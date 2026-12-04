//! Grouped fiber storage and batch kernels for `Steel02` and `Concrete02` (prototype).
//!
//! `FiberSection` splits its fibers into runs of consecutive fibers of one material type and identical
//! parameters. A `Steel02` or `Concrete02` run keeps its parameters once and every per-fiber field as its
//! own column (structure of arrays, one allocation per run), and is evaluated by a kernel that handles a
//! chunk of fibers per call with no `match` and no branches inside the per-fiber loop: every branch of the
//! scalar `Material::evaluate` is computed and the right result is chosen with a select. The loops can then
//! be vectorized; on x86-64 they also run through a copy compiled with AVX2 when the CPU has it.
//!
//! Each fiber does exactly the same floating-point operations as the scalar port in
//! `materials/steel02.rs` / `materials/concrete02.rs`, so results are bit-identical to it (the test below
//! checks this). `Steel02`'s three `powf` calls are library calls, so its loops stay scalar; the gain there
//! is the layout and the cached values. `Concrete02` vectorizes.

// The per-fiber loops index several arrays by the same `i` on purpose: that is the shape that vectorizes.
#![allow(clippy::needless_range_loop)]

use super::{Fiber, Material};

/// Fibers per chunk: the per-fiber temporaries live on the stack in arrays of this length.
pub(super) const CHUNK: usize = 16;

#[inline(always)]
fn sel(c: bool, a: f64, b: f64) -> f64 {
    if c {
        a
    } else {
        b
    }
}

/// Calls `$generic` through a copy compiled with AVX2 when the CPU has it (checked once, then a cached
/// load), otherwise directly. AVX2 only widens the vectors: Rust never contracts `a * b + c` into an FMA,
/// so both copies do the same operations and give the same bits.
macro_rules! dispatch_avx2 {
    ($self:ident, $avx2:ident, $generic:ident, ($($arg:ident),*)) => {{
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: `$avx2` is only `$generic` compiled with AVX2, which the check above found.
            return unsafe { $self.$avx2($($arg),*) };
        }
        $self.$generic($($arg),*)
    }};
}

/// The per-fiber columns of a run, `n` values each, stored back to back in one allocation.
#[derive(Debug, Clone)]
struct Columns<const K: usize> {
    n: usize,
    data: Vec<f64>,
}

impl<const K: usize> Columns<K> {
    fn new(n: usize) -> Self {
        Columns {
            n,
            data: vec![0.0; K * n],
        }
    }

    #[inline(always)]
    fn col(&self, k: usize, r: std::ops::Range<usize>) -> &[f64] {
        &self.data[k * self.n..(k + 1) * self.n][r]
    }

    #[inline(always)]
    fn set(&mut self, k: usize, j: usize, v: f64) {
        self.data[k * self.n + j] = v;
    }

    #[inline(always)]
    fn col_mut(&mut self, k: usize, r: std::ops::Range<usize>) -> &mut [f64] {
        &mut self.data[k * self.n..(k + 1) * self.n][r]
    }
}

/// Whether two `f64` parameters are the same value (bitwise, so `-0.0`/`0.0` and NaNs stay distinct).
fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits()
}

// ---------------------------------------------------------------------------------------------------------
// Steel02

/// `Steel02` parameters shared by every fiber of a run, plus `epsy` and `esh`, which the scalar port
/// recomputes on every call (computed here once, with its expressions, so caching changes no bits).
#[derive(Debug, Clone, Copy)]
struct Steel02Params {
    fy: f64,
    e0: f64,
    b: f64,
    r0: f64,
    cr1: f64,
    cr2: f64,
    a1: f64,
    a2: f64,
    a3: f64,
    a4: f64,
    epsy: f64,
    esh: f64,
}

/// Column indices of a `Steel02Run`: geometry, `Material::Steel02`'s history fields (`kon` as 0/1/2 so it
/// vectorizes with the rest), and `r`, the committed curve's curvature (a function of the history, kept
/// up to date on commit).
mod s02 {
    pub const Y: usize = 0;
    pub const AREA: usize = 1;
    pub const MIN: usize = 2;
    pub const MAX: usize = 3;
    pub const PL: usize = 4;
    pub const ASYM_STRAIN: usize = 5;
    pub const ASYM_STRESS: usize = 6;
    pub const REV_STRAIN: usize = 7;
    pub const REV_STRESS: usize = 8;
    pub const KON: usize = 9;
    pub const STRAIN: usize = 10;
    pub const STRESS: usize = 11;
    pub const R: usize = 12;
    pub const COUNT: usize = 13;
}

/// A run of consecutive `Steel02` fibers with identical parameters.
#[derive(Debug, Clone)]
pub(super) struct Steel02Run {
    p: Steel02Params,
    c: Columns<{ s02::COUNT }>,
}

/// Fibers per `Steel02` chunk (rebar runs are short, and every temporary below is an array this long).
pub(super) const STEEL_CHUNK: usize = 8;

/// One chunk's results: stress, tangent and the new history of each fiber, in `s02` column order
/// (`Y`/`AREA` unused).
pub(super) struct Steel02Chunk {
    pub stress: [f64; STEEL_CHUNK],
    pub tangent: [f64; STEEL_CHUNK],
    h: [[f64; STEEL_CHUNK]; s02::COUNT],
}

impl Steel02Chunk {
    pub fn new() -> Self {
        Steel02Chunk {
            stress: [0.0; STEEL_CHUNK],
            tangent: [0.0; STEEL_CHUNK],
            h: [[0.0; STEEL_CHUNK]; s02::COUNT],
        }
    }
}

/// `r` of a curve from `pl_strain` and `asymptote_strain`, as `steel02::evaluate` computes it.
#[inline(always)]
fn curvature(p: &Steel02Params, pl_strain: f64, asymptote_strain: f64) -> f64 {
    let xi = ((pl_strain - asymptote_strain) / p.epsy).abs();
    p.r0 * (1.0 - (p.cr1 * xi) / (p.cr2 + xi))
}

impl Steel02Run {
    /// Parameters of a `Steel02` material, or `None` for any other material.
    fn params(material: &Material) -> Option<Steel02Params> {
        let Material::Steel02 {
            fy,
            e0,
            b,
            r0,
            cr1,
            cr2,
            a1,
            a2,
            a3,
            a4,
            ..
        } = *material
        else {
            return None;
        };
        Some(Steel02Params {
            fy,
            e0,
            b,
            r0,
            cr1,
            cr2,
            a1,
            a2,
            a3,
            a4,
            epsy: fy / e0,
            esh: b * e0,
        })
    }

    /// Whether `a` and `b` can share a run: both `Steel02` with the same parameters.
    pub fn compatible(a: &Material, b: &Material) -> bool {
        match (Self::params(a), Self::params(b)) {
            (Some(p), Some(q)) => [
                (p.fy, q.fy),
                (p.e0, q.e0),
                (p.b, q.b),
                (p.r0, q.r0),
                (p.cr1, q.cr1),
                (p.cr2, q.cr2),
                (p.a1, q.a1),
                (p.a2, q.a2),
                (p.a3, q.a3),
                (p.a4, q.a4),
            ]
            .iter()
            .all(|&(x, y)| same(x, y)),
            _ => false,
        }
    }

    /// A run of `fibers`, which must all be `compatible` with the first.
    pub fn new(fibers: &[Fiber]) -> Self {
        let p = Self::params(&fibers[0].material).expect("Steel02 run of a non-Steel02 fiber");
        let mut c = Columns::new(fibers.len());
        for (j, fiber) in fibers.iter().enumerate() {
            debug_assert!(Self::compatible(&fibers[0].material, &fiber.material));
            let Material::Steel02 {
                min_strain,
                max_strain,
                pl_strain,
                asymptote_strain,
                asymptote_stress,
                reversal_strain,
                reversal_stress,
                kon,
                strain,
                stress,
                ..
            } = fiber.material
            else {
                unreachable!()
            };
            let kon = match kon {
                super::materials::Steel02Kon::Initial => 0.0,
                super::materials::Steel02Kon::Positive => 1.0,
                super::materials::Steel02Kon::Negative => 2.0,
            };
            let r = curvature(&p, pl_strain, asymptote_strain);
            let values = [
                fiber.y,
                fiber.area,
                min_strain,
                max_strain,
                pl_strain,
                asymptote_strain,
                asymptote_stress,
                reversal_strain,
                reversal_stress,
                kon,
                strain,
                stress,
                r,
            ];
            for (k, v) in values.into_iter().enumerate() {
                c.set(k, j, v);
            }
        }
        Steel02Run { p, c }
    }

    pub fn len(&self) -> usize {
        self.c.n
    }

    /// `(y, area)` of fibers `r`.
    pub fn geometry(&self, r: std::ops::Range<usize>) -> (&[f64], &[f64]) {
        (self.c.col(s02::Y, r.clone()), self.c.col(s02::AREA, r))
    }

    /// Evaluates fibers `start..start + len` (`len <= STEEL_CHUNK`) at `strain = eps0 - y * kappa` into
    /// `out`. Same operations per fiber as `steel02::evaluate`.
    pub fn evaluate(
        &self,
        start: usize,
        len: usize,
        eps0: f64,
        kappa: f64,
        out: &mut Steel02Chunk,
    ) {
        dispatch_avx2!(
            self,
            evaluate_avx2,
            evaluate_generic,
            (start, len, eps0, kappa, out)
        )
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn evaluate_avx2(
        &self,
        start: usize,
        len: usize,
        eps0: f64,
        kappa: f64,
        out: &mut Steel02Chunk,
    ) {
        self.evaluate_generic(start, len, eps0, kappa, out)
    }

    #[inline(always)]
    fn evaluate_generic(
        &self,
        start: usize,
        len: usize,
        eps0: f64,
        kappa: f64,
        out: &mut Steel02Chunk,
    ) {
        use s02::*;
        assert!(len <= STEEL_CHUNK);
        let p = self.p;
        let r = start..start + len;
        let col = |k| self.c.col(k, r.clone());
        let (y, cstrain, cstress, ckon) = (col(Y), col(STRAIN), col(STRESS), col(KON));
        let (cmin, cmax, cpl, cr) = (col(MIN), col(MAX), col(PL), col(R));
        let (casym_strain, casym_stress) = (col(ASYM_STRAIN), col(ASYM_STRESS));
        let (crev_strain, crev_stress) = (col(REV_STRAIN), col(REV_STRESS));
        let h = &mut out.h;

        // Pass 1: strain, first-increment initialization, and whether any fiber reverses or starts.
        let mut any_change = false;
        for i in 0..len {
            let strain = eps0 - y[i] * kappa;
            let dstrain = strain - cstrain[i];
            let init = ckon[i] == 0.0;
            let neg = dstrain < 0.0;
            let max_strain = sel(init, p.epsy, cmax[i]);
            let min_strain = sel(init, -p.epsy, cmin[i]);
            let kon = sel(init, sel(neg, 2.0, 1.0), ckon[i]);
            h[STRAIN][i] = strain;
            h[MAX][i] = max_strain;
            h[MIN][i] = min_strain;
            h[KON][i] = kon;
            h[ASYM_STRAIN][i] = sel(init, sel(neg, min_strain, max_strain), casym_strain[i]);
            h[ASYM_STRESS][i] = sel(init, sel(neg, -p.fy, p.fy), casym_stress[i]);
            h[PL][i] = sel(init, sel(neg, min_strain, max_strain), cpl[i]);
            h[REV_STRAIN][i] = crev_strain[i];
            h[REV_STRESS][i] = crev_stress[i];
            h[R][i] = cr[i];
            any_change |= init | (kon == 2.0 && dstrain > 0.0) | (kon == 1.0 && dstrain < 0.0);
        }

        // Pass 2, only when some fiber reverses (or takes its first increment): the new asymptote
        // intersection (one `pow` per fiber) and the curvature of the new curve.
        if any_change {
            let (fy, e0, epsy, esh) = (p.fy, p.e0, p.epsy, p.esh);
            for i in 0..len {
                let dstrain = h[STRAIN][i] - cstrain[i];
                let kon = h[KON][i];
                let up = kon == 2.0 && dstrain > 0.0;
                let down = kon == 1.0 && dstrain < 0.0;
                let (min0, max0) = (h[MIN][i], h[MAX][i]);
                let min_strain = sel(up && cstrain[i] < min0, cstrain[i], min0);
                let max_strain = sel(down && cstrain[i] > max0, cstrain[i], max0);
                let (rev_strain, rev_stress) = (cstrain[i], cstress[i]);
                let d1 = (max_strain - min_strain) / (2.0 * (sel(up, p.a4, p.a2) * epsy));
                let shift = 1.0 + sel(up, p.a3, p.a1) * d1.powf(0.8);
                let up_strain =
                    (fy * shift - esh * epsy * shift - rev_stress + e0 * rev_strain) / (e0 - esh);
                let up_stress = fy * shift + esh * (up_strain - epsy * shift);
                let down_strain =
                    (-fy * shift + esh * epsy * shift - rev_stress + e0 * rev_strain) / (e0 - esh);
                let down_stress = -fy * shift + esh * (down_strain + epsy * shift);
                let rev = up || down;
                h[KON][i] = sel(up, 1.0, sel(down, 2.0, kon));
                h[REV_STRAIN][i] = sel(rev, rev_strain, h[REV_STRAIN][i]);
                h[REV_STRESS][i] = sel(rev, rev_stress, h[REV_STRESS][i]);
                h[MIN][i] = min_strain;
                h[MAX][i] = max_strain;
                let asym_strain = sel(up, up_strain, sel(down, down_strain, h[ASYM_STRAIN][i]));
                let pl_strain = sel(up, max_strain, sel(down, min_strain, h[PL][i]));
                h[ASYM_STRAIN][i] = asym_strain;
                h[ASYM_STRESS][i] = sel(up, up_stress, sel(down, down_stress, h[ASYM_STRESS][i]));
                h[PL][i] = pl_strain;
                let changed = rev || ckon[i] == 0.0;
                h[R][i] = sel(changed, curvature(&p, pl_strain, asym_strain), h[R][i]);
            }
        }

        // Pass 3: Menegotto-Pinto curve (two `pow`s per fiber).
        let b = p.b;
        for i in 0..len {
            let (asym_strain, asym_stress) = (h[ASYM_STRAIN][i], h[ASYM_STRESS][i]);
            let (rev_strain, rev_stress) = (h[REV_STRAIN][i], h[REV_STRESS][i]);
            let r = h[R][i];
            let eps_ratio = (h[STRAIN][i] - rev_strain) / (asym_strain - rev_strain);
            let dum1 = 1.0 + eps_ratio.abs().powf(r);
            let dum2 = dum1.powf(1.0 / r);
            let stress = (b * eps_ratio + (1.0 - b) * eps_ratio / dum2)
                * (asym_stress - rev_stress)
                + rev_stress;
            out.stress[i] = stress;
            h[STRESS][i] = stress;
            out.tangent[i] = (b + (1.0 - b) / (dum1 * dum2)) * (asym_stress - rev_stress)
                / (asym_strain - rev_strain);
        }
    }

    /// Commits every fiber at `(eps0, kappa)`.
    pub fn commit(&mut self, eps0: f64, kappa: f64) {
        let mut out = Steel02Chunk::new();
        let mut start = 0;
        while start < self.len() {
            let len = STEEL_CHUNK.min(self.len() - start);
            self.evaluate(start, len, eps0, kappa, &mut out);
            for k in s02::MIN..s02::COUNT {
                self.c
                    .col_mut(k, start..start + len)
                    .copy_from_slice(&out.h[k][..len]);
            }
            start += len;
        }
    }
}

// ---------------------------------------------------------------------------------------------------------
// Concrete02

/// `Concrete02` parameters shared by every fiber of a run, plus what the scalar port recomputes on every
/// call although it depends only on them (`ec0`, the softening slope, the tension envelope's corners and
/// point R), computed once with its expressions.
#[derive(Debug, Clone, Copy)]
struct Concrete02Params {
    fc: f64,
    epsc0: f64,
    fcu: f64,
    epscu: f64,
    rat: f64,
    ft: f64,
    ets: f64,
    ec0: f64,
    soft_tangent: f64,
    reload_strain: f64,
    reload_stress: f64,
    tens_eps0: f64,
    tens_epsu: f64,
}

/// Column indices of a `Concrete02Run`: geometry, `Material::Concrete02`'s history, and four functions of
/// the committed history the scalar port recomputes on every call (the reloading line through the previous
/// minimum and the tension unloading slope), kept up to date on commit.
mod c02 {
    pub const Y: usize = 0;
    pub const AREA: usize = 1;
    pub const MIN: usize = 2;
    pub const TENSION: usize = 3;
    pub const STRAIN: usize = 4;
    pub const STRESS: usize = 5;
    pub const TANGENT: usize = 6;
    pub const MIN_STRESS: usize = 7;
    pub const RELOAD_SLOPE: usize = 8;
    pub const ZERO_STRESS: usize = 9;
    pub const WITHIN_TANGENT: usize = 10;
    pub const COUNT: usize = 11;
}

/// A run of consecutive `Concrete02` fibers with identical parameters. A trial needs one division per
/// fiber, against about fifteen in the scalar port, with the same bits.
#[derive(Debug, Clone)]
pub(super) struct Concrete02Run {
    p: Concrete02Params,
    c: Columns<{ c02::COUNT }>,
}

/// `concrete02_compr_envlp` with the cached slope, branch-free.
#[inline(always)]
fn compr_envlp(p: &Concrete02Params, strain: f64) -> (f64, f64) {
    let ratio = strain / p.epsc0;
    let rising = strain >= p.epsc0;
    let softening = strain > p.epscu;
    let stress = sel(
        rising,
        p.fc * ratio * (2.0 - ratio),
        sel(softening, p.soft_tangent * (strain - p.epsc0) + p.fc, p.fcu),
    );
    let tangent = sel(
        rising,
        p.ec0 * (1.0 - ratio),
        sel(softening, p.soft_tangent, 1.0e-10),
    );
    (stress, tangent)
}

/// `concrete02_tens_envlp` with the cached corners, branch-free.
#[inline(always)]
fn tens_envlp(p: &Concrete02Params, strain: f64) -> (f64, f64) {
    let elastic = strain <= p.tens_eps0;
    let softening = strain <= p.tens_epsu;
    let softened = p.ft - p.ets * (strain - p.tens_eps0);
    let stress = sel(elastic, strain * p.ec0, sel(softening, softened, 0.0));
    let tangent = sel(elastic, p.ec0, sel(softening, -p.ets, 1.0e-10));
    (stress, tangent)
}

/// `(min_stress, reload_slope, zero_stress_strain, within_tangent)` of a committed
/// `(min_strain, tension_strain)`, with `concrete02::evaluate`'s expressions.
#[inline(always)]
fn c02_derived(p: &Concrete02Params, min_strain: f64, tension_strain: f64) -> [f64; 4] {
    let (min_stress, _) = compr_envlp(p, min_strain);
    let reload_slope = (min_stress - p.reload_stress) / (min_strain - p.reload_strain);
    let zero_stress_strain = min_strain - min_stress / reload_slope;
    let (peak_stress, _) = tens_envlp(p, tension_strain);
    let within_tangent = sel(tension_strain != 0.0, peak_stress / tension_strain, p.ec0);
    [min_stress, reload_slope, zero_stress_strain, within_tangent]
}

/// One fiber's committed state, as read from the columns.
struct C02State {
    strain: f64,
    stress: f64,
    tangent: f64,
    min_strain: f64,
    tension_strain: f64,
    min_stress: f64,
    reload_slope: f64,
    zero_stress_strain: f64,
    within_tangent: f64,
}

/// One fiber's trial result and the history it would commit.
struct C02Next {
    stress: f64,
    tangent: f64,
    strain: f64,
    min_strain: f64,
    tension_strain: f64,
}

/// One fiber at `strain`: every branch of `concrete02::evaluate` computed, the right one selected.
#[inline(always)]
fn c02_trial(p: &Concrete02Params, s: &C02State, strain: f64) -> C02Next {
    let ec0 = p.ec0;
    // `Concrete02.cpp` returns early below `DBL_EPSILON`: nothing changes.
    let unchanged = (strain - s.strain).abs() < f64::EPSILON;

    // New compression minimum: on the envelope.
    let new_min = strain < s.min_strain;
    let (env_stress, env_tangent) = compr_envlp(p, strain);

    // Unloading/reloading, compression side of the reloading line's zero-stress strain.
    let (reload_slope, zero_stress_strain) = (s.reload_slope, s.zero_stress_strain);
    let compression = strain <= zero_stress_strain;
    let lower = s.min_stress + reload_slope * (strain - s.min_strain);
    let upper = reload_slope * 0.5 * (strain - zero_stress_strain);
    let s0 = s.stress + ec0 * (strain - s.strain);
    let below = s0 <= lower;
    let s1 = sel(below, lower, s0);
    let t1 = sel(below, reload_slope, ec0);
    let above = s1 >= upper;
    let c_stress = sel(above, upper, s1);
    let c_tangent = sel(above, 0.5 * reload_slope, t1);

    // Tension side: below the tension peak reached so far, or past it on the envelope.
    let within = strain <= zero_stress_strain + s.tension_strain;
    let w_stress = s.within_tangent * (strain - zero_stress_strain);
    let new_tension = strain - zero_stress_strain;
    let (p_stress, p_tangent) = tens_envlp(p, new_tension);

    let t_stress = sel(within, w_stress, p_stress);
    let t_tangent = sel(within, s.within_tangent, p_tangent);
    let b_stress = sel(compression, c_stress, t_stress);
    let b_tangent = sel(compression, c_tangent, t_tangent);
    let tension_updated = !new_min && !compression && !within;
    C02Next {
        stress: sel(unchanged, s.stress, sel(new_min, env_stress, b_stress)),
        tangent: sel(unchanged, s.tangent, sel(new_min, env_tangent, b_tangent)),
        strain: sel(unchanged, s.strain, strain),
        min_strain: sel(!unchanged && new_min, strain, s.min_strain),
        tension_strain: sel(!unchanged && tension_updated, new_tension, s.tension_strain),
    }
}

impl Concrete02Run {
    fn params(material: &Material) -> Option<Concrete02Params> {
        let Material::Concrete02 {
            fc,
            epsc0,
            fcu,
            epscu,
            rat,
            ft,
            ets,
            ..
        } = *material
        else {
            return None;
        };
        let ec0 = 2.0 * fc / epsc0;
        let reload_strain = (fcu - rat * ec0 * epscu) / (ec0 * (1.0 - rat));
        Some(Concrete02Params {
            fc,
            epsc0,
            fcu,
            epscu,
            rat,
            ft,
            ets,
            ec0,
            soft_tangent: (fcu - fc) / (epscu - epsc0),
            reload_strain,
            reload_stress: ec0 * reload_strain,
            tens_eps0: ft / ec0,
            tens_epsu: ft * (1.0 / ets + 1.0 / ec0),
        })
    }

    /// Whether `a` and `b` can share a run: both `Concrete02` with the same parameters.
    pub fn compatible(a: &Material, b: &Material) -> bool {
        match (Self::params(a), Self::params(b)) {
            (Some(p), Some(q)) => [
                (p.fc, q.fc),
                (p.epsc0, q.epsc0),
                (p.fcu, q.fcu),
                (p.epscu, q.epscu),
                (p.rat, q.rat),
                (p.ft, q.ft),
                (p.ets, q.ets),
            ]
            .iter()
            .all(|&(x, y)| same(x, y)),
            _ => false,
        }
    }

    /// A run of `fibers`, which must all be `compatible` with the first.
    pub fn new(fibers: &[Fiber]) -> Self {
        let p =
            Self::params(&fibers[0].material).expect("Concrete02 run of a non-Concrete02 fiber");
        let mut c = Columns::new(fibers.len());
        for (j, fiber) in fibers.iter().enumerate() {
            debug_assert!(Self::compatible(&fibers[0].material, &fiber.material));
            let Material::Concrete02 {
                min_strain,
                tension_strain,
                strain,
                stress,
                tangent,
                ..
            } = fiber.material
            else {
                unreachable!()
            };
            let [a, b, d, e] = c02_derived(&p, min_strain, tension_strain);
            let values = [
                fiber.y,
                fiber.area,
                min_strain,
                tension_strain,
                strain,
                stress,
                tangent,
                a,
                b,
                d,
                e,
            ];
            for (k, v) in values.into_iter().enumerate() {
                c.set(k, j, v);
            }
        }
        Concrete02Run { p, c }
    }

    pub fn len(&self) -> usize {
        self.c.n
    }

    /// `(y, area)` of fibers `r`.
    pub fn geometry(&self, r: std::ops::Range<usize>) -> (&[f64], &[f64]) {
        (self.c.col(c02::Y, r.clone()), self.c.col(c02::AREA, r))
    }

    /// Calls `f(i, trial)` for fibers `start..start + len` (`i` counted from `start`).
    #[inline(always)]
    fn for_each_trial(
        &self,
        start: usize,
        len: usize,
        eps0: f64,
        kappa: f64,
        mut f: impl FnMut(usize, C02Next),
    ) {
        use c02::*;
        let r = start..start + len;
        let col = |k| self.c.col(k, r.clone());
        let (y, strain, stress, tangent, min, tension) = (
            col(Y),
            col(STRAIN),
            col(STRESS),
            col(TANGENT),
            col(MIN),
            col(TENSION),
        );
        let (min_stress, reload_slope, zero_stress, within) = (
            col(MIN_STRESS),
            col(RELOAD_SLOPE),
            col(ZERO_STRESS),
            col(WITHIN_TANGENT),
        );
        for i in 0..len {
            let s = C02State {
                strain: strain[i],
                stress: stress[i],
                tangent: tangent[i],
                min_strain: min[i],
                tension_strain: tension[i],
                min_stress: min_stress[i],
                reload_slope: reload_slope[i],
                zero_stress_strain: zero_stress[i],
                within_tangent: within[i],
            };
            f(i, c02_trial(&self.p, &s, eps0 - y[i] * kappa));
        }
    }

    /// Stress and tangent of fibers `start..start + len` (`len <= CHUNK`) at `strain = eps0 - y * kappa`.
    pub fn evaluate(
        &self,
        start: usize,
        len: usize,
        eps0: f64,
        kappa: f64,
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        dispatch_avx2!(
            self,
            evaluate_avx2,
            evaluate_generic,
            (start, len, eps0, kappa, stress, tangent)
        )
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn evaluate_avx2(
        &self,
        start: usize,
        len: usize,
        eps0: f64,
        kappa: f64,
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        self.evaluate_generic(start, len, eps0, kappa, stress, tangent)
    }

    #[inline(always)]
    fn evaluate_generic(
        &self,
        start: usize,
        len: usize,
        eps0: f64,
        kappa: f64,
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        let (stress, tangent) = (&mut stress[..len], &mut tangent[..len]);
        self.for_each_trial(start, len, eps0, kappa, |i, t| {
            stress[i] = t.stress;
            tangent[i] = t.tangent;
        });
    }

    /// Commits every fiber at `(eps0, kappa)`.
    pub fn commit(&mut self, eps0: f64, kappa: f64) {
        dispatch_avx2!(self, commit_avx2, commit_generic, (eps0, kappa))
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn commit_avx2(&mut self, eps0: f64, kappa: f64) {
        self.commit_generic(eps0, kappa)
    }

    #[inline(always)]
    fn commit_generic(&mut self, eps0: f64, kappa: f64) {
        use c02::*;
        let mut next = [[0.0; CHUNK]; COUNT];
        let mut start = 0;
        while start < self.len() {
            let len = CHUNK.min(self.len() - start);
            let p = self.p;
            self.for_each_trial(start, len, eps0, kappa, |i, t| {
                let [a, b, c, d] = c02_derived(&p, t.min_strain, t.tension_strain);
                next[MIN][i] = t.min_strain;
                next[TENSION][i] = t.tension_strain;
                next[STRAIN][i] = t.strain;
                next[STRESS][i] = t.stress;
                next[TANGENT][i] = t.tangent;
                next[MIN_STRESS][i] = a;
                next[RELOAD_SLOPE][i] = b;
                next[ZERO_STRESS][i] = c;
                next[WITHIN_TANGENT][i] = d;
            });
            for (k, values) in next.iter().enumerate().skip(MIN) {
                self.c
                    .col_mut(k, start..start + len)
                    .copy_from_slice(&values[..len]);
            }
            start += len;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-random sequence (no `rand` dependency).
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    enum AnyRun {
        Steel(Steel02Run),
        Concrete(Concrete02Run),
    }

    impl AnyRun {
        fn new(fibers: &[Fiber]) -> Self {
            match fibers[0].material {
                Material::Steel02 { .. } => AnyRun::Steel(Steel02Run::new(fibers)),
                _ => AnyRun::Concrete(Concrete02Run::new(fibers)),
            }
        }

        /// `(stress, tangent)` of every fiber, chunk by chunk.
        fn trial(&self, eps0: f64, kappa: f64) -> Vec<(f64, f64)> {
            let mut responses = Vec::new();
            match self {
                AnyRun::Steel(run) => {
                    let mut out = Steel02Chunk::new();
                    for start in (0..run.len()).step_by(STEEL_CHUNK) {
                        let len = STEEL_CHUNK.min(run.len() - start);
                        run.evaluate(start, len, eps0, kappa, &mut out);
                        responses.extend((0..len).map(|i| (out.stress[i], out.tangent[i])));
                    }
                }
                AnyRun::Concrete(run) => {
                    let (mut stress, mut tangent) = ([0.0; CHUNK], [0.0; CHUNK]);
                    for start in (0..run.len()).step_by(CHUNK) {
                        let len = CHUNK.min(run.len() - start);
                        run.evaluate(start, len, eps0, kappa, &mut stress, &mut tangent);
                        responses.extend((0..len).map(|i| (stress[i], tangent[i])));
                    }
                }
            }
            responses
        }

        fn commit(&mut self, eps0: f64, kappa: f64) {
            match self {
                AnyRun::Steel(run) => run.commit(eps0, kappa),
                AnyRun::Concrete(run) => run.commit(eps0, kappa),
            }
        }
    }

    /// Random cyclic strain histories with several trials per commit (including repeats of the committed
    /// strain, which hit Concrete02's early return) over 37 fibers (not a multiple of any chunk or vector
    /// width): the batch kernels must match `Material::evaluate` bit for bit.
    #[test]
    fn batch_kernels_match_scalar_material_evaluate() {
        let materials = [
            Material::steel02(420.0, 200000.0, 0.01, 18.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0),
            Material::steel02(
                355.0, 200000.0, 0.02, 20.0, 0.925, 0.15, 0.04, 1.0, 0.04, 1.0,
            ),
            Material::concrete02(42.0, 0.0025, 30.0, 0.02, 0.1, 3.0, 1500.0),
            Material::concrete02(35.0, 0.002, 7.0, 0.006, 0.1, 3.0, 1500.0),
        ];
        let mut rng = Lcg(42);
        for material in materials {
            let n = 37;
            let fibers: Vec<Fiber> = (0..n)
                .map(|k| Fiber::new(k as f64 - 18.0, 1.0, material.clone()))
                .collect();
            let mut scalar: Vec<Material> = fibers.iter().map(|f| f.material.clone()).collect();
            let mut run = AnyRun::new(&fibers);
            let mut amp = 0.0;
            let (mut eps0, mut kappa) = (0.0, 0.0);
            for step in 0..400 {
                amp += 2.5e-6;
                let base_k = amp * (step as f64 * 0.37).sin();
                let base_e = -3.0e-4 * rng.next();
                for trial in 0..4 {
                    let (e, k) = if trial == 0 {
                        (eps0, kappa) // the committed state itself
                    } else {
                        (
                            base_e + 1e-5 * (rng.next() - 0.5),
                            base_k * (1.0 + 0.2 * (rng.next() - 0.5)),
                        )
                    };
                    let batch = run.trial(e, k);
                    for (i, m) in scalar.iter().enumerate() {
                        let (s, t) = m.trial_stress_tangent(e - fibers[i].y * k);
                        let (bs, bt) = batch[i];
                        assert_eq!(
                            (s.to_bits(), t.to_bits()),
                            (bs.to_bits(), bt.to_bits()),
                            "step {step} trial {trial} fiber {i}: {s} {t} vs {bs} {bt}"
                        );
                    }
                }
                eps0 = base_e;
                kappa = base_k;
                for (i, m) in scalar.iter_mut().enumerate() {
                    *m = m.commit(eps0 - fibers[i].y * kappa);
                }
                run.commit(eps0, kappa);
            }
        }
    }
}
