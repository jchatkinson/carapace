//! Grouped fiber storage and batch kernels for `Steel01`, `Concrete01`, `Steel02` and `Concrete02`.
//!
//! `FiberSection` and `FiberSection3` split their fibers into runs of consecutive fibers of one material
//! type with identical parameters ([`group`]). A run of one of these four materials keeps its parameters
//! once and every per-fiber history field as its own column (structure of arrays, one allocation per run).
//! It is evaluated a chunk of fibers at a time, from strains the section computes, by a kernel with no
//! `match` and no branches inside the per-fiber loop: every branch of the scalar `Material::evaluate` is
//! computed and the right result chosen with a select. The loops can then be vectorized; on x86-64 they
//! also run through a copy compiled with AVX2 when the CPU has it. Any other material stays a plain
//! `Material` per fiber ([`MaterialRun::Other`]).
//!
//! Each fiber does exactly the same floating-point operations as the scalar ports in `materials/`, so
//! results are bit-identical to them (the tests below check this). Values the ports recompute on every call
//! but that depend only on the parameters or only on the committed history are cached, computed with the
//! ports' own expressions. `powf` is a library call, so the passes that need it (`Steel02` reversals and
//! curve, `Steel01`'s hardening shift at commit) stay scalar.

// The per-fiber loops index several arrays by the same `i` on purpose: that is the shape that vectorizes.
#![allow(clippy::needless_range_loop)]

use super::materials::{menegotto_pinto_powers, Steel01Loading, Steel02Kon};
use super::Material;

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
    fn get(&self, k: usize, j: usize) -> f64 {
        self.data[k * self.n + j]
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

// ---------------------------------------------------------------------------------------------------------
// Runs of any material

/// The materials of a run of consecutive fibers, in the original fiber order.
#[derive(Debug, Clone)]
pub(super) enum MaterialRun {
    Steel01(Steel01Run),
    Concrete01(Concrete01Run),
    Steel02(Steel02Run),
    Concrete02(Concrete02Run),
    Other(Vec<Material>),
}

/// Which batch kernel, if any, handles `m`, and the parameters a run of it must share.
fn kind(m: &Material) -> Option<(u8, Vec<u64>)> {
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect();
    match *m {
        Material::Steel01 {
            fy,
            e0,
            b,
            a1,
            a2,
            a3,
            a4,
            ..
        } => Some((1, bits(&[fy, e0, b, a1, a2, a3, a4]))),
        Material::Concrete01 {
            fpc,
            epsc0,
            fpcu,
            epscu,
            ..
        } => Some((2, bits(&[fpc, epsc0, fpcu, epscu]))),
        Material::Steel02 {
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
        } => Some((3, bits(&[fy, e0, b, r0, cr1, cr2, a1, a2, a3, a4]))),
        Material::Concrete02 {
            fc,
            epsc0,
            fcu,
            epscu,
            rat,
            ft,
            ets,
            ..
        } => Some((4, bits(&[fc, epsc0, fcu, epscu, rat, ft, ets]))),
        _ => None,
    }
}

/// Splits `materials` into runs of consecutive fibers that share a kernel and its parameters (any other
/// materials form `Other` runs), returning each run's length and materials.
pub(super) fn group(materials: &[&Material]) -> Vec<(usize, MaterialRun)> {
    let mut runs = Vec::new();
    let mut rest = materials;
    while let Some(first) = rest.first() {
        let key = kind(first);
        let len = rest
            .iter()
            .take_while(|m| match &key {
                Some(_) => kind(m) == key,
                None => kind(m).is_none(),
            })
            .count();
        let (group, tail) = rest.split_at(len);
        let run = match key.map(|(k, _)| k) {
            Some(1) => MaterialRun::Steel01(Steel01Run::new(group)),
            Some(2) => MaterialRun::Concrete01(Concrete01Run::new(group)),
            Some(3) => MaterialRun::Steel02(Steel02Run::new(group)),
            Some(4) => MaterialRun::Concrete02(Concrete02Run::new(group)),
            _ => MaterialRun::Other(group.iter().map(|m| (*m).clone()).collect()),
        };
        runs.push((len, run));
        rest = tail;
    }
    runs
}

impl MaterialRun {
    pub fn len(&self) -> usize {
        match self {
            MaterialRun::Steel01(r) => r.c.n,
            MaterialRun::Concrete01(r) => r.c.n,
            MaterialRun::Steel02(r) => r.c.n,
            MaterialRun::Concrete02(r) => r.c.n,
            MaterialRun::Other(m) => m.len(),
        }
    }

    /// Stress and tangent of fibers `start..start + strain.len()` (at most `CHUNK`) at `strain`.
    #[inline(always)]
    fn trial(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        match self {
            MaterialRun::Steel01(r) => r.trial(start, strain, stress, tangent),
            MaterialRun::Concrete01(r) => r.trial(start, strain, stress, tangent),
            MaterialRun::Steel02(r) => r.trial(start, strain, stress, tangent),
            MaterialRun::Concrete02(r) => r.trial(start, strain, stress, tangent),
            MaterialRun::Other(m) => {
                for (i, &e) in strain.iter().enumerate() {
                    (stress[i], tangent[i]) = m[start + i].trial_stress_tangent(e);
                }
            }
        }
    }

    /// Commits fibers `start..start + strain.len()` (at most `CHUNK`) at `strain`.
    fn commit(&mut self, start: usize, strain: &[f64]) {
        match self {
            MaterialRun::Steel01(r) => r.commit(start, strain),
            MaterialRun::Concrete01(r) => r.commit(start, strain),
            MaterialRun::Steel02(r) => r.commit(start, strain),
            MaterialRun::Concrete02(r) => r.commit(start, strain),
            MaterialRun::Other(m) => {
                for (i, &e) in strain.iter().enumerate() {
                    m[start + i] = m[start + i].commit(e);
                }
            }
        }
    }

    /// Calls `f(j, strain, stress, tangent)` for every fiber `j` of the run in order, where fiber `j`'s
    /// strain is `strain_of(j)`.
    #[inline(always)]
    pub fn for_each_response(
        &self,
        strain_of: impl Fn(usize) -> f64,
        mut f: impl FnMut(usize, f64, f64, f64),
    ) {
        let (mut strain, mut stress, mut tangent) = ([0.0; CHUNK], [0.0; CHUNK], [0.0; CHUNK]);
        let n = self.len();
        let mut start = 0;
        while start < n {
            let len = CHUNK.min(n - start);
            for i in 0..len {
                strain[i] = strain_of(start + i);
            }
            self.trial(start, &strain[..len], &mut stress, &mut tangent);
            for i in 0..len {
                f(start + i, strain[i], stress[i], tangent[i]);
            }
            start += len;
        }
    }

    /// Commits every fiber `j` of the run at `strain_of(j)`.
    pub fn commit_all(&mut self, strain_of: impl Fn(usize) -> f64) {
        let mut strain = [0.0; CHUNK];
        let n = self.len();
        let mut start = 0;
        while start < n {
            let len = CHUNK.min(n - start);
            for i in 0..len {
                strain[i] = strain_of(start + i);
            }
            self.commit(start, &strain[..len]);
            start += len;
        }
    }
}

// ---------------------------------------------------------------------------------------------------------
// Steel01

/// `Steel01` parameters shared by a run, plus the parameter-only values `steel01::evaluate` recomputes.
#[derive(Debug, Clone, Copy)]
struct Steel01Params {
    e0: f64,
    a1: f64,
    a2: f64,
    a3: f64,
    a4: f64,
    fy_one_minus_b: f64,
    esh: f64,
    epsy: f64,
}

/// Column indices of a `Steel01Run`: `Material::Steel01`'s history, `loading` as 0 (none), 1 (loading)
/// or 2 (unloading).
mod s01 {
    pub const MIN: usize = 0;
    pub const MAX: usize = 1;
    pub const SHIFT_P: usize = 2;
    pub const SHIFT_N: usize = 3;
    pub const LOADING: usize = 4;
    pub const STRAIN: usize = 5;
    pub const STRESS: usize = 6;
    pub const TANGENT: usize = 7;
    pub const COUNT: usize = 8;
}

/// A run of consecutive `Steel01` fibers with identical parameters. The trial stress does not depend on
/// the loading-direction bookkeeping (it only updates the hardening shifts for later steps), so a trial is
/// branch-free and needs no `powf`; the bookkeeping runs on commit.
#[derive(Debug, Clone)]
pub(super) struct Steel01Run {
    p: Steel01Params,
    c: Columns<{ s01::COUNT }>,
}

impl Steel01Run {
    fn new(materials: &[&Material]) -> Self {
        let Material::Steel01 {
            fy,
            e0,
            b,
            a1,
            a2,
            a3,
            a4,
            ..
        } = *materials[0]
        else {
            unreachable!()
        };
        let p = Steel01Params {
            e0,
            a1,
            a2,
            a3,
            a4,
            fy_one_minus_b: fy * (1.0 - b),
            esh: b * e0,
            epsy: fy / e0,
        };
        let mut c = Columns::new(materials.len());
        for (j, m) in materials.iter().enumerate() {
            let Material::Steel01 {
                min_strain,
                max_strain,
                shift_p,
                shift_n,
                loading,
                strain,
                stress,
                tangent,
                ..
            } = **m
            else {
                unreachable!()
            };
            let loading = match loading {
                Steel01Loading::None => 0.0,
                Steel01Loading::Loading => 1.0,
                Steel01Loading::Unloading => 2.0,
            };
            let values = [
                min_strain, max_strain, shift_p, shift_n, loading, strain, stress, tangent,
            ];
            for (k, v) in values.into_iter().enumerate() {
                c.set(k, j, v);
            }
        }
        Steel01Run { p, c }
    }

    fn trial(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        dispatch_avx2!(
            self,
            trial_avx2,
            trial_generic,
            (start, strain, stress, tangent)
        )
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn trial_avx2(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        self.trial_generic(start, strain, stress, tangent)
    }

    /// `steel01::evaluate`'s stress and tangent, branch-free.
    #[inline(always)]
    fn trial_generic(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        use s01::*;
        let len = strain.len();
        let r = start..start + len;
        let col = |k| self.c.col(k, r.clone());
        let (cstrain, cstress, ctangent) = (col(STRAIN), col(STRESS), col(TANGENT));
        let (shift_p, shift_n) = (col(SHIFT_P), col(SHIFT_N));
        let (stress, tangent) = (&mut stress[..len], &mut tangent[..len]);
        let p = self.p;
        for i in 0..len {
            let e = strain[i];
            let dstrain = e - cstrain[i];
            let unchanged = dstrain.abs() <= f64::EPSILON;
            let c1 = p.esh * e;
            let c2 = shift_n[i] * p.fy_one_minus_b;
            let c3 = shift_p[i] * p.fy_one_minus_b;
            let c = cstress[i] + p.e0 * dstrain;
            let s = (c1 - c2).max((c1 + c3).min(c));
            let t = sel((s - c).abs() < f64::EPSILON, p.e0, p.esh);
            stress[i] = sel(unchanged, cstress[i], s);
            tangent[i] = sel(unchanged, ctangent[i], t);
        }
    }

    /// The stress and tangent from `trial`, then `steel01::evaluate`'s loading bookkeeping per fiber.
    fn commit(&mut self, start: usize, strain: &[f64]) {
        use s01::*;
        let (mut stress, mut tangent) = ([0.0; CHUNK], [0.0; CHUNK]);
        self.trial(start, strain, &mut stress, &mut tangent);
        let p = self.p;
        for (i, &e) in strain.iter().enumerate() {
            let j = start + i;
            let dstrain = e - self.c.get(STRAIN, j);
            if dstrain.abs() <= f64::EPSILON {
                continue;
            }
            let cstrain = self.c.get(STRAIN, j);
            let (mut min_strain, mut max_strain) = (self.c.get(MIN, j), self.c.get(MAX, j));
            let mut loading = self.c.get(LOADING, j);
            if loading == 0.0 && dstrain != 0.0 {
                loading = if dstrain > 0.0 { 1.0 } else { 2.0 };
            }
            if loading == 1.0 && dstrain < 0.0 {
                loading = 2.0;
                if cstrain > max_strain {
                    max_strain = cstrain;
                }
                let shift_n =
                    1.0 + p.a1 * ((max_strain - min_strain) / (2.0 * p.a2 * p.epsy)).powf(0.8);
                self.c.set(SHIFT_N, j, shift_n);
            }
            if loading == 2.0 && dstrain > 0.0 {
                loading = 1.0;
                if cstrain < min_strain {
                    min_strain = cstrain;
                }
                let shift_p =
                    1.0 + p.a3 * ((max_strain - min_strain) / (2.0 * p.a4 * p.epsy)).powf(0.8);
                self.c.set(SHIFT_P, j, shift_p);
            }
            self.c.set(MIN, j, min_strain);
            self.c.set(MAX, j, max_strain);
            self.c.set(LOADING, j, loading);
            self.c.set(STRAIN, j, e);
            self.c.set(STRESS, j, stress[i]);
            self.c.set(TANGENT, j, tangent[i]);
        }
    }
}

// ---------------------------------------------------------------------------------------------------------
// Concrete01

/// `Concrete01` parameters shared by a run, plus `ec0` and the softening slope, which
/// `concrete01::evaluate` recomputes.
#[derive(Debug, Clone, Copy)]
struct Concrete01Params {
    fpc: f64,
    epsc0: f64,
    fpcu: f64,
    epscu: f64,
    ec0: f64,
    soft_tangent: f64,
}

/// Column indices of a `Concrete01Run`: `Material::Concrete01`'s history.
mod c01 {
    pub const MIN: usize = 0;
    pub const END: usize = 1;
    pub const SLOPE: usize = 2;
    pub const STRAIN: usize = 3;
    pub const STRESS: usize = 4;
    pub const TANGENT: usize = 5;
    pub const COUNT: usize = 6;
}

/// A run of consecutive `Concrete01` fibers with identical parameters.
#[derive(Debug, Clone)]
pub(super) struct Concrete01Run {
    p: Concrete01Params,
    c: Columns<{ c01::COUNT }>,
}

/// `concrete01_envelope`, branch-free.
#[inline(always)]
fn c01_envelope(p: &Concrete01Params, strain: f64) -> (f64, f64) {
    let rising = strain > p.epsc0;
    let softening = strain > p.epscu;
    let eta = strain / p.epsc0;
    let rise_stress = p.fpc * (2.0 * eta - eta * eta);
    let rise_tangent = p.ec0 * (1.0 - eta);
    let soft_stress = p.fpc + p.soft_tangent * (strain - p.epsc0);
    (
        sel(rising, rise_stress, sel(softening, soft_stress, p.fpcu)),
        sel(rising, rise_tangent, sel(softening, p.soft_tangent, 0.0)),
    )
}

/// `concrete01_unload`, branch-free: `(end_strain, unload_slope)`.
#[inline(always)]
fn c01_unload(p: &Concrete01Params, min_strain: f64, stress_at_min: f64) -> (f64, f64) {
    let temp_strain = sel(min_strain < p.epscu, p.epscu, min_strain);
    let eta = temp_strain / p.epsc0;
    let ratio = sel(
        eta < 2.0,
        0.145 * eta * eta + 0.13 * eta,
        0.707 * (eta - 2.0) + 0.834,
    );
    let end_strain = ratio * p.epsc0;
    let temp1 = min_strain - end_strain;
    let temp2 = stress_at_min / p.ec0;
    let first = temp1 > -f64::EPSILON;
    let second = temp1 <= temp2;
    (
        sel(
            first,
            end_strain,
            sel(second, min_strain - temp1, min_strain - temp2),
        ),
        sel(first, p.ec0, sel(second, stress_at_min / temp1, p.ec0)),
    )
}

/// One `Concrete01` fiber's trial result and the history it would commit.
struct C01Next {
    stress: f64,
    tangent: f64,
    strain: f64,
    min_strain: f64,
    end_strain: f64,
    unload_slope: f64,
}

/// `concrete01::evaluate`, every branch computed and the right one selected.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn c01_trial(
    p: &Concrete01Params,
    strain: f64,
    cstrain: f64,
    cstress: f64,
    ctangent: f64,
    min_strain: f64,
    end_strain: f64,
    unload_slope: f64,
) -> C01Next {
    let unchanged = (strain - cstrain).abs() < f64::EPSILON;
    let tension = strain > 0.0;
    let temp_stress = cstress + unload_slope * strain - unload_slope * cstrain;

    // Further into compression: `reload()`.
    let further = strain < cstrain;
    let on_envelope = strain <= min_strain;
    let (env_stress, env_tangent) = c01_envelope(p, strain);
    let (env_end, env_slope) = c01_unload(p, strain, env_stress);
    let on_line = strain <= end_strain;
    let line_stress = unload_slope * (strain - end_strain);
    let r_stress = sel(on_envelope, env_stress, sel(on_line, line_stress, 0.0));
    let r_tangent = sel(on_envelope, env_tangent, sel(on_line, unload_slope, 0.0));
    let r_min = sel(on_envelope, strain, min_strain);
    let r_end = sel(on_envelope, env_end, end_strain);
    let r_slope = sel(on_envelope, env_slope, unload_slope);
    let unload_wins = temp_stress > r_stress;
    let r_stress = sel(unload_wins, temp_stress, r_stress);
    let r_tangent = sel(unload_wins, r_slope, r_tangent);

    // Otherwise on the unload line, or at zero stress past it.
    let below = temp_stress <= 0.0;
    let u_stress = sel(below, temp_stress, 0.0);
    let u_tangent = sel(below, unload_slope, 0.0);

    let stress = sel(further, r_stress, u_stress);
    let tangent = sel(further, r_tangent, u_tangent);
    let compressed = !unchanged && !tension && further;
    C01Next {
        stress: sel(unchanged, cstress, sel(tension, 0.0, stress)),
        tangent: sel(unchanged, ctangent, sel(tension, 0.0, tangent)),
        strain: sel(unchanged, cstrain, strain),
        min_strain: sel(compressed, r_min, min_strain),
        end_strain: sel(compressed, r_end, end_strain),
        unload_slope: sel(compressed, r_slope, unload_slope),
    }
}

impl Concrete01Run {
    fn new(materials: &[&Material]) -> Self {
        let Material::Concrete01 {
            fpc,
            epsc0,
            fpcu,
            epscu,
            ..
        } = *materials[0]
        else {
            unreachable!()
        };
        let p = Concrete01Params {
            fpc,
            epsc0,
            fpcu,
            epscu,
            ec0: 2.0 * fpc / epsc0,
            soft_tangent: (fpc - fpcu) / (epsc0 - epscu),
        };
        let mut c = Columns::new(materials.len());
        for (j, m) in materials.iter().enumerate() {
            let Material::Concrete01 {
                min_strain,
                end_strain,
                unload_slope,
                strain,
                stress,
                tangent,
                ..
            } = **m
            else {
                unreachable!()
            };
            let values = [
                min_strain,
                end_strain,
                unload_slope,
                strain,
                stress,
                tangent,
            ];
            for (k, v) in values.into_iter().enumerate() {
                c.set(k, j, v);
            }
        }
        Concrete01Run { p, c }
    }

    #[inline(always)]
    fn for_each_trial(&self, start: usize, strain: &[f64], mut f: impl FnMut(usize, C01Next)) {
        use c01::*;
        let len = strain.len();
        let r = start..start + len;
        let col = |k| self.c.col(k, r.clone());
        let (cstrain, cstress, ctangent) = (col(STRAIN), col(STRESS), col(TANGENT));
        let (min, end, slope) = (col(MIN), col(END), col(SLOPE));
        for i in 0..len {
            let next = c01_trial(
                &self.p,
                strain[i],
                cstrain[i],
                cstress[i],
                ctangent[i],
                min[i],
                end[i],
                slope[i],
            );
            f(i, next);
        }
    }

    fn trial(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        dispatch_avx2!(
            self,
            trial_avx2,
            trial_generic,
            (start, strain, stress, tangent)
        )
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn trial_avx2(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        self.trial_generic(start, strain, stress, tangent)
    }

    #[inline(always)]
    fn trial_generic(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        let (stress, tangent) = (&mut stress[..strain.len()], &mut tangent[..strain.len()]);
        self.for_each_trial(start, strain, |i, t| {
            stress[i] = t.stress;
            tangent[i] = t.tangent;
        });
    }

    fn commit(&mut self, start: usize, strain: &[f64]) {
        use c01::*;
        let mut next = [[0.0; CHUNK]; COUNT];
        self.for_each_trial(start, strain, |i, t| {
            next[MIN][i] = t.min_strain;
            next[END][i] = t.end_strain;
            next[SLOPE][i] = t.unload_slope;
            next[STRAIN][i] = t.strain;
            next[STRESS][i] = t.stress;
            next[TANGENT][i] = t.tangent;
        });
        let len = strain.len();
        for (k, values) in next.iter().enumerate() {
            self.c
                .col_mut(k, start..start + len)
                .copy_from_slice(&values[..len]);
        }
    }
}

// ---------------------------------------------------------------------------------------------------------
// Steel02

/// `Steel02` parameters shared by a run, plus `epsy` and `esh`, which `steel02::evaluate` recomputes.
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

/// Column indices of a `Steel02Run`: `Material::Steel02`'s history (`kon` as 0/1/2 so it vectorizes with
/// the rest) and `r`, the committed curve's curvature (a function of the history, kept up to date).
mod s02 {
    pub const MIN: usize = 0;
    pub const MAX: usize = 1;
    pub const PL: usize = 2;
    pub const ASYM_STRAIN: usize = 3;
    pub const ASYM_STRESS: usize = 4;
    pub const REV_STRAIN: usize = 5;
    pub const REV_STRESS: usize = 6;
    pub const KON: usize = 7;
    pub const STRAIN: usize = 8;
    pub const STRESS: usize = 9;
    pub const R: usize = 10;
    pub const COUNT: usize = 11;
}

/// A run of consecutive `Steel02` fibers with identical parameters.
#[derive(Debug, Clone)]
pub(super) struct Steel02Run {
    p: Steel02Params,
    c: Columns<{ s02::COUNT }>,
}

/// Fibers per `Steel02` sub-chunk (every temporary of `evaluate` is an array this long).
const STEEL_CHUNK: usize = 8;

/// One sub-chunk's results: stress, tangent and the new history of each fiber, in `s02` column order.
struct Steel02Chunk {
    stress: [f64; STEEL_CHUNK],
    tangent: [f64; STEEL_CHUNK],
    h: [[f64; STEEL_CHUNK]; s02::COUNT],
}

impl Steel02Chunk {
    fn new() -> Self {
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
    fn new(materials: &[&Material]) -> Self {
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
        } = *materials[0]
        else {
            unreachable!()
        };
        let p = Steel02Params {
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
        };
        let mut c = Columns::new(materials.len());
        for (j, m) in materials.iter().enumerate() {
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
            } = **m
            else {
                unreachable!()
            };
            let kon = match kon {
                Steel02Kon::Initial => 0.0,
                Steel02Kon::Positive => 1.0,
                Steel02Kon::Negative => 2.0,
            };
            let r = curvature(&p, pl_strain, asymptote_strain);
            let values = [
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

    fn trial(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        let mut out = Steel02Chunk::new();
        for (k, part) in strain.chunks(STEEL_CHUNK).enumerate() {
            let offset = k * STEEL_CHUNK;
            self.evaluate(start + offset, part, &mut out);
            stress[offset..offset + part.len()].copy_from_slice(&out.stress[..part.len()]);
            tangent[offset..offset + part.len()].copy_from_slice(&out.tangent[..part.len()]);
        }
    }

    fn commit(&mut self, start: usize, strain: &[f64]) {
        let mut out = Steel02Chunk::new();
        for (k, part) in strain.chunks(STEEL_CHUNK).enumerate() {
            let s = start + k * STEEL_CHUNK;
            self.evaluate(s, part, &mut out);
            for (col, values) in out.h.iter().enumerate() {
                self.c
                    .col_mut(col, s..s + part.len())
                    .copy_from_slice(&values[..part.len()]);
            }
        }
    }

    /// Evaluates fibers `start..start + strain.len()` (at most `STEEL_CHUNK`) into `out`. Same
    /// operations per fiber as `steel02::evaluate`.
    fn evaluate(&self, start: usize, strain: &[f64], out: &mut Steel02Chunk) {
        dispatch_avx2!(self, evaluate_avx2, evaluate_generic, (start, strain, out))
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn evaluate_avx2(&self, start: usize, strain: &[f64], out: &mut Steel02Chunk) {
        self.evaluate_generic(start, strain, out)
    }

    #[inline(always)]
    fn evaluate_generic(&self, start: usize, strain: &[f64], out: &mut Steel02Chunk) {
        use s02::*;
        let len = strain.len();
        assert!(len <= STEEL_CHUNK);
        let p = self.p;
        let r = start..start + len;
        let col = |k| self.c.col(k, r.clone());
        let (cstrain, cstress, ckon) = (col(STRAIN), col(STRESS), col(KON));
        let (cmin, cmax, cpl, cr) = (col(MIN), col(MAX), col(PL), col(R));
        let (casym_strain, casym_stress) = (col(ASYM_STRAIN), col(ASYM_STRESS));
        let (crev_strain, crev_stress) = (col(REV_STRAIN), col(REV_STRESS));
        let h = &mut out.h;

        // Pass 1: first-increment initialization, and whether any fiber reverses or starts.
        let mut any_change = false;
        for i in 0..len {
            let e = strain[i];
            let dstrain = e - cstrain[i];
            let init = ckon[i] == 0.0;
            let neg = dstrain < 0.0;
            let max_strain = sel(init, p.epsy, cmax[i]);
            let min_strain = sel(init, -p.epsy, cmin[i]);
            let kon = sel(init, sel(neg, 2.0, 1.0), ckon[i]);
            h[STRAIN][i] = e;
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
        // intersection (one `powf` per fiber) and the curvature of the new curve.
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

        // Pass 3: Menegotto-Pinto curve (two `powf`s per fiber, skipped where they cannot change the result).
        let b = p.b;
        for i in 0..len {
            let (asym_strain, asym_stress) = (h[ASYM_STRAIN][i], h[ASYM_STRESS][i]);
            let (rev_strain, rev_stress) = (h[REV_STRAIN][i], h[REV_STRESS][i]);
            let r = h[R][i];
            let eps_ratio = (h[STRAIN][i] - rev_strain) / (asym_strain - rev_strain);
            let (dum1, dum2) = menegotto_pinto_powers(eps_ratio.abs(), r);
            let stress = (b * eps_ratio + (1.0 - b) * eps_ratio / dum2)
                * (asym_stress - rev_stress)
                + rev_stress;
            out.stress[i] = stress;
            h[STRESS][i] = stress;
            out.tangent[i] = (b + (1.0 - b) / (dum1 * dum2)) * (asym_stress - rev_stress)
                / (asym_strain - rev_strain);
        }
    }
}

// ---------------------------------------------------------------------------------------------------------
// Concrete02

/// `Concrete02` parameters shared by a run, plus what `concrete02::evaluate` recomputes although it
/// depends only on them (`ec0`, the softening slope, the tension envelope's corners and point R).
#[derive(Debug, Clone, Copy)]
struct Concrete02Params {
    fc: f64,
    epsc0: f64,
    fcu: f64,
    epscu: f64,
    ft: f64,
    ets: f64,
    ec0: f64,
    soft_tangent: f64,
    reload_strain: f64,
    reload_stress: f64,
    tens_eps0: f64,
    tens_epsu: f64,
}

/// Column indices of a `Concrete02Run`: `Material::Concrete02`'s history, and four functions of the
/// committed history `concrete02::evaluate` recomputes on every call (the reloading line through the
/// previous minimum and the tension unloading slope), kept up to date on commit.
mod c02 {
    pub const MIN: usize = 0;
    pub const TENSION: usize = 1;
    pub const STRAIN: usize = 2;
    pub const STRESS: usize = 3;
    pub const TANGENT: usize = 4;
    pub const MIN_STRESS: usize = 5;
    pub const RELOAD_SLOPE: usize = 6;
    pub const ZERO_STRESS: usize = 7;
    pub const WITHIN_TANGENT: usize = 8;
    pub const COUNT: usize = 9;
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
    fn new(materials: &[&Material]) -> Self {
        let Material::Concrete02 {
            fc,
            epsc0,
            fcu,
            epscu,
            rat,
            ft,
            ets,
            ..
        } = *materials[0]
        else {
            unreachable!()
        };
        let ec0 = 2.0 * fc / epsc0;
        let reload_strain = (fcu - rat * ec0 * epscu) / (ec0 * (1.0 - rat));
        let p = Concrete02Params {
            fc,
            epsc0,
            fcu,
            epscu,
            ft,
            ets,
            ec0,
            soft_tangent: (fcu - fc) / (epscu - epsc0),
            reload_strain,
            reload_stress: ec0 * reload_strain,
            tens_eps0: ft / ec0,
            tens_epsu: ft * (1.0 / ets + 1.0 / ec0),
        };
        let mut c = Columns::new(materials.len());
        for (j, m) in materials.iter().enumerate() {
            let Material::Concrete02 {
                min_strain,
                tension_strain,
                strain,
                stress,
                tangent,
                ..
            } = **m
            else {
                unreachable!()
            };
            let [a, b, d, e] = c02_derived(&p, min_strain, tension_strain);
            let values = [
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

    #[inline(always)]
    fn for_each_trial(&self, start: usize, strain: &[f64], mut f: impl FnMut(usize, C02Next)) {
        use c02::*;
        let len = strain.len();
        let r = start..start + len;
        let col = |k| self.c.col(k, r.clone());
        let (cstrain, stress, tangent, min, tension) = (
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
                strain: cstrain[i],
                stress: stress[i],
                tangent: tangent[i],
                min_strain: min[i],
                tension_strain: tension[i],
                min_stress: min_stress[i],
                reload_slope: reload_slope[i],
                zero_stress_strain: zero_stress[i],
                within_tangent: within[i],
            };
            f(i, c02_trial(&self.p, &s, strain[i]));
        }
    }

    fn trial(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        dispatch_avx2!(
            self,
            trial_avx2,
            trial_generic,
            (start, strain, stress, tangent)
        )
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn trial_avx2(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        self.trial_generic(start, strain, stress, tangent)
    }

    #[inline(always)]
    fn trial_generic(
        &self,
        start: usize,
        strain: &[f64],
        stress: &mut [f64; CHUNK],
        tangent: &mut [f64; CHUNK],
    ) {
        let (stress, tangent) = (&mut stress[..strain.len()], &mut tangent[..strain.len()]);
        self.for_each_trial(start, strain, |i, t| {
            stress[i] = t.stress;
            tangent[i] = t.tangent;
        });
    }

    fn commit(&mut self, start: usize, strain: &[f64]) {
        dispatch_avx2!(self, commit_avx2, commit_generic, (start, strain))
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn commit_avx2(&mut self, start: usize, strain: &[f64]) {
        self.commit_generic(start, strain)
    }

    #[inline(always)]
    fn commit_generic(&mut self, start: usize, strain: &[f64]) {
        use c02::*;
        let mut next = [[0.0; CHUNK]; COUNT];
        let p = self.p;
        self.for_each_trial(start, strain, |i, t| {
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
        let len = strain.len();
        for (k, values) in next.iter().enumerate() {
            self.c
                .col_mut(k, start..start + len)
                .copy_from_slice(&values[..len]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-random sequence (no `rand` dependency).
    pub(crate) struct Lcg(pub u64);
    impl Lcg {
        pub fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// Random cyclic strain histories, several trials per commit (including repeats of the committed
    /// strain, which hit every port's early return), over 37 fibers of one material (not a multiple of any
    /// chunk or vector width): each batch kernel must match `Material::evaluate` bit for bit, through
    /// compression crushing, tension, reversals and (Steel01/Steel02) isotropic hardening.
    #[test]
    fn batch_kernels_match_scalar_material_evaluate() {
        let materials = [
            Material::steel01(420.0, 200000.0, 0.01, 0.0, 1.0, 0.0, 1.0),
            Material::steel01(355.0, 200000.0, 0.02, 0.04, 2.0, 0.04, 2.0),
            Material::concrete01(42.0, 0.0025, 30.0, 0.02),
            Material::concrete01(35.0, 0.002, 7.0, 0.006),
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
            let y: Vec<f64> = (0..n).map(|k| k as f64 - 18.0).collect();
            let mut scalar = vec![material.clone(); n];
            let refs: Vec<&Material> = scalar.iter().collect();
            let mut runs = group(&refs);
            assert_eq!(runs.len(), 1, "one run for one material");
            assert!(
                !matches!(runs[0].1, MaterialRun::Other(_)),
                "{material:?} should have a kernel"
            );
            let run = &mut runs[0].1;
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
                    run.for_each_response(
                        |j| e - y[j] * k,
                        |j, strain, bs, bt| {
                            let (s, t) = scalar[j].trial_stress_tangent(strain);
                            assert_eq!(
                                (s.to_bits(), t.to_bits()),
                                (bs.to_bits(), bt.to_bits()),
                                "{material:?} step {step} trial {trial} fiber {j}: {s} {t} vs {bs} {bt}"
                            );
                        },
                    );
                }
                eps0 = base_e;
                kappa = base_k;
                for (j, m) in scalar.iter_mut().enumerate() {
                    *m = m.commit(eps0 - y[j] * kappa);
                }
                run.commit_all(|j| eps0 - y[j] * kappa);
            }
        }
    }

    #[test]
    fn group_splits_by_material_and_parameters() {
        let s = Material::steel02(420.0, 200000.0, 0.01, 18.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0);
        let s2 = Material::steel02(500.0, 200000.0, 0.01, 18.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0);
        let c = Material::concrete01(30.0, 0.002, 6.0, 0.006);
        let e = Material::Elastic { e: 1.0 };
        let list = [&c, &c, &s, &s2, &s2, &e, &e, &c];
        let lens: Vec<usize> = group(&list).iter().map(|(n, _)| *n).collect();
        assert_eq!(lens, [2, 1, 2, 2, 1]);
    }

    /// `pow_below_half_ulp_of_one` is never wrong: across x from 2^-100 to 2^10 (random mantissas), zero,
    /// subnormals, 1.0, NaN and infinity, and r in [0.5, 30], whenever it says true, `1 + x^r` is exactly
    /// 1.0 and so is its `1/r` power, with this platform's `powf`. It must also fire often enough to matter:
    /// for r = 20 on most of |eps_ratio| < 0.14.
    #[test]
    fn steel02_pow_shortcut_is_exact_and_fires() {
        use crate::model::materials::{menegotto_pinto_powers, pow_below_half_ulp_of_one};
        let mut rng = Lcg(7);
        let mut xs = vec![
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE / 3.0,
            f64::MIN_POSITIVE,
            1.0,
            f64::NAN,
            f64::INFINITY,
        ];
        for _ in 0..200_000 {
            xs.push(2.0_f64.powf(-100.0 + 110.0 * rng.next()));
        }
        let mut fired = 0;
        for &x in &xs {
            for _ in 0..4 {
                let r = 0.5 + 29.5 * rng.next();
                if pow_below_half_ulp_of_one(x, r) {
                    fired += 1;
                    let dum1 = 1.0 + x.powf(r);
                    assert_eq!(dum1, 1.0, "x {x:e} r {r}");
                    assert_eq!(dum1.powf(1.0 / r), 1.0, "x {x:e} r {r}");
                } else {
                    assert!(
                        x.is_nan() || x >= 1.0 || x.powf(r) >= 2.0_f64.powi(-63),
                        "x {x:e} r {r}"
                    );
                }
                let dum1 = 1.0 + x.powf(r);
                let (a, b) = menegotto_pinto_powers(x, r);
                assert_eq!(a.to_bits(), dum1.to_bits());
                assert_eq!(b.to_bits(), dum1.powf(1.0 / r).to_bits());
            }
        }
        assert!(fired > xs.len(), "fired {fired} of {}", 4 * xs.len());
        let realistic = (0..10_000)
            .filter(|_| pow_below_half_ulp_of_one(0.14 * rng.next(), 20.0))
            .count();
        assert!(realistic > 9_000, "fired on {realistic} of 10000 at r = 20");
    }
}
