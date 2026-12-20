//! `HystereticSM`: OpenSees' multi-point hysteretic material (Silvia Mazzoni), a `Hysteretic` with up to seven backbone
//! points per side (the two sides may differ), pinching, ductility and energy damage, degraded unloading (`beta`), optional
//! envelope degradation (`-degEnv`) and an elastic rotation added for ductility (`-rotY`).
//!
//! Ported from `SRC/material/uniaxial/HystereticSMMaterial.cpp` at OpenSees v3.8.0, the version Carapace is verified
//! against: a reload runs from the last committed point at the degraded slope `Eup·kp` (as in `Hysteretic`) until it meets
//! the pinched line. OpenSees after 3.8.0 (`623bb95874`, `d178f22044`, September 2026) anchors each reload line at the
//! reversal and steepens it to reach the retained envelope point; port that when the pin moves past it. Carapace evaluates a
//! material from its committed state, so OpenSees' later fixes to trial-state history (`revertToLastCommit`, rejected trials
//! contaminating `-degEnv`) are already how it behaves. The limit-state and DCR recorders are not ported.

use super::Material;

/// `POS_INF_STRAIN` / `NEG_INF_STRAIN` (`UniaxialMaterial.h`): "no limit".
const POS_INF: f64 = 1.0e16;
const NEG_INF: f64 = -1.0e16;
const TINY: f64 = 1e-14;

/// The direction the material last loaded in (`CloadIndicator`): `None` only before the first nonzero increment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SmLoad {
    None,
    Positive,
    Negative,
}

/// One side's seven backbone points (stress, strain; negative values on the negative side) and the slopes between them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SmEnvelope {
    pub mom: [f64; 7],
    pub rot: [f64; 7],
    /// `E1..E7`: `mom[0] / rot[0]`, then each segment's slope.
    pub e: [f64; 7],
}

impl SmEnvelope {
    fn new(mom: [f64; 7], rot: [f64; 7]) -> Self {
        let mut e = [0.0; 7];
        e[0] = mom[0] / rot[0];
        for k in 1..7 {
            e[k] = (mom[k] - mom[k - 1]) / (rot[k] - rot[k - 1]);
        }
        SmEnvelope { mom, rot, e }
    }

    /// `Eup` / `Eun`: the steepest slope.
    fn eu(&self) -> f64 {
        self.e.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    }

    /// `posEnvlpStress`.
    fn pos_stress(&self, s: f64) -> f64 {
        let (m, r, e) = (&self.mom, &self.rot, &self.e);
        if s <= 0.0 {
            return 0.0;
        }
        if s <= r[0] {
            return e[0] * s;
        }
        for k in 1..6 {
            if s <= r[k] {
                return m[k - 1] + e[k] * (s - r[k - 1]);
            }
        }
        if s <= r[6] || e[6] > 0.0 {
            m[5] + e[6] * (s - r[5])
        } else {
            m[6]
        }
    }

    /// `negEnvlpStress`.
    fn neg_stress(&self, s: f64) -> f64 {
        let (m, r, e) = (&self.mom, &self.rot, &self.e);
        if s >= 0.0 {
            return 0.0;
        }
        if s >= r[0] {
            return e[0] * s;
        }
        for k in 1..6 {
            if s >= r[k] {
                return m[k - 1] + e[k] * (s - r[k - 1]);
            }
        }
        if s >= r[6] || e[6] > 0.0 {
            m[5] + e[6] * (s - r[5])
        } else {
            m[6]
        }
    }

    /// `posEnvlpTangent`.
    fn pos_tangent(&self, s: f64) -> f64 {
        let (r, e) = (&self.rot, &self.e);
        if s < 0.0 {
            return e[0] * 1.0e-9;
        }
        for k in 0..6 {
            if s <= r[k] {
                return e[k];
            }
        }
        if s <= r[6] || e[6] > 0.0 {
            e[6]
        } else {
            e[0] * 1.0e-9
        }
    }

    /// `negEnvlpTangent`.
    fn neg_tangent(&self, s: f64) -> f64 {
        let (r, e) = (&self.rot, &self.e);
        if s > 0.0 {
            return e[0] * 1.0e-9;
        }
        for k in 0..6 {
            if s >= r[k] {
                return e[k];
            }
        }
        if s >= r[6] || e[6] > 0.0 {
            e[6]
        } else {
            e[0] * 1.0e-9
        }
    }

    /// `posEnvlpRotlim`: where a softening positive branch reaches zero stress.
    fn pos_rotlim(&self, s: f64) -> f64 {
        let (m, r, e) = (&self.mom, &self.rot, &self.e);
        if s <= r[0] {
            return POS_INF;
        }
        let mut limit = POS_INF;
        let mut found = false;
        for k in 1..6 {
            if s <= r[k] && e[k] < 0.0 {
                limit = r[k - 1] - m[k - 1] / e[k];
                found = true;
                break;
            }
        }
        if !found && e[6] < 0.0 {
            limit = r[5] - m[5] / e[6];
        }
        if limit == POS_INF || self.pos_stress(limit) > 0.0 {
            return POS_INF;
        }
        limit
    }

    /// `negEnvlpRotlim`.
    fn neg_rotlim(&self, s: f64) -> f64 {
        let (m, r, e) = (&self.mom, &self.rot, &self.e);
        if s >= r[0] {
            return NEG_INF;
        }
        let mut limit = NEG_INF;
        let mut found = false;
        for k in 1..6 {
            if s >= r[k] && e[k] < 0.0 {
                limit = r[k - 1] - m[k - 1] / e[k];
                found = true;
                break;
            }
        }
        if !found && e[6] < 0.0 {
            limit = r[5] - m[5] / e[6];
        }
        if limit == NEG_INF || self.neg_stress(limit) < 0.0 {
            return NEG_INF;
        }
        limit
    }

    /// The envelope degraded by `adj` (`-degEnv`): points 2–7 scaled in stress, and in strain (from point 1) when `with_strain`.
    fn degraded(reference: &SmEnvelope, adj: f64, with_strain: bool) -> SmEnvelope {
        let mut mom = reference.mom;
        let mut rot = reference.rot;
        for k in 1..7 {
            mom[k] = adj * reference.mom[k];
            if with_strain {
                rot[k] = reference.rot[0] + adj * (reference.rot[k] - reference.rot[0]);
            }
        }
        SmEnvelope::new(mom, rot)
    }
}

/// Seven points from the two to seven given (OpenSees' input expansion): the given points except the last fill the first
/// slots, the last is point 7, and the slots between are on the last given segment at strains `k / 10` of the way along it
/// (point `k`, 1-based). The envelope is the same polyline as the given points.
pub fn expand_points(points: &[(f64, f64)]) -> ([f64; 7], [f64; 7]) {
    let n = points.len();
    let mut mom = [0.0; 7];
    let mut rot = [0.0; 7];
    for k in 0..n - 1 {
        (mom[k], rot[k]) = points[k];
    }
    (mom[6], rot[6]) = points[n - 1];
    let (mb, rb) = points[n - 2];
    let slope = (mom[6] - mb) / (rot[6] - rb);
    for k in n - 1..6 {
        rot[k] = rb + (k as f64 + 1.0) / 10.0 * (rot[6] - rb);
        mom[k] = mb + (rot[k] - rb) * slope;
    }
    (mom, rot)
}

/// Everything behind `Material::HystereticSM`: fixed parameters, then the committed history.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HystereticSmFields {
    /// The backbones as given (degradation scales from these).
    pub pos_ref: SmEnvelope,
    pub neg_ref: SmEnvelope,
    pub pinch_x: f64,
    pub pinch_y: f64,
    /// `|damage1|`; a negative `damage1` counts ductility on both sides (`ductBothSides`).
    pub damfc1: f64,
    pub duct_both_sides: bool,
    pub damfc2: f64,
    pub beta: f64,
    pub deg_env_p: f64,
    pub deg_env_n: f64,
    pub rot_y_p: f64,
    pub rot_y_n: f64,
    pub ke_p: f64,
    pub ke_n: f64,
    pub energy_a: f64,
    // Committed state.
    pub pos: SmEnvelope,
    pub neg: SmEnvelope,
    pub rot_max: f64,
    pub rot_min: f64,
    pub rot_pu: f64,
    pub rot_nu: f64,
    pub energy_d: f64,
    pub load: SmLoad,
    pub strain: f64,
    pub stress: f64,
    pub tangent: f64,
    pub rot_max_duct_used: f64,
    pub rot_min_duct_used: f64,
    pub damfc_peak: f64,
}

/// The parameters of a `HystereticSM`, as the command takes them.
#[derive(Debug, Clone, PartialEq)]
pub struct HystereticSmParams {
    /// Two to seven (stress, strain) points, strain increasing from a positive first one.
    pub pos: Vec<(f64, f64)>,
    /// Two to seven points, strain decreasing from a negative first one; empty for a symmetric backbone.
    pub neg: Vec<(f64, f64)>,
    pub pinch_x: f64,
    pub pinch_y: f64,
    pub damage1: f64,
    pub damage2: f64,
    pub beta: f64,
    /// `-degEnv` (positive side, negative side).
    pub deg_env: (f64, f64),
    /// `-rotY` (positive side, negative side).
    pub rot_y: (f64, f64),
}

impl HystereticSmParams {
    /// What the backbones must be (OpenSees refuses them otherwise).
    pub fn validate(&self) -> Result<(), &'static str> {
        let side = |pts: &[(f64, f64)], sign: f64| -> Result<(), &'static str> {
            if !(2..=7).contains(&pts.len()) {
                return Err("a HystereticSM backbone has two to seven points per side");
            }
            if pts.iter().any(|(s, e)| !s.is_finite() || !e.is_finite()) {
                return Err("HystereticSM backbone values must be finite");
            }
            if sign * pts[0].1 <= 0.0 || sign * pts[0].0 <= 0.0 {
                return Err("a HystereticSM backbone's first point must have the side's sign (a positive first slope)");
            }
            if pts.windows(2).any(|w| sign * (w[1].1 - w[0].1) <= 0.0) {
                return Err(
                    "HystereticSM backbone strains must move away from zero, point after point",
                );
            }
            Ok(())
        };
        side(&self.pos, 1.0)?;
        if !self.neg.is_empty() {
            side(&self.neg, -1.0)?;
        }
        Ok(())
    }

    pub fn build(&self) -> Material {
        let (mp, rp) = expand_points(&self.pos);
        let (mn, rn) = if self.neg.is_empty() {
            (mp.map(|x| -x), rp.map(|x| -x))
        } else {
            expand_points(&self.neg)
        };
        let pos = SmEnvelope::new(mp, rp);
        let neg = SmEnvelope::new(mn, rn);
        let rot_y_p = self.rot_y.0.abs();
        let rot_y_n = -self.rot_y.1.abs();
        let ke_p = if rot_y_p > 0.0 {
            mp[0] / rot_y_p
        } else {
            mp[0] / rp[0]
        };
        let ke_n = if rot_y_n < 0.0 {
            mn[0] / rot_y_n
        } else {
            mn[0] / rn[0]
        };
        let area = |m: &[f64; 7], r: &[f64; 7], r1: f64| {
            r1 * m[0]
                + (1..7)
                    .map(|k| (r[k] - r[k - 1]) * (m[k] + m[k - 1]))
                    .sum::<f64>()
        };
        let energy_a = 0.5 * (area(&mp, &rp, rp[0] + rot_y_p) + area(&mn, &rn, rn[0] + rot_y_n));
        Material::HystereticSM(Box::new(HystereticSmFields {
            pos_ref: pos,
            neg_ref: neg,
            pinch_x: self.pinch_x,
            pinch_y: self.pinch_y,
            damfc1: self.damage1.abs(),
            duct_both_sides: self.damage1 < 0.0,
            damfc2: self.damage2,
            beta: self.beta,
            deg_env_p: self.deg_env.0,
            deg_env_n: self.deg_env.1,
            rot_y_p,
            rot_y_n,
            ke_p,
            ke_n,
            energy_a,
            pos,
            neg,
            rot_max: 0.0,
            rot_min: 0.0,
            rot_pu: 0.0,
            rot_nu: 0.0,
            energy_d: 0.0,
            load: SmLoad::None,
            strain: 0.0,
            stress: 0.0,
            tangent: pos.e[0],
            rot_max_duct_used: rp[0],
            rot_min_duct_used: rn[0],
            damfc_peak: 0.0,
        }))
    }
}

/// `pow(|num / den|, beta)` folded to a stiffness factor at most 1 (`kp`, `kn`).
fn degrade(num: f64, mut den: f64, beta: f64) -> f64 {
    if den.abs() < TINY {
        den = if den < 0.0 { -TINY } else { TINY };
    }
    let k = (num / den).abs().powf(beta);
    if k < 1.0 {
        1.0
    } else {
        1.0 / k
    }
}

/// `setTrialStrain`: `(stress, tangent, trial state)` from the committed state `c`.
pub(super) fn evaluate(m: &Material, strain: f64) -> (f64, f64, Material) {
    let Material::HystereticSM(c) = m else {
        unreachable!()
    };
    let c = **c;
    let dstrain = strain - c.strain;
    if dstrain.abs() < f64::EPSILON {
        return (c.stress, c.tangent, m.clone());
    }
    let mut t = c;
    t.strain = strain;
    if t.load == SmLoad::None {
        t.load = if dstrain < 0.0 {
            SmLoad::Negative
        } else {
            SmLoad::Positive
        };
    }
    if strain >= c.rot_max {
        t.rot_max = strain;
        t.tangent = t.pos.pos_tangent(strain);
        t.stress = t.pos.pos_stress(strain);
        t.load = SmLoad::Positive;
    } else if strain <= c.rot_min {
        t.rot_min = strain;
        t.tangent = t.neg.neg_tangent(strain);
        t.stress = t.neg.neg_stress(strain);
        t.load = SmLoad::Negative;
    } else if dstrain < 0.0 {
        negative_increment(&c, &mut t, dstrain);
    } else {
        positive_increment(&c, &mut t, dstrain);
    }
    t.energy_d = c.energy_d + 0.5 * (c.stress + t.stress) * dstrain;
    (t.stress, t.tangent, Material::HystereticSM(Box::new(t)))
}

/// `damDuctPos`: ductility damage from the positive peak (sets the trial peak used).
fn dam_duct_pos(c: &HystereticSmFields, t: &mut HystereticSmFields) -> f64 {
    let rot1p = c.pos.rot[0];
    if c.rot_max <= rot1p {
        return 0.0;
    }
    t.rot_max_duct_used = c.rot_max.max(c.rot_max_duct_used);
    let mut den = rot1p + c.rot_y_p;
    if den.abs() < TINY {
        den = if den < 0.0 { -TINY } else { TINY };
    }
    if t.rot_max_duct_used <= rot1p {
        return 0.0;
    }
    c.damfc1 * (t.rot_max_duct_used - rot1p) / den.abs()
}

/// `damDuctNeg`.
fn dam_duct_neg(c: &HystereticSmFields, t: &mut HystereticSmFields) -> f64 {
    let rot1n = c.neg.rot[0];
    if c.rot_min >= rot1n {
        return 0.0;
    }
    t.rot_min_duct_used = c.rot_min.min(c.rot_min_duct_used);
    let mut den = rot1n + c.rot_y_n;
    if den.abs() < TINY {
        den = if den < 0.0 { -TINY } else { TINY };
    }
    if t.rot_min_duct_used >= rot1n {
        return 0.0;
    }
    c.damfc1 * (rot1n - t.rot_min_duct_used) / den.abs()
}

/// The damage factor at a reversal: energy plus ductility, clamped to `[0, 1e6]`.
fn damage(
    c: &HystereticSmFields,
    t: &mut HystereticSmFields,
    energy: f64,
    own_side_pos: bool,
) -> f64 {
    let dam_energy = if c.energy_a > 0.0 {
        c.damfc2 * energy / c.energy_a
    } else {
        0.0
    };
    let dam_duct = if c.duct_both_sides {
        dam_duct_pos(c, t) + dam_duct_neg(c, t)
    } else if own_side_pos {
        dam_duct_pos(c, t)
    } else {
        dam_duct_neg(c, t)
    };
    (dam_energy + dam_duct).clamp(0.0, 1.0e6)
}

/// `positiveIncrement`.
fn positive_increment(c: &HystereticSmFields, t: &mut HystereticSmFields, dstrain: f64) {
    let (rot1p, rot1n) = (c.pos.rot[0], c.neg.rot[0]);
    let den_n = if c.rot_min < rot1n {
        rot1n + c.rot_y_n
    } else {
        rot1n
    };
    let den_p = if c.rot_max > rot1p {
        rot1p + c.rot_y_p
    } else {
        rot1p
    };
    let mut kn = degrade(c.rot_min, den_n, c.beta);
    let kp = degrade(c.rot_max, den_p, c.beta);

    if t.load == SmLoad::Negative {
        t.load = SmLoad::Positive;
        if c.stress <= 0.0 {
            // Total rotation (plastic plus the elastic part in series) at the reversal.
            let mut num = c.rot_min;
            if c.rot_y_n != 0.0 {
                num += c.stress / c.ke_n;
            }
            kn = degrade(num, rot1n + c.rot_y_n, c.beta);
            let eun = c.neg.eu();
            t.rot_nu = c.strain - c.stress / (eun * kn);
            let energy = (c.energy_d - 0.5 * c.stress / (eun * kn) * c.stress).max(0.0);
            let mut damfc = damage(c, t, energy, true);
            if damfc > 0.0 && c.deg_env_p != 0.0 {
                let adj = (1.0 - c.deg_env_p.abs() * damfc).clamp(1e-9, 1.0);
                t.pos = SmEnvelope::degraded(&c.pos_ref, adj, c.deg_env_p > 0.0);
            }
            if damfc < c.damfc_peak {
                damfc = c.damfc_peak;
            }
            t.rot_max = c.rot_max * (1.0 + damfc) / (1.0 + c.damfc_peak);
            t.damfc_peak = damfc;
        }
    }
    t.load = SmLoad::Positive;
    t.rot_max = t.rot_max.min(POS_INF).max(rot1p);
    let (eup, eun) = (t.pos.eu(), t.neg.eu());
    let maxmom = t.pos.pos_stress(t.rot_max);
    let rotlim = t.neg.neg_rotlim(c.rot_min);
    let rotrel = rotlim.max(t.rot_nu);
    let ereload = eup * kp;
    let rotmp2 = t.rot_max - (1.0 - c.pinch_y) * maxmom / (eup * kp);
    let rotch = rotrel + (rotmp2 - rotrel) * c.pinch_x;
    let s = t.strain;
    let reload = c.stress + ereload * dstrain;
    if s < t.rot_nu {
        t.tangent = eun * kn;
        t.stress = c.stress + t.tangent * dstrain;
        if t.stress >= 0.0 {
            t.stress = 0.0;
            t.tangent = eun * 1.0e-9;
        }
    } else if s < rotch {
        if s <= rotrel {
            t.stress = 0.0;
            t.tangent = eup * 1.0e-9;
        } else {
            let k = maxmom * c.pinch_y / (rotch - rotrel);
            let pinched = (s - rotrel) * k;
            (t.stress, t.tangent) = if reload < pinched {
                (reload, ereload)
            } else {
                (pinched, k)
            };
        }
    } else {
        let k = (1.0 - c.pinch_y) * maxmom / (t.rot_max - rotch);
        let pinched = c.pinch_y * maxmom + (s - rotch) * k;
        (t.stress, t.tangent) = if reload < pinched {
            (reload, ereload)
        } else {
            (pinched, k)
        };
    }
}

/// `negativeIncrement`.
fn negative_increment(c: &HystereticSmFields, t: &mut HystereticSmFields, dstrain: f64) {
    let (rot1p, rot1n) = (c.pos.rot[0], c.neg.rot[0]);
    let den_n = if c.rot_min < rot1n {
        rot1n + c.rot_y_n
    } else {
        rot1n
    };
    let den_p = if c.rot_max > rot1p {
        rot1p + c.rot_y_p
    } else {
        rot1p
    };
    let kn = degrade(c.rot_min, den_n, c.beta);
    let mut kp = degrade(c.rot_max, den_p, c.beta);

    if t.load == SmLoad::Positive {
        t.load = SmLoad::Negative;
        if c.stress >= 0.0 {
            let mut num = c.rot_max;
            if c.rot_y_p != 0.0 {
                num += c.stress / c.ke_p;
            }
            kp = degrade(num, rot1p + c.rot_y_p, c.beta);
            let eup = c.pos.eu();
            t.rot_pu = c.strain - c.stress / (eup * kp);
            let energy = (c.energy_d - 0.5 * c.stress / (eup * kp) * c.stress).max(0.0);
            let mut damfc = damage(c, t, energy, false);
            if damfc > 0.0 && c.deg_env_n != 0.0 {
                let adj = (1.0 - c.deg_env_n.abs() * damfc).clamp(1e-9, 1.0);
                t.neg = SmEnvelope::degraded(&c.neg_ref, adj, c.deg_env_n > 0.0);
            }
            if damfc < c.damfc_peak {
                damfc = c.damfc_peak;
            }
            t.rot_min = c.rot_min * (1.0 + damfc) / (1.0 + c.damfc_peak);
            t.damfc_peak = damfc;
        }
    }
    t.load = SmLoad::Negative;
    t.rot_min = t.rot_min.max(NEG_INF).min(rot1n);
    let (eup, eun) = (t.pos.eu(), t.neg.eu());
    let minmom = t.neg.neg_stress(t.rot_min);
    let rotlim = t.pos.pos_rotlim(c.rot_max);
    let rotrel = rotlim.min(t.rot_pu);
    let ereload = eun * kn;
    let rotmp2 = t.rot_min - (1.0 - c.pinch_y) * minmom / (eun * kn);
    let rotch = rotrel + (rotmp2 - rotrel) * c.pinch_x;
    let s = t.strain;
    let reload = c.stress + ereload * dstrain;
    if s > t.rot_pu {
        t.tangent = eup * kp;
        t.stress = c.stress + t.tangent * dstrain;
        if t.stress <= 0.0 {
            t.stress = 0.0;
            t.tangent = eup * 1.0e-9;
        }
    } else if s > rotch {
        if s >= rotrel {
            t.stress = 0.0;
            t.tangent = eun * 1.0e-9;
        } else {
            let k = minmom * c.pinch_y / (rotch - rotrel);
            let pinched = (s - rotrel) * k;
            (t.stress, t.tangent) = if reload > pinched {
                (reload, ereload)
            } else {
                (pinched, k)
            };
        }
    } else {
        let k = (1.0 - c.pinch_y) * minmom / (t.rot_min - rotch);
        let pinched = c.pinch_y * minmom + (s - rotch) * k;
        (t.stress, t.tangent) = if reload > pinched {
            (reload, ereload)
        } else {
            (pinched, k)
        };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn concrete() -> Material {
        HystereticSmParams {
            pos: vec![(0.08, 0.00002), (0.08, 0.0002)],
            neg: vec![
                (-8.0, -0.002),
                (-8.0, -0.003),
                (-0.08, -0.004),
                (-0.08, -0.05),
            ],
            pinch_x: 1.0,
            pinch_y: 0.6,
            damage1: 0.0,
            damage2: 0.0,
            beta: 0.0,
            deg_env: (0.0, 0.0),
            rot_y: (0.0, 0.0),
        }
        .build()
    }

    /// Run a strain path, committing every step; the stresses.
    fn path(mut m: Material, strains: &[f64]) -> Vec<f64> {
        strains
            .iter()
            .map(|&e| {
                let (s, _, next) = m.evaluate(e);
                m = next;
                s
            })
            .collect()
    }

    #[test]
    fn expands_short_backbones_onto_the_same_polyline() {
        let (m, r) = expand_points(&[(1.0, 1.0), (3.0, 3.0)]);
        assert_eq!(r, [1.0, 1.4, 1.6, 1.8, 2.0, 2.2, 3.0]);
        assert_eq!(m, r);
    }

    /// The values OpenSeesPy 3.8.0 gives on the envelope for the same backbone: plateau, strength loss, residual.
    #[test]
    fn follows_a_backbone_with_a_plateau_and_strength_loss() {
        let s = path(concrete(), &[0.00001, -0.001, -0.0025, -0.0035, -0.01]);
        let want = [0.04, -4.0, -8.0, -4.04, -0.08];
        for (a, b) in s.iter().zip(want) {
            assert!((a - b).abs() < 1e-9, "{s:?}");
        }
    }

    #[test]
    fn refuses_a_first_point_of_the_wrong_sign() {
        let p = HystereticSmParams {
            pos: vec![(-1.0, 1.0), (2.0, 2.0)],
            neg: vec![],
            pinch_x: 1.0,
            pinch_y: 1.0,
            damage1: 0.0,
            damage2: 0.0,
            beta: 0.0,
            deg_env: (0.0, 0.0),
            rot_y: (0.0, 0.0),
        };
        assert!(p.validate().is_err());
    }
}
