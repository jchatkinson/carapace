/// Rayleigh (mass- and stiffness-proportional) damping, OpenSees' `rayleigh alphaM betaK betaKinit betaKcomm`
/// without `betaKinit` (yet): `C = alpha_m*M + beta_k*K_t + beta_k_comm*K_c`, where `K_t` is the tangent at the
/// trial state and `K_c` the tangent at the last committed state (OpenSees' `Element::commitState` copies
/// `getTangentStiff()` into `Kc`). `K_c` is constant within a step, so its damping force is linear in the
/// trial velocity; `beta_k`'s is not, because `K_t` jumps whenever a fiber cracks, yields or unloads.
/// `TransientAnalysis` takes `K_c` from the tangent assembled at the converged trial state of the previous
/// step (the state that step committed), assembling it afresh at step start only when there is none (the
/// first step, after a cutback, or after a `linear` step). The hysteretic materials return their committed tangent for a zero strain increment, as
/// OpenSees does, so the two agree. The exception is `ElasticPP` exactly on its yield surface: Carapace treats
/// that state as elastic (see `Material::ElasticPP`), where OpenSees' `Kc` would hold 0.
/// A concrete struct, not an enum — Rayleigh damping is the only form provided; other forms (e.g. explicit modal damping ratios) would be a
/// distinct, separate mechanism, not another variant of this one.
#[derive(Debug, Clone, Copy)]
pub struct RayleighDamping {
    pub alpha_m: f64,
    pub beta_k: f64,
    pub beta_k_comm: f64,
}

impl RayleighDamping {
    pub const NONE: RayleighDamping = RayleighDamping {
        alpha_m: 0.0,
        beta_k: 0.0,
        beta_k_comm: 0.0,
    };

    pub fn new(alpha_m: f64, beta_k: f64) -> Self {
        RayleighDamping {
            alpha_m,
            beta_k,
            beta_k_comm: 0.0,
        }
    }

    /// Stiffness-proportional damping on the committed tangent (OpenSees' `betaKcomm`).
    pub fn with_committed_stiffness(mut self, beta_k_comm: f64) -> Self {
        self.beta_k_comm = beta_k_comm;
        self
    }
}
