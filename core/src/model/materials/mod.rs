/// Uniaxial material catalog. Closed enum, not a trait object — the set is fixed at compile time.
///
/// # Trial vs. commit
///
/// A `Material` value holds only *committed* state (e.g. `ElasticPP`'s
/// plastic strain `ep`) — there is no OpenSees-style parallel `T`/`C`
/// field pair. Instead there are two pure (`&self`, non-mutating) views
/// over that committed state:
///
/// - [`trial_stress_tangent`](Material::trial_stress_tangent) — called
///   every Newton iteration, as many times as needed, always relative to
///   the same fixed committed state. Since it can't mutate anything,
///   there's no way for one iteration's (possibly discarded) trial to leak
///   into the next — a real correctness requirement for path-dependent
///   materials, not just a convenience: `setTrialStrain` in OpenSees is
///   `&mut self`, but its `T*` fields are always recomputed from the `C*`
///   fields, i.e. it's *this* pure-function property, not the mutation
///   itself, that OpenSees's parallel field pair exists to guarantee.
/// - [`commit`](Material::commit) — called once, only after a step's
///   Newton iteration actually converges (or, for `Algorithm::Linear`,
///   after its one unconditional solve), producing the new committed
///   `Material`. `Domain::commit` is what calls this and writes the
///   result back into the model; nothing else ever mutates a `Material`.
///
/// This gets rollback "for free": since nothing is mutated until
/// `commit`, a step that fails partway through a Newton loop has left no
/// material in an inconsistent state to revert — only nodal displacement
/// (mutated eagerly every iteration, which is correct Newton behavior)
/// needs `Analysis`/`TransientAnalysis`'s snapshot-and-restore-on-failure.
///
/// # Porting a new leaf material from OpenSees/Xara
///
/// OpenSees implements each `UniaxialMaterial` as `setTrialStrain`/
/// `determineTrialState` mutating parallel `T*`/`C*` field pairs. None of
/// that duplication is needed here — every port becomes a pure
/// `fn evaluate(&self, strain: f64) -> (stress, tangent, next_self)` where
/// `self` is always the committed state:
///
/// 1. Every place the C++ reads a `C*` field, read `self`'s corresponding
///    field. Every place it reads/writes a `T*` field, use a local variable
///    (never write to `self` — `evaluate` takes `&self`).
/// 2. Watch for places the algorithm reads `Cstrain`/`Cstress` directly, not
///    just the "obvious" history variables (e.g. `Cloading`-style fields) —
///    `Steel01`/`Concrete01` both need last-committed strain and stress as
///    explicit fields, and it's easy to miss if you only skim the header's
///    "History Variables" section (OpenSees files `Cstrain`/`Cstress`
///    separately under "State Variables", but they're just as load-bearing).
/// 3. The function's return is `(Tstress, Ttangent, Self { ..committed
///    fields updated.. })`; `trial_stress_tangent` discards the third
///    element, `commit` discards the first two.
/// 4. Port the *math* faithfully (published, referenced research — see each
///    source `.cpp`'s `// References` comment), but the *state-machine
///    mechanics* (trial/commit, no field duplication) always follow the
///    recipe above, not the C++ structure.
///
/// Once a variant's field count gets large (`HystereticFields`,
/// `Pinching4Fields`), box the payload as its own `Copy` struct instead of
/// inlining it into `Material` — otherwise every `Material` value pays the
/// largest variant's stack size, not just values that are actually that
/// variant (`clippy::large_enum_variant` is the trip-wire for this).
///
/// `Material` is `Clone`, not `Copy`: `Parallel`/`Series`/`MinMax` hold a
/// `Vec`/`Box` of child materials, so every call site that used to rely on
/// an implicit copy (array-repeat initializers, `match *self`, ...) needs
/// an explicit `.clone()` instead.
mod composite;
mod concrete01;
mod concrete02;
mod csfm_concrete;
mod csfm_rebar;
mod elastic_like;
mod hysteretic;
mod hysteretic_sm;
mod limit_state;
mod pinching4;
mod plane;
mod shell_section;
mod steel01;
mod steel02;

pub use csfm_rebar::{CsfmRebarFields, CsfmRebarRouting};
pub use hysteretic::HystereticFields;
pub use hysteretic_sm::{
    expand_points, HystereticSmFields, HystereticSmParams, SmEnvelope, SmLoad,
};
pub use limit_state::{LimitKind, LimitStateConfig};
pub use pinching4::{Pinching4DmgCyc, Pinching4Fields, Pinching4State};
pub use plane::{
    CsfmConcreteFields, CsfmConcreteLaw, PlaneMaterial, PlaneMaterialError, PlaneMatrix,
    PlaneVector,
};
pub use shell_section::{
    ShellMatrix, ShellModifiers, ShellSection, ShellSectionError, ShellVector,
};
pub use steel01::Steel01Loading;
pub(crate) use steel02::menegotto_pinto_powers;
#[cfg(test)]
pub(crate) use steel02::pow_below_half_ulp_of_one;
pub use steel02::Steel02Kon;

/// Why a `Material` constructor's inputs are unusable. Unlike the leaf
/// materials ported from OpenSees (which construct unconditionally — any
/// garbage-in/garbage-out is the caller's problem, matching the C++), a
/// `CsfmRebar` must validate at construction (plan `docs/csfm-plan.md`
/// §2.2): `evaluate` has no error channel (`Domain` assembly cannot fail),
/// so every precondition an inverse branch needs has to be checked before
/// the material exists.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MaterialError {
    /// Anchorage stiffness, slack, or bearing inputs are invalid.
    InvalidAnchorageProperties,
    /// A steel modulus/yield/ultimate parameter is not finite and
    /// positive, or `ft <= fy`, or `eps_u <= fy / es` (so the hardening
    /// branch would have a non-positive or infinite modulus).
    InvalidSteelProperties,
    /// The effective reinforcement ratio is not in `(0, 1)`.
    InvalidReinforcementRatio,
    /// A bond/concrete input (`fctm`, `ecm`, bar diameter, crack-spacing
    /// coefficient `lambda`) is not finite and positive.
    InvalidConcreteInputs,
    /// TCM routing with `2 * sigma_min > fy`: the startup bridge would
    /// overshoot the yield branch and the forward stress would jump at the
    /// startup strain (plan §1, §6). Reduce `lambda`, or widen the
    /// reinforcement ratio enough to route to POM instead.
    TcmStartupExceedsYield,
}

impl MaterialError {
    pub fn message(&self) -> &'static str {
        match self {
            MaterialError::InvalidAnchorageProperties => {
                "anchorage tension and bearing parameters must be finite and non-negative, slack must be finite and non-negative, and bearing stiffness/resistance must be positive"
            }
            MaterialError::InvalidSteelProperties => {
                "steel properties must be finite and positive with ft > fy and eps_u > fy / es"
            }
            MaterialError::InvalidReinforcementRatio => {
                "effective reinforcement ratio must satisfy 0 < rho_eff < 1"
            }
            MaterialError::InvalidConcreteInputs => {
                "fctm, ecm, bar diameter and lambda must be finite and positive"
            }
            MaterialError::TcmStartupExceedsYield => {
                "2 * sigma_min exceeds fy: reduce lambda or this reinforcement ratio routes to POM"
            }
        }
    }
}

impl std::fmt::Display for MaterialError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.message())
    }
}

impl std::error::Error for MaterialError {}

fn anchorage_response(
    tension: f64,
    slack: f64,
    bearing: AnchorageBearing,
    strain: f64,
) -> (f64, f64) {
    if strain > 0.0 {
        let extension = (strain - slack).max(0.0);
        if extension == 0.0 {
            (0.0, 0.0)
        } else {
            (tension * extension, tension)
        }
    } else {
        match bearing {
            AnchorageBearing::Linear { k } => (k * strain, k),
            AnchorageBearing::O86Crush { qr } => {
                let crush = -strain;
                let (r, tangent) = if crush <= 0.5 {
                    (0.73 * crush / 0.5, 0.73 * qr / 0.5)
                } else if crush <= 1.0 {
                    (0.73 + 0.27 * (crush / 0.5 - 1.0), 0.27 * qr / 0.5)
                } else {
                    (crush.cbrt(), qr / (3.0 * crush.powf(2.0 / 3.0)))
                };
                (-r * qr, tangent)
            }
        }
    }
}

/// Compression response for [`Material::Anchorage`], in N and mm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AnchorageBearing {
    /// Linear compression spring, stiffness in N/mm.
    Linear { k: f64 },
    /// WoodWorks Shearwalls bottom-plate crushing curve, with factored
    /// compression-perpendicular resistance `qr` in N. Crush is in mm.
    O86Crush { qr: f64 },
}

#[derive(Debug, Clone, PartialEq)]
pub enum Material {
    Elastic {
        e: f64,
    },
    /// Elastic-perfectly-plastic, with real permanent-set tracking via the
    /// committed plastic strain `ep` — standard 1D return-mapping
    /// plasticity. Construct via [`Material::elastic_pp`], not the struct
    /// literal: `ep` is internal history, not a material parameter, and
    /// must start at zero.
    ElasticPP {
        e: f64,
        eyp: f64,
        ep: f64,
    },
    /// One-sided gap: zero stiffness until the strain closes the gap
    /// (`strain + gap < 0`, i.e. compressive strain past the opening), then
    /// linear elastic. Stateless — a genuine function of current strain
    /// only (no permanent set to track), unlike `ElasticPP`.
    Gap {
        e: f64,
        gap: f64,
    },
    /// "No tension": zero stiffness in tension (`strain >= 0`), linear
    /// elastic in compression. Equivalent to `Gap { e, gap: 0.0 }`, kept as
    /// its own variant since OpenSees exposes it separately and it's the
    /// simplest possible nonlinear material (useful as the base case for
    /// element wiring tests). Stateless, same reasoning as `Gap`.
    Ent {
        e: f64,
    },
    /// Stateless pier-end hold-down and bottom-plate bearing law. Positive
    /// strain is uplift: tension engages after `slack`; negative strain is
    /// compression and follows `bearing`. Construct with
    /// [`Material::anchorage`] so parameters are validated.
    Anchorage {
        tension: f64,
        slack: f64,
        bearing: AnchorageBearing,
    },
    /// Bilinear kinematic hardening with isotropic hardening on load
    /// reversal (Filippou 1983), ported from OpenSees' `Steel01`. Construct
    /// via [`Material::steel01`].
    ///
    /// `min_strain`/`max_strain` track the largest excursion ever committed
    /// in each direction (used only to update `shift_p`/`shift_n` on a
    /// reversal, so they lag one reversal behind, exactly like OpenSees'
    /// `CminStrain`/`CmaxStrain`); `shift_p`/`shift_n` are the isotropic
    /// hardening shifts applied to the bounding lines; `strain`/`stress`
    /// are the last committed point (needed because the bounding formula
    /// `c = Cstress + E0*dStrain` references it directly, not just the
    /// "obvious" history fields).
    Steel01 {
        fy: f64,
        e0: f64,
        b: f64,
        a1: f64,
        a2: f64,
        a3: f64,
        a4: f64,
        min_strain: f64,
        max_strain: f64,
        shift_p: f64,
        shift_n: f64,
        loading: Steel01Loading,
        strain: f64,
        stress: f64,
        /// Committed tangent (OpenSees' `Ctangent`). A trial at the
        /// committed strain returns it unchanged, so a displacement-control
        /// predictor sees the hardening tangent of a yielded fiber, not `e0`.
        tangent: f64,
    },
    /// Kent-Scott-Park compression envelope with Karsan-Jirsa degrading
    /// unload/reload and zero tensile strength, ported from OpenSees'
    /// `Concrete01`. Construct via [`Material::concrete01`] — `fpc`,
    /// `epsc0`, `fpcu`, `epscu` are normalized negative (compression) at
    /// construction, matching the OpenSees convention.
    ///
    /// `min_strain` is the most negative strain ever committed (drives the
    /// envelope); `end_strain` is where the current unload/reload line
    /// would cross zero stress (needed by `reload`'s branch to tell
    /// whether a trial strain is still on that line or must re-enter the
    /// envelope); `unload_slope` is that line's slope; `strain`/`stress`
    /// are the last committed point (same reason as `Steel01` above).
    Concrete01 {
        fpc: f64,
        epsc0: f64,
        fpcu: f64,
        epscu: f64,
        min_strain: f64,
        end_strain: f64,
        unload_slope: f64,
        strain: f64,
        stress: f64,
        /// Committed tangent (OpenSees' `Ctangent`), returned unchanged for
        /// a trial at the committed strain.
        tangent: f64,
    },
    /// Menegotto-Pinto transition curve with Filippou isotropic hardening,
    /// ported from OpenSees' `Steel02`. Unlike `Steel01`'s piecewise-linear
    /// bilinear rule, the loading/unloading branches are smooth curved
    /// asymptotes to the elastic and strain-hardening lines (parameters
    /// `r0`/`cr1`/`cr2` control the transition sharpness). Construct via
    /// [`Material::steel02`] — `sigini` (OpenSees' optional initial-stress
    /// offset) is not supported, matching `Material::steel01`'s scope.
    ///
    /// `min_strain`/`max_strain` are the peak strain reached on each side so
    /// far (`Steel02`'s `epsmaxP`/`epsminP` — note the reversed initial
    /// values vs. `Steel01`: `Steel02` seeds them to `±fy/e0`, not `0.0`, so
    /// the very first reversal has a nonzero isotropic-hardening baseline);
    /// `pl_strain`/`asymptote_strain`/`asymptote_stress` are the strain at
    /// the last reversal's plastic-excursion bound and the strain/stress
    /// where the current curve's two asymptotes (elastic and
    /// strain-hardening) intersect (`Steel02`'s `epsplP`/`epss0P`/`sigs0P`);
    /// `reversal_strain`/`reversal_stress` are the point of the last load
    /// reversal (`epssrP`/`sigsrP`) — the curve's other anchor. `kon`
    /// mirrors `Steel02`'s `konP`, minus its `sigini`-only pinned state.
    Steel02 {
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
        min_strain: f64,
        max_strain: f64,
        pl_strain: f64,
        asymptote_strain: f64,
        asymptote_stress: f64,
        reversal_strain: f64,
        reversal_stress: f64,
        kon: Steel02Kon,
        strain: f64,
        stress: f64,
    },
    /// `Concrete01`'s Kent-Scott-Park compression envelope plus linear
    /// tension softening and a stiffer reloading rule, ported from
    /// OpenSees' `Concrete02`. Construct via [`Material::concrete02`] —
    /// `fc`/`epsc0`/`fcu`/`epscu` are normalized negative, same as
    /// `Concrete01`.
    ///
    /// `min_strain` is the most negative strain ever committed (`Concrete02`'s
    /// `ecminP`, same role as `Concrete01`'s `min_strain`); `tension_strain`
    /// is the peak tensile-excursion strain beyond the unload line's
    /// zero-stress crossing (`Concrete02`'s `deptP` — the tension-side
    /// analogue of `min_strain`, with no `Concrete01` equivalent since
    /// `Concrete01` carries no tension branch at all).
    Concrete02 {
        fc: f64,
        epsc0: f64,
        fcu: f64,
        epscu: f64,
        rat: f64,
        ft: f64,
        ets: f64,
        min_strain: f64,
        tension_strain: f64,
        strain: f64,
        stress: f64,
        /// Committed tangent (OpenSees' `eP`), returned unchanged for a
        /// trial at the committed strain.
        tangent: f64,
    },
    /// Multi-linear (up to 3 points per side) backbone with pinching,
    /// deformation/energy-based damage, and ductility-degraded unloading
    /// stiffness, ported from OpenSees' `HystereticMaterial`. Construct via
    /// [`Material::hysteretic`].
    ///
    /// Boxed (`HystereticFields` bundles ~30 fields — see its own doc
    /// comment) rather than inlined into the enum like every other leaf
    /// variant: `Material`'s size is its largest variant's size, and
    /// without boxing this one, *every* `Material` — including the huge
    /// majority that are a plain `Elastic { e: f64 }` — would pay for the
    /// most field-heavy variant's stack space, everywhere a `Material`
    /// is stored (`Fiber`, `ZeroLength`'s per-DOF array, every composite's
    /// `Vec<Material>`). `Pinching4` (stage 4's other material) boxes the
    /// same way, for the same reason.
    Hysteretic(Box<HystereticFields>),
    /// Four-point-per-side backbone with a pinched trilinear unload/reload
    /// path and three independent cyclic-damage rules (stiffness, strength,
    /// and deformation-demand degradation), ported from OpenSees'
    /// `Pinching4Material`. Construct via [`Material::pinching4`].
    ///
    /// The most involved material in this catalog: a genuine 5-state
    /// machine (see [`Pinching4State`]) rather than the
    /// positive/negative/interior split every other path-dependent variant
    /// here uses, driven by an explicit strain bracket per state rather
    /// than re-derived thresholds.
    ///
    /// Boxed for the same reason `Hysteretic` is (see above) — this one is
    /// larger still (~60 fields, including four 6-element envelope arrays).
    Pinching4(Box<Pinching4Fields>),
    /// Up to seven backbone points per side, ported from OpenSees' `HystereticSMMaterial` (`hysteretic_sm.rs`). Construct
    /// via [`HystereticSmParams::build`]. Boxed like `Hysteretic`.
    HystereticSM(Box<HystereticSmFields>),
    /// Composite: every child sees the same strain, stress/tangent are the
    /// factor-weighted sum. Ported from OpenSees' `ParallelMaterial` — the
    /// factor defaults to `1.0` (see [`Material::parallel`]) but is kept
    /// explicit per OpenSees' API.
    Parallel(Vec<(Material, f64)>),
    /// Composite: every child sees the same *stress*, total strain is the
    /// sum of the children's individual strains. Not directly invertible
    /// (unlike `Parallel`), so `evaluate` runs its own small internal
    /// flexibility-based Newton loop, entirely self-contained within one
    /// call — see the type's doc for why this
    /// doesn't violate the trial/commit purity rule. `child_strains`
    /// is the last converged per-child strain split, kept explicitly
    /// (mirroring OpenSees' own `SeriesMaterial::strain[]` array) since not
    /// every leaf material tracks its own committed strain. Construct via
    /// [`Material::series`].
    Series {
        children: Vec<Material>,
        child_strains: Vec<f64>,
        stress: f64,
        max_iter: usize,
        tol: f64,
    },
    /// Wraps one material with strain bounds: once a committed strain
    /// exits `[min_strain, max_strain]`, `failed` becomes (and permanently
    /// stays) `true` — stress reads as `0.0`, tangent as `1e-8 *
    /// inner.initial_tangent()` (not exactly zero, to avoid handing back a
    /// structurally singular row/column — see OpenSees'
    /// `MinMaxMaterial::getTangent`). Once failed, the inner material's
    /// state is frozen (no further trial/commit reaches it), matching
    /// OpenSees' `Cfailed` short-circuit. Construct via
    /// [`Material::min_max`].
    MinMax {
        inner: Box<Material>,
        min_strain: f64,
        max_strain: f64,
        failed: bool,
    },
    /// CSFM embedded-rebar law (plan `docs/csfm-plan.md` §1 point 3, §2.2):
    /// bilinear bare steel in compression (and in tension when tension
    /// stiffening is off), or the inverse of the Tension Chord Model (TCM)
    /// / Pull-Out Model (POM) average strain in tension. Construct via
    /// [`Material::csfm_rebar`] — every field here is resolved once at
    /// construction (routing, crack spacing, branch boundaries), exactly
    /// as CalcsApp's `resolveModel` does, so `evaluate` is a total,
    /// branch-dispatching function with no error channel.
    ///
    /// Stateless and nonlinear-elastic: unloading retraces the loading
    /// curve (`commit` is a no-op, like `Elastic`/`Gap`/`Ent`) — this is
    /// monotonic-only by construction, not an approximation of hysteresis.
    ///
    /// Boxed for the same reason as `HystereticFields` (see above):
    /// `CsfmRebarFields` carries the full set of resolved TCM/POM
    /// quantities, and inlining it would make every `Material` pay for the
    /// largest variant's stack space.
    CsfmRebar(Box<CsfmRebarFields>),
}

impl Material {
    /// Construct a stateless pier-end anchorage law. `tension` is the
    /// effective hold-down stiffness in N/mm, `slack` is shrinkage/gap in
    /// mm, and bearing parameters use N and mm.
    pub fn anchorage(
        tension: f64,
        slack: f64,
        bearing: AnchorageBearing,
    ) -> Result<Self, MaterialError> {
        let bearing_valid = match bearing {
            AnchorageBearing::Linear { k } => k.is_finite() && k > 0.0,
            AnchorageBearing::O86Crush { qr } => qr.is_finite() && qr > 0.0,
        };
        if !tension.is_finite()
            || tension < 0.0
            || !slack.is_finite()
            || slack < 0.0
            || !bearing_valid
        {
            return Err(MaterialError::InvalidAnchorageProperties);
        }
        Ok(Material::Anchorage {
            tension,
            slack,
            bearing,
        })
    }

    /// For an anchorage, split current strain into the positive slack
    /// portion and the remaining deformation. Compression is returned wholly
    /// as the second component. Returns `None` for other materials.
    pub fn anchorage_split(&self, strain: f64) -> Option<(f64, f64)> {
        let Material::Anchorage { slack, .. } = self else {
            return None;
        };
        let slack_part = strain.max(0.0).min(*slack);
        Some((slack_part, strain - slack_part))
    }

    /// `(stress, tangent)` for a trial evaluation at `strain` — read-only,
    /// safe to call any number of times from any Newton iteration. See the
    /// type-level doc comment for why this must never mutate `self`.
    pub fn trial_stress_tangent(&self, strain: f64) -> (f64, f64) {
        let (stress, tangent, _next) = self.evaluate(strain);
        (stress, tangent)
    }

    /// The new committed `Material` if `strain` were accepted as the
    /// converged state. Called once per converged step, by `Domain::commit`
    /// — see the type-level doc comment.
    pub fn commit(&self, strain: f64) -> Material {
        let (_stress, _tangent, next) = self.evaluate(strain);
        next
    }

    /// Whether the material can leave its initial stiffness (every kind but `Elastic`): convergence diagnostics probe
    /// only elements with such materials.
    pub fn is_nonlinear(&self) -> bool {
        !matches!(self, Material::Elastic { .. })
    }

    /// The tangent ratio (tangent over initial) the next outward step from `strain` sees, `None` for an elastic
    /// material or one with no initial stiffness. Taken just beyond `strain` (`probe_strain`): at a committed state on
    /// the yield surface the tangent at the point itself is still the elastic one.
    pub fn tangent_ratio(&self, strain: f64) -> Option<f64> {
        if !self.is_nonlinear() {
            return None;
        }
        crate::analysis::ElementProbe::ratio(
            self.trial_stress_tangent(probe_strain(strain)).1,
            self.initial_tangent(),
        )
    }

    /// The tangent modulus at zero history — OpenSees' `getInitialTangent`.
    /// Only needed by `MinMax` (for its post-failure tangent) and the
    /// composites (to propagate it to a wrapping `MinMax`).
    pub fn initial_tangent(&self) -> f64 {
        match self {
            Material::Elastic { e } => *e,
            Material::ElasticPP { e, .. } => *e,
            Material::Gap { e, .. } => *e,
            Material::Ent { e } => *e,
            Material::Anchorage { bearing, .. } => match bearing {
                AnchorageBearing::Linear { k } => *k,
                AnchorageBearing::O86Crush { qr } => 0.73 / 0.5 * qr,
            },
            Material::Steel01 { e0, .. } => *e0,
            Material::Concrete01 { fpc, epsc0, .. } => 2.0 * fpc / epsc0,
            Material::Steel02 { e0, .. } => *e0,
            Material::Concrete02 { fc, epsc0, .. } => 2.0 * fc / epsc0,
            Material::Hysteretic(h) => h.e1p,
            // `Pinching4Material::getInitialTangent` — the slope of the
            // synthesized near-origin envelope point, i.e. the state-0
            // slope, not `stress1p/strain1p` directly (they're equal only
            // when the positive side is the stiffer of the two).
            Material::Pinching4(p) => p.envlp_pos_stress[0] / p.envlp_pos_strain[0],
            Material::HystereticSM(h) => h.pos_ref.e[0],
            Material::Parallel(children) => {
                children.iter().map(|(m, f)| f * m.initial_tangent()).sum()
            }
            Material::Series { children, .. } => {
                let total_flex: f64 = children.iter().map(|m| 1.0 / m.initial_tangent()).sum();
                if total_flex.abs() > 1e-12 {
                    1.0 / total_flex
                } else {
                    0.0
                }
            }
            Material::MinMax { inner, .. } => inner.initial_tangent(),
            Material::CsfmRebar(fields) => fields.es,
        }
    }

    /// `CsfmRebar`-only: whether `strain` is past the rupture threshold
    /// (plan §1's sign- and mode-dependent thresholds — tension with
    /// tension stiffening past `eps_m(ft)`, compression or bare steel past
    /// `eps_u`), reported alongside `trial_stress_tangent`'s rupture
    /// response (stress `±ft`, a small positive secant) rather than only
    /// absorbed into it. Panics if `self` is not `Material::CsfmRebar`.
    pub fn csfm_rebar_ruptured(&self, strain: f64) -> bool {
        let Material::CsfmRebar(fields) = self else {
            panic!("csfm_rebar_ruptured called on a non-CsfmRebar material");
        };
        csfm_rebar::ruptured(fields, strain)
    }

    /// `CsfmRebar`-only: the rupture utilization at `strain` (plan §2.5
    /// point 3) — `RebarRupture`'s formula always, and `RebarStrainLimit`'s
    /// instead when `rebar_strain_limit` is usable (finite and positive)
    /// and gives a higher utilization. Utilization `1` is "landed on the
    /// limit"; `csfm_rebar_ruptured` uses a strict `>` past it (plan §2.5:
    /// "the query reports both"). Panics if `self` is not
    /// `Material::CsfmRebar`.
    pub fn csfm_rebar_limit_utilization(
        &self,
        strain: f64,
        rebar_strain_limit: Option<f64>,
    ) -> (f64, LimitKind) {
        let Material::CsfmRebar(fields) = self else {
            panic!("csfm_rebar_limit_utilization called on a non-CsfmRebar material");
        };
        csfm_rebar::limit_utilization(fields, strain, rebar_strain_limit)
    }

    /// Shared core: `(stress, tangent, next_committed_state)`. Leaf
    /// materials without history (`Elastic`, `Gap`, `Ent`) return `self`'s
    /// own fields unchanged as `next_committed_state` — committing them is
    /// a no-op, correctly, since they have nothing to remember.
    pub(crate) fn evaluate(&self, strain: f64) -> (f64, f64, Material) {
        match self {
            Material::Elastic { e } => elastic_like::evaluate_elastic(*e, strain),
            Material::ElasticPP { e, eyp, ep } => {
                elastic_like::evaluate_elastic_pp(*e, *eyp, *ep, strain)
            }
            Material::Gap { e, gap } => elastic_like::evaluate_gap(*e, *gap, strain),
            Material::Ent { e } => elastic_like::evaluate_ent(*e, strain),
            Material::Anchorage {
                tension,
                slack,
                bearing,
            } => {
                let (stress, tangent) = anchorage_response(*tension, *slack, *bearing, strain);
                (stress, tangent, self.clone())
            }
            Material::Steel01 { .. } => steel01::evaluate(self, strain),
            Material::Concrete01 { .. } => concrete01::evaluate(self, strain),
            Material::Steel02 { .. } => steel02::evaluate(self, strain),
            Material::Concrete02 { .. } => concrete02::evaluate(self, strain),
            Material::Hysteretic(_) => hysteretic::evaluate(self, strain),
            Material::Pinching4(_) => pinching4::evaluate(self, strain),
            Material::HystereticSM(_) => hysteretic_sm::evaluate(self, strain),
            Material::Parallel(children) => composite::evaluate_parallel(children, strain),
            Material::Series { .. } => composite::evaluate_series(self, strain),
            Material::MinMax {
                inner,
                min_strain,
                max_strain,
                failed,
            } => composite::evaluate_min_max(inner, *min_strain, *max_strain, *failed, strain),
            Material::CsfmRebar(fields) => {
                let (stress, tangent) = csfm_rebar::evaluate(fields, strain);
                (stress, tangent, self.clone())
            }
        }
    }
}

/// The strain convergence diagnostics probe a material at: a hair beyond `strain`, away from zero.
pub(crate) fn probe_strain(strain: f64) -> f64 {
    let step = (strain.abs() * 1e-6).max(1e-12);
    strain + step.copysign(if strain == 0.0 { 1.0 } else { strain })
}
