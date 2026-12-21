use super::fiber_kernels::{group, MaterialRun};
use super::Material;

/// One fiber: a small patch of cross-section area at distance `y` from the
/// section centroid, carrying a `Material`. 2D only: `y` alone, no `z`,
/// since bending is about the section's local z-axis only.
#[derive(Debug, Clone)]
pub struct Fiber {
    pub y: f64,
    pub area: f64,
    pub material: Material,
}

impl Fiber {
    pub fn new(y: f64, area: f64, material: Material) -> Self {
        Fiber { y, area, material }
    }
}

/// A fiber-discretized cross-section: given the section's axial strain
/// `eps0` (at the centroid) and curvature `kappa`, each fiber's strain is
/// `eps0 - y*kappa`. Work-conjugate to `[eps0, kappa]` is `[N, M]`
/// (`N = sum(stress*area)`, `M = -sum(stress*area*y)`) — derived directly
/// from virtual work, not assumed: `d(stress power) = integral(stress *
/// d(strain)) dA = integral(stress*(d(eps0) - y*d(kappa))) dA =
/// d(eps0)*N + d(kappa)*M` with `M` as defined above.
///
/// Each `DispBeamColumn` integration point owns its own `FiberSection`
/// (independent material history — see `Element`'s commit/trial split),
/// even when every point starts from an identical fiber layout (the
/// prismatic-member assumption this element makes: same cross-section
/// everywhere along the length — a tapered/non-prismatic member is a
/// natural extension, not built until needed).
#[derive(Debug, Clone)]
pub struct FiberSection {
    /// The fibers in their original order, split into runs of consecutive fibers of one material type
    /// with identical parameters (`fiber_kernels::group`). `Steel01`, `Concrete01`, `Steel02` and
    /// `Concrete02` runs are evaluated by the batch kernels in `fiber_kernels.rs`.
    runs: Vec<Run>,
    /// When `new` merged fibers: for each fiber as passed to `new`, the index of the merged fiber that
    /// carries it (in run order), so per-fiber results keep the caller's fiber numbering. `None` when no two
    /// fibers merged.
    merged_from: Option<Vec<u32>>,
}

#[derive(Debug, Clone)]
struct Run {
    y: Vec<f64>,
    area: Vec<f64>,
    materials: MaterialRun,
    /// Each fiber's initial tangent, for convergence diagnostics' tangent ratio (`NaN` for an elastic fiber).
    initial: Vec<f64>,
}

/// `(N, M)` and the section tangent `[[dN/deps0, dN/dkappa], [dM/deps0, dM/dkappa]]`.
pub type SectionResponse = (f64, f64, [[f64; 2]; 2]);

impl FiberSection {
    /// Fibers at the same `y` with equal materials (parameters and state) are merged into one fiber with
    /// their summed area, at the position of the first: in a plane section they always see the same strain,
    /// so this changes nothing but the order of the sums. It is what keeps a 2D section written as a 3D one
    /// (a patch with several fibers through the thickness, a layer of bars across it) from paying for every
    /// fiber; OpenSees evaluates them all. `fiber_responses` still reports one entry per fiber as given.
    pub fn new(fibers: Vec<Fiber>) -> Self {
        let (fibers, merged_from) = merge_same_y(fibers);
        let materials: Vec<&Material> = fibers.iter().map(|f| &f.material).collect();
        let mut start = 0;
        let runs = group(&materials)
            .into_iter()
            .map(|(len, materials)| {
                let fibers = &fibers[start..start + len];
                start += len;
                Run {
                    y: fibers.iter().map(|f| f.y).collect(),
                    area: fibers.iter().map(|f| f.area).collect(),
                    materials,
                    initial: fibers.iter().map(|f| initial_of(&f.material)).collect(),
                }
            })
            .collect();
        FiberSection { runs, merged_from }
    }

    /// Calls `f(y, area, strain, stress, tangent)` for every fiber at `(eps0, kappa)`, in the original
    /// fiber order. Read-only.
    #[inline(always)]
    fn for_each_response(&self, eps0: f64, kappa: f64, mut f: impl FnMut(f64, f64, f64, f64, f64)) {
        for run in &self.runs {
            let (y, area) = (&run.y[..], &run.area[..]);
            run.materials.for_each_response(
                |j| eps0 - y[j] * kappa,
                |j, strain, stress, tangent| f(y[j], area[j], strain, stress, tangent),
            );
        }
    }

    /// Trial evaluation at `(eps0, kappa)` — read-only, safe every Newton
    /// iteration; see `Material`'s doc comment for why this must not
    /// mutate any fiber's material.
    pub fn trial(&self, eps0: f64, kappa: f64) -> SectionResponse {
        let (mut n, mut m) = (0.0, 0.0);
        let (mut ea, mut eq, mut ei) = (0.0, 0.0, 0.0);
        self.for_each_response(eps0, kappa, |y, area, _strain, stress, tangent| {
            n += stress * area;
            m += -stress * area * y;
            ea += tangent * area;
            eq += tangent * area * y;
            ei += tangent * area * y * y;
        });
        (n, m, [[ea, -eq], [-eq, ei]])
    }

    /// Commit every fiber's material at `(eps0, kappa)` — called once per
    /// converged step, by `DispBeamColumn::commit`.
    pub fn commit(&mut self, eps0: f64, kappa: f64) {
        for run in &mut self.runs {
            let y = &run.y;
            run.materials.commit_all(|j| eps0 - y[j] * kappa);
        }
    }

    pub fn total_area(&self) -> f64 {
        self.runs.iter().flat_map(|run| run.area.iter()).sum()
    }

    /// The smallest fiber tangent ratio (trial over initial) at `(eps0, kappa)`; `None` when every fiber is elastic.
    pub fn min_tangent_ratio(&self, eps0: f64, kappa: f64) -> Option<f64> {
        let mut min: Option<f64> = None;
        for run in &self.runs {
            if run.initial.iter().all(|e| e.is_nan()) {
                continue;
            }
            let (y, initial) = (&run.y[..], &run.initial[..]);
            run.materials.for_each_response(
                |j| crate::model::materials::probe_strain(eps0 - y[j] * kappa),
                |j, _strain, _stress, tangent| {
                    if let Some(r) = crate::analysis::ElementProbe::ratio(tangent, initial[j]) {
                        min = Some(min.map_or(r, |m: f64| m.min(r)));
                    }
                },
            );
        }
        min
    }

    /// Every fiber's `(strain, stress)` at `(eps0, kappa)`, in the same
    /// order fibers were originally passed to `new` — the same evaluation
    /// `trial` sums into `(N, M)`, broken out per fiber instead of
    /// aggregated. Read-only, safe every Newton iteration (`trial`'s own
    /// doc comment); calling it at a section's current *committed*
    /// `(eps0, kappa)` reproduces that fiber's committed stress exactly,
    /// the same "recompute, don't cache" pattern `ZeroLength::local_force`
    /// relies on.
    pub fn fiber_responses(&self, eps0: f64, kappa: f64) -> Vec<(f64, f64)> {
        let mut responses = Vec::new();
        self.for_each_response(eps0, kappa, |_y, _area, strain, stress, _tangent| {
            responses.push((strain, stress))
        });
        match &self.merged_from {
            Some(map) => map.iter().map(|&k| responses[k as usize]).collect(),
            None => responses,
        }
    }
}

/// `FiberSection::new`'s merge: fibers with bit-equal `y` and equal materials become one, in first-occurrence
/// order, with the areas summed in input order. Returns the merged list and, if anything merged, the map from
/// input fiber to merged fiber.
fn merge_same_y(fibers: Vec<Fiber>) -> (Vec<Fiber>, Option<Vec<u32>>) {
    let mut by_y: std::collections::HashMap<u64, Vec<u32>> = std::collections::HashMap::new();
    let mut merged: Vec<Fiber> = Vec::with_capacity(fibers.len());
    let mut map = Vec::with_capacity(fibers.len());
    for fiber in fibers {
        let candidates = by_y.entry(fiber.y.to_bits()).or_default();
        match candidates
            .iter()
            .find(|&&k| merged[k as usize].material == fiber.material)
        {
            Some(&k) => {
                merged[k as usize].area += fiber.area;
                map.push(k);
            }
            None => {
                let k = merged.len() as u32;
                candidates.push(k);
                map.push(k);
                merged.push(fiber);
            }
        }
    }
    let any = merged.len() < map.len();
    (merged, any.then_some(map))
}

/// `FiberSection`'s spatial (biaxial) counterpart: each fiber carries both
/// a `y` and a `z` coordinate, since bending can now occur about either
/// local section axis. Torsion is deliberately *not* modeled here — a
/// fiber's uniaxial material only sees axial strain, so torsional
/// stiffness needs a separate (elastic, `G*J`) term, kept on the element
/// (`DispBeamColumn3`/`ForceBeamColumn3`) rather than the section, the same
/// decoupled treatment `ElasticBeamColumn3` already uses. This mirrors
/// Xara's `FiberSection3d`, which likewise keeps torsion out of the fiber
/// loop and folds it in afterward via a separate elastic term.
#[derive(Debug, Clone)]
pub struct Fiber3 {
    pub y: f64,
    pub z: f64,
    pub area: f64,
    pub material: Material,
}

impl Fiber3 {
    pub fn new(y: f64, z: f64, area: f64, material: Material) -> Self {
        Fiber3 {
            y,
            z,
            area,
            material,
        }
    }
}

/// Biaxial fiber-discretized cross-section: given axial strain `eps0`,
/// curvature about local z `kappa_z` (bending that displaces local y, the
/// plane `FiberSection`/`ElasticBeamColumn3`'s `Iz` governs), and curvature
/// about local y `kappa_y` (displaces local z, `Iy`'s plane), each fiber's
/// strain is `eps0 - y*kappa_z + z*kappa_y` — the natural biaxial extension
/// of `FiberSection`'s `eps0 - y*kappa`, verified against Xara's
/// `FiberSection3d::addFiber`/`getStressResultant` (`matData`/`sData`
/// layout: `strain = e0 - y*e1 + z*e2`, `N = sum(stress*A)`,
/// `Mz = sum(-y*stress*A)`, `My = sum(z*stress*A)`) rather than re-derived
/// from scratch.
///
/// Work-conjugate to `[eps0, kappa_z, kappa_y]` is `[N, Mz, My]`, and the
/// tangent's off-diagonal terms follow directly from differentiating those
/// three sums (see [`FiberSection3::trial`]'s body) — independently
/// reproducing Xara's `kData` layout (`kData[1]=-y*EA` summed → `-EQz`,
/// `kData[2]=z*EA` summed → `EQy`, `kData[6]=-y*z*EA` summed → `-EIyz`)
/// gives useful cross-confirmation that the sign convention here matches
/// the reference exactly, not just plausibly.
#[derive(Debug, Clone)]
pub struct FiberSection3 {
    /// As `FiberSection::runs`, with both coordinates.
    runs: Vec<Run3>,
}

#[derive(Debug, Clone)]
struct Run3 {
    y: Vec<f64>,
    z: Vec<f64>,
    area: Vec<f64>,
    materials: MaterialRun,
    initial: Vec<f64>,
}

/// `(N, Mz, My)` and the section tangent, ordered
/// `[[dN/deps0, dN/dkz, dN/dky], [dMz/deps0, dMz/dkz, dMz/dky], [dMy/deps0, dMy/dkz, dMy/dky]]`.
pub type SectionResponse3 = (f64, f64, f64, [[f64; 3]; 3]);

impl FiberSection3 {
    pub fn new(fibers: Vec<Fiber3>) -> Self {
        let materials: Vec<&Material> = fibers.iter().map(|f| &f.material).collect();
        let mut start = 0;
        let runs = group(&materials)
            .into_iter()
            .map(|(len, materials)| {
                let fibers = &fibers[start..start + len];
                start += len;
                Run3 {
                    y: fibers.iter().map(|f| f.y).collect(),
                    z: fibers.iter().map(|f| f.z).collect(),
                    area: fibers.iter().map(|f| f.area).collect(),
                    materials,
                    initial: fibers.iter().map(|f| initial_of(&f.material)).collect(),
                }
            })
            .collect();
        FiberSection3 { runs }
    }

    /// Calls `f(y, z, area, strain, stress, tangent)` for every fiber, in the original fiber order.
    #[inline(always)]
    fn for_each_response(
        &self,
        eps0: f64,
        kappa_z: f64,
        kappa_y: f64,
        mut f: impl FnMut(f64, f64, f64, f64, f64, f64),
    ) {
        for run in &self.runs {
            let (y, z, area) = (&run.y[..], &run.z[..], &run.area[..]);
            run.materials.for_each_response(
                |j| eps0 - y[j] * kappa_z + z[j] * kappa_y,
                |j, strain, stress, tangent| f(y[j], z[j], area[j], strain, stress, tangent),
            );
        }
    }

    /// Trial evaluation at `(eps0, kappa_z, kappa_y)` — read-only, safe
    /// every Newton iteration (see `FiberSection::trial`'s doc comment for
    /// why).
    pub fn trial(&self, eps0: f64, kappa_z: f64, kappa_y: f64) -> SectionResponse3 {
        let (mut n, mut mz, mut my) = (0.0, 0.0, 0.0);
        let (mut ea, mut eqz, mut eqy, mut eizz, mut eiyy, mut eiyz) =
            (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        self.for_each_response(
            eps0,
            kappa_z,
            kappa_y,
            |y, z, area, _strain, stress, tangent| {
                let fs = stress * area;
                n += fs;
                mz += -y * fs;
                my += z * fs;

                let ta = tangent * area;
                ea += ta;
                eqz += ta * y;
                eqy += ta * z;
                eizz += ta * y * y;
                eiyy += ta * z * z;
                eiyz += ta * y * z;
            },
        );
        (
            n,
            mz,
            my,
            [[ea, -eqz, eqy], [-eqz, eizz, -eiyz], [eqy, -eiyz, eiyy]],
        )
    }

    /// Commit every fiber's material at `(eps0, kappa_z, kappa_y)` — called
    /// once per converged step.
    pub fn commit(&mut self, eps0: f64, kappa_z: f64, kappa_y: f64) {
        for run in &mut self.runs {
            let (y, z) = (&run.y, &run.z);
            run.materials
                .commit_all(|j| eps0 - y[j] * kappa_z + z[j] * kappa_y);
        }
    }

    pub fn total_area(&self) -> f64 {
        self.runs.iter().flat_map(|run| run.area.iter()).sum()
    }

    /// See `FiberSection::min_tangent_ratio`.
    pub fn min_tangent_ratio(&self, eps0: f64, kappa_z: f64, kappa_y: f64) -> Option<f64> {
        let mut min: Option<f64> = None;
        for run in &self.runs {
            if run.initial.iter().all(|e| e.is_nan()) {
                continue;
            }
            let (y, z, initial) = (&run.y[..], &run.z[..], &run.initial[..]);
            run.materials.for_each_response(
                |j| crate::model::materials::probe_strain(eps0 - y[j] * kappa_z + z[j] * kappa_y),
                |j, _strain, _stress, tangent| {
                    if let Some(r) = crate::analysis::ElementProbe::ratio(tangent, initial[j]) {
                        min = Some(min.map_or(r, |m: f64| m.min(r)));
                    }
                },
            );
        }
        min
    }

    /// See `FiberSection::fiber_responses`'s doc comment — same contract,
    /// biaxial strain field.
    pub fn fiber_responses(&self, eps0: f64, kappa_z: f64, kappa_y: f64) -> Vec<(f64, f64)> {
        let mut responses = Vec::new();
        self.for_each_response(
            eps0,
            kappa_z,
            kappa_y,
            |_y, _z, _area, strain, stress, _tangent| responses.push((strain, stress)),
        );
        responses
    }
}

/// A fiber's initial tangent for diagnostics' tangent ratio, `NaN` for an elastic fiber (never probed).
fn initial_of(material: &Material) -> f64 {
    if material.is_nonlinear() {
        material.initial_tangent()
    } else {
        f64::NAN
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fibers_at_the_same_y_merge_and_keep_their_numbering() {
        let steel =
            || Material::steel02(60.0, 29000.0, 0.01, 18.5, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0);
        let other = Material::steel02(50.0, 29000.0, 0.01, 18.5, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0);
        // Two bars at y = 3 (merged), one at y = 3 with another material and one at y = -3 (kept).
        let split = FiberSection::new(vec![
            Fiber::new(3.0, 1.0, steel()),
            Fiber::new(-3.0, 2.0, steel()),
            Fiber::new(3.0, 1.0, steel()),
            Fiber::new(3.0, 0.5, other.clone()),
        ]);
        let whole = FiberSection::new(vec![
            Fiber::new(3.0, 2.0, steel()),
            Fiber::new(-3.0, 2.0, steel()),
            Fiber::new(3.0, 0.5, other),
        ]);
        assert_eq!(split.merged_from, Some(vec![0, 1, 0, 2]));
        assert!(whole.merged_from.is_none());
        let mut a = split;
        let mut b = whole;
        for (eps0, kappa) in [(0.002, 0.0004), (-0.001, 0.0009), (0.0005, -0.0012)] {
            assert_eq!(a.trial(eps0, kappa), b.trial(eps0, kappa));
            let fibers = a.fiber_responses(eps0, kappa);
            assert_eq!(fibers.len(), 4);
            assert_eq!(fibers[0], fibers[2]);
            assert_eq!(fibers[3], b.fiber_responses(eps0, kappa)[2]);
            a.commit(eps0, kappa);
            b.commit(eps0, kappa);
        }
    }

    #[test]
    fn two_symmetric_elastic_fibers_reproduce_ea_ei_exactly() {
        let (e, area, iz): (f64, f64, f64) = (30000.0, 2.0, 1000.0);
        let h = (iz / area).sqrt();
        let section = FiberSection::new(vec![
            Fiber::new(h, area / 2.0, Material::Elastic { e }),
            Fiber::new(-h, area / 2.0, Material::Elastic { e }),
        ]);

        let (n, m, k) = section.trial(0.001, 0.0002);
        assert!(
            (k[0][0] - e * area).abs() < 1e-6,
            "EA mismatch: {}",
            k[0][0]
        );
        assert!((k[1][1] - e * iz).abs() < 1e-6, "EI mismatch: {}", k[1][1]);
        assert!(
            k[0][1].abs() < 1e-9,
            "should be EQ=0 for a symmetric section"
        );

        // N = EA*eps0 (kappa doesn't couple in for a symmetric section),
        // M = EI*kappa.
        assert!((n - e * area * 0.001).abs() < 1e-6);
        assert!((m - e * iz * 0.0002).abs() < 1e-6);
    }

    /// Nonlinear composite check: a real
    /// reinforced-concrete-style section — one `Steel01` rebar layer plus
    /// two `Concrete01` layers — pushed past first yield/cracking and then
    /// partially unloaded. No closed form exists for a nonlinear composite
    /// section (unlike the elastic case above), so each state is checked
    /// against a hand computation: evaluate every fiber's `Material`
    /// directly at that fiber's own strain and sum `N = sum(stress*area)`,
    /// `M = -sum(stress*area*y)` — the same definition `FiberSection::trial`
    /// uses, but computed independently, fiber by fiber, outside it.
    #[test]
    fn steel_and_concrete_fiber_section_matches_hand_computed_n_m_through_yield_and_partial_unload()
    {
        let y_rebar = 5.0;
        let area_rebar = 0.4;
        let y_c1 = -2.0;
        let area_c1 = 3.0;
        let y_c2 = -4.0;
        let area_c2 = 3.0;

        let rebar = || Material::steel01(60.0, 29000.0, 0.01, 0.9, 5.0, 0.9, 5.0);
        let concrete = || Material::concrete01(4.0, 0.002, 3.0, 0.006);

        let mut section = FiberSection::new(vec![
            Fiber::new(y_rebar, area_rebar, rebar()),
            Fiber::new(y_c1, area_c1, concrete()),
            Fiber::new(y_c2, area_c2, concrete()),
        ]);

        // Independent "by hand" copies of each fiber's material, committed
        // in lockstep with the section, to compute the expected (N, M) at
        // each state from scratch.
        let mut hand_rebar = rebar();
        let mut hand_c1 = concrete();
        let mut hand_c2 = concrete();

        let check = |section: &mut FiberSection,
                     hand_rebar: &mut Material,
                     hand_c1: &mut Material,
                     hand_c2: &mut Material,
                     eps0: f64,
                     kappa: f64,
                     label: &str| {
            let strain_rebar = eps0 - y_rebar * kappa;
            let strain_c1 = eps0 - y_c1 * kappa;
            let strain_c2 = eps0 - y_c2 * kappa;

            let (stress_rebar, _) = hand_rebar.trial_stress_tangent(strain_rebar);
            let (stress_c1, _) = hand_c1.trial_stress_tangent(strain_c1);
            let (stress_c2, _) = hand_c2.trial_stress_tangent(strain_c2);

            let expected_n = stress_rebar * area_rebar + stress_c1 * area_c1 + stress_c2 * area_c2;
            let expected_m = -(stress_rebar * area_rebar * y_rebar
                + stress_c1 * area_c1 * y_c1
                + stress_c2 * area_c2 * y_c2);

            let (n, m, _k) = section.trial(eps0, kappa);
            assert!(
                (n - expected_n).abs() < 1e-9,
                "{label}: N mismatch, expected {expected_n}, got {n}"
            );
            assert!(
                (m - expected_m).abs() < 1e-9,
                "{label}: M mismatch, expected {expected_m}, got {m}"
            );

            section.commit(eps0, kappa);
            *hand_rebar = hand_rebar.commit(strain_rebar);
            *hand_c1 = hand_c1.commit(strain_c1);
            *hand_c2 = hand_c2.commit(strain_c2);
        };

        // State 1: curvature alone (eps0=0) puts the rebar (y=5) into
        // strain +0.005 — well past yield (epsy = 60/29000 ≈ 0.00207) —
        // and the two concrete layers into -0.002 (right at the peak,
        // epsc0) and -0.004 (past the peak, on the descending branch).
        check(
            &mut section,
            &mut hand_rebar,
            &mut hand_c1,
            &mut hand_c2,
            0.0,
            -0.001,
            "state 1: first yield/cracking",
        );

        // State 2: push further — deeper into the steel hardening range and
        // the concrete's descending branch.
        check(
            &mut section,
            &mut hand_rebar,
            &mut hand_c1,
            &mut hand_c2,
            0.0,
            -0.002,
            "state 2: deeper into the nonlinear range",
        );

        // State 3: partial unload (smaller-magnitude curvature) — history
        // (steel's isotropic-hardening shift, concrete's degraded
        // unload-reload slope) must carry over correctly for the (N, M) to
        // still match the independently-committed hand computation.
        check(
            &mut section,
            &mut hand_rebar,
            &mut hand_c1,
            &mut hand_c2,
            0.0,
            -0.0008,
            "state 3: partial unload",
        );
    }

    /// `FiberSection3` biaxial analogue of `two_symmetric_elastic_fibers_
    /// reproduce_ea_ei_exactly`: four corner fibers at `(±hy, ±hz)`
    /// reproduce `EA`, `EIy`, `EIz` exactly and give zero product-of-inertia
    /// coupling (`dMz/dky` / `dMy/dkz` = 0) by symmetry — verifying the
    /// `eps0 - y*kappa_z + z*kappa_y` strain field and the `N`/`Mz`/`My`
    /// sums independently of any element that will later drive this
    /// section.
    #[test]
    fn four_corner_elastic_fibers_reproduce_ea_eiy_eiz_with_zero_cross_coupling() {
        let (e, area, iy, iz): (f64, f64, f64, f64) = (30000.0, 4.0, 500.0, 2000.0);
        let hz = (iy / area).sqrt();
        let hy = (iz / area).sqrt();
        let a4 = area / 4.0;
        let section = FiberSection3::new(vec![
            Fiber3::new(hy, hz, a4, Material::Elastic { e }),
            Fiber3::new(hy, -hz, a4, Material::Elastic { e }),
            Fiber3::new(-hy, hz, a4, Material::Elastic { e }),
            Fiber3::new(-hy, -hz, a4, Material::Elastic { e }),
        ]);

        let (n, mz, my, k) = section.trial(0.001, 0.0002, 0.0003);
        assert!(
            (k[0][0] - e * area).abs() < 1e-6,
            "EA mismatch: {}",
            k[0][0]
        );
        assert!((k[1][1] - e * iz).abs() < 1e-6, "EIz mismatch: {}", k[1][1]);
        assert!((k[2][2] - e * iy).abs() < 1e-6, "EIy mismatch: {}", k[2][2]);
        assert!(
            k[0][1].abs() < 1e-9,
            "EQz should be 0 for a symmetric section"
        );
        assert!(
            k[0][2].abs() < 1e-9,
            "EQy should be 0 for a symmetric section"
        );
        assert!(
            k[1][2].abs() < 1e-9,
            "EIyz should be 0 for a symmetric section"
        );

        assert!((n - e * area * 0.001).abs() < 1e-6);
        assert!((mz - e * iz * 0.0002).abs() < 1e-6);
        assert!((my - e * iy * 0.0003).abs() < 1e-6);
    }

    /// Mixed materials in interleaved runs (all four batched kinds, two parameter sets each, and an
    /// unbatched `Elastic`), 2D and 3D: every trial response, tangent and per-fiber stress must equal a
    /// naive fiber-by-fiber evaluation of each `Material` bit for bit, through 300 cyclic committed steps.
    #[test]
    fn grouped_sections_match_naive_fiber_loop_bit_for_bit_2d_and_3d() {
        let mats = [
            Material::concrete02(42.0, 0.0025, 30.0, 0.02, 0.1, 3.0, 1500.0),
            Material::concrete02(35.0, 0.002, 7.0, 0.006, 0.1, 3.0, 1500.0),
            Material::concrete01(42.0, 0.0025, 30.0, 0.02),
            Material::concrete01(35.0, 0.002, 7.0, 0.006),
            Material::steel02(420.0, 200000.0, 0.01, 18.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0),
            Material::steel01(420.0, 200000.0, 0.01, 0.0, 1.0, 0.0, 1.0),
            Material::steel01(420.0, 200000.0, 0.02, 0.04, 2.0, 0.04, 2.0),
            Material::Elastic { e: 30000.0 },
        ];
        // Runs of varied length (some longer than a chunk), materials revisited out of order.
        let layout = [
            (0, 21),
            (2, 3),
            (1, 2),
            (4, 3),
            (7, 2),
            (3, 17),
            (5, 4),
            (6, 1),
            (0, 5),
            (4, 9),
        ];
        let mut fibers3 = Vec::new();
        for (m, count) in layout {
            for _ in 0..count {
                let k = fibers3.len() as f64;
                let (y, z) = (((k * 0.61).sin()) * 250.0, ((k * 0.37).cos()) * 200.0);
                fibers3.push(Fiber3::new(y, z, 50.0 + k, mats[m].clone()));
            }
        }
        let fibers: Vec<Fiber> = fibers3
            .iter()
            .map(|f| Fiber::new(f.y, f.area, f.material.clone()))
            .collect();
        let (mut section, mut section3) = (
            FiberSection::new(fibers.clone()),
            FiberSection3::new(fibers3.clone()),
        );
        let (mut naive, mut naive3) = (fibers, fibers3);
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        for step in 0..300 {
            let amp = 2.0e-5 * (1.0 + step as f64 / 60.0);
            let (kz, ky) = (
                amp * (step as f64 * 0.3).sin(),
                amp * (step as f64 * 0.17).cos(),
            );
            let eps0 = -3.0e-4 + 2.0e-4 * (step as f64 * 0.11).sin();
            for scale in [0.8, 0.95, 1.0] {
                let (e, z_, y_) = (eps0, kz * scale, ky * scale);
                let (mut n, mut m, mut ea, mut eq, mut ei) = (0.0, 0.0, 0.0, 0.0, 0.0);
                for f in &naive {
                    let (stress, tangent) = f.material.trial_stress_tangent(e - f.y * z_);
                    n += stress * f.area;
                    m += -stress * f.area * f.y;
                    ea += tangent * f.area;
                    eq += tangent * f.area * f.y;
                    ei += tangent * f.area * f.y * f.y;
                }
                let (gn, gm, gk) = section.trial(e, z_);
                assert_eq!(
                    bits(&[gn, gm, gk[0][0], gk[0][1], gk[1][1]]),
                    bits(&[n, m, ea, -eq, ei]),
                    "2D step {step}"
                );

                let (mut n, mut mz, mut my) = (0.0, 0.0, 0.0);
                let mut k = [0.0; 6];
                for f in &naive3 {
                    let (stress, tangent) =
                        f.material.trial_stress_tangent(e - f.y * z_ + f.z * y_);
                    let (fs, ta) = (stress * f.area, tangent * f.area);
                    n += fs;
                    mz += -f.y * fs;
                    my += f.z * fs;
                    k[0] += ta;
                    k[1] += ta * f.y;
                    k[2] += ta * f.z;
                    k[3] += ta * f.y * f.y;
                    k[4] += ta * f.z * f.z;
                    k[5] += ta * f.y * f.z;
                }
                let (gn, gmz, gmy, g) = section3.trial(e, z_, y_);
                assert_eq!(
                    bits(&[gn, gmz, gmy, g[0][0], g[0][1], g[0][2], g[1][1], g[2][2], g[1][2]]),
                    bits(&[n, mz, my, k[0], -k[1], k[2], k[3], k[4], -k[5]]),
                    "3D step {step}"
                );
            }
            let expected: Vec<f64> = naive
                .iter()
                .map(|f| f.material.trial_stress_tangent(eps0 - f.y * kz).0)
                .collect();
            let got: Vec<f64> = section
                .fiber_responses(eps0, kz)
                .iter()
                .map(|r| r.1)
                .collect();
            assert_eq!(bits(&got), bits(&expected), "2D fiber stresses step {step}");
            section.commit(eps0, kz);
            section3.commit(eps0, kz, ky);
            for f in &mut naive {
                f.material = f.material.commit(eps0 - f.y * kz);
            }
            for f in &mut naive3 {
                f.material = f.material.commit(eps0 - f.y * kz + f.z * ky);
            }
        }
    }
}
