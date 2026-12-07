//! Load patterns: frozen patterns across phases and `Path` series walked by `LoadControl`.

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator, TangentStrategy,
};
use carapace_core::model::{
    Domain, ElasticBeamColumn, Element, GeomTransf, LoadSeries, Material, Node, NodeId, Truss,
};

/// Cantilever properties used by `build` (and by the closed forms below).
const E: f64 = 30000.0;
const IZ: f64 = 1000.0;
const AREA: f64 = 100.0;
const LENGTH: f64 = 100.0;

/// Pseudo-time the lateral phase stops at. It must differ from the gravity
/// phase's final pseudo-time (1.0): phase 2 restarts pseudo-time at 0, and
/// gravity's `Linear` series would give the same load at t = 1 whether or not
/// it was frozen. At t = 2 an *unfrozen* gravity would have doubled, so the
/// freeze is observable.
const LATERAL_PHASE_END: f64 = 2.0;

/// A cantilever `ElasticBeamColumn` with two independent `LoadPattern`s: a
/// compressive axial ("gravity") load on `default_pattern()`, and a
/// separate transverse ("lateral") load on its own pattern. Axial and
/// bending DOFs are fully decoupled for a straight, axis-aligned prismatic
/// beam (`ElasticBeamColumn::geometric_stiffness` only ever populates the
/// bending rows/columns, and the local-to-global transform here is the
/// identity, since the beam runs along +x) — so the axial DOF's
/// displacement is a clean probe for whether the gravity pattern's
/// contribution actually stayed fixed through a second phase that never
/// touches it directly.
fn build(
    transform: GeomTransf,
    gravity_axial: f64,
    node_j: &mut Option<NodeId>,
) -> (Domain, carapace_core::model::LoadPatternId) {
    let (e, iz, area, length) = (E, IZ, AREA, LENGTH);

    let mut domain = Domain::new();
    let node_i = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let j = domain.add_node(Node::new([length, 0.0]));
    *node_j = Some(j);

    domain.add_element(Element::ElasticBeamColumn(ElasticBeamColumn::new(
        node_i, j, e, area, iz, transform,
    )));

    let gravity = domain.default_pattern();
    domain.add_nodal_load(gravity, j, 0, gravity_axial);

    // The lateral pattern is created now but deliberately left with no
    // nodal load until phase 2 (see `run_two_phase`) — adding the load
    // itself only after gravity's phase has already converged is what
    // keeps phase 1 genuinely gravity-only, since an *unfrozen* pattern
    // with no reference load contributes exactly zero regardless of how
    // far its series has ramped.
    let lateral_pattern = domain.add_load_pattern(LoadSeries::Linear { slope: 1.0 });

    (domain, lateral_pattern)
}

/// Runs gravity to full scale (two `LoadControl` increments — `PDelta`'s
/// geometric-stiffness correction is read from the *pre-step* axial force,
/// so it needs a first step to establish a nonzero force before a second
/// step's tangent can react to it, same subtlety `elements/elastic_beam.rs` documents),
/// freezes gravity's pattern, then runs a second phase (a fresh `Analysis`
/// built from the same `Domain`, pseudo-time restarting at 0) that ramps
/// only the lateral pattern, in two unit increments to pseudo-time
/// `LATERAL_PHASE_END` = 2 (so the lateral load ends at `2 * lateral`, and an
/// unfrozen gravity would end at twice its phase-1 value). Returns `(axial_after_gravity,
/// axial_after_lateral, transverse_after_lateral)`.
fn run_two_phase(
    domain: Domain,
    gravity: carapace_core::model::LoadPatternId,
    lateral_pattern: carapace_core::model::LoadPatternId,
    lateral: f64,
    node_j: NodeId,
) -> (f64, f64, f64) {
    let mut gravity_phase = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 0.5 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain);
    gravity_phase
        .step()
        .expect("gravity increment 1/2 should solve");
    let gravity_time = gravity_phase
        .step()
        .expect("gravity increment 2/2 should solve")
        .load_factor;
    let axial_after_gravity = gravity_phase.domain().node(node_j).displacement[0];

    let mut domain = gravity_phase.into_domain();
    domain.hold_pattern_constant(gravity, gravity_time);
    domain.add_nodal_load(lateral_pattern, node_j, 1, lateral);

    let mut lateral_phase = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        // Newton (not `Linear`) so each lateral step is re-equilibrated with the
        // `PDelta` geometric stiffness at the step's *own* axial force: a
        // one-solve step would keep using the pre-step axial force and hide
        // whether gravity actually stayed frozen.
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 20,
        })
        .build(domain);
    lateral_phase
        .step()
        .expect("lateral increment 1/2 should solve");
    let lateral_time = lateral_phase
        .step()
        .expect("lateral increment 2/2 should solve")
        .load_factor;
    assert_eq!(lateral_time, LATERAL_PHASE_END);

    let axial_after_lateral = lateral_phase.domain().node(node_j).displacement[0];
    let transverse_after_lateral = lateral_phase.domain().node(node_j).displacement[1];
    (
        axial_after_gravity,
        axial_after_lateral,
        transverse_after_lateral,
    )
}

/// A cantilever beam is loaded axially by a gravity pattern, which is then frozen, and a separate
/// lateral pattern is applied in a second phase that runs to pseudo-time 2. The axial
/// displacement from gravity must be nonzero after phase one and unchanged by the lateral phase,
/// since the frozen pattern no longer ramps (unfrozen, its `Linear` series would double it).
#[test]
fn frozen_gravity_pattern_survives_a_second_phase_untouched() {
    let mut node_j = None;
    let (domain, lateral_pattern) = build(GeomTransf::Linear, -1000.0, &mut node_j);
    let gravity = domain.default_pattern();
    let (axial_after_gravity, axial_after_lateral, _) =
        run_two_phase(domain, gravity, lateral_pattern, -1.0, node_j.unwrap());

    // Closed form for phase one: u = P*L/(E*A).
    let expected_axial = -1000.0 * LENGTH / (E * AREA);
    assert!(
        (axial_after_gravity - expected_axial).abs() < 1e-12,
        "gravity phase should give u = P*L/(E*A) = {expected_axial}, got {axial_after_gravity}"
    );
    assert!(
        (axial_after_gravity - axial_after_lateral).abs() < 1e-9,
        "frozen gravity pattern's axial contribution must be unchanged by the lateral phase: {axial_after_gravity} vs {axial_after_lateral}"
    );
}

/// Same two-phase (frozen gravity → lateral) protocol, run once with
/// `GeomTransf::Linear` and once with `PDelta`: with zero gravity the two
/// must match exactly (no axial force means `PDelta`'s geometric-stiffness
/// correction vanishes), and with compressive gravity `PDelta` must soften
/// the beam relative to `Linear` — the same physical checks `elements/elastic_beam.rs`
/// makes within a single `Analysis`, but here driven by two genuinely
/// separate analysis phases sharing one evolving `Domain`. With compression,
/// both lateral responses must also match their closed forms at the *frozen*
/// axial force N = -1000 and the final lateral load F = 2 * (-1): `Linear`
/// gives `F L^3 / (3 E I)`, and `PDelta` solves the free end's 2x2 system
/// `(K + Kg(N)) [v, theta] = [F, 0]`. An unfrozen gravity would have reached
/// N = -2000 by pseudo-time 2 and changed the `PDelta` response.
#[test]
fn pdelta_softening_holds_across_a_frozen_gravity_phase_boundary() {
    let mut nj = None;
    let (d, lp) = build(GeomTransf::Linear, 0.0, &mut nj);
    let g = d.default_pattern();
    let (_, _, v_linear_no_axial) = run_two_phase(d, g, lp, -1.0, nj.unwrap());

    let mut nj = None;
    let (d, lp) = build(GeomTransf::PDelta, 0.0, &mut nj);
    let g = d.default_pattern();
    let (_, _, v_pdelta_no_axial) = run_two_phase(d, g, lp, -1.0, nj.unwrap());

    assert!(
        (v_linear_no_axial - v_pdelta_no_axial).abs() < 1e-9,
        "PDelta with zero gravity axial force should match Linear exactly"
    );

    let mut nj = None;
    let (d, lp) = build(GeomTransf::Linear, -1000.0, &mut nj);
    let g = d.default_pattern();
    let (_, _, v_linear_compression) = run_two_phase(d, g, lp, -1.0, nj.unwrap());

    let mut nj = None;
    let (d, lp) = build(GeomTransf::PDelta, -1000.0, &mut nj);
    let g = d.default_pattern();
    let (_, _, v_pdelta_compression) = run_two_phase(d, g, lp, -1.0, nj.unwrap());

    assert!(
        v_pdelta_compression.abs() > v_linear_compression.abs(),
        "compressive frozen gravity should still soften the PDelta lateral response relative to Linear: got {v_pdelta_compression} vs {v_linear_compression}"
    );

    let (l, ei, f, n) = (LENGTH, E * IZ, -LATERAL_PHASE_END, -1000.0);
    let v_linear_expected = f * l.powi(3) / (3.0 * ei);
    assert!(
        (v_linear_compression - v_linear_expected).abs() < 1e-9 * v_linear_expected.abs(),
        "Linear lateral response should be F L^3/(3EI) = {v_linear_expected}, got {v_linear_compression}"
    );
    // Free-end (v, theta) block of the elastic stiffness plus the consistent
    // geometric stiffness at axial force N (tension positive).
    let k11 = 12.0 * ei / l.powi(3) + n / l * 6.0 / 5.0;
    let k12 = -6.0 * ei / l.powi(2) - n / l * l / 10.0;
    let k22 = 4.0 * ei / l + n / l * 2.0 * l * l / 15.0;
    let v_pdelta_expected = f * k22 / (k11 * k22 - k12 * k12);
    assert!(
        (v_pdelta_compression - v_pdelta_expected).abs() < 1e-9 * v_pdelta_expected.abs(),
        "PDelta lateral response at the frozen N = {n} should be {v_pdelta_expected}, got {v_pdelta_compression}"
    );
}

/// A `LoadSeries::Path` pattern driven by `Integrator::LoadControl` walking
/// pseudo-time along the path's own control points — the load-controlled
/// equivalent of Xara's dedicated `Integrator::LoadPath` (a `StaticIntegrator`
/// that walks a prescribed load-factor vector one entry per step, see
/// `SRC/analysis/integrator/Static/LoadPath.h`): no separate `Integrator`
/// variant needed here, since a `Path` series already *is* a prescribed
/// load-factor-vs-pseudo-time path, and `LoadControl` already knows how to
/// step pseudo-time forward by a fixed amount each step.
///
/// A single elastic `Truss` makes this an exact, closed-form check at every
/// step (`u = F/k`, `k = E*A/L`), not just a "did it run" smoke test — the
/// load factor at pseudo-time `t` is exactly `path.factor(t)` (piecewise-
/// linear interpolation over the control points), so the expected
/// displacement at each step is computable directly from the same control
/// points the test hands to the pattern.
#[test]
fn load_control_walks_a_path_series_pattern_through_its_prescribed_load_factors() {
    let (e, area, length) = (30000.0, 2.0, 100.0);
    let k = e * area / length;

    let times = vec![0.0, 1.0, 2.0, 3.0, 4.0];
    let factors = vec![0.0, 50.0, -20.0, -20.0, 30.0];

    let mut domain = Domain::new();
    let node_i = domain.add_node(Node::new([0.0, 0.0]).fix(0).fix(1).fix(2));
    let node_j = domain.add_node(Node::new([length, 0.0]).fix(1).fix(2));
    domain.add_element(Element::Truss(Truss::new(
        node_i,
        node_j,
        area,
        Material::Elastic { e },
    )));

    let pattern = domain.add_load_pattern(LoadSeries::Path {
        times: times.clone(),
        factors: factors.clone(),
    });
    domain.add_nodal_load(pattern, node_j, 0, 1.0);

    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain);

    // Step through every control point exactly (pseudo-time advances by
    // 1.0 each step, matching `times`' spacing) and check the closed form
    // at each one — including the flat segment (2.0 -> 3.0, factor held at
    // -20.0) and the final reversal back up to 30.0.
    for (i, &expected_factor) in factors.iter().enumerate().skip(1) {
        let result = analysis
            .step()
            .expect("path-controlled truss should solve every step");
        assert_eq!(result.load_factor, times[i]);

        let expected_u = expected_factor / k;
        let u = analysis.domain().node(node_j).displacement[0];
        assert!(
            (u - expected_u).abs() < 1e-9,
            "step {i} (t={}): expected u={expected_u} (F={expected_factor}), got u={u}",
            times[i]
        );
    }
}
