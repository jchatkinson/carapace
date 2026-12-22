//! The sparse direct solver at system scale: a closed-form check of a long element chain, and the numeric
//! factorization cache (`SparseSolver::factor` reusing the factors of a bit-identical matrix). The cache
//! tests run each analysis twice, with reuse on and off, and require bit-identical results; references
//! are those reuse-off runs, tolerance zero.

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, GroundMotion, Integrator,
    RayleighDamping, TangentStrategy, TransientAnalysis3,
};
use carapace_core::model::{
    Domain, Domain3, ElasticBeamColumn, ElasticBeamColumn3, Element, Element3, GeomTransf,
    GeomTransf3, LoadSeries, Node, Node3,
};

/// A correctness + scale check for the
/// `SparseSolver` swap to `faer` .
/// A single 2-node `ElasticBeamColumn` is exact for a simply-supported UDL case; this does the equivalent check for a *chain* of many
/// elements, which exercises the sparse assembly/solve path at a
/// non-trivial system size (150 free DOFs) with a real banded/sparse
/// pattern, rather than the single- or few-element systems every other
/// test uses. Chaining `n` identical prismatic Euler-Bernoulli elements
/// under only a tip point load (no interior element loads) is exact
/// against the classical cantilever closed form `delta = P*L^3/(3*E*I)`
/// regardless of `n` — cubic Hermite elements reproduce a cubic
/// deflection field exactly, so subdividing adds no discretization error.
#[test]
fn long_cantilever_chain_matches_closed_form_under_sparse_solve() {
    let (e, iz, area) = (30000.0, 1000.0, 100.0);
    let total_length = 1000.0;
    let n = 50;
    let element_length = total_length / n as f64;
    let tip_load = -10.0;

    let mut domain = Domain::new();
    let mut nodes = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let x = element_length * i as f64;
        let mut node = Node::new([x, 0.0]);
        if i == 0 {
            node = node.fix(0).fix(1).fix(2); // fixed support
        }
        let is_tip = i == n;
        let node_id = domain.add_node(node);
        if is_tip {
            domain.load_node(node_id, 1, tip_load);
        }
        nodes.push(node_id);
    }
    for i in 0..n {
        domain.add_element(Element::ElasticBeamColumn(ElasticBeamColumn::new(
            nodes[i],
            nodes[i + 1],
            e,
            area,
            iz,
            GeomTransf::Linear,
        )));
    }

    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain);

    analysis.step().expect("long cantilever chain should solve");

    let v_tip = analysis.domain().node(*nodes.last().unwrap()).displacement[1];
    let expected = tip_load * total_length.powi(3) / (3.0 * e * iz);
    assert!(
        (v_tip - expected).abs() < 1e-6,
        "expected tip deflection={expected}, got {v_tip}"
    );
}

/// A 3-story, 2 x 2-bay 3D elastic frame with 10 t at every floor node and a fixed base; returns the
/// domain and its nodes.
fn elastic_frame_3d() -> (Domain3, Vec<carapace_core::model::Node3Id>) {
    let (stories, bays, h, l) = (3, 2, 3500.0, 6000.0);
    let mut domain = Domain3::new();
    let mut nodes = std::collections::BTreeMap::new();
    for s in 0..=stories {
        for a in 0..=bays {
            for b in 0..=bays {
                let node = Node3::new([a as f64 * l, b as f64 * l, s as f64 * h]);
                let node = if s == 0 {
                    (0..6).fold(node, |n, d| n.fix(d))
                } else {
                    (0..3).fold(node, |n, d| n.with_mass(d, 10.0))
                };
                nodes.insert((s, a, b), domain.add_node(node));
            }
        }
    }
    let mut add = |i, k, vec_xz, (area, iz): (f64, f64)| {
        domain.add_element(Element3::ElasticBeamColumn3(ElasticBeamColumn3::new(
            nodes[&i],
            nodes[&k],
            200_000.0,
            77_000.0,
            area,
            1.0e7,
            5.0e7,
            iz,
            GeomTransf3::Linear3 { vec_xz },
        )));
    };
    for s in 0..stories {
        for a in 0..=bays {
            for b in 0..=bays {
                add((s, a, b), (s + 1, a, b), [1.0, 0.0, 0.0], (12_000.0, 2.0e8));
            }
        }
    }
    for s in 1..=stories {
        for a in 0..=bays {
            for b in 0..=bays {
                if a < bays {
                    add((s, a, b), (s, a + 1, b), [0.0, 0.0, 1.0], (8_000.0, 3.0e8));
                }
                if b < bays {
                    add((s, a, b), (s, a, b + 1), [0.0, 0.0, 1.0], (8_000.0, 3.0e8));
                }
            }
        }
    }
    let ids = nodes.into_values().collect();
    (domain, ids)
}

/// Linear Newmark on a 3D elastic frame: 20 steps, every one a factor request for the same `K_eff`, take
/// exactly one numeric factorization, and every displacement, velocity and acceleration is bit-identical
/// to the same run with reuse turned off.
#[test]
fn linear_transient_factors_its_constant_effective_stiffness_once() {
    let run = |reuse: bool| {
        let (domain, nodes) = elastic_frame_3d();
        let times: Vec<f64> = (0..=20).map(|k| k as f64 * 0.01).collect();
        let factors = times.iter().map(|t| 2000.0 * (7.0 * t).sin()).collect();
        let mut analysis = TransientAnalysis3::new(domain, RayleighDamping::new(0.3, 0.0), 0.01)
            .unwrap()
            .with_ground_motion(GroundMotion::new(0, LoadSeries::Path { times, factors }))
            .unwrap();
        analysis.solver().set_numeric_reuse(reuse);
        let (mut state, mut requests) = (Vec::new(), 0);
        for _ in 0..20 {
            requests += analysis.step().unwrap().factorizations;
            for &id in &nodes {
                let node = analysis.domain().node(id);
                let values = [&node.displacement, &node.velocity, &node.acceleration];
                state.extend(values.iter().flat_map(|v| v.iter().map(|x| x.to_bits())));
            }
        }
        let solver = analysis.solver();
        (
            state,
            requests,
            solver.numeric_factorizations(),
            solver.reused_factorizations(),
        )
    };
    let (cached, requests, numeric, reused) = run(true);
    assert_eq!((requests, numeric, reused), (20, 1, 19));
    let (fresh, _, numeric, reused) = run(false);
    assert_eq!((numeric, reused), (20, 0));
    assert_eq!(cached, fresh);
}

/// A 2D portal frame under a lateral load in 10 load-control steps with `Newton` and
/// `TangentStrategy::Current`; returns the load factor and roof sway after each step, as bits, and the
/// solver's numeric factorizations and reuses.
fn newton_portal(transform: GeomTransf, reuse: bool) -> (Vec<u64>, usize, usize) {
    let mut domain = Domain::new();
    let base = [0.0, 6000.0].map(|x| domain.add_node(Node::new([x, 0.0]).fix(0).fix(1).fix(2)));
    let top = [0.0, 6000.0].map(|x| domain.add_node(Node::new([x, 4000.0])));
    let beam = |i, j, a, iz, t| {
        Element::ElasticBeamColumn(ElasticBeamColumn::new(i, j, 200_000.0, a, iz, t))
    };
    for k in 0..2 {
        domain.add_element(beam(base[k], top[k], 8000.0, 2.0e8, transform));
    }
    domain.add_element(beam(top[0], top[1], 6000.0, 3.0e8, GeomTransf::Linear));
    domain.load_node(top[0], 0, 50_000.0);
    for &t in &top {
        domain.load_node(t, 1, -1.5e6);
    }
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 0.1 })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormDispIncr {
            tol: 1e-10,
            max_iter: 20,
        })
        .build(domain);
    analysis.solver().set_numeric_reuse(reuse);
    let mut history = Vec::new();
    for _ in 0..10 {
        let r = analysis.step().unwrap();
        history.extend([
            r.load_factor.to_bits(),
            analysis.domain().node(top[0]).displacement[0].to_bits(),
            r.iterations as u64,
            r.factorizations as u64,
        ]);
    }
    let solver = analysis.solver();
    (
        history,
        solver.numeric_factorizations(),
        solver.reused_factorizations(),
    )
}

/// An elastic model under `Newton` with `TangentStrategy::Current` asks for a factorization every
/// iteration of an unchanging tangent: only the first is computed, and the results (load factors,
/// sway, iteration and factor-request counts) are bit-identical to factoring every time.
#[test]
fn newton_on_an_elastic_model_reuses_the_factorization_after_the_first() {
    let (cached, numeric, reused) = newton_portal(GeomTransf::Linear, true);
    assert_eq!(numeric, 1);
    assert!(reused >= 10, "{reused} reuses");
    let (fresh, _, reused) = newton_portal(GeomTransf::Linear, false);
    assert_eq!(reused, 0);
    assert_eq!(cached, fresh);
}

/// With `PDelta` and `Corotational` columns the tangent changes with the displacements, so the cache
/// must not hit, and the results are bit-identical to factoring every time.
#[test]
fn geometric_nonlinearity_gets_no_false_hits() {
    for transform in [GeomTransf::PDelta, GeomTransf::Corotational] {
        let (cached, numeric, reused) = newton_portal(transform, true);
        assert_eq!(reused, 0, "{transform:?}");
        assert!(numeric > 10, "{transform:?}: {numeric} factorizations");
        let (fresh, _, _) = newton_portal(transform, false);
        assert_eq!(cached, fresh, "{transform:?}");
    }
}
