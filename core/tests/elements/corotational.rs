//! 2D co-rotational frames at large rotation: a cantilever under a tip moment (pure-bending elastica) rolls up into a
//! circular arc, at `M = 2 pi EI / L` into a closed circle, and at `M = 4 pi EI / L` winds round it twice. Every element carries the same end moments and no
//! axial or shear force, so the discrete solution is known exactly: the nodes lie on a circle of radius
//! `R_h = L_e / (2 sin(phi/2))`, `phi = M L_e / EI`, node `k` at angle `k phi`. It is checked to 1e-9 of the length, at
//! every load step, on the elastic, displacement-based and force-based beam-columns, and it converges to the
//! continuum arc `R = EI / M` as the mesh is refined. The reference is closed form (Euler-Bernoulli bending with
//! curvature `M / EI`); no published values are used.

use std::f64::consts::PI;

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator, TangentStrategy,
};
use carapace_core::model::{
    BeamIntegration, DispBeamColumn, Domain, ElasticBeamColumn, Element, Fiber, ForceBeamColumn,
    GeomTransf, Material, Node, NodeId,
};

const E: f64 = 200_000.0;
const AREA: f64 = 1.0e4;
const I: f64 = 1.0e8;
const LENGTH: f64 = 5_000.0;

#[derive(Clone, Copy, Debug)]
enum Kind {
    Elastic,
    Disp,
    Force,
}

/// Two elastic fibers of `A/2` at `+-sqrt(I/A)`: exactly `E A` and `E I`, so the fiber elements match the elastic one.
fn fibers() -> Vec<Fiber> {
    let h = (I / AREA).sqrt();
    let material = Material::Elastic { e: E };
    vec![
        Fiber::new(h, AREA / 2.0, material.clone()),
        Fiber::new(-h, AREA / 2.0, material),
    ]
}

/// Cantilever along +x, clamped at the origin, `n` equal elements, ramped to tip moment `m_end` in `steps`
/// Newton load steps, calling `check(nodes, domain, lambda)` after each step.
fn roll_up(
    kind: Kind,
    n: usize,
    m_end: f64,
    steps: usize,
    mut check: impl FnMut(&[NodeId], &Domain, f64),
) {
    let mut domain = Domain::new();
    let nodes: Vec<NodeId> = (0..=n)
        .map(|k| {
            let node = Node::new([LENGTH * k as f64 / n as f64, 0.0]);
            domain.add_node(if k == 0 {
                node.fix(0).fix(1).fix(2)
            } else {
                node
            })
        })
        .collect();
    for pair in nodes.windows(2) {
        let (i, j) = (pair[0], pair[1]);
        let element = match kind {
            Kind::Elastic => Element::ElasticBeamColumn(ElasticBeamColumn::new(
                i,
                j,
                E,
                AREA,
                I,
                GeomTransf::Corotational,
            )),
            Kind::Disp => Element::DispBeamColumn(
                DispBeamColumn::new(i, j, fibers(), BeamIntegration::Lobatto { points: 3 })
                    .with_corotational(),
            ),
            Kind::Force => Element::ForceBeamColumn(
                ForceBeamColumn::new(i, j, fibers(), BeamIntegration::Lobatto { points: 3 })
                    .with_corotational(),
            ),
        };
        domain.add_element(element);
    }
    domain.load_node(nodes[n], 2, m_end);

    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl {
            increment: 1.0 / steps as f64,
        })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-6 * m_end / LENGTH,
            max_iter: 30,
        })
        .build(domain);
    for step in 1..=steps {
        analysis
            .step()
            .unwrap_or_else(|e| panic!("{kind:?}, n={n}: step {step}/{steps} failed: {e:?}"));
        check(&nodes, analysis.domain(), step as f64 / steps as f64);
    }
}

/// Every node of the rolled-up cantilever sits exactly where the chord-polygon solution puts it, at every step up
/// to two full turns (tip rotation 4 pi; the tip is back at the clamp after each turn), for each co-rotational
/// beam-column. Chords turn past pi early in the first turn, which OpenSees' `CorotCrdTransf2d` cannot follow.
/// Tolerance 1e-9 of the length for positions and 1e-9 rad for rotations; the Newton tolerance is far tighter.
#[test]
fn tip_moment_rolls_the_cantilever_onto_the_exact_chord_polygon() {
    let n = 8;
    let m_full = 4.0 * PI * E * I / LENGTH;
    for kind in [Kind::Elastic, Kind::Disp, Kind::Force] {
        roll_up(kind, n, m_full, 32, |nodes, domain, lambda| {
            let phi = lambda * m_full * (LENGTH / n as f64) / (E * I);
            let radius = (LENGTH / n as f64) / (2.0 * (phi / 2.0).sin());
            for (k, &id) in nodes.iter().enumerate() {
                let node = domain.node(id);
                let angle = k as f64 * phi;
                let x = node.coords[0] + node.displacement[0];
                let y = node.coords[1] + node.displacement[1];
                let (xe, ye) = (radius * angle.sin(), radius * (1.0 - angle.cos()));
                assert!(
                    (x - xe).abs() < 1e-9 * LENGTH && (y - ye).abs() < 1e-9 * LENGTH,
                    "{kind:?} lambda={lambda} node {k}: ({x}, {y}) vs exact ({xe}, {ye})"
                );
                assert!(
                    (node.displacement[2] - angle).abs() < 1e-9,
                    "{kind:?} lambda={lambda} node {k}: rotation {} vs exact {angle}",
                    node.displacement[2]
                );
            }
        });
    }
}

/// At a half circle (`M = pi EI / L`) the tip
/// position converges to the continuum elastica `x = 0`, `y = 2 EI / M = 2 L / pi` at second order: the chord
/// polygon's radius is `R (phi/2) / sin(phi/2) = R (1 + phi^2/24 + ...)`, so doubling the mesh cuts the error
/// fourfold (checked to within 3%).
#[test]
fn half_circle_tip_converges_to_the_continuum_elastica() {
    let m_half = PI * E * I / LENGTH;
    let continuum_y = 2.0 * LENGTH / PI;
    let tip_y = |n: usize| {
        let mut tip = [0.0; 2];
        roll_up(Kind::Elastic, n, m_half, 8, |nodes, domain, _| {
            let node = domain.node(*nodes.last().unwrap());
            tip = [0, 1].map(|d| node.coords[d] + node.displacement[d]);
        });
        assert!(
            tip[0].abs() < 1e-9 * LENGTH,
            "n={n}: tip x {} must vanish",
            tip[0]
        );
        tip[1]
    };
    let errors: Vec<f64> = [4, 8, 16].iter().map(|&n| tip_y(n) - continuum_y).collect();
    for pair in errors.windows(2) {
        let ratio = pair[0] / pair[1];
        assert!(
            pair[1] > 0.0 && (ratio - 4.0).abs() < 0.12,
            "errors {errors:?}: ratio {ratio} not 4"
        );
    }
    assert!(errors[2] / continuum_y < 2e-3, "n=16 error {errors:?}");
}
