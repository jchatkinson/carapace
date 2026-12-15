//! Second-order analysis benchmark problems of the AISC 360-16 Commentary, Section C2 (Figures C-C2.2 and C-C2.3,
//! p. 16.1-291), on a W14x48 (major axis, `E = 29,000 ksi`, `L = 28 ft`).
//!
//! Members along x, in elements of `ElasticBeamColumn` (`PDelta` and `Corotational`) and of co-rotational
//! `DispBeamColumn` and `ForceBeamColumn` with an elastic two-fiber section:
//!
//! - Case 1: a simply supported beam-column under `0.200 kip/ft` and axial `P` (P-delta only): midspan moment and
//!   deflection.
//! - Case 2: a fixed-base cantilever under `1.0 kip` lateral at the top and axial `P` (P-Delta and P-delta): base
//!   moment and tip deflection.
//!
//! Loading is proportional, in ten Newton steps. Shear deformation is left out, so the references are the bracketed
//! values of the figures. The section properties `A = 14.1 in^2`, `I = 484 in^4` are the AISC Manual's nominal W14x48 values (not in
//! the code library); `I` is confirmed by the figures' `P = 0` results, which these elements reproduce. The
//! Commentary asks for agreement within 3% on moments and 5% on deflections.

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator, TangentStrategy,
};
use carapace_core::model::{
    BeamIntegration, DispBeamColumn, Domain, ElasticBeamColumn, Element, ElementLoad, Fiber,
    ForceBeamColumn, GeomTransf, Material, Node,
};

const E: f64 = 29_000.0;
const AREA: f64 = 14.1;
const I: f64 = 484.0;
const LENGTH: f64 = 336.0;

#[derive(Clone, Copy, Debug)]
enum Kind {
    ElasticPDelta,
    ElasticCorotational,
    DispCorotational,
    ForceCorotational,
}

const KINDS: [Kind; 4] = [
    Kind::ElasticPDelta,
    Kind::ElasticCorotational,
    Kind::DispCorotational,
    Kind::ForceCorotational,
];

fn element(
    kind: Kind,
    i: carapace_core::model::NodeId,
    j: carapace_core::model::NodeId,
) -> Element {
    let h = (I / AREA).sqrt();
    let fibers = || {
        let m = Material::Elastic { e: E };
        vec![
            Fiber::new(h, AREA / 2.0, m.clone()),
            Fiber::new(-h, AREA / 2.0, m),
        ]
    };
    let lobatto = BeamIntegration::Lobatto { points: 5 };
    match kind {
        Kind::ElasticPDelta => {
            Element::ElasticBeamColumn(ElasticBeamColumn::new(i, j, E, AREA, I, GeomTransf::PDelta))
        }
        Kind::ElasticCorotational => Element::ElasticBeamColumn(ElasticBeamColumn::new(
            i,
            j,
            E,
            AREA,
            I,
            GeomTransf::Corotational,
        )),
        Kind::DispCorotational => Element::DispBeamColumn(
            DispBeamColumn::new(i, j, fibers(), lobatto).with_corotational(),
        ),
        Kind::ForceCorotational => Element::ForceBeamColumn(
            ForceBeamColumn::new(i, j, fibers(), lobatto).with_corotational(),
        ),
    }
}

/// A member of `n` elements along +x from the origin: `fix_base` clamps the base (Case 2) or pins it with a roller at
/// the far end (Case 1); `w` is a downward uniform load, `lateral` a load at the far end; `P` compresses the member.
/// Returns `(|moment|, |deflection|)` at the midspan node (Case 1) or the base and tip (Case 2), after 10 proportional
/// Newton steps.
fn run(kind: Kind, n: usize, case_2: bool, p: f64) -> (f64, f64) {
    let mut domain = Domain::new();
    let nodes: Vec<_> = (0..=n)
        .map(|k| {
            let node = Node::new([LENGTH * k as f64 / n as f64, 0.0]);
            let node = match (case_2, k) {
                (true, 0) => node.fix(0).fix(1).fix(2),
                (false, 0) => node.fix(0).fix(1),
                (false, k) if k == n => node.fix(1),
                _ => node,
            };
            domain.add_node(node)
        })
        .collect();
    let elements: Vec<_> = nodes
        .windows(2)
        .map(|pair| domain.add_element(element(kind, pair[0], pair[1])))
        .collect();
    let pattern = domain.default_pattern();
    domain.load_node(nodes[n], 0, -p);
    if case_2 {
        domain.load_node(nodes[n], 1, 1.0);
    } else {
        for &e in &elements {
            domain.add_element_load(pattern, e, ElementLoad::uniform(0.0, -0.2 / 12.0));
        }
    }
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 0.1 })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 20,
        })
        .build(domain);
    for step in 0..10 {
        analysis
            .step()
            .unwrap_or_else(|e| panic!("{kind:?} P={p}: step {step} failed: {e:?}"));
    }
    let domain = analysis.domain();
    if case_2 {
        let base = domain.element_end_force(elements[0], 1.0)[2];
        (base.abs(), domain.node(nodes[n]).displacement[1].abs())
    } else {
        let mid = domain.element_end_force(elements[n / 2 - 1], 1.0)[5];
        (mid.abs(), domain.node(nodes[n / 2]).displacement[1].abs())
    }
}

/// Every formulation meets the Commentary's 3% (moment) and 5% (deflection) with four elements. Refined until
/// within 0.5% of the table (four elements for `PDelta`, whose consistent geometric stiffness captures the in-span
/// P-delta; sixteen for the co-rotational members, whose basic stiffness is linear), each result agrees with it to
/// three significant figures.
fn check(case_2: bool, table: [(f64, f64, f64); 4]) {
    for kind in KINDS {
        let fine = if matches!(kind, Kind::ElasticPDelta) {
            4
        } else {
            16
        };
        for (p, moment, deflection) in table {
            let (m, d) = run(kind, 4, case_2, p);
            assert!(
                (m / moment - 1.0).abs() < 0.03 && (d / deflection - 1.0).abs() < 0.05,
                "{kind:?} 4 elements, P={p}: M {m} vs {moment}, deflection {d} vs {deflection}"
            );
            let (m, d) = run(kind, fine, case_2, p);
            assert!(
                (m / moment - 1.0).abs() < 5e-3 && (d / deflection - 1.0).abs() < 5e-3,
                "{kind:?} {fine} elements, P={p}: M {m} vs {moment}, deflection {d} vs {deflection}"
            );
        }
    }
}

/// Case 1 (Figure C-C2.2, bracketed values): `P` = 0, 150, 300, 450 kips; `M_mid` (kip-in.) and `Delta_mid` (in.).
#[test]
fn aisc_case_1_simply_supported_beam_column() {
    check(
        false,
        [
            (0.0, 235.0, 0.197),
            (150.0, 269.0, 0.224),
            (300.0, 313.0, 0.261),
            (450.0, 375.0, 0.311),
        ],
    );
}

/// Case 2 (Figure C-C2.3, bracketed values): `P` = 0, 100, 150, 200 kips; `M_base` (kip-in.) and `Delta_tip` (in.).
#[test]
fn aisc_case_2_cantilever_beam_column() {
    check(
        true,
        [
            (0.0, 336.0, 0.901),
            (100.0, 469.0, 1.33),
            (150.0, 598.0, 1.75),
            (200.0, 848.0, 2.56),
        ],
    );
}
