//! The solver thread count (`set_parallelism`, `parallel` feature) must not change results: a frame large
//! enough to take the supernodal factorization path is solved serially and on 4 threads, and every nodal
//! displacement must be bit-identical. An element failure in the threaded assembly must report the same
//! element as the serial loop.

use carapace_core::analysis::{
    parallelism, set_parallelism, Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest,
    Integrator, Parallelism,
};
use carapace_core::model::{Domain, ElasticBeamColumn, Element, GeomTransf, Node};
use std::sync::Mutex;

/// `set_parallelism` is process-wide; tests that switch it take this lock.
static PARALLELISM: Mutex<()> = Mutex::new(());

/// Displacements of a `bays x stories` rectangular frame under a lateral roof-line load.
fn solve_frame(bays: usize, stories: usize) -> Vec<f64> {
    let mut domain = Domain::new();
    let mut ids = Vec::new();
    for s in 0..=stories {
        for b in 0..=bays {
            let mut node = Node::new([b as f64 * 6000.0, s as f64 * 3000.0]);
            if s == 0 {
                node = node.fix(0).fix(1).fix(2);
            }
            ids.push(domain.add_node(node));
        }
    }
    let at = |s: usize, b: usize| ids[s * (bays + 1) + b];
    let beam = |i, j| {
        Element::ElasticBeamColumn(ElasticBeamColumn::new(
            i,
            j,
            200000.0,
            8000.0,
            2.0e8,
            GeomTransf::Linear,
        ))
    };
    for s in 0..=stories {
        for b in 0..=bays {
            if s < stories {
                domain.add_element(beam(at(s, b), at(s + 1, b)));
            }
            if s > 0 && b < bays {
                domain.add_element(beam(at(s, b), at(s, b + 1)));
            }
        }
    }
    for s in 1..=stories {
        domain.load_node(at(s, 0), 0, 10.0 * s as f64);
    }
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-6,
            max_iter: 10,
        })
        .build(domain);
    analysis.step().expect("frame should solve");
    ids.iter()
        .flat_map(|&id| analysis.domain().node(id).displacement)
        .collect()
}

#[test]
fn thread_count_does_not_change_the_solution() {
    let _guard = PARALLELISM.lock().unwrap_or_else(|e| e.into_inner());
    assert!(set_parallelism(Parallelism::Serial));
    let serial = solve_frame(20, 40);
    assert!(set_parallelism(Parallelism::Threads(4)));
    assert_eq!(parallelism(), Parallelism::Threads(4));
    let threaded = solve_frame(20, 40);
    set_parallelism(Parallelism::Serial);
    assert!(serial.iter().any(|&v| v != 0.0));
    assert_eq!(serial, threaded);
}

/// 300 cantilever force beams (past the threaded loop's 256-element threshold, three 128-element
/// chunks) of which elements 150 and 290, in different chunks, fail their state determination
/// (fixture in `element_failure.rs`). Serial and 4-thread assembly must both report element 150, the
/// first failure in element order, and leave the tips exactly at zero: both when the iteration assembles the
/// failing state and with `Algorithm::Linear`, which first meets it in the (also threaded) commit.
#[test]
fn threaded_assembly_reports_the_same_element_failure_as_serial() {
    let _guard = PARALLELISM.lock().unwrap_or_else(|e| e.into_inner());
    let run = |linear: bool| {
        let (domain, tips, elements) = crate::element_failure::cantilevers(300, &[150, 290]);
        let integrator = Integrator::LoadControl { increment: 1.0 };
        let mut analysis = if linear {
            AnalysisBuilder::new()
                .constraint_handler(ConstraintHandler::Plain)
                .integrator(integrator)
                .algorithm(Algorithm::Linear)
                .test(ConvergenceTest::NormUnbalance {
                    tol: 1e-9,
                    max_iter: 1,
                })
                .build(domain)
        } else {
            crate::element_failure::newton_analysis(domain, integrator)
        };
        let error = analysis.step().unwrap_err();
        assert!(tips
            .iter()
            .all(|&tip| analysis.domain().node(tip).displacement == [0.0; 3]));
        for &element in &elements {
            let force = analysis.domain().element_local_force(element);
            assert!(force.iter().all(|&f| f == 0.0), "nothing is committed");
        }
        error
    };
    for linear in [false, true] {
        assert!(set_parallelism(Parallelism::Serial));
        let serial = run(linear);
        assert!(set_parallelism(Parallelism::Threads(4)));
        let threaded = run(linear);
        set_parallelism(Parallelism::Serial);
        assert_eq!(
            serial,
            carapace_core::analysis::AnalysisError::ElementFailed {
                element: 150,
                failure: carapace_core::model::ElementFailure::StateDetermination {
                    subdivisions: 256
                },
            }
        );
        assert_eq!(serial, threaded);
    }
}

#[allow(dead_code)]
fn element_and_domain_are_thread_safe() {
    fn send_sync<T: Send + Sync>() {}
    send_sync::<Domain>();
    send_sync::<carapace_core::model::Domain3>();
}
