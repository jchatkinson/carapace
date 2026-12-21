//! Plan `docs/csfm-plan.md` §4 I, "Native vs wire": the CSFM span-beam golden model (15 x 7 Q4
//! mesh, two embedded `CsfmRebar` paths, 20 load-control increments) converted to a
//! `CarapaceInputV1` and run through a `Session` must equal the same model built and stepped
//! natively with `carapace-core`, bit for bit, at every increment: node displacements, the bulk
//! Gauss strain/stress/`kc2` of the concrete, the bulk bar force/strain/stress/rupture, and the
//! controlling material-limit utilization with its location.
//!
//! The native model adds elements in the order the decoder does (triangles, quads, bars), so the
//! assembly sums in the same order and identical results are expected, not just close ones.

mod model;

use carapace_input::input_v1::decode;
use serde_json::Value;

use model::{fixture, run_native, wire_input, Frame};

/// One `advance` budget of the whole run, and 3-step budgets: the result must not depend on how
/// the host slices the run.
fn run_wire(fx: &Value, budget: u32) -> (Vec<Frame>, f64) {
    let mut session = decode(wire_input(fx)).expect("span beam decodes");
    let mut bulk: Vec<Vec<Vec<f64>>> = vec![Vec::new(); 7]; // recorder -> frames
    let mut displacements: Vec<Vec<f64>> = Vec::new();
    let mut limits = Vec::new();
    let mut disp_samples: Vec<Vec<f64>> = vec![Vec::new(); 256];
    let load_factor;
    loop {
        let outcome = session.advance(budget);
        assert!(outcome.error.is_none(), "{:?}", outcome.error);
        for batch in &outcome.bulk_batches {
            let width = (batch.elements * batch.points * batch.components) as usize;
            for frame in batch.values.chunks(width) {
                bulk[batch.recorder_index].push(frame.to_vec());
            }
        }
        for batch in &outcome.recorder_samples.batches() {
            disp_samples[batch.recorder_index - 7]
                .extend(batch.samples.iter().map(|&(_, value)| value));
        }
        limits.extend(outcome.limit_history.clone());
        if outcome.done {
            load_factor = outcome.load_factor;
            break;
        }
    }
    let steps = bulk[0].len();
    for k in 0..steps {
        displacements.push(disp_samples.iter().map(|series| series[k]).collect());
    }
    let frames = (0..steps)
        .map(|k| Frame {
            displacements: displacements[k].clone(),
            strain: bulk[0][k].clone(),
            stress: bulk[1][k].clone(),
            kc2: bulk[2][k].clone(),
            bar_force: bulk[3][k].clone(),
            bar_strain: bulk[4][k].clone(),
            bar_stress: bulk[5][k].clone(),
            bar_ruptured: bulk[6][k].clone(),
            limit: limits
                .get(k)
                .map(|s| (s.utilization, s.kind, s.element_kind, s.element_index)),
        })
        .collect();
    (frames, load_factor)
}

fn assert_identical(native: &[Frame], wire: &[Frame]) {
    assert_eq!(native.len(), wire.len(), "increment count");
    for (i, (n, w)) in native.iter().zip(wire).enumerate() {
        let fields = [
            ("displacements", &n.displacements, &w.displacements),
            ("strain", &n.strain, &w.strain),
            ("stress", &n.stress, &w.stress),
            ("kc2", &n.kc2, &w.kc2),
            ("bar force", &n.bar_force, &w.bar_force),
            ("bar strain", &n.bar_strain, &w.bar_strain),
            ("bar stress", &n.bar_stress, &w.bar_stress),
            ("bar ruptured", &n.bar_ruptured, &w.bar_ruptured),
        ];
        for (name, a, b) in fields {
            assert_eq!(a.len(), b.len(), "increment {i}: {name} length");
            for (k, (x, y)) in a.iter().zip(b).enumerate() {
                assert!(
                    x == y,
                    "increment {i}: {name}[{k}]: native {x:e} vs wire {y:e}"
                );
            }
        }
        assert_eq!(n.limit, w.limit, "increment {i}: controlling limit");
    }
}

/// The three runs (native, wire in one budget, wire in 3-step budgets) are independent and run on
/// separate threads.
#[test]
#[ignore = "slow CSFM span beam (~9 s debug): skipped by plain `cargo test`; CI runs it via --include-ignored"]
fn span_beam_through_the_wire_equals_the_native_run_including_recorders() {
    let fx = fixture();
    let (native, (wire, load_factor), (sliced, _)) = std::thread::scope(|scope| {
        let wire = scope.spawn(|| run_wire(&fx, 1000));
        let sliced = scope.spawn(|| run_wire(&fx, 3));
        let native = run_native(&fx);
        (native, wire.join().unwrap(), sliced.join().unwrap())
    });
    assert_eq!(native.len(), 20);
    // The model really is nonlinear and loaded: the bars carry force and the concrete cracks.
    let last = native.last().unwrap();
    assert!(last.bar_force.iter().any(|&force| force > 1e3));
    assert!(last
        .limit
        .is_some_and(|(utilization, ..)| utilization > 0.0));

    assert!((load_factor - 1.0).abs() < 1e-12);
    assert_identical(&native, &wire);

    // Slicing the run into small `advance` budgets changes nothing.
    assert_identical(&native, &sliced);
}
