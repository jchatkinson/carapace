//! Convergence diagnostics through the wire format and the results store: attempts, the step under way, `high`'s hot
//! DOFs, blamed elements, events and nonlinearity channel, the store's step bits and logs, the progress record, and
//! the pre-flight warnings.

use crate::recovery::{coarse_step_response, halving};
use carapace_input::input_v1::diagnostics::DiagnosticsSpec;
use carapace_input::input_v1::materials::MaterialSpec;
use carapace_input::input_v1::sequence::{
    BulkQuantity, BulkTable, ConvergenceSpec, RecorderSpec, StageSpec,
};
use carapace_input::input_v1::tables::*;
use carapace_input::input_v1::{decode, CarapaceInputV1, StepOutcome};
use carapace_input::store::{
    self, unpack_recovery_detail, MemorySink, ProgressTracker, StoreOptions, StoreReader,
    StoreWriter,
};

/// The coarse SDOF with a yielding spring (elastic-perfectly-plastic, yield at 0.15 under a step load of 10 that would overshoot to 0.2): its steps need recovery and its
/// spring leaves the elastic range.
fn yielding(level: Option<DiagnosticsSpec>) -> CarapaceInputV1 {
    let mut input = coarse_step_response(Some(halving(4)));
    input.header.diagnostics = level;
    input.materials = vec![MaterialSpec::ElasticPp {
        e: 100.0,
        eyp: 0.15,
    }];
    input.sequence.recorders.push(RecorderSpec::Bulk {
        table: BulkTable::ZeroLengths,
        quantity: BulkQuantity::Nonlinearity,
        element_kind: None,
        rows: None,
    });
    input
}

fn run(input: CarapaceInputV1) -> Vec<StepOutcome> {
    let mut session = decode(input).unwrap();
    session.set_diagnostics_clock(|| 0.0);
    let mut outcomes = Vec::new();
    loop {
        let outcome = session.advance(64);
        assert!(outcome.error.is_none(), "{:?}", outcome.error);
        let done = outcome.done;
        outcomes.push(outcome);
        if done {
            return outcomes;
        }
    }
}

fn store_of(input: CarapaceInputV1) -> (MemorySink, ProgressTracker) {
    let header = input.header.clone();
    let stages = store::stages_of(&input);
    let mut session = decode(input).unwrap();
    let mut writer = StoreWriter::new(
        MemorySink::default(),
        &header,
        session.store_channels(),
        stages.clone(),
        StoreOptions::default(),
    )
    .unwrap();
    writer
        .describe_session(session.diagnostics().name(), session.model_output())
        .unwrap();
    let mut tracker = ProgressTracker::new(stages);
    loop {
        let stage = session.current_stage_id().map(str::to_owned);
        let outcome = session.advance(64);
        tracker.observe(&outcome, stage.as_deref());
        writer.push(&outcome, 0.0).unwrap();
        if outcome.done {
            break;
        }
    }
    writer.finish("complete", None).unwrap();
    (writer.into_sink(), tracker)
}

#[test]
fn the_store_keeps_each_recovered_steps_verdict_detail_and_failed_attempts() {
    let (sink, tracker) = store_of(coarse_step_response(Some(halving(3))));
    let reader = StoreReader::open(sink).unwrap();
    let steps = reader.steps().unwrap();
    let recovered: Vec<_> = steps.iter().filter(|s| s.recovery_detail != 0).collect();
    assert!(!recovered.is_empty());
    for s in &recovered {
        let (deepest, end, _rung) = unpack_recovery_detail(s.recovery_detail);
        assert!(deepest >= 1 && end <= deepest, "{s:?}");
    }
    assert!(steps.iter().any(|s| s.verdict() != 0));
    assert!(steps.iter().any(|s| s.carried()));
    let attempts = reader.attempts().unwrap();
    assert!(!attempts.is_empty());
    assert!(attempts
        .iter()
        .all(|a| a["stage"] == 0 && a["converged"] == false && a["verdict"].is_string()));
    let m = &reader.manifest;
    assert_eq!(m.diagnostics.as_deref(), Some("normal"));
    let c = &m.convergence[0];
    assert_eq!(
        c.recovered_steps as usize,
        recovered.len().max(c.recovered_steps as usize)
    );
    assert!(c.failed_attempts as usize == attempts.len());
    let newton = c
        .algorithms
        .iter()
        .find(|a| a.algorithm == "newton")
        .unwrap();
    assert!(newton.attempts > newton.converged && newton.converged > 0);
    assert!(reader.events().unwrap().is_empty());
    // The progress record counted them and kept the last failure.
    let mut tracker = tracker;
    let record = tracker.record(1.0);
    assert!(record.recovered > 0);
    assert!(record.last_failure.is_some());
}

#[test]
fn a_clean_run_writes_no_attempt_log() {
    let mut input = coarse_step_response(None);
    if let StageSpec::Transient { convergence, .. } = &mut input.sequence.stages[0] {
        *convergence = Some(ConvergenceSpec::NormDispIncr {
            tol: 1.0,
            max_iter: 1,
        });
    }
    let (sink, _) = store_of(input);
    let reader = StoreReader::open(sink).unwrap();
    assert!(reader.attempts().unwrap().is_empty());
    assert!(reader
        .steps()
        .unwrap()
        .iter()
        .all(|s| s.recovery_detail == 0 && s.verdict() == 0));
    assert!(reader
        .manifest
        .convergence
        .iter()
        .all(|c| c.recovered_steps == 0));
}

#[test]
fn high_names_the_hot_dof_blames_the_spring_and_reports_events() {
    let outcomes = run(yielding(Some(DiagnosticsSpec::High)));
    let failed: Vec<_> = outcomes
        .iter()
        .flat_map(|o| &o.attempts)
        .filter(|a| !a.converged)
        .collect();
    assert!(!failed.is_empty());
    assert!(failed
        .iter()
        .all(|a| a.hot.first().is_some_and(|h| h.node == 1 && h.dof == 0)));
    assert!(failed.iter().all(|a| a.cost.is_some()));
    assert!(failed.iter().any(|a| a
        .blame
        .iter()
        .any(|b| b.element_kind == ElementKind::ZeroLength && b.row == 0)));
    let steps: usize = outcomes.iter().map(|o| o.step_diagnostics.len()).sum();
    let events: Vec<_> = outcomes.iter().flat_map(|o| &o.events).collect();
    assert_eq!(events.len(), steps);
    assert!(events.iter().map(|e| e.yielded).sum::<u32>() >= 1);
    // The nonlinearity channel: [tangent ratio, regime], elastic at first, flat once yielded.
    let regimes: Vec<f64> = outcomes
        .iter()
        .flat_map(|o| &o.bulk_batches)
        .flat_map(|b| b.values.chunks(2).map(|v| v[1]).collect::<Vec<_>>())
        .collect();
    assert_eq!(regimes.first(), Some(&0.0));
    assert!(regimes.contains(&2.0), "{regimes:?}");
}

#[test]
fn normal_and_high_give_the_same_bits() {
    let disp = |outcomes: &[StepOutcome]| -> Vec<u64> {
        outcomes
            .iter()
            .flat_map(|o| o.recorder_samples.batches())
            .filter(|b| b.recorder_index == 0)
            .flat_map(|b| b.samples.into_iter().map(|(_, v)| v.to_bits()))
            .collect()
    };
    let normal = run(yielding(None));
    let high = run(yielding(Some(DiagnosticsSpec::High)));
    assert!(!disp(&normal).is_empty());
    assert_eq!(disp(&normal), disp(&high));
    // Normal reports no high-level detail.
    assert!(normal
        .iter()
        .flat_map(|o| &o.attempts)
        .all(|a| a.hot.is_empty() && a.blame.is_empty() && a.cost.is_none()));
    assert!(normal.iter().all(|o| o.events.is_empty()));
}

#[test]
fn preflight_names_flat_branches_penalty_springs_and_floating_spring_nodes() {
    let mut input = coarse_step_response(Some(halving(3)));
    // Node 1 (massive) on a soft spring to ground and a penalty spring to node 2, which an elastic-perfectly-plastic
    // spring holds to node 3 (fixed): node 2 is massless and only springs reach it.
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0],
        fixed: vec![0b111, 0b110, 0b110, 0b111],
        mass_node_index: vec![1],
        mass: vec![1.0, 0.0, 0.0],
    };
    input.materials = vec![
        MaterialSpec::Elastic { e: 100.0 },
        MaterialSpec::Elastic { e: 1e9 },
        MaterialSpec::ElasticPp { e: 50.0, eyp: 0.1 },
    ];
    input.zero_lengths = ZeroLengthTable {
        node_i: vec![0, 1, 2],
        node_j: vec![1, 2, 3],
        materials: vec![(0, 0, 0), (1, 0, 1), (2, 0, 2)],
        friction: vec![],
        orient: vec![],
    };
    let session = decode(input).unwrap();
    let warnings = &session.model_output().warnings;
    let kinds: Vec<&str> = warnings.iter().map(|w| w.kind.as_str()).collect();
    assert!(kinds.contains(&"flatBranch"), "{kinds:?}");
    assert!(kinds.contains(&"penaltySpring"), "{kinds:?}");
    assert!(kinds.contains(&"masslessSpringPair"), "{kinds:?}");
    let flat = warnings.iter().find(|w| w.kind == "flatBranch").unwrap();
    assert_eq!(flat.materials, vec![2]);
    let penalty = warnings.iter().find(|w| w.kind == "penaltySpring").unwrap();
    assert_eq!(penalty.elements, vec![(ElementKind::ZeroLength, 1)]);
    // The plain coarse model warns of nothing.
    assert!(decode(coarse_step_response(None))
        .unwrap()
        .model_output()
        .warnings
        .is_empty());
}

#[test]
fn install_state_names_the_nodes_staged_stages_install() {
    let session = decode(crate::staged::model(3)).unwrap();
    let install = &session.model_output().install_state;
    assert_eq!(install.len(), 1);
    assert_eq!((install[0].node, install[0].stage), (2, 1));
}
