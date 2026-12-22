//! Response spectrum stages through the wire format: one recorded step per mode, matching OpenSees'
//! `responseSpectrumAnalysis` mode by mode on a six-storey cantilever (values from OpenSeesPy 3.7.1.2).

use crate::common::empty_input;
use carapace_input::input_v1::sequence::{
    AlgorithmSpec, IntegratorSpec, RecorderSpec, SequenceSpec, StageSpec,
};
use carapace_input::input_v1::tables::*;
use carapace_input::input_v1::{decode, CarapaceInputV1};

fn cantilever(stages: Vec<StageSpec>) -> CarapaceInputV1 {
    let n = 6;
    let mut input = empty_input(2);
    input.nodes = NodeTable {
        coords: (0..=n).flat_map(|i| [0.0, 3.0 * i as f64]).collect(),
        fixed: (0..=n).map(|i| if i == 0 { 0b111 } else { 0 }).collect(),
        mass_node_index: (1..=n as u32).collect(),
        mass: (1..=n).flat_map(|_| [1000.0, 1000.0, 0.0]).collect(),
    };
    input.elastic_beam_columns_2d = ElasticBeamColumn2dTable {
        node_i: (0..n as u32).collect(),
        node_j: (1..=n as u32).collect(),
        e: vec![200e9; n],
        a: vec![0.01; n],
        iz: vec![1e-4; n],
        transform: vec![TransformSpec::Linear; n],
        density: vec![0.0; n],
        ..Default::default()
    };
    let force = |component| RecorderSpec::ElementForce {
        element_kind: ElementKind::ElasticBeamColumn2d,
        element_index: 0,
        component,
    };
    input.sequence = SequenceSpec {
        stages,
        recorders: vec![
            RecorderSpec::NodeDisp {
                node: n as u32,
                dof: 0,
            },
            force(1),
            force(2),
            force(5),
        ],
    };
    input
}

fn spectrum(id: &str) -> StageSpec {
    StageSpec::ResponseSpectrum {
        id: id.to_string(),
        modes: 3,
        direction: 0,
        series: TimeSeriesSpec::Path {
            times: vec![0.0, 0.5, 1.0, 4.0],
            factors: vec![9.81, 9.81, 5.0, 2.0],
        },
        scale_factor: 1.0,
    }
}

fn samples(outcome: &carapace_input::input_v1::StepOutcome, recorder: usize) -> Vec<(f64, f64)> {
    outcome
        .recorder_samples
        .batches()
        .into_iter()
        .filter(|b| b.recorder_index == recorder)
        .flat_map(|b| b.samples.clone())
        .collect()
}

fn close(got: f64, want: f64, scale: f64) {
    assert!((got - want).abs() <= 1e-6 * scale, "got {got}, want {want}");
}

/// Each mode's top displacement and base element forces, as OpenSees records them per `-mode`.
#[test]
fn records_each_modes_peak_response_like_opensees() {
    let mut session = decode(cantilever(vec![spectrum("rsa")])).expect("decodes");
    let outcome = session.advance(100);
    assert!(outcome.done && outcome.error.is_none(), "{outcome:?}");
    let disp = samples(&outcome, 0);
    assert_eq!(
        disp.iter().map(|s| s.0).collect::<Vec<_>>(),
        vec![1.0, 2.0, 3.0]
    );
    for (got, want) in disp.iter().zip([
        0.8813650673639493,
        -0.026997149444273807,
        0.0014286069303746985,
    ]) {
        close(got.1, want, 0.88);
    }
    let v = samples(&outcome, 1);
    let mi = samples(&outcome, 2);
    let mj = samples(&outcome, 3);
    for (k, (want_v, want_mi, want_mj)) in [
        (12974.391489733243, 182885.9512635872, -143962.77679438746),
        (11978.21483216766, 48505.34307885426, -12570.69858235128),
        (4099.180639115278, 10138.193933279092, 2159.347984066741),
    ]
    .into_iter()
    .enumerate()
    {
        close(v[k].1, want_v, 2e5);
        close(mi[k].1, want_mi, 2e5);
        close(mj[k].1, want_mj, 2e5);
    }
    // The stage reports its modes like a modal stage, and leaves the model as it found it.
    let modal = session.modal_results();
    assert_eq!(modal.stages.len(), 1);
    assert_eq!(modal.stages[0].stage_id, "rsa");
    assert_eq!(modal.stages[0].modes.len(), 3);
}

/// A second spectrum stage after the first sees the same model: its modes record the same response.
#[test]
fn leaves_the_model_unchanged_for_the_next_stage() {
    let mut session = decode(cantilever(vec![spectrum("a"), spectrum("b")])).expect("decodes");
    let mut disp = Vec::new();
    loop {
        let outcome = session.advance(100);
        assert!(outcome.error.is_none(), "{outcome:?}");
        disp.extend(samples(&outcome, 0));
        if outcome.done {
            break;
        }
    }
    assert_eq!(disp.len(), 6);
    for k in 0..3 {
        close(disp[k + 3].1, disp[k].1, 1.0);
    }
}

fn run_all(input: CarapaceInputV1) -> (carapace_input::input_v1::Session, Vec<(f64, f64)>) {
    let mut session = decode(input).expect("decodes");
    let mut disp = Vec::new();
    loop {
        let outcome = session.advance(100);
        assert!(outcome.error.is_none(), "{outcome:?}");
        disp.extend(samples(&outcome, 0));
        if outcome.done {
            return (session, disp);
        }
    }
}

/// Spectrum stages on an unchanged model reuse the modes of the stage that solved them: the same responses and
/// frequencies bit for bit, with the shapes reported once (`shapes_from`). A different number of modes is solved anew.
#[test]
fn reuses_the_modes_of_an_unchanged_model() {
    let modal = |id: &str, modes| StageSpec::Modal {
        id: id.into(),
        modes,
    };
    let (_, alone) = run_all(cantilever(vec![spectrum("a")]));
    let (session, disp) = run_all(cantilever(vec![
        modal("eigen", 3),
        spectrum("a"),
        spectrum("b"),
        modal("two", 2),
    ]));
    let rows = &disp[disp.len() - 6..];
    assert_eq!(&rows[..3], &alone[..]);
    assert_eq!(&rows[3..], &alone[..]);
    let stages = session.modal_results().stages;
    let from: Vec<_> = stages.iter().map(|s| s.shapes_from).collect();
    assert_eq!(from, [None, Some(0), Some(0), None]);
    assert!(stages[0].modes.iter().all(|m| m.shape.len() == 7 * 3));
    for stage in &stages[1..3] {
        for (reused, solved) in stage.modes.iter().zip(&stages[0].modes) {
            assert!(reused.shape.is_empty());
            assert_eq!(reused.frequency, solved.frequency);
            assert_eq!(reused.participation, solved.participation);
        }
    }
}

/// A held axial load softens a P-Delta column, so the spectrum stage after it solves its own, lower frequencies.
#[test]
fn solves_the_modes_again_when_the_stiffness_changes() {
    let mut input = cantilever(vec![
        StageSpec::Modal {
            id: "unloaded".into(),
            modes: 3,
        },
        StageSpec::Static {
            id: "gravity".into(),
            steps: 1,
            integrator: IntegratorSpec::LoadControl { increment: 1.0 },
            algorithm: AlgorithmSpec::Newton {
                tangent: Default::default(),
                line_search: None,
            },
            convergence: None,
            hold_patterns_after: vec![0],
        },
        spectrum("rsa"),
    ]);
    input.elastic_beam_columns_2d.transform = vec![TransformSpec::PDelta; 6];
    input.load_patterns = LoadPatternTable {
        series: vec![TimeSeriesSpec::Linear { slope: 1.0 }],
        scale_factor: vec![1.0],
    };
    input.nodal_loads = NodalLoadTable {
        pattern: vec![0],
        node: vec![6],
        dof: vec![1],
        value: vec![-3e4],
        stage: vec![1],
    };
    let (session, _) = run_all(input);
    let stages = session.modal_results().stages;
    assert_eq!(stages[1].shapes_from, None);
    assert!(stages[1].modes[0].frequency < 0.99 * stages[0].modes[0].frequency);
}

#[test]
fn rejects_a_direction_beyond_the_model() {
    let mut input = cantilever(vec![spectrum("rsa")]);
    if let StageSpec::ResponseSpectrum { direction, .. } = &mut input.sequence.stages[0] {
        *direction = 2;
    }
    assert!(decode(input).is_err());
}

/// The 3D portal of the PySees report: two 3 m columns and a 6 m beam, fixed bases,
/// `ElasticBeamColumn` A 0.09, E 25e6, G 10e6, J 1.1e-3, Iy = Iz 6.75e-4 (kN-m), mass 10 in x, y
/// and z at the two top nodes only: 6 DOFs carry mass.
fn portal(modes: u32) -> CarapaceInputV1 {
    let mut input = empty_input(3);
    input.nodes = NodeTable {
        coords: vec![0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 3.0, 6.0, 0.0, 3.0],
        fixed: vec![0b111111, 0b111111, 0, 0],
        mass_node_index: vec![2, 3],
        mass: [10.0, 10.0, 10.0, 0.0, 0.0, 0.0].repeat(2),
    };
    input.elastic_beam_columns_3d = ElasticBeamColumn3dTable {
        node_i: vec![0, 1, 2],
        node_j: vec![2, 3, 3],
        e: vec![25e6; 3],
        g: vec![10e6; 3],
        a: vec![0.09; 3],
        j: vec![1.1e-3; 3],
        iy: vec![6.75e-4; 3],
        iz: vec![6.75e-4; 3],
        transform: [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
            .map(|vec_xz| TransformSpec3::Linear3 { vec_xz })
            .to_vec(),
        density: vec![0.0; 3],
        ..Default::default()
    };
    input.sequence = SequenceSpec {
        stages: vec![StageSpec::ResponseSpectrum {
            id: "rsa".to_string(),
            modes,
            direction: 0,
            series: TimeSeriesSpec::Constant,
            scale_factor: 9.81,
        }],
        recorders: vec![RecorderSpec::NodeDisp { node: 2, dof: 0 }],
    };
    input
}

/// Four modes of the portal: the solver once returned only three (its symmetric seed missed
/// one), and the spectrum stage then indexed past the list and panicked. Now one step per mode,
/// with periods matching OpenSeesPy (`eigen -fullGenLapack`: 0.458859, 0.362887, 0.303629,
/// 0.0229429 s) to a relative 1e-6.
#[test]
fn portal_with_few_massive_dofs_runs_every_requested_mode() {
    let mut session = decode(portal(4)).expect("decodes");
    let outcome = session.advance(100);
    assert!(outcome.done && outcome.error.is_none(), "{outcome:?}");
    assert_eq!(samples(&outcome, 0).len(), 4);
    let modes = &session.modal_results().stages[0].modes;
    let expected = [
        0.458858976763638,
        0.36288677483501935,
        0.3036292279705055,
        0.022942948838181904,
    ];
    assert_eq!(modes.len(), 4);
    for (mode, t) in modes.iter().zip(expected) {
        let period = 2.0 * std::f64::consts::PI / mode.frequency;
        assert!((period - t).abs() / t < 1e-6, "got T={period}, want {t}");
    }
}

/// Asking for more modes than the portal's 6 massive DOFs is a clean `invalidModeCount` error at
/// the stage's start, with no step taken and no panic.
#[test]
fn more_spectrum_modes_than_massive_dofs_is_an_error() {
    let mut session = decode(portal(7)).expect("decodes");
    let outcome = session.advance(100);
    assert_eq!(
        outcome.error,
        Some(
            carapace_input::input_v1::AnalysisErrorDetail::InvalidModeCount {
                requested: 7,
                free_dofs: 6
            }
        )
    );
    assert!(samples(&outcome, 0).is_empty());
}
