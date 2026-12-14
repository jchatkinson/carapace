//! `joistFloors` rows: decode, solve and record like the direct core element (two unequal continuous spans, closed-form
//! three-moment reactions), the `joists` bulk recorder, and the table's errors.

use crate::common::empty_input;
use carapace_input::input_v1::{decode, CarapaceInputV1, DecodeError};

/// A 6 × 1 floor (Z up) on three lines at x = 0, 4, 6 (nodes at y = 0, 1, held fixed), joists along X at 0.5, floor
/// pressure `p` in pattern 0, a linear static stage, an `elementForce` per node and a `joists` bulk recorder.
fn input(joists: &str, p: f64) -> CarapaceInputV1 {
    let mut coords = Vec::new();
    for x in [0., 4., 6.] {
        for y in [0., 1.] {
            coords.extend([x, y, 0.]);
        }
    }
    let mut v = serde_json::to_value(empty_input(3)).unwrap();
    v["nodes"] = serde_json::json!({ "coords": coords, "fixed": [63, 63, 63, 63, 63, 63], "massNodeIndex": [], "mass": [] });
    v["joistFloors"] = serde_json::json!([{
        "up": 2, "outline": [[0, 0], [6, 0], [6, 1], [0, 1]], "level": 0, "angle": 0, "spacing": 0.5, "ei": 1000,
        "continuity": "continuous", "joists": joists, "supports": [[0, 1], [2, 3], [4, 5]]
    }]);
    v["loadPatterns"] =
        serde_json::json!({ "series": [{ "kind": "linear", "slope": 1.0 }], "scaleFactor": [1.0] });
    v["elementLoads"] = serde_json::json!({ "pattern": [0], "elementKind": ["joistFloor"], "elementIndex": [0],
        "load": [{ "kind": "floorPressure", "pressure": p }], "stage": [0] });
    let mut recorders: Vec<serde_json::Value> = (0..6)
        .map(|c| serde_json::json!({ "response": "elementForce", "elementKind": "joistFloor", "elementIndex": 0, "component": c }))
        .collect();
    recorders.push(serde_json::json!({ "response": "bulk", "table": "elements", "quantity": "joists", "elementKind": "joistFloor" }));
    v["sequence"] = serde_json::json!({
        "stages": [{ "kind": "static", "id": "g", "steps": 1, "integrator": { "kind": "loadControl", "increment": 1 },
            "algorithm": { "kind": "linear" }, "holdPatternsAfter": [] }],
        "recorders": recorders
    });
    serde_json::from_value(v).expect("joist floor input parses")
}

fn run(input: CarapaceInputV1) -> (Vec<f64>, Vec<f64>) {
    let mut session = decode(input).expect("decodes");
    let (mut scalars, mut bulk) = (vec![0.; 6], Vec::new());
    loop {
        let out = session.advance(100);
        assert!(out.error.is_none(), "{:?}", out.error);
        for b in &out.recorder_samples.batches() {
            if let Some(s) = b.samples.last() {
                scalars[b.recorder_index] = s.1;
            }
        }
        for b in &out.bulk_batches {
            bulk.clone_from(&b.values);
        }
        if out.done {
            break;
        }
    }
    (scalars, bulk)
}

/// Static and Elements on fixed supports both give the three-moment reactions 1.625, 4.125, 0.25 per unit width (each line
/// node half), and the bulk recorder reports the three joists with the hogging moment over the middle support.
#[test]
fn two_unequal_spans_over_the_wire() {
    for joists in ["static", "elements"] {
        let (f, bulk) = run(input(joists, 2.));
        for (k, want) in [1.625, 1.625, 4.125, 4.125, 0.25, 0.25]
            .into_iter()
            .enumerate()
        {
            assert!(
                (f[k] - want).abs() < 1e-9,
                "{joists} node {k}: {} vs {want}",
                f[k]
            );
        }
        // Lines at t = 0, 0.5, 1, each over x = 0..4..6 in two segments: per piece [maxM, minM, maxV, maxW], then [M, V, q] per
        // segment.
        assert_eq!(bulk.len(), 3 * (4 + 2 * 3));
        // Joist at t = 0 (band 0.25): w = 0.5 per length; M over x = 4 is −w (64 + 8) / 48 = −0.75, the second segment's start.
        assert!(
            (bulk[1] - -0.75).abs() < 1e-9,
            "{joists}: min moment {}",
            bulk[1]
        );
        let seg = &bulk[4..];
        let (m1, v0, q) = (seg[3], seg[1], seg[2]);
        assert!(
            (m1 - -0.75).abs() < 1e-9,
            "{joists}: moment over the support {m1}"
        );
        assert!((q - 0.5).abs() < 1e-12, "{joists}: q {q}");
        assert!(
            seg[0].abs() < 1e-9,
            "{joists}: no moment at the end support"
        );
        // The first segment's moment at its far end, from its start values, is the second's start.
        assert!(
            (seg[0] + v0 * 4. - q * 16. / 2. - m1).abs() < 1e-9,
            "{joists}: M along the segment"
        );
    }
}

#[test]
fn table_errors_surface() {
    let mut bad = input("static", 1.);
    bad.joist_floors[0].supports.truncate(1);
    match decode(bad) {
        Err(DecodeError::InvalidMacroElement {
            table: "joist_floors",
            reason,
            ..
        }) => assert!(reason.contains("fewer than two")),
        other => panic!("expected InvalidMacroElement, got {:?}", other.err()),
    }
    let mut v = serde_json::to_value(input("static", 1.)).unwrap();
    v["elementLoads"]["load"][0] = serde_json::json!({ "kind": "shellPressure", "pressure": 1 });
    let shell_on_floor: CarapaceInputV1 = serde_json::from_value(v).unwrap();
    assert!(matches!(
        decode(shell_on_floor),
        Err(DecodeError::UnsupportedElementLoad { .. })
    ));
    let mut v = serde_json::to_value(input("static", 1.)).unwrap();
    v["header"]["ndm"] = serde_json::json!(2);
    v["nodes"]["coords"] = serde_json::json!([0, 0, 0, 1, 4, 0, 4, 1, 6, 0, 6, 1]);
    v["nodes"]["fixed"] = serde_json::json!([7, 7, 7, 7, 7, 7]);
    let in_2d: CarapaceInputV1 = serde_json::from_value(v).unwrap();
    assert!(decode(in_2d).is_err());
}
