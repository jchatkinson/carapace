//! areamesh `grid`: parity with PySees' `autoMesh.ts`, the TypeScript it was ported from.
//!
//! Each fixture in `tests/fixtures/` is one `withAutoMesh` call made by PySees' test suite (2026-12-10, PySees
//! `3e18bbb`): the input as PySees builds it, and the result its TypeScript produced, in indices. The port must give
//! the same new nodes (to 1e-12 relative), the same member chains and shells (exactly, in the same order, which
//! sets PySees' element ids) and the same problems.

use std::path::Path;

use carapace_areamesh::{mesh_areas, AreaMeshInput};
use serde_json::Value;

fn check(path: &Path) -> Result<(), String> {
    let text = std::fs::read_to_string(path).unwrap();
    let fixture: Value = serde_json::from_str(&text).unwrap();
    let input: AreaMeshInput =
        serde_json::from_value(fixture["input"].clone()).map_err(|e| format!("input: {e}"))?;
    let out = serde_json::to_value(mesh_areas(&input).map_err(|e| e.to_string())?).unwrap();
    let exp = &fixture["expected"];
    let (en, an) = (
        exp["nodes"].as_array().unwrap(),
        out["nodes"].as_array().unwrap(),
    );
    if en.len() != an.len() {
        return Err(format!("{} new nodes, expected {}", an.len(), en.len()));
    }
    for (k, (e, a)) in en.iter().zip(an).enumerate() {
        for c in 0..3 {
            let (e, a) = (e[c].as_f64().unwrap(), a[c].as_f64().unwrap());
            if (e - a).abs() > 1e-12 * e.abs().max(1.0) {
                return Err(format!("node {k} coordinate {c}: {a}, expected {e}"));
            }
        }
    }
    for key in ["frames", "shells", "splits"] {
        let (e, a) = (exp[key].as_array().unwrap(), out[key].as_array().unwrap());
        if e.len() != a.len() {
            return Err(format!("{} {key}, expected {}", a.len(), e.len()));
        }
        if let Some(k) = (0..e.len()).find(|&k| e[k] != a[k]) {
            return Err(format!("{key}[{k}]: {}, expected {}", a[k], e[k]));
        }
    }
    let (e, a) = (
        exp["problems"].as_array().unwrap(),
        out["problems"].as_array().unwrap(),
    );
    let same = e.len() == a.len()
        && e.iter().zip(a).all(|(e, a)| {
            e.as_object()
                .unwrap()
                .iter()
                .all(|(k, v)| a.get(k) == Some(v))
        });
    if !same {
        return Err(format!("problems {a:?}, expected {e:?}"));
    }
    Ok(())
}

/// Every fixture reproduces PySees' mesh: nodes to 1e-12 relative, chains, shells and problems exactly.
#[test]
fn grid_matches_pysees_automesh() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let mut paths: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    paths.sort();
    assert!(paths.len() >= 30, "fixtures missing");
    let failures: Vec<String> = paths
        .iter()
        .filter_map(|p| {
            check(p)
                .err()
                .map(|e| format!("{}: {e}", p.file_name().unwrap().to_string_lossy()))
        })
        .collect();
    assert!(
        failures.is_empty(),
        "{} of {} fixtures differ:\n{}",
        failures.len(),
        paths.len(),
        failures.join("\n")
    );
}

/// Input that cannot be meshed is an error, not a silently dropped area: bad indices, a degenerate member, a short
/// opening, a non-positive tolerance.
#[test]
fn rejects_unreadable_input() {
    let square = || AreaMeshInput {
        points: vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        areas: vec![carapace_areamesh::Area {
            outline: vec![0, 1, 2, 3],
            size: 0.5,
            ..Default::default()
        }],
        tolerance: 1e-5,
        ..Default::default()
    };
    assert_eq!(mesh_areas(&square()).unwrap().shells.len(), 4);
    let mut bad = square();
    bad.areas[0].outline[3] = 9;
    assert!(mesh_areas(&bad).is_err());
    let mut bad = square();
    bad.areas[0].openings = vec![vec![0, 1]];
    assert!(mesh_areas(&bad).is_err());
    let mut bad = square();
    bad.members = vec![carapace_areamesh::Member {
        i: 2,
        j: 2,
        split: None,
    }];
    assert!(mesh_areas(&bad).is_err());
    let mut bad = square();
    bad.tolerance = 0.0;
    assert!(mesh_areas(&bad).is_err());
}
