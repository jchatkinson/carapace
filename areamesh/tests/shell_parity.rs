//! `subdivide_shells`: parity with PySees' `meshShells.ts` (Edit › Mesh shells), the TypeScript it was ported from.
//!
//! Each fixture in `tests/shell_fixtures/` is one `meshShells` call made by PySees' test suite or by
//! `tests/export/shellMeshExtra.test.ts` (2026-12-11, PySees `3e18bbb` for `meshShells.ts`): the input as PySees
//! builds it and the result its TypeScript produced, in indices. The port must give the same new nodes (to 1e-12
//! relative), the same shells in the same order (which sets PySees' element ids), the same member chains and the
//! same hanging-node count.

use std::path::Path;

use carapace_areamesh::{subdivide_shells, ShellMeshInput};
use serde_json::Value;

fn check(path: &Path) -> Result<(), String> {
    let fixture: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let input: ShellMeshInput =
        serde_json::from_value(fixture["input"].clone()).map_err(|e| format!("input: {e}"))?;
    let out = serde_json::to_value(subdivide_shells(&input).map_err(|e| e.to_string())?).unwrap();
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
    for key in ["elements", "splits"] {
        let (e, a) = (exp[key].as_array().unwrap(), out[key].as_array().unwrap());
        if e.len() != a.len() {
            return Err(format!("{} {key}, expected {}", a.len(), e.len()));
        }
        if let Some(k) = (0..e.len()).find(|&k| e[k] != a[k]) {
            return Err(format!("{key}[{k}]: {}, expected {}", a[k], e[k]));
        }
    }
    if exp["hanging"] != out["hanging"] {
        return Err(format!(
            "hanging {}, expected {}",
            out["hanging"], exp["hanging"]
        ));
    }
    Ok(())
}

/// Every fixture reproduces PySees' `meshShells` exactly (nodes to 1e-12 relative).
#[test]
fn subdivide_matches_pysees_mesh_shells() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/shell_fixtures");
    let mut files: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    files.sort();
    assert!(files.len() >= 16);
    let failures: Vec<String> = files
        .iter()
        .filter_map(|f| {
            check(f)
                .err()
                .map(|e| format!("{}: {e}", f.file_name().unwrap().to_string_lossy()))
        })
        .collect();
    assert!(
        failures.is_empty(),
        "{} of {} fixtures differ:\n{}",
        failures.len(),
        files.len(),
        failures.join("\n")
    );
}

/// Unreadable input is an error, not a guess.
#[test]
fn rejects_unreadable_shell_input() {
    let ok = || ShellMeshInput {
        points: vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        shells: vec![vec![0, 1, 2, 3]],
        n: 2.0,
        ndm: 3,
        tolerance: 1e-5,
        merge_tolerance: 1e-6,
        ..Default::default()
    };
    assert_eq!(subdivide_shells(&ok()).unwrap().elements.len(), 4);
    let mut bad = ok();
    bad.shells[0].push(1);
    assert!(subdivide_shells(&bad).is_err());
    let mut bad = ok();
    bad.members = vec![[0, 7]];
    assert!(subdivide_shells(&bad).is_err());
    let mut bad = ok();
    bad.merge_tolerance = 0.0;
    assert!(subdivide_shells(&bad).is_err());
    let mut bad = ok();
    bad.ndm = 4;
    assert!(subdivide_shells(&bad).is_err());
}
