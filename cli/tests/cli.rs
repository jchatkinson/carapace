//! End-to-end checks of the `carapace` binary: exit codes and the JSON it prints.

use std::process::{Command, Output};

const BIN: &str = env!("CARGO_BIN_EXE_carapace");
const EXAMPLE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../examples/models/portal_frame_2d.json"
);
const STUD_WALL: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../examples/models/stud_wall_2d.json"
);
const BUILDING: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../examples/models/two_storey_box_building.json"
);
const BUILDING_SPEC: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../examples/models/two_storey_box_building.spec.json"
);
const BUILDING_SEQUENCE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../examples/models/two_storey_box_building.sequence.json"
);

fn run(args: &[&str]) -> (Output, serde_json::Value) {
    let output = Command::new(BIN).args(args).output().unwrap();
    let json = serde_json::from_slice(&output.stdout).unwrap_or(serde_json::Value::Null);
    (output, json)
}

/// The portal frame example validates and runs; the lateral drift matches a hand check of sign and size.
#[test]
fn runs_the_example_model() {
    let (output, json) = run(&["validate", EXAMPLE]);
    assert!(output.status.success());
    assert_eq!(json["valid"], true);

    let (output, json) = run(&["run", EXAMPLE]);
    assert!(output.status.success(), "{json}");
    assert_eq!(json["report"]["completed"], true);
    let drift = json["report"]["recorders"][0]["samples"][0][1]
        .as_f64()
        .unwrap();
    assert!(drift > 0.0 && drift < 100.0, "{drift}");
}

/// The wire wall and two-storey builder examples solve through the CLI and match hand shear/displacement values.
#[test]
fn runs_macro_element_examples() {
    for (path, expected, tol) in [
        (STUD_WALL, 0.00028333333333333335, 1e-12),
        (BUILDING, 1.25, 1e-8),
    ] {
        let (output, json) = run(&["run", path]);
        assert!(output.status.success(), "{json}");
        assert_eq!(json["report"]["completed"], true);
        let value = json["report"]["recorders"][0]["samples"][0][1]
            .as_f64()
            .unwrap();
        assert!(
            (value - expected).abs() <= tol,
            "{path}: {value} vs {expected}"
        );
        if path == BUILDING {
            let rotation = json["report"]["recorders"][1]["samples"][0][1]
                .as_f64()
                .unwrap();
            assert!(
                rotation.abs() < 1e-12,
                "symmetric rigid building rotation {rotation}"
            );
        }
    }
}

/// A schema mismatch reports the JSON path of the bad value and exits 1.
#[test]
fn parse_errors_carry_a_path() {
    let dir = std::env::temp_dir().join("carapace_cli_test");
    std::fs::create_dir_all(&dir).unwrap();
    let text = std::fs::read_to_string(EXAMPLE)
        .unwrap()
        .replace("\"ndm\": 2", "\"ndm\": \"two\"");
    let path = dir.join("bad.json");
    std::fs::write(&path, text).unwrap();
    let (output, json) = run(&["validate", path.to_str().unwrap()]);
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(json["valid"], false);
    assert_eq!(json["errors"][0]["stage"], "parse");
    assert_eq!(json["errors"][0]["path"], "header.ndm");
}

/// A missing file is a usage/I/O error (exit 2), and the schema command prints the model's definitions.
#[test]
fn io_errors_and_schema() {
    let (output, _) = run(&["run", "/nonexistent/model.json"]);
    assert_eq!(output.status.code(), Some(2));
    let (output, json) = run(&["schema"]);
    assert!(output.status.success());
    assert!(json["properties"]["header"].is_object());
    for table in ["studWalls", "diaphragms", "floorLoads"] {
        assert!(
            json["properties"][table].is_object(),
            "schema missing {table}"
        );
    }
    assert!(
        json["properties"]["building"].is_null(),
        "building is not a table"
    );
    let (output, json) = run(&["schema", "--building"]);
    assert!(output.status.success());
    assert!(json["properties"]["storeys"].is_object());
}

/// `expand` prints `{ input, map }` for a building spec: the model has the explicit tables, the map names every wall
/// row, and `--up z` changes the diaphragm normal and the coordinates (plan x-z to model x-y).
#[test]
fn expand_prints_input_and_map() {
    let (output, json) = run(&["expand", BUILDING_SPEC]);
    assert!(output.status.success(), "{json}");
    assert_eq!(json["input"]["header"]["ndm"], 3);
    assert_eq!(json["input"]["studWalls"].as_array().unwrap().len(), 8);
    assert_eq!(json["input"]["rigidDiaphragms"]["normal"][0], "y");
    let walls = &json["map"]["storeys"][1]["walls"];
    assert_eq!(walls[0]["name"], "front");
    assert_eq!(walls[0]["element"], 4);
    assert_eq!(json["map"]["slotPatterns"][0], 0);
    let top = json["input"]["nodes"]["coords"].as_array().unwrap();
    // Wall 0's top-end corner (map: corners[2]) is at elevation 2440 + 254 along y.
    let corner = walls_corner(&json, 0, 2);
    assert_eq!(top[3 * corner + 1], 2694.0);

    let (output, z) = run(&["expand", BUILDING_SPEC, "--up", "z"]);
    assert!(output.status.success(), "{z}");
    assert_eq!(z["input"]["rigidDiaphragms"]["normal"][0], "z");
    let top = z["input"]["nodes"]["coords"].as_array().unwrap();
    assert_eq!(top[3 * corner + 2], 2694.0);
    assert_eq!(z["map"], json["map"]);
}

fn walls_corner(json: &serde_json::Value, wall: usize, corner: usize) -> usize {
    json["map"]["storeys"][0]["walls"][wall]["corners"][corner]
        .as_u64()
        .unwrap() as usize
}

/// The committed `two_storey_box_building.json` is what `expand` generates from the spec and the sequence file next
/// to it (`expand ... --sequence ... --model-only`); regenerate it with that command when the spec or the generator
/// changes.
#[test]
fn committed_example_model_is_the_expansion() {
    let (output, generated) = run(&[
        "expand",
        BUILDING_SPEC,
        "--sequence",
        BUILDING_SEQUENCE,
        "--model-only",
    ]);
    assert!(output.status.success(), "{generated}");
    let committed: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(BUILDING).unwrap()).unwrap();
    assert_eq!(generated, committed);
}

/// A bad spec is reported like a bad model: a schema mismatch with the JSON path, a spec the builder rejects as an
/// `expand` error, a missing file as an I/O error; all stdout JSON with exit 1 (2 for I/O).
#[test]
fn expand_reports_bad_specs() {
    let dir = std::env::temp_dir().join("carapace_cli_test_expand");
    std::fs::create_dir_all(&dir).unwrap();
    let text = std::fs::read_to_string(BUILDING_SPEC).unwrap();
    let write = |name: &str, text: String| {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        path.to_str().unwrap().to_string()
    };
    let wrong_type = write("type.json", text.replace("\"rigid\"", "\"stiff\""));
    let (output, json) = run(&["expand", &wrong_type]);
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(json["valid"], false);
    assert_eq!(json["errors"][0]["stage"], "parse");
    assert_eq!(json["errors"][0]["path"], "diaphragm");

    let misaligned = write(
        "misaligned.json",
        text.replacen(
            "\"direction\": [\n            1,\n            0\n          ]",
            "\"direction\": [\n            2,\n            0\n          ]",
            1,
        ),
    );
    let (output, json) = run(&["expand", &misaligned]);
    assert_eq!(output.status.code(), Some(1), "{json}");
    assert_eq!(json["errors"][0]["stage"], "expand");
    assert!(json["errors"][0]["detail"]
        .as_str()
        .unwrap()
        .contains("direction"));

    let not_json = write("not.json", "{".into());
    let (output, json) = run(&["expand", &not_json]);
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(json["errors"][0]["stage"], "parse");

    let (output, _) = run(&["expand", "/nonexistent/spec.json"]);
    assert_eq!(output.status.code(), Some(2));
    let (output, _) = run(&["run", BUILDING_SPEC]);
    assert_eq!(output.status.code(), Some(1), "a spec is not a model");
}

/// `batch` returns one result per model in argument order, keeps going past an invalid model, and exits 1.
#[test]
fn batch_runs_models_concurrently_in_order() {
    let missing_field = std::env::temp_dir().join("carapace_cli_test_batch.json");
    std::fs::write(&missing_field, "{}").unwrap();
    let (output, json) = run(&[
        "batch",
        EXAMPLE,
        missing_field.to_str().unwrap(),
        EXAMPLE,
        "--threads",
        "2",
    ]);
    assert_eq!(output.status.code(), Some(1));
    let results = json["results"].as_array().unwrap();
    assert_eq!(results.len(), 3);
    assert_eq!(results[0]["report"]["completed"], true);
    assert_eq!(results[1]["valid"], false);
    assert_eq!(results[2]["path"], EXAMPLE);
    assert_eq!(
        results[0]["report"]["recorders"],
        results[2]["report"]["recorders"]
    );
}

/// Solver threads do not change the printed results.
#[test]
fn run_threads_flag_is_accepted() {
    let (a, one) = run(&["run", EXAMPLE]);
    let (b, many) = run(&["run", EXAMPLE, "--threads", "4"]);
    assert!(a.status.success() && b.status.success());
    // Each step's wall time differs from run to run.
    let timeless = |mut v: serde_json::Value| {
        for d in v["report"]["stepDiagnostics"].as_array_mut().unwrap() {
            d["seconds"] = serde_json::Value::Null;
        }
        v
    };
    assert_eq!(timeless(one), timeless(many));
}

/// `mesh-areas` meshes PySees' 4 x 3 rectangle at size 1 (the `autoMesh.test.ts` fixture in
/// `areamesh/tests/fixtures/`) into 12 quads on 16 new nodes, every corner a valid point; `--out` writes the
/// same document. An index past the points is an `input` error and a schema mismatch a `parse` error with its
/// path, both exit 1.
#[test]
fn mesh_areas_meshes_and_reports_errors() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"));
    let write = |name: &str, json: serde_json::Value| {
        let path = dir.join(name);
        std::fs::write(&path, json.to_string()).unwrap();
        path.to_str().unwrap().to_owned()
    };
    let area = |outline: Vec<usize>| {
        serde_json::json!({
            "points": [[0, 0, 3], [4, 0, 3], [4, 3, 3], [0, 3, 3]],
            "members": [],
            "areas": [{ "outline": outline, "openings": [], "size": 1, "shape": "quad", "angle": 0 }],
            "shells": [],
            "tolerance": 4e-5,
        })
    };

    let input = write("mesh_areas_rectangle.json", area(vec![0, 1, 2, 3]));
    let (output, json) = run(&["mesh-areas", &input]);
    assert!(output.status.success(), "{json}");
    assert_eq!(json["ok"], true);
    let mesh = &json["mesh"];
    assert_eq!(mesh["nodes"].as_array().unwrap().len(), 16);
    let shells = mesh["shells"].as_array().unwrap();
    assert_eq!(shells.len(), 12);
    for shell in shells {
        let corners = shell["corners"].as_array().unwrap();
        assert_eq!((shell["area"].as_u64(), corners.len()), (Some(0), 4));
        assert!(corners.iter().all(|c| c.as_u64().unwrap() < 4 + 16));
    }
    assert!(mesh["problems"].as_array().unwrap().is_empty());

    let out = dir.join("mesh_areas_out.json");
    let (output, _) = run(&["mesh-areas", &input, "--out", out.to_str().unwrap()]);
    assert!(output.status.success());
    let written: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
    assert_eq!(written, json);

    let bad = write("mesh_areas_bad_index.json", area(vec![0, 1, 2, 9]));
    let (output, json) = run(&["mesh-areas", &bad]);
    assert!(!output.status.success());
    assert_eq!(
        (&json["ok"], &json["errors"][0]["stage"]),
        (&false.into(), &"input".into())
    );

    let mut missing = area(vec![0, 1, 2, 3]);
    missing["areas"][0].as_object_mut().unwrap().remove("size");
    let missing = write("mesh_areas_missing_size.json", missing);
    let (output, json) = run(&["mesh-areas", &missing]);
    assert!(!output.status.success());
    assert_eq!(json["errors"][0]["stage"], "parse");
    assert_eq!(json["errors"][0]["path"], "areas[0]");
}

/// `subdivide-shells` divides a 4 x 2 quad 2 x 2 into four quads on five new nodes, each corner a valid point; a
/// shell with five corners is an `input` error and a missing `mode` a `parse` error, both exit 1.
#[test]
fn subdivide_shells_meshes_and_reports_errors() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"));
    let write = |name: &str, json: serde_json::Value| {
        let path = dir.join(name);
        std::fs::write(&path, json.to_string()).unwrap();
        path.to_str().unwrap().to_owned()
    };
    let request = |shell: Vec<u32>| {
        serde_json::json!({
            "points": [[0, 0, 0], [4, 0, 0], [4, 2, 0], [0, 2, 0]],
            "shells": [shell],
            "mode": "divide", "n": 2, "shape": "quad",
            "tolerance": 4e-5, "mergeTolerance": 4e-6,
        })
    };
    let (output, json) = run(&[
        "subdivide-shells",
        &write("subdivide_quad.json", request(vec![0, 1, 2, 3])),
    ]);
    assert!(output.status.success(), "{json}");
    let mesh = &json["mesh"];
    assert_eq!(mesh["nodes"].as_array().unwrap().len(), 5);
    let elements = mesh["elements"].as_array().unwrap();
    assert_eq!(elements.len(), 4);
    for e in elements {
        assert_eq!(e["shell"], 0);
        assert!(e["corners"]
            .as_array()
            .unwrap()
            .iter()
            .all(|c| c.as_u64().unwrap() < 9));
    }
    assert_eq!(mesh["hanging"], 0);

    let (output, json) = run(&[
        "subdivide-shells",
        &write("subdivide_bad.json", request(vec![0, 1, 2, 3, 0])),
    ]);
    assert!(!output.status.success());
    assert_eq!(json["errors"][0]["stage"], "input");

    let mut missing = request(vec![0, 1, 2, 3]);
    missing.as_object_mut().unwrap().remove("mode");
    let (output, json) = run(&[
        "subdivide-shells",
        &write("subdivide_missing.json", missing),
    ]);
    assert!(!output.status.success());
    assert_eq!(json["errors"][0]["stage"], "parse");
}
