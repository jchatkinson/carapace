//! `HystereticSM` against OpenSeesPy 3.8.0, step by step along a cyclic strain path that commits every step
//! (`fixtures/hysteretic-sm-opensees-3.8.0.json`): an asymmetric 3-point backbone, a 6/4-point one with pinching, damage,
//! `beta` and strength loss, a 7-point symmetric one with `-degEnv` and `-rotY`, and a concrete-like backbone (a plateau,
//! then strength loss to a residual) that OpenSees before 3.8 refused.

use carapace_core::model::{HystereticSmParams, Material};
use serde_json::Value;

fn fixture() -> Value {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/materials/fixtures/hysteretic-sm-opensees-3.8.0.json"
    );
    serde_json::from_str(&std::fs::read_to_string(path).expect("fixture")).expect("valid JSON")
}

/// The flag form of the command's arguments.
fn params(args: &[Value]) -> HystereticSmParams {
    let mut p = HystereticSmParams {
        pos: vec![],
        neg: vec![],
        pinch_x: 1.0,
        pinch_y: 1.0,
        damage1: 0.0,
        damage2: 0.0,
        beta: 0.0,
        deg_env: (0.0, 0.0),
        rot_y: (0.0, 0.0),
    };
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str().expect("a flag");
        let mut values = vec![];
        i += 1;
        while i < args.len() && args[i].is_number() {
            values.push(args[i].as_f64().unwrap());
            i += 1;
        }
        let pairs = || values.chunks(2).map(|c| (c[0], c[1])).collect::<Vec<_>>();
        match flag {
            "-posEnv" => p.pos = pairs(),
            "-negEnv" => p.neg = pairs(),
            "-pinch" => (p.pinch_x, p.pinch_y) = (values[0], values[1]),
            "-damage" => (p.damage1, p.damage2) = (values[0], values[1]),
            "-beta" => p.beta = values[0],
            "-degEnv" => p.deg_env = (values[0], values[1]),
            "-rotY" => p.rot_y = (values[0], values[1]),
            _ => panic!("unknown flag {flag}"),
        }
    }
    p
}

#[test]
fn matches_opensees_3_8_0_along_a_cyclic_path() {
    let f = fixture();
    let path: Vec<f64> = f["path"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect();
    for name in ["plain", "pinch_damage_beta", "degenv_roty", "plateau"] {
        let case = &f[name];
        let p = params(case["args"].as_array().unwrap());
        p.validate().unwrap();
        let mut m: Material = p.build();
        let stress = case["stress"].as_array().unwrap();
        let tangent = case["tangent"].as_array().unwrap();
        let peak = stress
            .iter()
            .map(|v| v.as_f64().unwrap().abs())
            .fold(0.0, f64::max);
        let stiff = tangent
            .iter()
            .map(|v| v.as_f64().unwrap().abs())
            .fold(0.0, f64::max);
        for (k, &e) in path.iter().enumerate() {
            let (s, t) = m.trial_stress_tangent(e);
            m = m.commit(e);
            let (ws, wt) = (stress[k].as_f64().unwrap(), tangent[k].as_f64().unwrap());
            assert!(
                (s - ws).abs() <= 1e-9 * peak,
                "{name} step {k} strain {e}: stress {s} vs OpenSees {ws}"
            );
            assert!(
                (t - wt).abs() <= 1e-9 * stiff,
                "{name} step {k} strain {e}: tangent {t} vs OpenSees {wt}"
            );
        }
    }
}
