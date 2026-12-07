//! Material probe cases (unit zero-length spring, prescribed strain), as used by the PySees material preview.

use carapace_input::input_v1::materials::MaterialSpec;
use carapace_input::material_probe::{MaterialProbe, MaterialProbeConfig, MaterialProbeError};

fn probe(material: MaterialSpec) -> MaterialProbe {
    MaterialProbe::new(&MaterialProbeConfig {
        material,
        arena: vec![],
        initial_strain: None,
    })
    .unwrap()
}

fn run(probe: &mut MaterialProbe, targets: &[f64]) -> Vec<f64> {
    targets
        .iter()
        .map(|&t| {
            let r = probe.apply_strain(t).unwrap();
            assert_eq!(r.strain, t);
            r.stress
        })
        .collect()
}

fn close(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < 1e-6, "{got:?} vs {want:?}");
    }
}

/// An elastic probe follows a prescribed strain history through zero, positive and negative
/// strains: stress equals E times strain.
#[test]
fn elastic() {
    let mut p = probe(MaterialSpec::Elastic { e: 200_000.0 });
    close(
        &run(&mut p, &[0.0, 0.001, -0.001, 0.0]),
        &[0.0, 200.0, -200.0, 0.0],
    );
}

/// A Concrete01 probe has no tension capacity (zero stress at positive strain), goes into
/// compression with softening past the peak, and unloads to zero stress at zero strain.
#[test]
fn concrete01_tension_then_compression() {
    let mut p = probe(MaterialSpec::Concrete01 {
        fpc: -30.0,
        epsc0: -0.002,
        fpcu: -6.0,
        epscu: -0.006,
    });
    let s = run(&mut p, &[0.0, 0.001, -0.0005, -0.002, 0.0]);
    assert_eq!(s[0], 0.0);
    assert_eq!(s[1], 0.0, "no tension capacity");
    assert!(s[2] < 0.0 && s[3] < s[2], "{s:?}");
    assert!(
        s[4].abs() < 1e-6,
        "unloads to zero stress at zero strain: {s:?}"
    );
}

/// An elastic-perfectly-plastic probe keeps its committed plastic strain across targets: strains of
/// +0.002, -0.002 and -0.0005 give stresses of +100, -100 and +50 (elastic unloading from the
/// permanent set).
#[test]
fn elastic_pp_keeps_committed_plastic_history() {
    let mut p = probe(MaterialSpec::ElasticPp {
        e: 100_000.0,
        eyp: 0.001,
    });
    close(
        &run(&mut p, &[0.002, -0.002, -0.0005]),
        &[100.0, -100.0, 50.0],
    );
}

/// Applying the same target strain repeatedly does not advance material state: the
/// elastic-perfectly-plastic probe returns the same stress each time.
#[test]
fn repeated_targets_do_not_advance_state() {
    let mut p = probe(MaterialSpec::ElasticPp {
        e: 100_000.0,
        eyp: 0.001,
    });
    close(
        &run(&mut p, &[0.0, 0.0, 0.0005, 0.0005]),
        &[0.0, 0.0, 50.0, 50.0],
    );
}

/// `reset` discards the history, and the configured initial strain is applied: with an initial
/// strain of 0.5, a target of 1.0 and later 0.5 give stresses 10 and 5 for E = 10.
#[test]
fn reset_discards_history_and_initial_strain_is_applied() {
    let mut p = MaterialProbe::new(&MaterialProbeConfig {
        material: MaterialSpec::Elastic { e: 10.0 },
        arena: vec![],
        initial_strain: Some(0.5),
    })
    .unwrap();
    close(&run(&mut p, &[1.0]), &[10.0]);
    p.reset().unwrap();
    close(&run(&mut p, &[0.5]), &[5.0]);
}

/// Probe errors are structured: an unsupported material (`Gap`) is `UnsupportedMaterial`, a NaN
/// target is `invalidTarget`, and a rejected target leaves the committed state unchanged.
#[test]
fn errors_are_structured() {
    let unsupported = MaterialProbe::new(&MaterialProbeConfig {
        material: MaterialSpec::Gap { e: 1.0, gap: 0.1 },
        arena: vec![],
        initial_strain: None,
    });
    assert_eq!(
        unsupported.err(),
        Some(MaterialProbeError::UnsupportedMaterial { material: "gap" })
    );
    let mut p = probe(MaterialSpec::Elastic { e: 1.0 });
    p.apply_strain(0.25).unwrap();
    assert_eq!(
        p.apply_strain(f64::NAN).unwrap_err().to_string_kind(),
        "invalidTarget"
    );
    // Rejected target leaves committed state intact.
    assert_eq!(p.apply_strain(0.25).unwrap().stress, 0.25);
}

trait Kind {
    fn to_string_kind(&self) -> &'static str;
}
impl Kind for MaterialProbeError {
    fn to_string_kind(&self) -> &'static str {
        match self {
            MaterialProbeError::InvalidTarget { .. } => "invalidTarget",
            _ => "other",
        }
    }
}

/// Composite materials refer to arena entries by index; the probed material may be any of them, and a
/// `Gap` anywhere in the arena is still rejected.
#[test]
fn composites_resolve_through_the_arena() {
    let config = |material, arena| MaterialProbeConfig {
        material,
        arena,
        initial_strain: None,
    };
    let mut p = MaterialProbe::new(&config(
        MaterialSpec::Parallel {
            children: vec![(0, 1.0), (1, 2.0)],
        },
        vec![
            MaterialSpec::Elastic { e: 10.0 },
            MaterialSpec::Elastic { e: 5.0 },
        ],
    ))
    .unwrap();
    close(&run(&mut p, &[0.1]), &[2.0]);
    let mut p = MaterialProbe::new(&config(
        MaterialSpec::Series {
            children: vec![0, 1],
        },
        vec![
            MaterialSpec::Elastic { e: 10.0 },
            MaterialSpec::Elastic { e: 10.0 },
        ],
    ))
    .unwrap();
    close(&run(&mut p, &[1.0]), &[5.0]);
    let gapped = MaterialProbe::new(&config(
        MaterialSpec::MinMax {
            inner: 0,
            min_strain: -1.0,
            max_strain: 1.0,
        },
        vec![MaterialSpec::Gap { e: 1.0, gap: 0.1 }],
    ));
    assert_eq!(
        gapped.err(),
        Some(MaterialProbeError::UnsupportedMaterial { material: "gap" })
    );
}

/// Steel02 and Concrete02 probe on their closed-form monotonic envelopes.
///
/// Steel02 (`fy = 50`, `E0 = 1000`, `b = 0.01`, `R0 = 15`): on first loading from zero the
/// Menegotto-Pinto curve is `sigma* = b eps* + (1 - b) eps* / (1 + eps*^R0)^(1/R0)` with
/// `eps* = eps / eps_y`, `sigma* = sigma / fy`, `eps_y = fy / E0 = 0.05`. So at `eps = 0.001`
/// (`eps* = 0.02`) the stress is `E0 eps = 1` (the curvature term is ~1e-26); at the yield strain
/// it is `fy (b + (1 - b) / 2^(1/15)) ~ 47.76`; at `4 eps_y` it is within 1e-7 of the hardening
/// asymptote `fy + b E0 (eps - eps_y) = 51.5`. A cyclic history to `+-2 eps_y` passes `fy` in
/// tension, reverses into compression and stays bounded.
///
/// Concrete02 (`fc = -30`, `epsc0 = -0.002`, `ft = 3`, `Ets = 200`): the compression envelope is the
/// Hognestad parabola `fc (2 eta - eta^2)`, `eta = eps / epsc0`, so `-22.5` at `-0.001` and the peak
/// `fc = -30` at `epsc0`; tension cracks at `ft / Ec = 1e-4` (`Ec = 2 fc / epsc0 = 30000`) and
/// softens linearly, `ft - Ets (eps - 1e-4) = 2.92` at `0.0005`.
#[test]
fn steel02_and_concrete02_probe() {
    let steel = || {
        probe(MaterialSpec::Steel02 {
            fy: 50.0,
            e0: 1000.0,
            b: 0.01,
            r0: 15.0,
            cr1: 0.925,
            cr2: 0.15,
            a1: 0.0,
            a2: 1.0,
            a3: 0.0,
            a4: 1.0,
        })
    };
    let (fy, e0, b, r0) = (50.0_f64, 1000.0_f64, 0.01_f64, 15.0_f64);
    let eps_y = fy / e0;
    let menegotto_pinto = |eps: f64| {
        let x = eps / eps_y;
        fy * (b * x + (1.0 - b) * x / (1.0 + x.powf(r0)).powf(1.0 / r0))
    };
    let s = run(&mut steel(), &[0.001, eps_y, 4.0 * eps_y]);
    assert!((s[0] - e0 * 0.001).abs() < 1e-9, "initial slope E0: {s:?}");
    assert!(
        (s[1] - menegotto_pinto(eps_y)).abs() < 1e-9 && (s[1] - 47.76).abs() < 0.01,
        "stress at the yield strain: {s:?}"
    );
    assert!(
        (s[2] - menegotto_pinto(4.0 * eps_y)).abs() < 1e-9
            && (s[2] - (fy + b * e0 * 3.0 * eps_y)).abs() < 1e-6,
        "hardening branch: {s:?}"
    );
    let cyclic = run(&mut steel(), &[0.1, 0.0, -0.1]);
    assert!(cyclic[0] > fy && cyclic[2] < 0.0, "{cyclic:?}");
    assert!(cyclic.iter().all(|s| s.abs() <= 60.0), "{cyclic:?}");

    let concrete = || {
        probe(MaterialSpec::Concrete02 {
            fc: -30.0,
            epsc0: -0.002,
            fcu: -20.0,
            epscu: -0.006,
            rat: 0.1,
            ft: 3.0,
            ets: 200.0,
        })
    };
    close(&run(&mut concrete(), &[-0.001, -0.002]), &[-22.5, -30.0]);
    close(&run(&mut concrete(), &[0.0005]), &[2.92]);
}
