//! `ShellT3` (the shear-deformable ANDeS/MITC3 triangle) against OpenSees `ASDShellT3` (default 3-point rule) and
//! closed-form checks. OpenSees references are from OpenSeesPy 3.8.0 (`ASDShellT3` + `ElasticMembranePlateSection`)
//! on the exact models built here; the tolerance is 1e-8 relative to the largest value. `ASDShellT3` takes no
//! element loads (no self-weight, no surface load), so the loads are checked against closed forms.

use carapace_core::analysis::{
    Algorithm, Analysis, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator,
};
use carapace_core::model::{
    Domain3, Element3, Element3Id, ElementLoad3, Node3, Node3Id, Shell3, Shell4, ShellModifiers,
    ShellSection, ShellT3, ShellT3Integration,
};

type A = Analysis<3, 6, Node3Id, Element3>;
/// Eight strain or resultant components at each of the three Gauss points.
type Points = [Point; 3];
/// Eight strain or resultant components at one Gauss point.
type Point = [f64; 8];

fn solve(domain: Domain3) -> A {
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Linear)
        .test(ConvergenceTest::NormUnbalance {
            tol: 1e-9,
            max_iter: 5,
        })
        .build(domain);
    analysis.step().expect("linear solve");
    analysis
}

fn check(name: &str, got: &[f64], want: &[f64], scale: f64) {
    assert_eq!(got.len(), want.len(), "{name}: length");
    for (i, (g, w)) in got.iter().zip(want).enumerate() {
        assert!(
            (g - w).abs() <= 1e-8 * scale,
            "{name}[{i}]: got {g}, want {w}"
        );
    }
}

/// Three distorted triangles on the tilted plane `z = 0.3 x + 0.1 y`, nodes 1 and 4 clamped, point loads on
/// nodes 3 and 5 (the `Shell3` patch of `shell3.rs`), with an optional user local x axis and the integration rule on
/// every triangle.
fn patch(
    local_x: Option<[f64; 3]>,
    integration: ShellT3Integration,
) -> (A, Vec<Node3Id>, Vec<Element3Id>) {
    let mut domain = Domain3::new();
    let xy = [(0.0, 0.0), (2.0, 0.2), (2.3, 1.7), (-0.1, 1.4), (4.2, 0.1)];
    let ids: Vec<Node3Id> = xy
        .iter()
        .enumerate()
        .map(|(i, &(x, y))| {
            let node = Node3::new([x, y, 0.3 * x + 0.1 * y]);
            domain.add_node(if i == 0 || i == 3 {
                (0..6).fold(node, |n, d| n.fix(d))
            } else {
                node
            })
        })
        .collect();
    let section = ShellSection::elastic_membrane_plate(3e4, 0.25, 0.4, 2e-3).unwrap();
    let elements: Vec<Element3Id> = [[0, 1, 2], [0, 2, 3], [1, 4, 2]]
        .iter()
        .map(|t| {
            let shell = ShellT3::new([ids[t[0]], ids[t[1]], ids[t[2]]], section.clone())
                .with_integration(integration);
            domain.add_element(Element3::ShellT3(match local_x {
                Some(v) => shell.with_local_x(v),
                None => shell,
            }))
        })
        .collect();
    for (dof, v) in [1.0, -2.0, 3.0, 0.5, -0.7, 0.2].into_iter().enumerate() {
        domain.load_node(ids[4], dof, v);
    }
    for (dof, v) in [-0.5, 1.5, -4.0, 0.1, 0.3, -0.9].into_iter().enumerate() {
        domain.load_node(ids[2], dof, v);
    }
    (solve(domain), ids, elements)
}

/// Displacements, clamp reactions, and the first triangle's three Gauss-point strains and resultants (membrane,
/// bending and the stabilized MITC3 shear) for two distorted, tilted triangles under point loads.
#[test]
fn triangle_patch_matches_opensees() {
    let (analysis, ids, elements) = patch(None, ShellT3Integration::Full);
    let domain = analysis.domain();
    let u: Vec<f64> = [2, 3, 5]
        .iter()
        .flat_map(|&n| domain.node(ids[n - 1]).displacement)
        .collect();
    #[rustfmt::skip]
    let want_u = [
        -0.014866667659308613, -0.006497609240595434, 0.045993095360450764, -0.019251263855188022, -0.043400395083203855, -0.012037279573817639,
        -0.004745603699896815, -0.004539152460390692, 0.021087277545797683, -0.03110033132107992, -0.03693394059324752, -0.014987060301322793,
        -0.0691970979752536, -0.03346605783328138, 0.22106066333183774, -0.03140836518421958, -0.10729246296831074, -0.026657165233709628,
    ];
    check("u", &u, &want_u, 0.23);
    let r: Vec<f64> = [1, 4]
        .iter()
        .flat_map(|&n| (0..6).map(move |d| (n, d)))
        .map(|(n, d)| domain.reaction(ids[n - 1], d, 1.0).unwrap())
        .collect();
    #[rustfmt::skip]
    let want_r = [
        3.5703149512251406, -0.2886871531770583, -5.188671978130127, -3.6390002871796128, 4.950501965894212, -1.3580100254997398,
        -4.07031495122517, 0.7886871531770981, 6.188671978130191, -0.28838489535321954, -2.161634519072676, 0.6384378091023608,
    ];
    check("reaction", &r, &want_r, 6.2);
    #[rustfmt::skip]
    let stresses = [
        [-2.7455833681745476, 0.32433922387768677, -0.7673718281424577, -3.2097200297360953, -0.21712125768981771, 1.5527762029957144, 3.5284957470172222, -0.22321445035311738],
        [-0.0302859735441256, 1.7026884559708477, -1.2182540660724808, -3.2097200297360953, -0.21712125768981771, 1.5527762029957144, 3.7799640315262324, -0.6695699234863249],
        [-6.053204626843804, -1.3931111802883087, 0.4042281989061921, -3.2097200297360953, -0.21712125768981771, 1.5527762029957144, 3.5284957470172196, -0.5840372149753668],
    ];
    #[rustfmt::skip]
    let strains = [
        [-0.0002355556811786641, 8.42279221601103e-05, -0.00015986913086301203, 0.019721498220710253, -0.003658179685901288, -0.024262128171808037, 0.0008821239367543056, -5.5803612588279346e-05],
        [-3.799650729473646e-05, 0.0001425216624464066, -0.0002538029304317668, 0.019721498220710253, -0.003658179685901288, -0.024262128171808037, 0.0009449910078815581, -0.00016739248087158123],
        [-0.00047541056931431054, 1.0015831368553527e-05, 8.421420810545669e-05, 0.019721498220710253, -0.003658179685901288, -0.024262128171808037, 0.0008821239367543049, -0.0001460093037438417],
    ];
    let responses = domain.element_shell_responses(elements[0]).unwrap();
    assert_eq!(responses.len(), 3);
    for (g, response) in responses.iter().enumerate() {
        check(
            &format!("resultant {g}"),
            &response.resultant,
            &stresses[g],
            6.1,
        );
        check(&format!("strain {g}"), &response.strain, &strains[g], 0.025);
    }
}

/// A user local x axis (OpenSees `-local`) only rotates the recorded strains and resultants: the displacements are
/// unchanged, and the Gauss-point values of the first two triangles match OpenSees' `ASDShellT3 ... -local` for an
/// axis in the plane's direction of global X and for an oblique one that must be projected onto the plane.
#[test]
fn local_x_axis_matches_opensees() {
    #[rustfmt::skip]
    let cases: [([f64; 3], Points, Points, Points); 2] = [
        (
            [1.0, 0.0, 0.0],
            [
                [-2.5096751608897065, 0.0884310165928186, -1.1213504249594737, -3.5456860657475477, 0.11884477832160789, 1.1370264783282291, 3.528955115210398, 0.2158303092601342],
                [0.29598846036887416, 1.3764140220578704, -1.3939559585053813, -3.5456860657475477, 0.11884477832160789, 1.1370264783282291, 3.833806032109093, -0.19591648790511806],
                [-6.081047669724167, -1.3652681374080722, -0.18131194140394996, -3.5456860657475477, 0.11884477832160789, 1.1370264783282291, 3.5736756864463737, -0.1422103839270276],
            ],
            [
                [-0.0002109819095864926, 5.96541505679371e-05, -0.000233614671866557, 0.022346232877049683, -0.0062829143422405915, -0.01776603872387858, 0.0008822387788025995, 5.3957577315033546e-05],
                [-4.009587095466116e-06, 0.00010853474224713766, -0.0002904074913552878, 0.022346232877049683, -0.0062829143422405915, -0.01776603872387858, 0.0009584515080272733, -4.897912197627951e-05],
                [-0.00047831088628101236, 1.2916148335247456e-05, -3.7773321125822906e-05, 0.022346232877049683, -0.0062829143422405915, -0.01776603872387858, 0.0008934189216115935, -3.55525959817569e-05],
            ],
            [
                [5.476658650787517, 1.7866764062041236, -0.29547392301763004, -2.535915213880952, -0.47892773805724365, 0.7625441220621884, -14.279504406195159, 12.92301647496174],
                [2.6658508309844096, 0.6631986541535305, 0.05676741916465423, -2.535915213880952, -0.47892773805724365, 0.7625441220621884, -6.5263002683038165, 13.499319033536503],
                [0.5766364870107834, -0.3996604551090323, -0.21456292194394988, -2.535915213880952, -0.47892773805724365, 0.7625441220621884, -4.465739281975497, -0.331942372257756],
            ],
        ),
        (
            [0.3, 1.0, 0.5],
            [
                [-0.9962949875870526, -1.424949156709875, 1.702653694603891, 0.4088741057921672, -3.835715393218306, 0.3819565229524079, 1.466846763420747, -3.2169034023746073],
                [0.3043218570344427, 1.3680806253920779, 1.3971568929528808, 0.4088741057921672, -3.835715393218306, 0.3819565229524079, 1.1917891585576879, -3.6491218893887147],
                [-2.0929576672265764, -5.353358139905685, 1.7131740597168745, 0.4088741057921672, -3.835715393218306, 0.3819565229524079, 1.1486497445976518, -3.3870319557737805],
            ],
            [
                [-5.333814153413199e-05, -9.7989617484426e-05, 0.00035471951970914397, -0.008548768463104647, 0.02461208699791467, -0.005968070671131373, 0.00036671169085518673, -0.0008042258505936518],
                [-3.141524942798068e-06, 0.0001076666800944556, 0.0002910743526985168, -0.008548768463104647, 0.02461208699791467, -0.005968070671131373, 0.00029794728963942194, -0.0009122804723471786],
                [-6.288484435417958e-05, -0.00040250989359158674, 0.00035691126244101555, -0.008548768463104647, 0.02461208699791467, -0.005968070671131373, 0.00028716243614941296, -0.0008467579889434451],
            ],
            [
                [2.063295162355452, 5.20003989463607, -1.0156304454110747, -0.23291211183741256, -2.7819308401009586, 0.12206059051163609, 6.943520288422855, 17.96374479063184],
                [0.9586836827401496, 2.3703658023977, -0.7125060515390144, -0.23291211183741256, -2.7819308401009586, 0.12206059051163609, 10.261547365343592, 10.932742347191851],
                [-0.41777612051761515, 0.5947521524193287, -0.16740012364718035, -0.23291211183741256, -2.7819308401009586, 0.12206059051163609, -1.9111381040061917, 4.049761007824282],
            ],
        ),
    ];
    let (plain, plain_ids, _) = patch(None, ShellT3Integration::Full);
    for (local_x, stresses, strains, stresses2) in cases {
        let (analysis, ids, elements) = patch(Some(local_x), ShellT3Integration::Full);
        let domain = analysis.domain();
        for (&a, &b) in ids.iter().zip(&plain_ids) {
            let want = plain.domain().node(b).displacement;
            check("u", &domain.node(a).displacement, &want, 0.23);
        }
        let first = domain.element_shell_responses(elements[0]).unwrap();
        let second = domain.element_shell_responses(elements[1]).unwrap();
        for g in 0..3 {
            check(
                &format!("resultant {g}"),
                &first[g].resultant,
                &stresses[g],
                6.1,
            );
            check(&format!("strain {g}"), &first[g].strain, &strains[g], 0.025);
            check(
                &format!("second resultant {g}"),
                &second[g].resultant,
                &stresses2[g],
                18.0,
            );
        }
    }
}

/// The reduced rule (OpenSees `-reducedIntegration`: one centroid point with the drilling penalty and drilling-curvature
/// stabilization) matches OpenSees: displacements, clamp reactions and the first triangle's strains and resultants,
/// which repeat the one point three times. With `-local` along an oblique vector only the recorded values rotate.
#[test]
fn reduced_integration_matches_opensees() {
    #[rustfmt::skip]
    let u = [
        -0.01588907859703526, -0.007222437026557001, 0.04830391019842874, -0.02564091113524342, -0.04367352138673156, -0.014820460730846292,
        -0.00249826631828009, -0.004679000193357288, 0.01525205626528587, -0.03856387099314511, -0.035443225034218394, -0.017800460647443412,
        -0.0720779394811596, -0.04038796363164464, 0.22266124271222051, -0.027923550624275824, -0.10935072078732626, -0.03128083560353511,
    ];
    #[rustfmt::skip]
    let r = [
        4.91134094040247, 0.33315159232528513, -6.103024752381429, -4.061225793393709, 4.173845995520541, -2.0551917594663953,
        -5.4113409404024075, 0.1668484076746387, 7.103024752381465, -1.2146555350960802, -1.3289009673144838, -0.6040007163298323,
    ];
    #[rustfmt::skip]
    let cases: [(Option<[f64; 3]>, Point, Point); 2] = [
        (
            None,
            [-3.526694120263288, -0.5997912200819469, -0.8855587637763631, -3.2070978028105435, -0.3014373567417471, 1.8419468355501543, 4.97118161347486, 0.7302013167528796],
            [-0.00028139552627023343, 2.3490192498656264e-05, -0.00018449140912007566, 0.019573365397656913, -0.003127106837255554, -0.02878041930547116, 0.001242795403368715, 0.0001825503291882199],
        ),
        (
            Some([0.3, 1.0, 0.5]),
            [-1.9869146458100528, -2.139570694535112, 1.7088237192790334, 0.5843604382213143, -4.092895597773675, 0.18521013847148882, 2.987859759473274, -4.039620607787197],
            [-0.00012100183101468957, -0.00013690350275688323, 0.0003560049415164653, -0.010047402110404582, 0.026493660670806274, -0.0028939084136170128, 0.0007469649398683185, -0.0010099051519467993],
        ),
    ];
    for (local_x, stress, strain) in cases {
        let (analysis, ids, elements) = patch(local_x, ShellT3Integration::Reduced);
        let domain = analysis.domain();
        let got: Vec<f64> = [2, 3, 5]
            .iter()
            .flat_map(|&n| domain.node(ids[n - 1]).displacement)
            .collect();
        check("u", &got, &u, 0.23);
        let reactions: Vec<f64> = [1, 4]
            .iter()
            .flat_map(|&n| (0..6).map(move |d| (n, d)))
            .map(|(n, d)| domain.reaction(ids[n - 1], d, 1.0).unwrap())
            .collect();
        check("reaction", &reactions, &r, 7.2);
        let responses = domain.element_shell_responses(elements[0]).unwrap();
        assert_eq!(responses.len(), 3);
        for (g, response) in responses.iter().enumerate() {
            check(&format!("resultant {g}"), &response.resultant, &stress, 5.0);
            check(&format!("strain {g}"), &response.strain, &strain, 0.03);
        }
    }
}

/// The reduced rule is a different element: on the thin simply supported plate it stays free of locking (within 1 %
/// of the full rule).
#[test]
fn reduced_integration_does_not_lock() {
    let full = plate(1e-3, 16, shell_t3);
    let reduced = plate(1e-3, 16, |nodes, section| {
        Element3::ShellT3(
            ShellT3::new(nodes, section).with_integration(ShellT3Integration::Reduced),
        )
    });
    assert!((reduced / full - 1.0).abs() < 1e-2, "{reduced} vs {full}");
}

/// A local x axis that is zero or parallel to the shell normal fails validation.
#[test]
fn invalid_local_x_axis_is_a_model_error() {
    for local_x in [[0.0, 0.0, 0.0], [-0.3, -0.1, 1.0], [f64::NAN, 0.0, 0.0]] {
        let mut domain = Domain3::new();
        let ids = [[0.0, 0.0, 0.0], [2.0, 0.2, 0.62], [2.3, 1.7, 0.86]]
            .map(|c| domain.add_node((0..6).fold(Node3::new(c), |n, d| n.fix(d))));
        let section = ShellSection::elastic_membrane_plate(3e4, 0.25, 0.4, 0.0).unwrap();
        domain.add_element(Element3::ShellT3(
            ShellT3::new(ids, section).with_local_x(local_x),
        ));
        assert!(domain.validate().is_err(), "{local_x:?}");
    }
}

/// A simply supported `n x n` square plate (`a = 1`, `E = 1e4`, `nu = 0.3`) of triangles, `w` fixed on the edges and
/// the rotations free, under a unit pressure lumped to the nodes. Returns the centre deflection.
fn plate(h: f64, n: usize, element: fn([Node3Id; 3], ShellSection) -> Element3) -> f64 {
    let mut domain = Domain3::new();
    let section = ShellSection::elastic_membrane_plate(1e4, 0.3, h, 0.0).unwrap();
    let step = 1.0 / n as f64;
    let mut ids = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let mut node = Node3::new([i as f64 * step, j as f64 * step, 0.0]);
            if i == 0 || i == n || j == 0 || j == n {
                node = node.fix(2);
            }
            if (i, j) == (0, 0) {
                node = node.fix(0).fix(1).fix(5);
            }
            if (i, j) == (n, 0) {
                node = node.fix(1);
            }
            ids.push(domain.add_node(node));
        }
    }
    let at = |i: usize, j: usize| ids[i * (n + 1) + j];
    for i in 0..n {
        for j in 0..n {
            let q = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
            domain.add_element(element([q[0], q[1], q[2]], section.clone()));
            domain.add_element(element([q[0], q[2], q[3]], section.clone()));
        }
    }
    for i in 0..=n {
        for j in 0..=n {
            let edge = |k: usize| if k == 0 || k == n { 0.5 } else { 1.0 };
            domain.load_node(at(i, j), 2, -step * step * edge(i) * edge(j));
        }
    }
    let analysis = solve(domain);
    -analysis.domain().node(at(n / 2, n / 2)).displacement[2]
}

fn shell_t3(nodes: [Node3Id; 3], section: ShellSection) -> Element3 {
    Element3::ShellT3(ShellT3::new(nodes, section))
}

fn shell3(nodes: [Node3Id; 3], section: ShellSection) -> Element3 {
    Element3::Shell3(Shell3::new(nodes, section))
}

/// A thick (`a / h = 5`) simply supported plate, 8x8 cells of two triangles: the centre deflection matches OpenSees,
/// and transverse shear makes it about 30 % larger than the Kirchhoff `Shell3`.
#[test]
fn thick_plate_matches_opensees_and_includes_shear() {
    let w = plate(0.2, 8, shell_t3);
    check("w", &[w], &[0.0007137443883370707], 7.2e-4);
    let kirchhoff = plate(0.2, 8, shell3);
    assert!(w / kirchhoff > 1.25, "{w} vs {kirchhoff}");
}

/// A thin (`a / h = 1000`) simply supported plate, 16x16 cells: no shear locking. The centre deflection matches
/// OpenSees and is within 0.3 % of the thin-plate Navier value `0.004062 p a^4 / D`.
#[test]
fn thin_plate_does_not_lock() {
    let h = 1e-3;
    let w = plate(h, 16, shell_t3);
    check("w", &[w], &[4426.606950969928], 4427.0);
    let d = 1e4 * h.powi(3) / 12.0 / (1.0 - 0.3 * 0.3);
    let navier = 0.004062 / d;
    assert!((w / navier - 1.0).abs() < 3e-3, "{w} vs {navier}");
}

/// A simply supported unit square plate (`a / h = 100`, `E = 1e4`, `nu = 0.3`) meshed by `carapace-areamesh`
/// at size 1/12 and solved under a unit pressure lumped by tributary area: `free` (an unstructured mesh of
/// `ShellT3`) and `grid` (`Shell4`, MITC4) both give a centre deflection within 2 % of the Navier thin-plate value
/// `0.004062 p a^4 / D`, and within 2 % of each other.
#[test]
fn area_meshed_plate_free_t3_and_grid_mitc4() {
    use carapace_areamesh::{mesh_areas, Area, AreaMeshInput, Method};
    let h = 0.01;
    let section = ShellSection::elastic_membrane_plate(1e4, 0.3, h, 0.0).unwrap();
    let centre = |method: Method| {
        let mut points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        points.push([0.5, 0.5, 0.0]);
        let out = mesh_areas(&AreaMeshInput {
            points: points.clone(),
            areas: vec![Area {
                outline: vec![0, 1, 2, 3],
                size: 1.0 / 12.0,
                method,
                ..Default::default()
            }],
            tolerance: 1e-5,
            ..Default::default()
        })
        .unwrap();
        assert!(out.problems.is_empty(), "{:?}", out.problems);
        points.extend(&out.nodes);
        let mut domain = Domain3::new();
        let ids: Vec<Node3Id> = points
            .iter()
            .map(|&x| {
                let mut node = Node3::new(x);
                let edge = |v: f64| v.abs() < 1e-9 || (v - 1.0).abs() < 1e-9;
                if edge(x[0]) || edge(x[1]) {
                    node = node.fix(2);
                }
                if x == [0.0, 0.0, 0.0] {
                    node = node.fix(0).fix(1).fix(5);
                }
                if x == [1.0, 0.0, 0.0] {
                    node = node.fix(1);
                }
                domain.add_node(node)
            })
            .collect();
        let mut load = vec![0.0; points.len()];
        for s in &out.shells {
            let c: Vec<usize> = s.corners.iter().map(|&c| c as usize).collect();
            let n = c.len();
            let area = (0..n)
                .map(|k| {
                    let (p, q) = (points[c[k]], points[c[(k + 1) % n]]);
                    p[0] * q[1] - q[0] * p[1]
                })
                .sum::<f64>()
                / 2.0;
            for &k in &c {
                load[k] += area / n as f64;
            }
            let element = match n {
                3 => Element3::ShellT3(ShellT3::new(
                    [ids[c[0]], ids[c[1]], ids[c[2]]],
                    section.clone(),
                )),
                _ => Element3::Shell4(Shell4::new(
                    [ids[c[0]], ids[c[1]], ids[c[2]], ids[c[3]]],
                    section.clone(),
                )),
            };
            domain.add_element(element);
        }
        for (k, &f) in load.iter().enumerate() {
            if f != 0.0 {
                domain.load_node(ids[k], 2, -f);
            }
        }
        let shells = out
            .shells
            .iter()
            .map(|s| s.corners.len())
            .collect::<Vec<_>>();
        assert!(shells
            .iter()
            .all(|&n| n == if method == Method::Free { 3 } else { 4 }));
        let analysis = solve(domain);
        -analysis.domain().node(ids[4]).displacement[2]
    };
    let navier = 0.004062 / (1e4 * h.powi(3) / 12.0 / (1.0 - 0.3 * 0.3));
    let (free, grid) = (centre(Method::Free), centre(Method::Grid));
    assert!(
        (free / navier - 1.0).abs() < 0.02,
        "free {free} vs Navier {navier}"
    );
    assert!(
        (grid / navier - 1.0).abs() < 0.02,
        "grid {grid} vs Navier {navier}"
    );
    assert!(
        (free / grid - 1.0).abs() < 0.02,
        "free {free} vs grid {grid}"
    );
}

/// Constant-strain and constant-curvature patch test: an irregular flat mesh whose boundary nodes are held at an
/// exact field (linear membrane displacements with the matching rigid drilling rotation, quadratic `w` with
/// `theta_x = w,y` and `theta_y = -w,x`) reproduces the field at the interior nodes, with the field's membrane strain
/// and curvature (rotated into each triangle's local axes, `e1` along its first edge) and zero transverse shear at
/// every Gauss point (tolerance 1e-10).
#[test]
fn patch_test_is_exact_on_an_irregular_mesh() {
    let (ex, ey, gxy, rot) = (1e-3, -4e-4, 6e-4, 2e-4);
    let (kx, ky, kxy) = (2e-3, -1e-3, 5e-4);
    let field = |x: f64, y: f64| {
        let w = 0.5 * kx * x * x + 0.5 * ky * y * y + kxy * x * y;
        let (wx, wy) = (kx * x + kxy * y, ky * y + kxy * x);
        [
            ex * x + (0.5 * gxy - rot) * y,
            ey * y + (0.5 * gxy + rot) * x,
            w,
            wy,
            -wx,
            rot,
        ]
    };
    let n = 3;
    let mut domain = Domain3::new();
    let mut ids = Vec::new();
    let mut coords = Vec::new();
    let mut interior = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let boundary = i == 0 || i == n || j == 0 || j == n;
            let (mut x, mut y) = (i as f64, j as f64 * 0.8);
            if !boundary {
                x += 0.13 * (i as f64 - 1.4) + 0.07 * j as f64;
                y += 0.11 * (j as f64 - 1.6) - 0.05 * i as f64;
            }
            let mut node = Node3::new([x, y, 0.0]);
            if boundary {
                node.displacement = field(x, y);
                node = (0..6).fold(node, |n, d| n.fix(d));
            }
            let id = domain.add_node(node);
            coords.push([x, y]);
            if !boundary {
                interior.push((id, [x, y]));
            }
            ids.push(id);
        }
    }
    let section = ShellSection::elastic_membrane_plate(3e4, 0.2, 0.3, 0.0).unwrap();
    let at = |i: usize, j: usize| i * (n + 1) + j;
    let mut elements = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let q = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
            let pairs = if (i + j) % 2 == 0 {
                [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
            } else {
                [[q[0], q[1], q[3]], [q[1], q[2], q[3]]]
            };
            for t in pairs {
                let e = domain.add_element(shell_t3(t.map(|k| ids[k]), section.clone()));
                let (a, b) = (coords[t[0]], coords[t[1]]);
                elements.push((e, (b[1] - a[1]).atan2(b[0] - a[0])));
            }
        }
    }
    let analysis = solve(domain);
    let domain = analysis.domain();
    for (id, [x, y]) in interior {
        check(
            "interior",
            &domain.node(id).displacement,
            &field(x, y),
            1e-2,
        );
    }
    // A strain `(xx, yy, engineering xy)` in axes rotated by `angle`.
    let rotate = |[xx, yy, xy]: [f64; 3], angle: f64| {
        let (s, c) = angle.sin_cos();
        [
            xx * c * c + yy * s * s + xy * c * s,
            xx * s * s + yy * c * c - xy * c * s,
            2.0 * (yy - xx) * c * s + xy * (c * c - s * s),
        ]
    };
    for (e, angle) in elements {
        let [m0, m1, m2] = rotate([ex, ey, gxy], angle);
        let [k0, k1, k2] = rotate([kx, ky, 2.0 * kxy], angle);
        let want = [m0, m1, m2, k0, k1, k2, 0.0, 0.0];
        for response in domain.element_shell_responses(e).unwrap() {
            check("strain", &response.strain, &want, 1e-2);
        }
    }
}

/// A pressure is a consistent load: the clamp reactions sum to `-p A e3`; a body acceleration loads `rho h A b`.
#[test]
fn pressure_and_body_resultants() {
    let corners = [[0.0, 0.0, 0.0], [2.0, 0.3, 0.6], [0.4, 1.5, 0.5]];
    let (rho, h, p, b) = (2.5, 0.3, 1.7, [0.4, -0.2, -9.81]);
    let mut domain = Domain3::new();
    let ids = corners.map(|c| domain.add_node((0..6).fold(Node3::new(c), |n, d| n.fix(d))));
    let section = ShellSection::elastic_membrane_plate(3e4, 0.2, h, rho).unwrap();
    let e = domain.add_element(shell_t3(ids, section));
    let pattern = domain.default_pattern();
    domain.add_element_load(pattern, e, ElementLoad3::pressure(p));
    domain.add_element_load(pattern, e, ElementLoad3::body(b[0], b[1], b[2]));
    let analysis = solve(domain);
    let v = |i: usize, j: usize| {
        let c = |k: usize| corners[j][k] - corners[0][k];
        [c(0), c(1), c(2)][i]
    };
    let (a1, a2) = ([v(0, 1), v(1, 1), v(2, 1)], [v(0, 2), v(1, 2), v(2, 2)]);
    let cross = [
        a1[1] * a2[2] - a1[2] * a2[1],
        a1[2] * a2[0] - a1[0] * a2[2],
        a1[0] * a2[1] - a1[1] * a2[0],
    ];
    let norm = (cross[0].powi(2) + cross[1].powi(2) + cross[2].powi(2)).sqrt();
    let area = 0.5 * norm;
    for d in 0..3 {
        let total: f64 = ids
            .iter()
            .map(|&id| analysis.domain().reaction(id, d, 1.0).unwrap())
            .sum();
        let want = -(p * area * cross[d] / norm + rho * h * area * b[d]);
        check(&format!("reaction {d}"), &[total], &[want], 10.0);
    }
}

/// Stiffness modifiers: equal factors `c` on all eight terms equal scaling `E` by `c` (the shear stabilization
/// depends only on the thickness), and `v13`/`v23` act on the transverse shear.
#[test]
fn modifiers_scale_the_response() {
    let run = |e: f64, k: ShellModifiers| {
        let mut domain = Domain3::new();
        let xy = [(0.0, 0.0), (2.0, 0.2), (2.3, 1.7), (-0.1, 1.4)];
        let ids: Vec<Node3Id> = xy
            .iter()
            .enumerate()
            .map(|(i, &(x, y))| {
                let node = Node3::new([x, y, 0.3 * x]);
                domain.add_node(if i % 3 == 0 {
                    (0..6).fold(node, |n, d| n.fix(d))
                } else {
                    node
                })
            })
            .collect();
        let section = ShellSection::elastic_membrane_plate_modified(e, 0.25, 0.8, 0.0, k).unwrap();
        for t in [[0, 1, 2], [0, 2, 3]] {
            domain.add_element(shell_t3([ids[t[0]], ids[t[1]], ids[t[2]]], section.clone()));
        }
        for (dof, v) in [0.3, -0.2, 1.0, 0.1, -0.2, 0.05].into_iter().enumerate() {
            domain.load_node(ids[2], dof, v);
        }
        let analysis = solve(domain);
        analysis.domain().node(ids[2]).displacement
    };
    let c = 0.35;
    let uniform = ShellModifiers {
        f11: c,
        f22: c,
        f12: c,
        m11: c,
        m22: c,
        m12: c,
        v13: c,
        v23: c,
    };
    check(
        "uniform",
        &run(3e4, uniform),
        &run(3e4 * c, ShellModifiers::default()),
        1e-2,
    );
    let soft_shear = ShellModifiers {
        v13: 0.2,
        v23: 0.2,
        ..ShellModifiers::default()
    };
    let (stiff, soft) = (run(3e4, ShellModifiers::default()), run(3e4, soft_shear));
    assert!(
        soft[2].abs() > 1.01 * stiff[2].abs(),
        "{soft:?} vs {stiff:?}"
    );
}
