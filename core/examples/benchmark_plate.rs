//! Elastic shell plate benchmark: the same model as `comparison/opensees_plate.py`.
//!
//! A 10 m x 10 m, 200 mm concrete slab (E = 30000 MPa, nu = 0.2) meshed as N x N `Shell4` (MITC4) elements,
//! simply supported on all four edges (uz fixed, plus two corners holding it in plane), with 10 kPa applied
//! as nodal loads (each node takes the area it is tributary to). Units are N and mm. One Newton load step;
//! the timed region is that step (assembly, factorisation and solve).
//!
//! Usage: cargo run --release -p carapace-core --example benchmark_plate -- --n 40 [--json]

use std::env;
use std::time::Instant;

use carapace_core::analysis::{
    Algorithm, AnalysisBuilder, ConstraintHandler, ConvergenceTest, Integrator, TangentStrategy,
};
use carapace_core::model::{Domain3, Element3, Node3, Shell4, ShellSection};

const SIDE: f64 = 10_000.0;
const THICKNESS: f64 = 200.0;
const PRESSURE: f64 = 0.01;

fn main() {
    let args: Vec<String> = env::args().collect();
    let n: usize = args
        .iter()
        .position(|a| a == "--n")
        .map_or(40, |i| args[i + 1].parse().expect("--n must be an integer"));
    let json = args.iter().any(|a| a == "--json");
    assert!(
        n >= 2 && n.is_multiple_of(2),
        "--n must be even (the centre is a node)"
    );

    let mut domain = Domain3::new();
    let mut grid = Vec::new();
    let spacing = SIDE / n as f64;
    for j in 0..=n {
        for i in 0..=n {
            let mut node = Node3::new([i as f64 * spacing, j as f64 * spacing, 0.0]);
            if i == 0 || j == 0 || i == n || j == n {
                node = node.fix(2);
            }
            if i == 0 && j == 0 {
                node = node.fix(0).fix(1);
            }
            if i == n && j == 0 {
                node = node.fix(1);
            }
            grid.push(domain.add_node(node));
        }
    }
    let at = |i: usize, j: usize| j * (n + 1) + i;
    let section = ShellSection::elastic_membrane_plate(30_000.0, 0.2, THICKNESS, 0.0).unwrap();
    for j in 0..n {
        for i in 0..n {
            let nodes = [
                grid[at(i, j)],
                grid[at(i + 1, j)],
                grid[at(i + 1, j + 1)],
                grid[at(i, j + 1)],
            ];
            domain.add_element(Element3::Shell4(Shell4::new(nodes, section.clone())));
        }
    }
    for j in 0..=n {
        for i in 0..=n {
            let edges = [i == 0 || i == n, j == 0 || j == n]
                .iter()
                .filter(|&&e| e)
                .count();
            let share = [1.0, 0.5, 0.25][edges];
            domain.load_node(grid[at(i, j)], 2, -PRESSURE * spacing * spacing * share);
        }
    }
    let mut analysis = AnalysisBuilder::new()
        .constraint_handler(ConstraintHandler::Plain)
        .integrator(Integrator::LoadControl { increment: 1.0 })
        .algorithm(Algorithm::Newton {
            tangent: TangentStrategy::Current,
            line_search: None,
        })
        .test(ConvergenceTest::NormDispIncr {
            tol: 1e-9,
            max_iter: 10,
        })
        .build(domain);

    let start = Instant::now();
    let result = analysis.step().expect("plate converges");
    let solve_ms = start.elapsed().as_secs_f64() * 1000.0;

    let domain = analysis.domain();
    let centre = domain.node(grid[at(n / 2, n / 2)]).displacement[2];
    let norm = grid
        .iter()
        .map(|&id| {
            domain
                .node(id)
                .displacement
                .iter()
                .map(|d| d * d)
                .sum::<f64>()
        })
        .sum::<f64>()
        .sqrt();
    let free_dofs = 6 * (n + 1) * (n + 1) - (4 * n + 3);
    if json {
        println!("{{\"engine\": \"carapace\", \"n\": {n}, \"elements\": {}, \"free_dofs\": {free_dofs}, \"solve_ms\": {solve_ms:.4}, \"iterations\": {}, \"centre_uz\": {centre:.12e}, \"disp_norm\": {norm:.12e}}}", n * n, result.iterations);
    } else {
        println!("{n}x{n} Shell4 plate: {free_dofs} free DOFs, solve {solve_ms:.1} ms, {} iterations, centre uz {centre:.6e} mm", result.iterations);
    }
}
