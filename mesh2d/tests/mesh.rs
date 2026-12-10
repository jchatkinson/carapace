//! mesh2d: structural checks on meshes of simple and CalcsApp-like inputs. Every mesh passes `common::check`
//! (counter-clockwise triangles, symmetric neighbours, each input segment a chain of element edges, constrained
//! Delaunay, minimum angle met or the shortfall counted, total area equal to the domain area to 1e-9 relative).

mod common;
use common::*;

use carapace_mesh2d::{
    triangulate, MeshError, MeshOptions, Order, Placement, Pslg, Region, SegmentSplitting,
    SizeSource,
};

fn opts() -> MeshOptions {
    MeshOptions::default()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

/// A square with no refinement is two triangles (Triangle's `p`).
#[test]
fn square_cdt_only() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 1.0, 1.0));
    let o = MeshOptions {
        min_angle: 0.0,
        smoothing: 0,
        ..opts()
    };
    let m = run("square_cdt", &g, &o);
    assert_eq!(m.triangles.len(), 6);
    assert_eq!(
        m.segment_nodes,
        vec![vec![0, 1], vec![1, 2], vec![2, 3], vec![3, 0]]
    );
}

/// A rectangle meshed to a size: area preserved, minimum angle met, median edge length near the target.
#[test]
fn rectangle_to_size_both_placements() {
    for placement in [Placement::Frontal, Placement::OffCentre] {
        let mut g = Pslg::default();
        polygon(&mut g, &rect(0.0, 0.0, 10.0, 4.0));
        let o = MeshOptions {
            size: Some(0.5),
            placement,
            ..opts()
        };
        let m = run(&format!("rect_{placement:?}"), &g, &o);
        let a = check(&m, &g, &o);
        assert!(close(a, 40.0), "area {a}");
        assert_eq!(m.quality.below_min_angle, 0);
        let r = m.quality.median_edge_ratio.unwrap();
        assert!(
            (0.8..1.2).contains(&r),
            "{placement:?}: median edge ratio {r}"
        );
        eprintln!("{placement:?}: {:?}", m.quality);
    }
}

/// Holes, regions with attributes and a regional size.
#[test]
fn hole_and_regions() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 10.0, 10.0));
    polygon(&mut g, &circle(3.0, 3.0, 1.0, 24));
    polygon(&mut g, &rect(6.0, 6.0, 9.0, 9.0));
    g.holes.push([3.0, 3.0]);
    g.regions.push(region(1.0, 9.0, 1));
    g.regions.push(Region {
        size: Some(0.2),
        ..region(7.0, 7.0, 2)
    });
    let o = MeshOptions {
        size: Some(1.0),
        ..opts()
    };
    let m = run("hole_regions", &g, &o);
    let a = check(&m, &g, &o);
    let hole = poly_area(&circle(3.0, 3.0, 1.0, 24));
    assert!(close(a, 100.0 - hole), "area {a}");
    assert!(m.triangle_attributes.iter().all(|&x| x == 1 || x == 2));
    // No triangle inside the hole.
    assert!(!inside_any(&m, [3.0, 3.0]));
    // The fine region has smaller triangles.
    let mean_area = |attr: i32| {
        let (mut s, mut n) = (0.0, 0);
        for t in 0..m.triangle_attributes.len() {
            if m.triangle_attributes[t] == attr {
                let c = &m.triangles[3 * t..3 * t + 3];
                let p = |i: u32| m.points[i as usize];
                let (a, b, cc) = (p(c[0]), p(c[1]), p(c[2]));
                s += ((b[0] - a[0]) * (cc[1] - a[1]) - (b[1] - a[1]) * (cc[0] - a[0])) / 2.0;
                n += 1;
            }
        }
        s / n as f64
    };
    assert!(
        mean_area(2) < 0.25 * mean_area(1),
        "{} vs {}",
        mean_area(2),
        mean_area(1)
    );
}

/// Triangle's area bound (`a`), global and regional (`A`), without a size field.
#[test]
fn area_bounds() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 4.0, 2.0));
    g.segments.push([1, 3]); // a diagonal splits it into two regions
    g.regions.push(Region {
        max_area: Some(0.01),
        ..region(3.5, 0.3, 5)
    });
    g.regions.push(region(0.5, 1.5, 6));
    let o = MeshOptions {
        max_area: Some(0.1),
        ..opts()
    };
    let m = run("area_bounds", &g, &o);
    for t in 0..m.triangle_attributes.len() {
        let c = &m.triangles[3 * t..3 * t + 3];
        let p = |i: u32| m.points[i as usize];
        let (a, b, cc) = (p(c[0]), p(c[1]), p(c[2]));
        let ar = ((b[0] - a[0]) * (cc[1] - a[1]) - (b[1] - a[1]) * (cc[0] - a[0])) / 2.0;
        let bound = if m.triangle_attributes[t] == 5 {
            0.01
        } else {
            0.1
        };
        assert!(
            ar <= bound * (1.0 + 1e-9),
            "triangle {t} area {ar} > {bound}"
        );
    }
}

/// Crossing segments and a point on a segment are split; overlapping outlines need no pre-splitting.
#[test]
fn crossings_and_points_on_segments() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 10.0, 10.0));
    polygon(
        &mut g,
        &rect(2.0, 2.0, 12.0, 6.0)
            .into_iter()
            .map(|p| [p[0].min(10.0), p[1]])
            .collect::<Vec<_>>(),
    );
    g.points.push([5.0, 0.0]); // on the bottom edge
    let o = MeshOptions {
        size: Some(1.0),
        ..opts()
    };
    let m = run("crossings", &g, &o);
    assert!(close(check(&m, &g, &o), 100.0));
    assert!(
        m.preprocessing.crossings == 0,
        "the overlap ends exactly on the outline: {:?}",
        m.preprocessing
    );
    // A true X crossing.
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 4.0, 4.0));
    g.points
        .extend([[1.0, 1.0], [3.0, 3.0], [1.0, 3.0], [3.0, 1.0]]);
    g.segments.extend([[4, 5], [6, 7]]);
    let m = run("x_crossing", &g, &o);
    assert_eq!(m.preprocessing.crossings, 1);
    let centre = m.points.iter().position(|p| p == &[2.0, 2.0]).unwrap() as u32;
    assert!(m.segment_nodes[4].contains(&centre) && m.segment_nodes[5].contains(&centre));
}

/// `KeepAll` (Triangle's `YY`) adds no point on any segment; `KeepBoundary` (`Y`) none on the boundary.
#[test]
fn segment_splitting_modes() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 4.0, 4.0));
    g.points.extend([[1.0, 2.0], [3.0, 2.0]]);
    g.segments.push([4, 5]);
    for mode in [SegmentSplitting::KeepAll, SegmentSplitting::KeepBoundary] {
        let o = MeshOptions {
            max_area: Some(0.05),
            segment_splitting: mode,
            ..opts()
        };
        let m = run(&format!("split_{mode:?}"), &g, &o);
        for (s, nodes) in m.segment_nodes.iter().enumerate() {
            let interior = s == 4;
            if mode == SegmentSplitting::KeepAll || !interior {
                assert_eq!(nodes.len(), 2, "{mode:?}: segment {s} was split");
            }
        }
    }
}

/// Six-node triangles: midside nodes shared between neighbours and listed along segments.
#[test]
fn tri6() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 2.0, 1.0));
    let o = MeshOptions {
        size: Some(0.5),
        order: Order::Tri6,
        ..opts()
    };
    let m = run("tri6", &g, &o);
    let nt = m.triangles.len() / 6;
    let corners: std::collections::HashSet<u32> = (0..nt)
        .flat_map(|t| m.triangles[6 * t..6 * t + 3].to_vec())
        .collect();
    let mids: std::collections::HashSet<u32> = (0..nt)
        .flat_map(|t| m.triangles[6 * t + 3..6 * t + 6].to_vec())
        .collect();
    assert!(corners.is_disjoint(&mids));
    assert_eq!(corners.len() + mids.len(), m.points.len());
    // Euler: edges = corners + triangles - 1 for a disc.
    assert_eq!(mids.len(), corners.len() + nt - 1);
    assert!(m.segment_nodes.iter().all(|s| s.len() % 2 == 1));
}

/// A small input angle (a thin wedge) terminates, with the shortfall confined to the sharp corner.
#[test]
fn small_input_angle() {
    let mut g = Pslg::default();
    polygon(&mut g, &[[0.0, 0.0], [10.0, 0.0], [10.0, 0.5]]);
    let o = MeshOptions {
        size: Some(0.5),
        ..opts()
    };
    let m = run("wedge", &g, &o);
    assert!(m.quality.below_min_angle <= 4, "{:?}", m.quality);
}

/// A graded size from a point source: small near it, at the global size far away.
#[test]
fn size_source_grading() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 20.0, 20.0));
    let o = MeshOptions {
        size: Some(2.0),
        sources: vec![SizeSource {
            at: [5.0, 5.0],
            to: None,
            size: 0.1,
        }],
        ..opts()
    };
    let m = run("graded", &g, &o);
    let r = m.quality.median_edge_ratio.unwrap();
    assert!((0.75..1.25).contains(&r), "median edge ratio {r}");
    eprintln!("{:?}", m.quality);
}

/// Same input, same output, bit for bit.
#[test]
fn deterministic() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 10.0, 10.0));
    polygon(&mut g, &circle(4.0, 6.0, 2.0, 40));
    g.regions.push(region(4.0, 6.0, 3));
    let o = MeshOptions {
        size: Some(0.4),
        ..opts()
    };
    let a = serde_json::to_string(&triangulate(&g, &o).unwrap()).unwrap();
    let b = serde_json::to_string(&triangulate(&g, &o).unwrap()).unwrap();
    assert_eq!(a, b);
}

/// Invalid input is an error, never a silently altered mesh.
#[test]
fn errors() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 1.0, 1.0));
    let o = opts();
    let e = |g: &Pslg, o: &MeshOptions| triangulate(g, o).unwrap_err();
    let mut h = g.clone();
    h.holes.push([5.0, 5.0]);
    assert_eq!(e(&h, &o), MeshError::HoleOutsideDomain { hole: 0 });
    let mut h = g.clone();
    h.regions.push(region(5.0, 5.0, 1));
    assert_eq!(e(&h, &o), MeshError::RegionOutsideDomain { region: 0 });
    let mut h = g.clone();
    h.regions.extend([region(0.2, 0.2, 1), region(0.8, 0.8, 2)]);
    assert_eq!(e(&h, &o), MeshError::ConflictingRegions { a: 0, b: 1 });
    let mut h = g.clone();
    h.holes.push([0.5, 0.5]);
    assert_eq!(e(&h, &o), MeshError::EmptyMesh);
    let h = Pslg {
        points: vec![[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]],
        ..Pslg::default()
    };
    assert_eq!(e(&h, &o), MeshError::Degenerate);
    assert!(matches!(
        e(
            &g,
            &MeshOptions {
                min_angle: 40.0,
                ..o.clone()
            }
        ),
        MeshError::InvalidInput { .. }
    ));
    assert!(matches!(
        e(
            &g,
            &MeshOptions {
                size: Some(1e-4),
                max_added_points: 1000,
                ..o.clone()
            }
        ),
        MeshError::TooManyPoints { limit: 1000 }
    ));
    let mut h = g.clone();
    h.segments.push([0, 9]);
    assert!(matches!(e(&h, &o), MeshError::InvalidInput { .. }));
}

/// Duplicate points and zero-length segments are merged and reported.
#[test]
fn merging_reported() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 1.0, 1.0));
    g.points.push([1.0, 1.0 + 1e-14]);
    g.segments.push([2, 4]);
    let m = run(
        "merge",
        &g,
        &MeshOptions {
            min_angle: 0.0,
            ..opts()
        },
    );
    assert_eq!(m.preprocessing.merged_points, vec![[4, 2]]);
    assert_eq!(m.preprocessing.zero_length_segments, vec![4]);
    assert_eq!(m.point_nodes[4], m.point_nodes[2]);
}
