//! mesh2d: structural checks on meshes of simple and CalcsApp-like inputs. Every mesh passes `common::check`
//! (counter-clockwise triangles, symmetric neighbours, each input segment a chain of element edges, constrained
//! Delaunay, minimum angle met or the shortfall counted, total area equal to the domain area to 1e-9 relative).

mod common;
use common::*;

use carapace_mesh2d::{
    triangulate, FixedEncroachment, MeshError, MeshOptions, Order, Placement, Pslg, Region,
    SegmentSplitting, SizeSource,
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

/// `fixedSegments` keeps the listed segments whole (a point of the input on one still splits it) while the others
/// refine; an empty list gives exactly the mesh without the field, and a bad index is an error.
#[test]
fn fixed_segments_stay_whole() {
    let mut g = Pslg::default();
    polygon(&mut g, &rect(0.0, 0.0, 4.0, 4.0));
    g.points.extend([[1.0, 2.0], [3.0, 2.0], [4.0, 1.0]]);
    g.segments.push([4, 5]);
    let o = MeshOptions {
        size: Some(0.4),
        ..opts()
    };
    let free = run("fixed_none", &g, &o);
    let mut f = g.clone();
    f.fixed_segments = vec![1, 4];
    let m = run("fixed_some", &f, &o);
    // Segment 1 (the right side) holds the input point at (4, 1): two pieces, nothing added.
    assert_eq!(m.segment_nodes[1].len(), 3);
    assert_eq!(m.segment_nodes[4].len(), 2);
    for s in [0, 2, 3] {
        assert!(m.segment_nodes[s].len() > 5, "segment {s} should refine");
        assert_eq!(m.segment_nodes[s].len(), free.segment_nodes[s].len());
    }
    assert!(free.segment_nodes[4].len() > 2);
    let mut e = g.clone();
    e.fixed_segments = vec![];
    let same = run("fixed_empty", &e, &o);
    assert_eq!((same.points, same.triangles), (free.points, free.triangles));
    e.fixed_segments = vec![5];
    assert!(matches!(
        triangulate(&e, &o),
        Err(MeshError::InvalidInput { .. })
    ));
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

/// A lattice of fixed segments (CalcsApp's CSFM guide lines): x = 0, 2, 6, 10 by y = 0, 4, 8, every cell edge a
/// segment. The halves of the two 2 × 4 cells have a 26.6° angle, under 30°. With `Reject` (Triangle's `YY` rule) no
/// point goes inside a cell: each cell is two triangles and the four narrow halves are counted below the minimum
/// angle. With `Near` the off-centre, exactly a quarter of the long edge away, is inserted (today's behaviour).
#[test]
fn fixed_lattice_rejects_encroaching_points() {
    let xs = [0.0, 2.0, 6.0, 10.0];
    let ys = [0.0, 4.0, 8.0];
    let mut g = Pslg::default();
    for &y in &ys {
        for &x in &xs {
            g.points.push([x, y]);
        }
    }
    let id = |i: usize, j: usize| (j * xs.len() + i) as u32;
    for j in 0..ys.len() {
        for i in 0..xs.len() - 1 {
            g.segments.push([id(i, j), id(i + 1, j)]);
        }
    }
    for i in 0..xs.len() {
        for j in 0..ys.len() - 1 {
            g.segments.push([id(i, j), id(i, j + 1)]);
        }
    }
    assert_eq!((g.points.len(), g.segments.len()), (12, 17));
    let base = MeshOptions {
        min_angle: 30.0,
        max_area: Some(8.000008),
        size: Some(4.0f64.hypot(4.0)),
        segment_splitting: SegmentSplitting::KeepAll,
        placement: Placement::OffCentre,
        smoothing: 0,
        ..opts()
    };
    let m = run(
        "lattice_reject",
        &g,
        &MeshOptions {
            fixed_encroachment: FixedEncroachment::Reject,
            ..base.clone()
        },
    );
    assert_eq!(m.quality.added_points, 0);
    assert_eq!(m.quality.triangles, 12);
    assert_eq!(m.quality.below_min_angle, 4);
    let m = run("lattice_near", &g, &base);
    assert_eq!((m.quality.added_points, m.quality.triangles), (2, 16));
}

/// `Reject` refuses only encroaching points: a square whose boundary is already divided into unit segments, with a
/// fixed interior segment of length 4, is still refined to the area bound, and no added point lies inside the
/// diametral circle of any input segment, after smoothing too. With `Near` the same input gets such points next to the long segment.
#[test]
fn fixed_reject_refines_away_from_segments() {
    let mut g = Pslg::default();
    let mut outline = Vec::new();
    for k in 0..10 {
        outline.push([k as f64, 0.0]);
    }
    for k in 0..10 {
        outline.push([10.0, k as f64]);
    }
    for k in 0..10 {
        outline.push([10.0 - k as f64, 10.0]);
    }
    for k in 0..10 {
        outline.push([0.0, 10.0 - k as f64]);
    }
    polygon(&mut g, &outline);
    let n = g.points.len() as u32;
    g.points.extend([[3.0, 5.0], [7.0, 5.0]]);
    g.segments.push([n, n + 1]);
    let base = MeshOptions {
        min_angle: 30.0,
        max_area: Some(0.2),
        segment_splitting: SegmentSplitting::KeepAll,
        ..opts()
    };
    let encroaching = |m: &carapace_mesh2d::Mesh| {
        let ninput = g.points.len();
        m.points[ninput..]
            .iter()
            .filter(|q| {
                g.segments.iter().any(|s| {
                    let (a, b) = (g.points[s[0] as usize], g.points[s[1] as usize]);
                    (a[0] - q[0]) * (b[0] - q[0]) + (a[1] - q[1]) * (b[1] - q[1]) < -1e-9
                })
            })
            .count()
    };
    for placement in [Placement::OffCentre, Placement::Frontal] {
        let o = MeshOptions {
            placement,
            ..base.clone()
        };
        let m = run(
            &format!("fixed_reject_{placement:?}"),
            &g,
            &MeshOptions {
                fixed_encroachment: FixedEncroachment::Reject,
                ..o.clone()
            },
        );
        assert_eq!(
            encroaching(&m),
            0,
            "{placement:?}: an added point encroaches a fixed segment"
        );
        assert!(
            m.quality.triangles > 300,
            "{placement:?}: interior not refined ({} triangles)",
            m.quality.triangles
        );
        let near = run(&format!("fixed_near_{placement:?}"), &g, &o);
        assert!(
            encroaching(&near) > 0,
            "{placement:?}: Near should insert encroaching points here"
        );
    }
}
