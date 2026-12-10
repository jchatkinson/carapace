//! Turning the refined triangulation into a [`Mesh`]: numbering, markers, node maps, midside nodes, quality.

use crate::geom::{dist2, dot, lerp, shape, sub};
use crate::pre::Pre;
use crate::refine::Mesher;
use crate::tri::{Kind, GHOST, NONE};
use crate::{Mesh, MeshOptions, Order, Pslg, Quality};

pub fn assemble(m: &Mesher, pslg: &Pslg, opts: &MeshOptions, pre: Pre) -> Mesh {
    let t = &m.t;
    let mut points = t.p.clone();
    let real = |x: u32| t.alive(x) && !t.is_ghost(x) && t.interior(x);
    let mut index = vec![NONE; t.ntri()];
    let mut tris: Vec<u32> = Vec::new();
    for x in 0..t.ntri() as u32 {
        if real(x) {
            index[x as usize] = tris.len() as u32;
            tris.push(x);
        }
    }

    // Markers: input values, else Triangle's convention of 1 on the boundary.
    let seg_marker = |piece: u32| -> i32 {
        let s = m.piece_parent[piece as usize] as usize;
        pslg.segment_markers.get(s).copied().unwrap_or(0)
    };
    let mut first_input = vec![NONE; pre.points.len()];
    for (i, &d) in pre.input_map.iter().enumerate().rev() {
        first_input[d as usize] = i as u32;
    }
    let mut point_markers: Vec<i32> = (0..points.len())
        .map(|v| match t.kind[v] {
            Kind::Input => match first_input.get(v) {
                Some(&i) if i != NONE => pslg.point_markers.get(i as usize).copied().unwrap_or(0),
                _ => 0,
            },
            Kind::Segment => seg_marker(t.vseg[v]),
            Kind::Free => 0,
        })
        .collect();
    let mut segments = Vec::new();
    let mut segment_markers = Vec::new();
    for &x in &tris {
        for i in 0..3 {
            let c = t.c[x as usize][i];
            if c == NONE {
                continue;
            }
            let nt = t.n[x as usize][i] / 3;
            let boundary = !real(nt);
            if boundary || x < nt {
                let (a, b) = t.edge(x, i);
                let mut mk = seg_marker(c);
                if mk == 0 && boundary {
                    mk = 1;
                }
                if boundary {
                    for v in [a, b] {
                        if point_markers[v as usize] == 0 {
                            point_markers[v as usize] = 1;
                        }
                    }
                }
                segments.push([a, b]);
                segment_markers.push(mk);
            }
        }
    }

    // Nodes along each input segment, walking constraint edges from its first point.
    let mut star = Vec::new();
    let mut segment_nodes = Vec::with_capacity(pslg.segments.len());
    for (si, &[a, b]) in pslg.segments.iter().enumerate() {
        let (na, nb) = (pre.input_map[a as usize], pre.input_map[b as usize]);
        let mut list = vec![na];
        if na != nb {
            let (pa, pb) = (t.pt(na), t.pt(nb));
            let dir = sub(pb, pa);
            let len2 = dot(dir, dir);
            let len = len2.sqrt();
            // Edges of this segment's pieces, or (for an overlapping duplicate, whose edges carry the other
            // segment's id) edges lying on its line.
            let tol = 1e-12 * len + 2.0 * pre.tol;
            let mut cur = na;
            let mut s_cur = 0.0;
            while cur != nb && list.len() <= t.p.len() {
                t.star(cur, &mut star);
                let mut own_best: Option<(f64, u32)> = None;
                let mut geo_best: Option<(f64, u32)> = None;
                for &x in &star {
                    let k = t.index_of(x, cur);
                    let w = t.v[x as usize][(k + 1) % 3];
                    let c = t.c[x as usize][(k + 2) % 3];
                    if w == GHOST || c == NONE {
                        continue;
                    }
                    let own = m.piece_parent[c as usize] as usize == si;
                    let d = sub(t.pt(w), pa);
                    let s = dot(d, dir) / len2;
                    let perp = (d[0] * dir[1] - d[1] * dir[0]).abs() / len;
                    let slot = if own { &mut own_best } else { &mut geo_best };
                    if (own || perp <= tol) && s > s_cur && slot.is_none_or(|(bs, _)| s < bs) {
                        *slot = Some((s, w));
                    }
                }
                let best = own_best.or(geo_best);
                let Some((s, w)) = best else { break };
                list.push(w);
                cur = w;
                s_cur = s;
            }
        }
        segment_nodes.push(list);
    }

    // Midside nodes.
    let (npt, mut conn) = match opts.order {
        Order::Tri3 => (
            3,
            tris.iter()
                .flat_map(|&x| t.v[x as usize])
                .collect::<Vec<u32>>(),
        ),
        Order::Tri6 => {
            let mut mid = vec![[NONE; 3]; t.ntri()];
            let mut conn = Vec::with_capacity(tris.len() * 6);
            for &x in &tris {
                let v = t.v[x as usize];
                conn.extend_from_slice(&v);
                for k in 0..3 {
                    let i = (k + 2) % 3; // edge v[k]–v[k+1] is opposite v[k+2]
                    if mid[x as usize][i] == NONE {
                        let node = points.len() as u32;
                        points.push(lerp(t.pt(v[k]), t.pt(v[(k + 1) % 3]), 0.5));
                        let h = t.n[x as usize][i];
                        let mk = if t.c[x as usize][i] != NONE {
                            point_markers[v[k] as usize]
                                .min(point_markers[v[(k + 1) % 3] as usize])
                                .max(if real(h / 3) { 0 } else { 1 })
                        } else {
                            0
                        };
                        point_markers.push(mk);
                        mid[x as usize][i] = node;
                        mid[(h / 3) as usize][(h % 3) as usize] = node;
                    }
                    conn.push(mid[x as usize][i]);
                }
            }
            (6, conn)
        }
    };
    if opts.order == Order::Tri6 {
        // Midside nodes on segments belong in the segment node lists.
        for (s, list) in segment_nodes.iter_mut().enumerate() {
            let _ = s;
            let mut out = Vec::with_capacity(2 * list.len());
            for w in list.windows(2) {
                out.push(w[0]);
                if let Some(mn) = find_mid(t, &tris, &conn, w[0], w[1]) {
                    out.push(mn);
                }
            }
            if let Some(&l) = list.last() {
                out.push(l);
            }
            *list = out;
        }
    }

    let neighbors: Vec<i32> = tris
        .iter()
        .flat_map(|&x| {
            let n = t.n[x as usize];
            n.map(|h| {
                let i = index[(h / 3) as usize];
                if i == NONE {
                    -1
                } else {
                    i as i32
                }
            })
        })
        .collect();
    let triangle_attributes = tris
        .iter()
        .map(|&x| m.regions[t.reg[x as usize] as usize].attribute)
        .collect();

    // Quality.
    let mut min_angles = Vec::with_capacity(tris.len());
    let (mut amin, mut amax) = (f64::INFINITY, 0.0f64);
    let mut below = 0;
    for &x in &tris {
        let v = t.v[x as usize];
        // Smallest angle opposite the shortest edge (sin = l / 2R), largest opposite the longest (law of cosines).
        let s = shape(t.pt(v[0]), t.pt(v[1]), t.pt(v[2]));
        let mut l = s.l2;
        l.sort_by(f64::total_cmp);
        let lo = (l[0].sqrt() / (2.0 * s.r)).min(1.0).asin().to_degrees();
        let hi = ((l[0] + l[1] - l[2]) / (2.0 * (l[0] * l[1]).sqrt()))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        amin = amin.min(lo);
        amax = amax.max(hi);
        if opts.min_angle > 0.0 && lo < opts.min_angle - 1e-6 {
            below += 1;
        }
        min_angles.push(lo);
    }
    let median = |v: &mut Vec<f64>| {
        if v.is_empty() {
            return 0.0;
        }
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    };
    let median_edge_ratio = m.has_size.then(|| {
        let mut r = Vec::new();
        for &x in &tris {
            for i in 0..3 {
                let nt = t.n[x as usize][i] / 3;
                if real(nt) && nt < x {
                    continue;
                }
                let (a, b) = t.edge(x, i);
                let (pa, pb) = (t.pt(a), t.pt(b));
                let h = m.size_at(lerp(pa, pb, 0.5), t.reg[x as usize]);
                if h.is_finite() {
                    r.push(dist2(pa, pb).sqrt() / h);
                }
            }
        }
        median(&mut r)
    });
    let quality = Quality {
        triangles: tris.len() as u32,
        nodes: points.len() as u32,
        added_points: (t.p.len() - m.n_pre) as u32 + pre.info.crossings,
        min_angle: if tris.is_empty() { 0.0 } else { amin },
        max_angle: amax,
        median_min_angle: median(&mut min_angles),
        below_min_angle: below,
        median_edge_ratio,
    };
    if npt == 3 {
        conn.shrink_to_fit();
    }
    Mesh {
        points,
        point_markers,
        triangles: conn,
        nodes_per_triangle: npt,
        triangle_attributes,
        neighbors,
        segments,
        segment_markers,
        point_nodes: pre.input_map,
        segment_nodes,
        quality,
        preprocessing: pre.info,
    }
}

fn find_mid(t: &crate::tri::Tri, tris: &[u32], conn: &[u32], a: u32, b: u32) -> Option<u32> {
    let mut star = Vec::new();
    t.star(a, &mut star);
    for &x in &star {
        if let Ok(pos) = tris.binary_search(&x) {
            let c = &conn[pos * 6..pos * 6 + 6];
            for k in 0..3 {
                let (u, w) = (c[k], c[(k + 1) % 3]);
                if (u == a && w == b) || (u == b && w == a) {
                    return Some(c[3 + k]);
                }
            }
        }
    }
    None
}
