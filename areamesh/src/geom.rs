//! Vector helpers, written to round exactly as PySees' TypeScript (`areas.ts`) does, so the grid port reproduces
//! its nodes bit for bit: same operation order, JavaScript's `Math.hypot`, `Math.round` and `toPrecision(12)`.

pub type V3 = [f64; 3];
pub type P2 = [f64; 2];

pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
pub fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub fn len(a: V3) -> f64 {
    hypot(&a)
}
/// `a / |a|` as a multiplication by the reciprocal (a zero vector stays zero).
pub fn unit(a: V3) -> V3 {
    let l = len(a);
    scale(a, 1.0 / if l == 0.0 { 1.0 } else { l })
}
pub fn hypot2(x: f64, y: f64) -> f64 {
    hypot(&[x, y])
}

/// V8's `Math.hypot`: scaled by the largest magnitude, Kahan-summed.
pub fn hypot(values: &[f64]) -> f64 {
    let mut max = 0.0f64;
    let mut nan = false;
    for v in values {
        if v.is_nan() {
            nan = true;
        } else if v.abs() > max {
            max = v.abs();
        }
    }
    if max == f64::INFINITY {
        return f64::INFINITY;
    }
    if nan {
        return f64::NAN;
    }
    if max == 0.0 {
        return 0.0;
    }
    let (mut sum, mut comp) = (0.0f64, 0.0f64);
    for v in values {
        let n = v.abs() / max;
        let summand = n * n - comp;
        let pre = sum + summand;
        comp = (pre - sum) - summand;
        sum = pre;
    }
    sum.sqrt() * max
}

/// JavaScript's `Math.round`: the nearest integer, halves toward +∞.
pub fn js_round(x: f64) -> f64 {
    let f = x.floor();
    if x - f >= 0.5 {
        f + 1.0
    } else {
        f
    }
}

/// `Number(v.toPrecision(12))`: `v` rounded to 12 significant digits.
pub fn round12(v: f64) -> f64 {
    format!("{v:.11e}").parse().unwrap_or(v)
}

/// Newell's normal of a polygon: its direction follows the winding, its length is twice the area.
pub fn newell(pts: &[V3]) -> V3 {
    let mut n = [0.0; 3];
    for i in 0..pts.len() {
        let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
        n[0] += (a[1] - b[1]) * (a[2] + b[2]);
        n[1] += (a[2] - b[2]) * (a[0] + b[0]);
        n[2] += (a[0] - b[0]) * (a[1] + b[1]);
    }
    n
}

/// A unit normal flipped so its largest component is positive: coplanar polygons of either winding share it.
pub fn canonical_normal(n: V3) -> V3 {
    let mut k = 0;
    for i in 0..3 {
        if n[i].abs() > n[k].abs() + 1e-12 {
            k = i;
        }
    }
    if n[k] < 0.0 {
        scale(n, -1.0)
    } else {
        n
    }
}

/// In-plane axes for a plane of unit normal `n`, with u × v = n: a level plane takes global X and Y, any other
/// plane a horizontal u and an upward v. `angle` (degrees) turns them about `n`.
pub fn plane_axes(n: V3, angle: f64) -> (V3, V3) {
    let u0 = if n[2].abs() > 1.0 - 1e-9 {
        [1.0, 0.0, 0.0]
    } else {
        let v0 = unit(sub([0.0, 0.0, 1.0], scale(n, n[2])));
        cross(v0, n)
    };
    let v0 = cross(n, u0);
    let r = (angle * std::f64::consts::PI) / 180.0;
    let (c, s) = (r.cos(), r.sin());
    let u = add(scale(u0, c), scale(v0, s));
    (u, cross(n, u))
}

/// Whether `q` is inside the polygon or within `tol` of its boundary.
pub fn in_polygon(q: P2, poly: &[P2], tol: f64) -> bool {
    let mut inside = false;
    let mut j = poly.len() - 1;
    for i in 0..poly.len() {
        let (a, b) = (poly[j], poly[i]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let l2 = dx * dx + dy * dy;
        let t = if l2 > 0.0 {
            (((q[0] - a[0]) * dx + (q[1] - a[1]) * dy) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        if hypot2(a[0] + t * dx - q[0], a[1] + t * dy - q[1]) <= tol {
            return true;
        }
        if (a[1] > q[1]) != (b[1] > q[1])
            && q[0] < a[0] + ((q[1] - a[1]) / (b[1] - a[1])) * (b[0] - a[0])
        {
            inside = !inside;
        }
        j = i;
    }
    inside
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn js_number_helpers() {
        assert_eq!(js_round(2.5), 3.0);
        assert_eq!(js_round(-2.5), -2.0);
        assert_eq!(js_round(-2.6), -3.0);
        assert_eq!(round12(0.1 + 0.2), 0.3);
        assert_eq!(round12(-1234.56789012345), -1234.56789012);
        assert_eq!(hypot(&[3.0, 4.0]), 5.0);
        assert_eq!(hypot(&[0.0, 0.0]), 0.0);
    }
}
