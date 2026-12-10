//! Geometric predicates and helpers. Orientation and in-circle tests are exact (Shewchuk's adaptive predicates via
//! the `robust` crate); everything else is plain floating point.

pub type P = [f64; 2];

fn co(p: P) -> robust::Coord<f64> {
    robust::Coord { x: p[0], y: p[1] }
}

/// Positive when `a, b, c` turn counter-clockwise, zero when collinear (exact sign).
#[inline]
pub fn orient(a: P, b: P, c: P) -> f64 {
    robust::orient2d(co(a), co(b), co(c))
}

/// Positive when `d` lies strictly inside the circle through the counter-clockwise `a, b, c` (exact sign).
#[inline]
pub fn incircle(a: P, b: P, c: P, d: P) -> f64 {
    robust::incircle(co(a), co(b), co(c), co(d))
}

#[inline]
pub fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1]]
}

#[inline]
pub fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

#[inline]
pub fn dist2(a: P, b: P) -> f64 {
    let d = sub(a, b);
    dot(d, d)
}

#[inline]
pub fn lerp(a: P, b: P, t: f64) -> P {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
}

/// Circumcentre of `a, b, c`, computed relative to `a` for accuracy.
pub fn circumcenter(a: P, b: P, c: P) -> P {
    let (bx, by) = (b[0] - a[0], b[1] - a[1]);
    let (cx, cy) = (c[0] - a[0], c[1] - a[1]);
    let d = 2.0 * (bx * cy - by * cx);
    let b2 = bx * bx + by * by;
    let c2 = cx * cx + cy * cy;
    [
        a[0] + (cy * b2 - by * c2) / d,
        a[1] + (bx * c2 - cx * b2) / d,
    ]
}

/// Distance from `p` to the segment `a`–`b`.
pub fn seg_dist(p: P, a: P, b: P) -> f64 {
    let ab = sub(b, a);
    let l2 = dot(ab, ab);
    let t = if l2 > 0.0 {
        (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    dist2(p, lerp(a, b, t)).sqrt()
}

/// Shape measures of a triangle: squared edge lengths (edge `i` opposite vertex `i`), twice the signed area and the
/// circumradius.
pub struct Shape {
    pub l2: [f64; 3],
    pub area2: f64,
    pub r: f64,
}

pub fn shape(a: P, b: P, c: P) -> Shape {
    let l2 = [dist2(b, c), dist2(c, a), dist2(a, b)];
    let area2 = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let r = (l2[0] * l2[1] * l2[2]).sqrt() / (2.0 * area2.abs());
    Shape { l2, area2, r }
}
