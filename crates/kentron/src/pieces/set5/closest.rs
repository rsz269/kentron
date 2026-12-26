//! S1: the closest point of a filled triangle.
//!
//! The problem is moved so that the first corner is at the origin and scaled by a power of
//! two (exact) so that products cannot overflow or underflow; then: if the triangle is
//! flat enough to be a segment or a point at the rounding level, the closest point of its
//! three sides; otherwise, if the point projects inside, the projection; otherwise the
//! closest point of the sides whose outer half-plane holds the point (the closest point
//! of the triangle always lies on one of those).

use super::vec3::{add, cross, dot, norm2, scale, sub};

const EPS: f64 = f64::EPSILON;

/// 2^e for e in the normal exponent range.
fn pow2(e: i32) -> f64 {
    f64::from_bits(((e + 1023) as u64) << 52)
}

fn max_abs(v: [f64; 3]) -> f64 {
    v[0].abs().max(v[1].abs()).max(v[2].abs())
}

/// Closest point of the segment `a b` to `q`; a zero-length segment is its point.
#[inline]
fn on_segment(q: [f64; 3], a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    let ab = sub(b, a);
    let len2 = norm2(ab);
    if !(len2 > 0.0) {
        return a;
    }
    let t = dot(sub(q, a), ab) / len2;
    if !(t > 0.0) {
        a
    } else if t >= 1.0 {
        b
    } else {
        add(a, scale(ab, t))
    }
}

/// Keeps the candidate nearer to `q` (the first one on ties).
#[inline]
fn nearer(q: [f64; 3], best: Option<([f64; 3], f64)>, cand: [f64; 3]) -> Option<([f64; 3], f64)> {
    let d = norm2(sub(q, cand));
    match best {
        Some((_, bd)) if bd <= d => best,
        _ => Some((cand, d)),
    }
}

/// Core: corner A at the origin, B = `d`, C = `e`, point `q`; all of moderate size.
fn core(q: [f64; 3], d: [f64; 3], e: [f64; 3]) -> [f64; 3] {
    let o = [0.0; 3];
    let n = cross(d, e);
    let nn = norm2(n);
    let longest = norm2(d).max(norm2(e)).max(norm2(sub(e, d)));
    if !(longest > 0.0) {
        return o;
    }
    // Thickness |n| / sqrt(longest) at most 64 ulps of the longest side: a segment.
    let limit = 64.0 * EPS * longest;
    let flat = !(nn > limit * limit);
    if flat {
        let mut best = None;
        best = nearer(q, best, on_segment(q, o, d));
        best = nearer(q, best, on_segment(q, d, e));
        best = nearer(q, best, on_segment(q, e, o));
        return best.map(|b| b.0).unwrap_or(o);
    }

    // Signs of the point against the three sides (non-negative: inner side).
    let s_ab = dot(cross(d, q), n);
    let s_bc = dot(cross(sub(e, d), sub(q, d)), n);
    let s_ca = dot(cross(scale(e, -1.0), sub(q, e)), n);
    if s_ab >= 0.0 && s_bc >= 0.0 && s_ca >= 0.0 {
        return sub(q, scale(n, dot(q, n) / nn));
    }
    let mut best = None;
    if s_ab < 0.0 {
        best = nearer(q, best, on_segment(q, o, d));
    }
    if s_bc < 0.0 {
        best = nearer(q, best, on_segment(q, d, e));
    }
    if s_ca < 0.0 {
        best = nearer(q, best, on_segment(q, e, o));
    }
    best.map(|b| b.0).unwrap_or(o)
}

pub(crate) fn closest_on_triangle(p: [f64; 3], tri: [[f64; 3]; 3]) -> [f64; 3] {
    // Bring huge coordinates down so that differences cannot overflow.
    let m = max_abs(p).max(max_abs(tri[0])).max(max_abs(tri[1])).max(max_abs(tri[2]));
    if !m.is_finite() {
        return tri[0];
    }
    let (pre, unpre) = if m >= pow2(1000) { (pow2(-8), pow2(8)) } else { (1.0, 1.0) };
    let a = scale(tri[0], pre);
    let d = sub(scale(tri[1], pre), a);
    let e = sub(scale(tri[2], pre), a);
    let q = sub(scale(p, pre), a);

    // Normalise the moved problem so that its largest coordinate is in [1, 2).
    let size = max_abs(d).max(max_abs(e)).max(max_abs(q));
    if !(size > 0.0) {
        return tri[0];
    }
    // A subnormal size is first lifted by 2^600 (exact).
    let lift = if size < f64::MIN_POSITIVE { pow2(600) } else { 1.0 };
    let unlift = if size < f64::MIN_POSITIVE { pow2(-600) } else { 1.0 };
    let ex = ((((size * lift).to_bits() >> 52) & 0x7ff) as i32) - 1023;
    let (s, unscale) = if !(-200..=200).contains(&ex) { (pow2(-ex), pow2(ex)) } else { (1.0, 1.0) };
    let prep = |v: [f64; 3]| scale(scale(v, lift), s);
    let r = core(prep(q), prep(d), prep(e));
    let back = add(a, scale(scale(r, unscale), unlift));
    scale(back, unpre)
}
