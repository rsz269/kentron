//! Critical parameters of the distance to a conic, in the conic's own plane.
//!
//! In each case half the derivative of the squared distance is a short expression whose
//! monotone pieces are known exactly, so each root gets its own bracket and none can be
//! missed or found twice. The point is first reflected into a quadrant where its
//! coordinates are not negative; the parameters are reflected back at the end.
//!
//! `u`, `v` are the point's coordinates along the conic's `x` and `y`, and `size` the
//! magnitude of the coordinates they were computed from (which sets their rounding error).
//! A root is given as `(parameter, is_minimum)`.

use super::root::crossing;
use std::f64::consts::{FRAC_PI_2, PI};

const EPS: f64 = f64::EPSILON;
/// Multiple of the unit roundoff that counts as "within rounding".
const SLACK: f64 = 16.0 * EPS;

pub type Root = (f64, bool);

/// `None` when the point is on the axis.
pub fn circle(u: f64, v: f64, radius: f64, size: f64) -> Option<Vec<Root>> {
    if radius == 0.0 || u.hypot(v) <= SLACK * (size + radius) {
        return None;
    }
    let angle = v.atan2(u);
    Some(vec![(angle, true), (angle + PI, false)])
}

/// Half the derivative is `A sin t − B cos t − D sin t cos t`, with `A = a·u`, `B = b·v`,
/// `D = a² − b²`. For `A, B ≥ 0`, dividing by `sin t cos t` compares
/// `A/cos t − B/sin t` with `D`:
///
/// - first quadrant: it rises from −∞ to ∞, one root (the nearest point);
/// - third: it falls from ∞ to −∞, one root (the farthest);
/// - second: it is negative, no root;
/// - fourth: `A/cos τ + B/sin τ` (`t = −τ`) dips to `(A^⅔ + B^⅔)^{3/2}` at
///   `tan³τ = B/A`: two roots if that is below `D` (the point is inside the evolute).
///
/// `None` when the distance does not vary (a circle about the point, or no size).
pub fn ellipse(u: f64, v: f64, major: f64, minor: f64, size: f64) -> Option<Vec<Root>> {
    let a = major * u.abs();
    let b = minor * v.abs();
    let d = (major - minor) * (major + minor);
    let slack = SLACK * major * (size + major);
    if d <= slack && a.hypot(b) <= slack {
        return None;
    }

    // sa·A sin τ + sb·B cos τ + sd·D sin τ cos τ, its slope and its rounding error.
    let form = move |sa: f64, sb: f64, sd: f64| {
        move |t: f64| {
            let (s, c) = t.sin_cos();
            let (ta, tb, td) = (a * s, b * c, d * s * c);
            (
                sa * ta + sb * tb + sd * td,
                sa * a * c - sb * b * s + sd * d * (c - s) * (c + s),
                EPS * (ta + tb + td.abs()),
            )
        }
    };

    // On an axis the expression has a factor that vanishes at an end of the quadrants, a
    // zero a search could settle on in place of the one wanted. The other factor gives that
    // directly: cos τ = A/D for B = 0, sin τ = B/D for A = 0.
    let leg = |k: f64| ((d - k) * (d + k)).max(0.0).sqrt();
    let nearest = if a == 0.0 {
        FRAC_PI_2
    } else if b == 0.0 {
        if a >= d { 0.0 } else { leg(a).atan2(a) }
    } else {
        crossing(0.0, FRAC_PI_2, (major * v.abs()).atan2(minor * u.abs()), form(1.0, -1.0, -1.0))
    };
    let farthest = if b == 0.0 {
        0.0
    } else if a == 0.0 {
        if b >= d { FRAC_PI_2 } else { b.atan2(leg(b)) }
    } else {
        crossing(0.0, FRAC_PI_2, b.atan2(a + d), form(1.0, -1.0, 1.0))
    };
    let mut roots = Vec::with_capacity(4);
    roots.push((nearest, true));
    roots.push((PI + farthest, false));

    let (ra, rb) = (a.cbrt(), b.cbrt());
    let dip = (ra * ra + rb * rb).powf(1.5);
    if dip < d - slack {
        let turn = rb.atan2(ra);
        let far = if b == 0.0 {
            0.0
        } else if a == 0.0 {
            farthest
        } else {
            crossing(0.0, turn, b.atan2(d - a), form(-1.0, -1.0, 1.0))
        };
        let near = if a == 0.0 {
            FRAC_PI_2
        } else if b == 0.0 {
            nearest
        } else {
            crossing(turn, FRAC_PI_2, FRAC_PI_2 - a.atan2(d - b), form(1.0, 1.0, -1.0))
        };
        roots.push((-far, false));
        roots.push((-near, true));
    }

    for root in &mut roots {
        if u < 0.0 {
            root.0 = PI - root.0;
        }
        if v < 0.0 {
            root.0 = -root.0;
        }
    }
    Some(roots)
}

/// With `s = sinh t`, half the derivative over `cosh t` is `E s − A s/√(1+s²) − B`, where
/// `A = a·u`, `B = b·v ≥ 0`, `E = a² + b²`. It rises throughout for `A ≤ E`; otherwise it
/// falls between `±s₀`, `1 + s₀² = (A/E)^⅔`, and rises outside. As it is `−B ≤ 0` at 0
/// there is always one root at `s ≥ 0`, and two more below 0 when its peak at `−s₀` is
/// above zero.
pub fn hyperbola(u: f64, v: f64, major: f64, minor: f64, size: f64) -> Vec<Root> {
    let a = major * u;
    let b = minor * v.abs();
    let e = major * major + minor * minor;
    let grow = 1.0 + 4.0 * EPS;

    let form = move |se: f64, sa: f64, sb: f64| {
        move |s: f64| {
            let w = s.hypot(1.0);
            let (te, ta) = (e * s, a * (s / w));
            (
                se * te + sa * ta + sb * b,
                se * e + sa * a / w / w / w,
                EPS * (te.abs() + ta.abs() + b),
            )
        }
    };

    let mut roots = Vec::with_capacity(3);
    if a <= e {
        let s = if b == 0.0 {
            0.0
        } else {
            crossing(0.0, (a.max(0.0) + b) / e * grow, b / (e - a), form(1.0, -1.0, -1.0))
        };
        roots.push((s, true));
    } else {
        let q = (a / e).cbrt();
        // q − 1 through q³ − 1, which loses nothing when q is near 1.
        let turn = ((a - e) / e / (q * q + q + 1.0) * (q + 1.0)).sqrt();
        let bound = (a + b) / e * grow;
        roots.push((crossing(turn, bound, bound, form(1.0, -1.0, -1.0)), true));
        let peak = turn * (a / q - e) - b;
        if peak > SLACK * (major + minor) * (size + major + minor) {
            let far = if b == 0.0 { 0.0 } else { crossing(0.0, turn, b / (a - e), form(-1.0, 1.0, -1.0)) };
            let bound = a / e * grow;
            let near = crossing(turn, bound, bound, form(1.0, -1.0, 1.0));
            roots.push((-far, false));
            roots.push((-near, true));
        }
    }
    for root in &mut roots {
        root.0 = root.0.asinh();
        if v < 0.0 {
            root.0 = -root.0;
        }
    }
    roots
}

/// Half the derivative times `8f²` is `t³ + P t − Q`, `P = 4f(2f − u)`, `Q = 8f²·v ≥ 0`:
/// the same shape as for the hyperbola, turning at `±√(−P/3)` when `P < 0`.
pub fn parabola(u: f64, v: f64, focal: f64, size: f64) -> Vec<Root> {
    let p = 4.0 * focal * (2.0 * focal - u);
    let q = 8.0 * focal * focal * v.abs();
    let grow = 1.0 + 4.0 * EPS;

    // sc·(t³ + P t) − sq·Q
    let form = move |sc: f64, sq: f64| {
        move |t: f64| {
            let (cube, line) = (t * t * t, p * t);
            (sc * (cube + line) - sq * q, sc * (3.0 * t * t + p), EPS * (cube.abs() + line.abs() + q))
        }
    };

    let mut roots = Vec::with_capacity(3);
    if p >= 0.0 {
        let t = if q == 0.0 {
            0.0
        } else {
            let bound = q.cbrt().min(q / p) * grow;
            crossing(0.0, bound, bound, form(1.0, 1.0))
        };
        roots.push((t, true));
    } else {
        let edge = (-p).sqrt();
        let turn = edge / 3f64.sqrt();
        let bound = (q.cbrt() + edge) * grow;
        roots.push((crossing(turn, bound, bound, form(1.0, 1.0)), true));
        let slack = SLACK * 4.0 * focal * ((size + 2.0 * focal) * turn + 2.0 * focal * size);
        if 2.0 * turn * turn * turn - q > slack {
            let far = if q == 0.0 { 0.0 } else { crossing(0.0, turn, q / -p, form(-1.0, 1.0)) };
            let bound = edge * grow;
            let near = crossing(turn, bound, bound, form(1.0, -1.0));
            roots.push((-far, false));
            roots.push((-near, true));
        }
    }
    if v < 0.0 {
        for root in &mut roots {
            root.0 = -root.0;
        }
    }
    roots
}
