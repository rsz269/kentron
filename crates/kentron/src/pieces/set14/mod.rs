//! The local extrema of the distance from a point to a curve, closest points of segments,
//! chord resolutions, helix rates, frame setters, quaternion conversions and option
//! defaults, written in a clean room from behavioural requirements (2026-12-22).

mod conics;
mod distance;
mod root;
mod sampled;
mod vector;

use std::f64::consts::{PI, TAU};
use vector::{add, cross, dot, largest, safe_norm, scale, sub};

pub type P3 = [f64; 3];

// A value at or beyond `INFINITE` in magnitude stands for infinity; parameters closer than
// `PARAMETRIC` are the same.
pub use crate::tolerance::{INFINITE, PARAMETRIC};

// ---------------------------------------------------------------------------------------
// X. Extrema of the distance from a point to a curve
// ---------------------------------------------------------------------------------------

/// What a curve is, where it has a closed form (all directions unit, `x` and `y`
/// perpendicular; 2D curves have zero third coordinates).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Form {
    /// `origin + t·direction`.
    Line { origin: P3, direction: P3 },
    /// `centre + r cos t·x + r sin t·y`.
    Circle { centre: P3, x: P3, y: P3, radius: f64 },
    /// `centre + a cos t·x + b sin t·y`, `a ≥ b ≥ 0`.
    Ellipse { centre: P3, x: P3, y: P3, major: f64, minor: f64 },
    /// `centre + a cosh t·x + b sinh t·y`, `a, b > 0`.
    Hyperbola { centre: P3, x: P3, y: P3, major: f64, minor: f64 },
    /// `vertex + t²/(4f)·x + t·y`, `f ≥ 0`.
    Parabola { vertex: P3, x: P3, y: P3, focal: f64 },
    /// Any other curve: smooth (with continuous second derivative) between its `breaks`.
    Other,
}

/// A curve for X1.
pub trait CurveView {
    fn form(&self) -> Form;
    /// The point and first two derivatives at `t`.
    fn d2(&self, t: f64) -> (P3, P3, P3);
    /// The parameter range the curve is defined on (ends may be ±INFINITE or beyond).
    fn domain(&self) -> (f64, f64);
    /// The period, for a closed periodic curve (it is then defined for every `t`).
    fn period(&self) -> Option<f64>;
    /// Parameters within the domain, increasing, where the curve is less smooth than its
    /// second derivative (a B-spline's inner knots of high multiplicity): stretches between
    /// them are smooth. May be empty.
    fn breaks(&self) -> Vec<f64>;
}

/// A local extremum of the distance: its parameter, squared distance, and kind.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Extremum {
    pub parameter: f64,
    pub square_distance: f64,
    pub is_minimum: bool,
}

/// X1. The local extrema of the distance from `p` to `curve` over `[first, last]` (within
/// the curve's domain, as [`search_domain`] gives it).
///
/// - Interior extrema: the parameters where the distance's derivative is zero (the
///   difference `C(t) − p` square to the tangent), as minima or maxima of the distance; at
///   a break, also where the one-sided derivatives change sign. Located to rounding. Lines
///   and conics in closed form (Line, Circle, Ellipse, Hyperbola, Parabola), others
///   numerically, finding every extremum, including ones close together and tangencies
///   (where the distance has a double root of its derivative, a point of inflection of the
///   distance, it is no extremum).
/// - Extrema whose points are closer than `tolerance` to each other are merged into one.
/// - An extremum within PARAMETRIC of a domain end is reported exactly at that end.
/// - `endpoints`: callers after the nearest or farthest point of a stretch of curve need its
///   ends too: those where the distance is a local extremum over the stretch. A whole turn of
///   a periodic curve has no ends, nor has a side open to infinity (±INFINITE and beyond).
///   A stretch shrunk to a point is that point, its nearest.
/// - `minima_only`: only minima.
/// - None where the distance from `p` does not vary over the domain (a circle whose axis
///   passes through `p`, within rounding).
/// - An unbounded `Other` curve: searched out to ±1e6 from the bounded end, or from 0.
///
/// By increasing parameter. `None` where the question makes no sense (numbers that are not
/// finite, a reversed domain, no positive tolerance) or the search did not converge.
pub fn extrema(curve: &dyn CurveView, first: f64, last: f64, p: P3, tolerance: f64, minima_only: bool, endpoints: bool) -> Option<Vec<Extremum>> {
    distance::extrema(curve, first, last, p, tolerance, minima_only, endpoints)
}

/// X2. The domain a search over `[first, last]` runs over: for a periodic curve
/// `[first, last]` as given (it may span several periods); otherwise intersected with the
/// curve's `domain` (`curve_first`, `curve_last`).
pub fn search_domain(first: f64, last: f64, curve_first: f64, curve_last: f64, periodic: bool) -> (f64, f64) {
    if periodic {
        return (first, last);
    }
    // Comparisons rather than f64::max/min, which would hide a NaN from X1.
    (
        if curve_first > first { curve_first } else { first },
        if curve_last < last { curve_last } else { last },
    )
}

// ---------------------------------------------------------------------------------------
// G. Small geometry
// ---------------------------------------------------------------------------------------

/// G1. The parameters `(s, t)` in `[0, 1]` of the points `p0 + s(p1 − p0)` and
/// `q0 + t(q1 − q0)` of two segments nearest each other (for parallel segments one such
/// pair; a segment of no length is its point).
pub fn closest_on_segments(p0: P3, p1: P3, q0: P3, q1: P3) -> (f64, f64) {
    // The squared distance is a convex quadratic of (s, t). Its least value over the unit
    // square is at its free minimum, if that is in the square, or else on one of the four
    // sides, where it is the distance from an end of one segment to the other segment.
    let u = sub(p1, p0);
    let v = sub(q1, q0);
    let w = sub(q0, p0);
    let gap = |s: f64, t: f64| safe_norm(sub(sub(scale(u, s), w), scale(v, t)));

    let mut best = (along(w, u), 0.0);
    let mut least = gap(best.0, best.1);
    let mut consider = |s: f64, t: f64, or_equal: bool| {
        let distance = gap(s, t);
        if distance < least || (or_equal && distance <= least) {
            least = distance;
            best = (s, t);
        }
    };
    consider(along(add(w, v), u), 1.0, false);
    consider(0.0, along(scale(w, -1.0), v), false);
    consider(1.0, along(sub(u, w), v), false);

    // Free minimum: s·u − t·v − w is square to both, so along n = u × v; crossing with v
    // and with u, and taking the part along n, leaves s and t alone.
    let (ku, kv) = (largest(u), largest(v));
    if ku > 0.0 && kv > 0.0 {
        let (a, b) = (shrink(u, ku), shrink(v, kv));
        let n = cross(a, b);
        let nn = dot(n, n);
        if nn > 0.0 {
            let s = dot(cross(shrink(w, ku), b), n) / nn;
            let t = dot(cross(shrink(w, kv), a), n) / nn;
            if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
                consider(s, t, true);
            }
        }
    }
    best
}

fn shrink(a: P3, k: f64) -> P3 {
    [a[0] / k, a[1] / k, a[2] / k]
}

/// The parameter in `[0, 1]` of the point of the segment from 0 to `d` nearest `r`.
fn along(r: P3, d: P3) -> f64 {
    let k = largest(d);
    if k <= 0.0 {
        return 0.0;
    }
    let e = shrink(d, k);
    let part = dot(shrink(r, k), e) / dot(e, e);
    if part >= 1.0 {
        1.0
    } else if part > 0.0 {
        part
    } else {
        0.0
    }
}

/// G4. A helix of `pitch` (height per turn) about an axis, at angle `t` (radians): its
/// height is `rise·t` and its radius `r0 + widening·t`. `rise` = pitch / 2π.
pub fn helix_rise(pitch: f64) -> f64 {
    pitch / TAU
}

/// G5. `widening` = rise·tan(taper), the taper the angle of the cone it lies on to the
/// axis (0 for a cylinder).
pub fn helix_widening(pitch: f64, taper: f64) -> f64 {
    helix_rise(pitch) * taper.tan()
}

/// A rotation quaternion `w + xi + yj + zk`; any nonzero length stands for the same
/// rotation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quaternion {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub w: f64,
}

impl Quaternion {
    /// The scalar part and the vector part of the unit quaternion of the same rotation. The
    /// zero quaternion, which stands for no rotation at all, is taken as the identity.
    fn unit_parts(&self) -> (f64, P3) {
        let v = [self.x, self.y, self.z];
        let big = largest(v).max(self.w.abs());
        if !(big > 0.0 && big.is_finite()) {
            return (1.0, [0.0; 3]);
        }
        let (w, v) = (self.w / big, shrink(v, big));
        let length = (w * w + dot(v, v)).sqrt();
        (w / length, shrink(v, length))
    }

    /// G9. The rotation matrix (rows) of the rotation.
    pub fn to_matrix(&self) -> [[f64; 3]; 3] {
        // v + 2w(a × v) + 2a × (a × v), written as a matrix: with a × (a × v) =
        // a(a·v) − (a·a)v, the entries are 2aᵢaⱼ off the diagonal, 1 − 2(the other two
        // squares) on it, and 2w times the matrix of a × ·.
        let (w, a) = self.unit_parts();
        let mut m = [[0.0; 3]; 3];
        for i in 0..3 {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            m[i][i] = 1.0 - 2.0 * (a[j] * a[j] + a[k] * a[k]);
            m[i][j] = 2.0 * (a[i] * a[j] - w * a[k]);
            m[i][k] = 2.0 * (a[i] * a[k] + w * a[j]);
        }
        m
    }

    /// G10. `v` rotated.
    pub fn rotate(&self, v: P3) -> P3 {
        let (w, a) = self.unit_parts();
        let across = cross(a, v);
        add(v, scale(add(scale(across, w), cross(a, across)), 2.0))
    }

    /// G11. The unit quaternion of a rotation matrix (rows; orthonormal, determinant 1),
    /// with `w ≥ 0`.
    pub fn from_matrix(m: [[f64; 3]; 3]) -> Self {
        // Sums and differences of the entries give 4·q·qᵀ, q = (w, x, y, z), whose every
        // row is a multiple of q. The row with the largest diagonal entry is the longest,
        // so the least hurt by rounding.
        let trace = m[0][0] + m[1][1] + m[2][2];
        let mut outer = [[0.0; 4]; 4];
        outer[0][0] = 1.0 + trace;
        for i in 0..3 {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            outer[i + 1][i + 1] = 1.0 + 2.0 * m[i][i] - trace;
            let with_w = m[k][j] - m[j][k];
            outer[0][i + 1] = with_w;
            outer[i + 1][0] = with_w;
            let with_next = m[i][j] + m[j][i];
            outer[i + 1][j + 1] = with_next;
            outer[j + 1][i + 1] = with_next;
        }
        let diagonal = [outer[0][0], outer[1][1], outer[2][2], outer[3][3]];
        let row = outer[(1..4).fold(0, |best, i| if diagonal[i] > diagonal[best] { i } else { best })];
        let length = row.iter().map(|c| c * c).sum::<f64>().sqrt();
        if !(length > 0.0 && length.is_finite()) {
            return Quaternion { x: 0.0, y: 0.0, z: 0.0, w: 1.0 };
        }
        let k = if row[0] < 0.0 { -1.0 / length } else { 1.0 / length };
        Quaternion { x: row[1] * k, y: row[2] * k, z: row[3] * k, w: row[0].abs() / length }
    }
}

/// The angles `(a, b, c)` of `turn(i, a)·turn(j, b)·turn(i, c)`, given its parts (of any
/// common length): the scalar one, those on `i` and `j`, and that on `eᵢeⱼ`. Multiplied out,
/// they are
///
/// `cos(b/2)·(cos σ, sin σ)` and `sin(b/2)·(cos δ, sin δ)`, `σ = (a+c)/2`, `δ = (a−c)/2`.
///
/// `b` is given the sign `side`. Where one of the two pairs vanishes only the other's angle
/// is known; `a` is then zero.
fn split_turns(scalar: f64, on_i: f64, on_j: f64, on_ij: f64, side: f64) -> (f64, f64, f64) {
    const NONE: f64 = 1e-14;
    let cosine = scalar.hypot(on_i);
    let sine = on_j.hypot(on_ij);
    let sum = on_i.atan2(scalar);
    let difference = (side * on_ij).atan2(side * on_j);
    if sine <= NONE * cosine {
        (0.0, 0.0, into_turn(2.0 * sum))
    } else if cosine <= NONE * sine {
        (0.0, side * PI, into_turn(-2.0 * difference))
    } else {
        (into_turn(sum + difference), side * 2.0 * sine.atan2(cosine), into_turn(sum - difference))
    }
}

/// An angle within `[−2π, 2π]` brought into `[−π, π]`.
fn into_turn(angle: f64) -> f64 {
    let turned = if angle > PI {
        angle - TAU
    } else if angle < -PI {
        angle + TAU
    } else {
        angle
    };
    turned.clamp(-PI, PI)
}

// ---------------------------------------------------------------------------------------
// D. Option defaults
// ---------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Continuity {
    C0,
    C1,
    C2,
    C3,
}

/// Options for fitting a curve near points.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FitOptions {
    pub min_degree: usize,
    pub max_degree: usize,
    pub continuity: Continuity,
    pub tolerance: f64,
    pub smoothing: Option<[f64; 3]>,
}

/// D1. Degree 3 to 8, C2, within 1e-3, no smoothing.
impl Default for FitOptions {
    fn default() -> Self {
        FitOptions { min_degree: 3, max_degree: 8, continuity: Continuity::C2, tolerance: 1e-3, smoothing: None }
    }
}

/// Options for approximating a curve by a B-spline.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveApproximationOptions {
    pub tolerance: f64,
    pub continuity: Continuity,
    pub max_segments: usize,
    pub max_degree: usize,
}

/// D2. Within 1e-4, C2, at most 100 spans, degree at most 5.
impl Default for CurveApproximationOptions {
    fn default() -> Self {
        CurveApproximationOptions { tolerance: 1e-4, continuity: Continuity::C2, max_segments: 100, max_degree: 5 }
    }
}

/// Options for writing a shape file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WriteOptions {
    /// The format version (the writer's default is given).
    pub version: u32,
}

impl WriteOptions {
    pub fn with_version(version: u32) -> Self {
        WriteOptions { version }
    }
}

#[cfg(test)]
mod tests;
