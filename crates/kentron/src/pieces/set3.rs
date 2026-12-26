//! Report filters, moved boxes, torus parameters, knot refinement, a 2D hull, the in-circle
//! test, winding numbers, listed even-odd tests and a node of a tree of boxes, written in a
//! clean room from behavioural requirements (2026-12-21).

use crate::geometry::surface::Torus;
use crate::math::{BoundingBox, Point, Transform, Vector};
use std::f64::consts::{PI, TAU};

/// A point in a parameter plane: `[u, v]`.
pub type Uv = [f64; 2];

// ---------------------------------------------------------------------------------------
// F. Reports of shape checks
// ---------------------------------------------------------------------------------------

/// How serious a problem is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Severity {
    Error,
    Warning,
}

/// F1. The items of `items` whose severity (as `severity` gives it) is `wanted`, in their
/// order.
pub fn of_severity<'a, P>(items: &'a [P], severity: impl Fn(&P) -> Severity + 'a, wanted: Severity) -> impl Iterator<Item = &'a P> + 'a {
    items.iter().filter(move |&item| severity(item) == wanted)
}

/// F2. Whether some item has kind `kind` and severity `wanted` (`describe` gives an item's
/// kind and severity).
pub fn has<P, K: PartialEq>(items: &[P], describe: impl Fn(&P) -> (K, Severity), kind: K, wanted: Severity) -> bool {
    items.iter().any(|item| {
        let (k, s) = describe(item);
        s == wanted && k == kind
    })
}

// ---------------------------------------------------------------------------------------
// G. Boxes
// ---------------------------------------------------------------------------------------

/// One end (low or high) of an output interval, summed term by term while keeping the
/// infinite terms apart from the finite ones, so that ∞ − ∞ never gets computed.
struct EndSum {
    finite: f64,
    has_neg_inf: bool,
    has_pos_inf: bool,
}

impl EndSum {
    fn starting_at(value: f64) -> EndSum {
        EndSum { finite: value, has_neg_inf: false, has_pos_inf: false }
    }

    fn add(&mut self, term: f64) {
        if term == f64::NEG_INFINITY {
            self.has_neg_inf = true;
        } else if term == f64::INFINITY {
            self.has_pos_inf = true;
        } else {
            self.finite += term;
        }
    }

    /// As a lower bound: any −∞ term makes it −∞ (an open side wins).
    fn as_lower(&self) -> f64 {
        if self.has_neg_inf {
            f64::NEG_INFINITY
        } else if self.has_pos_inf {
            f64::INFINITY
        } else {
            self.finite
        }
    }

    /// As an upper bound: any +∞ term makes it +∞.
    fn as_upper(&self) -> f64 {
        if self.has_pos_inf {
            f64::INFINITY
        } else if self.has_neg_inf {
            f64::NEG_INFINITY
        } else {
            self.finite
        }
    }
}

/// Relative size below which a rotation entry, met with an open (infinite) side, is taken
/// as zero. See NOTES.md (G1): cos(π/2) evaluates to about 6e-17, not 0.
const OPEN_SIDE_NEGLIGIBLE: f64 = 1e-12;

/// G1. The axis-aligned box of `bbox` moved by the rigid motion `t` (rotation and
/// translation; `t.matrix` rows are `[r0, r1, r2, translation]`, a point `p` going to
/// `R p + translation`). For a finite box: the smallest box holding the eight moved corners.
/// The empty box (some `min` coordinate greater than the matching `max`) stays empty.
///
/// Sides may be infinite ("open", e.g. `min.x = −∞`): the box then stands for a region
/// unbounded in that direction. The result must contain the moved region: an output side
/// is open wherever an open input direction, moved, points that way (has a non-zero
/// component along it); a translation alone keeps open sides open and finite sides finite.
/// No NaN in the result (∞ − ∞ and 0 · ∞ must not arise).
pub fn transformed_box(bbox: &BoundingBox, t: &Transform) -> BoundingBox {
    let lows = [bbox.min.x, bbox.min.y, bbox.min.z];
    let highs = [bbox.max.x, bbox.max.y, bbox.max.z];
    if (0..3).any(|axis| lows[axis] > highs[axis]) {
        return *bbox;
    }

    let mut out_low = [0.0; 3];
    let mut out_high = [0.0; 3];
    for (axis, row) in t.rows().iter().enumerate() {
        let row_scale = row[0].abs().max(row[1].abs()).max(row[2].abs());
        let negligible = row_scale * OPEN_SIDE_NEGLIGIBLE;
        let mut low = EndSum::starting_at(row[3]);
        let mut high = EndSum::starting_at(row[3]);
        for col in 0..3 {
            let r = row[col];
            if r == 0.0 {
                continue;
            }
            let (a, b) = (lows[col], highs[col]);
            let open = a.is_infinite() || b.is_infinite();
            if open && r.abs() <= negligible {
                // The open direction is (to rounding) perpendicular to this output axis:
                // keep only the finite end's (tiny) contribution.
                let end = if a.is_finite() {
                    a
                } else if b.is_finite() {
                    b
                } else {
                    0.0
                };
                let x = r * end;
                low.add(x.min(0.0));
                high.add(x.max(0.0));
                continue;
            }
            let (x, y) = if r > 0.0 { (r * a, r * b) } else { (r * b, r * a) };
            low.add(x);
            high.add(y);
        }
        out_low[axis] = low.as_lower();
        out_high[axis] = high.as_upper();
    }
    BoundingBox {
        min: Point::new(out_low[0], out_low[1], out_low[2]),
        max: Point::new(out_high[0], out_high[1], out_high[2]),
    }
}

// ---------------------------------------------------------------------------------------
// H. Torus parameters
// ---------------------------------------------------------------------------------------

/// An angle brought into `[0, 2π)` (NaN becomes 0, −0 becomes +0).
fn wrap_angle(a: f64) -> f64 {
    let w = a.rem_euclid(TAU);
    if (0.0..TAU).contains(&w) {
        w + 0.0
    } else {
        0.0
    }
}

/// H1. The parameters `(u, v)` of `p` on (or near) `torus`, both angles in `[0, 2π)`, in
/// the parametrisation of `geometry::Surface::point` for a torus (`u` around the frame's Z
/// axis from its X axis, `v` around the tube from the outside of the XY plane). For a point
/// off the torus: the parameters of the nearest point of the torus (where there is one
/// nearest point). On a spindle torus (minor radius larger than the major one) a point can
/// lie on the tube around either side of the axis; it gets the angle of the side whose tube
/// it is nearer. A point on the tube's centre circle gets `v = 0`; a point on the Z axis
/// gets `u = 0`.
pub fn torus_parameters(torus: &Torus, p: Point) -> (f64, f64) {
    let frame = torus.frame();
    let offset = p - frame.origin();
    let lx = Vector::from(frame.x()).dot(offset);
    let ly = Vector::from(frame.y()).dot(offset);
    let lz = Vector::from(frame.z()).dot(offset);
    let major = torus.major_radius();
    let minor = torus.minor_radius();

    // Size of the problem, for the "exactly on the axis / centre circle" tolerances.
    let scale = offset.length() + major.abs() + minor.abs();
    let tiny = 32.0 * f64::EPSILON * scale;

    // Cylindrical coordinates in the frame.
    let rho = lx.hypot(ly);
    let on_axis = rho <= tiny;
    let (mut u, rho) = if on_axis { (0.0, 0.0) } else { (ly.atan2(lx), rho) };

    // In the meridian plane through p, the torus cuts two circles of radius `minor`: one
    // centred at radial distance +major (this side) and one at −major (the opposite side,
    // whose angle is u + π). Take the side whose circle p is nearer to.
    let gap_this_side = ((rho - major).hypot(lz) - minor).abs();
    let gap_other_side = ((rho + major).hypot(lz) - minor).abs();
    let mut radial = rho;
    if gap_other_side < gap_this_side {
        u += PI;
        radial = -rho;
    }

    // v: angle around the tube's centre circle, measured from the outside.
    let across = radial - major;
    let v = if across.hypot(lz) <= tiny { 0.0 } else { lz.atan2(across) };
    (wrap_angle(u), wrap_angle(v))
}

// ---------------------------------------------------------------------------------------
// I. B-splines and the plane
// ---------------------------------------------------------------------------------------

/// `a·(1 − s) + b·s`, componentwise.
fn blend4(a: [f64; 4], b: [f64; 4], s: f64) -> [f64; 4] {
    let r = 1.0 - s;
    [a[0] * r + b[0] * s, a[1] * r + b[1] * s, a[2] * r + b[2] * s, a[3] * r + b[3] * s]
}

/// The knot at position `j` of a knot sequence held in two parts: the finished front
/// `front`, followed by the not yet touched part of the original, `original[taken..]`.
fn split_knot(front: &[f64], original: &[f64], taken: usize, j: usize) -> f64 {
    if j < front.len() {
        front[j]
    } else {
        original[taken + (j - front.len())]
    }
}

/// I1. Knot refinement. The B-spline of degree `degree` with flat knots `flat` (each knot
/// repeated by its multiplicity; `poles.len() + degree + 1` of them, non-decreasing) and
/// homogeneous poles `poles` (`[w·x, w·y, w·z, w]`), with the knots `added` (non-decreasing,
/// each within `[flat[degree], flat[poles.len()]]`) inserted: returns its new flat knots
/// and poles. The curve must not change (same point at every parameter). Inserting a knot
/// already present raises its multiplicity. All of `added` are inserted (cost no worse
/// than about (poles + added) × degree; avoid inserting them one at a time from scratch
/// when there are many).
pub fn refine_knots(flat: &[f64], degree: usize, poles: &[[f64; 4]], added: &[f64]) -> (Vec<f64>, Vec<[f64; 4]>) {
    let deg = degree;
    let n_orig = poles.len();
    if added.is_empty() || n_orig < deg + 1 || flat.len() != n_orig + deg + 1 {
        return (flat.to_vec(), poles.to_vec());
    }

    // The method below needs the new knots in increasing order.
    let sorted_copy: Vec<f64>;
    let added: &[f64] = if added.windows(2).all(|w| w[0] <= w[1]) {
        added
    } else {
        let mut v = added.to_vec();
        v.sort_by(|a, b| a.total_cmp(b));
        sorted_copy = v;
        &sorted_copy
    };

    let domain_start = flat[deg];
    let domain_end = flat[n_orig];

    // The curve's current knots are `knots_out ++ flat[knots_taken..]`, its current poles
    // `poles_out ++ poles[poles_taken..]`. Each insertion (in increasing order) only
    // changes poles at or after the previous insertion's position, so the front parts
    // only ever grow at their end.
    let mut knots_out: Vec<f64> = Vec::with_capacity(flat.len() + added.len());
    let mut poles_out: Vec<[f64; 4]> = Vec::with_capacity(n_orig + added.len());
    let mut knots_taken = 0usize;
    let mut poles_taken = 0usize;
    for (inserted, &raw) in added.iter().enumerate() {
        let pole_count = n_orig + inserted;
        let t = raw.max(domain_start).min(domain_end);
        let knot_count = pole_count + deg + 1;

        // Span: the last knot position not after t, but at most pole_count − 1.
        let mut last = match knots_out.len() {
            0 => deg,
            len => (len - 1).max(deg),
        };
        while last + 1 < knot_count && split_knot(&knots_out, flat, knots_taken, last + 1) <= t {
            last += 1;
        }
        let span = last.min(pole_count - 1);

        // Bring knots 0..=span and poles 0..=span into the front parts.
        while knots_out.len() <= span {
            knots_out.push(flat[knots_taken]);
            knots_taken += 1;
        }
        while poles_out.len() <= span {
            poles_out.push(poles[poles_taken]);
            poles_taken += 1;
        }

        // Blossom view: pole i has the knots i+1 ..= i+deg as arguments. Putting t among
        // them is affine in t between the arguments of poles i−1 and i, which differ only
        // in knot i versus knot i+deg. Going downwards keeps pole i−1 unchanged until used.
        let shifted = poles_out[span];
        for i in (span + 1 - deg..=span).rev() {
            let left = split_knot(&knots_out, flat, knots_taken, i);
            let right = split_knot(&knots_out, flat, knots_taken, i + deg);
            let width = right - left;
            // A zero width means the new pole's basis function is zero everywhere; any
            // value will do, keep the existing one.
            let s = if width > 0.0 { (t - left) / width } else { 1.0 };
            poles_out[i] = blend4(poles_out[i - 1], poles_out[i], s);
        }
        knots_out.push(t);
        poles_out.push(shifted);
    }

    knots_out.extend_from_slice(&flat[knots_taken..]);
    poles_out.extend_from_slice(&poles[poles_taken..]);
    (knots_out, poles_out)
}

/// Twice the signed area of triangle `o a b` (positive when counter-clockwise).
fn turn(o: Uv, a: Uv, b: Uv) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

fn lex_order(p: &Uv, q: &Uv) -> std::cmp::Ordering {
    p[0].total_cmp(&q[0]).then(p[1].total_cmp(&q[1]))
}

/// I2. The convex hull of `points` (which may be reordered) into `out` (cleared first):
/// counter-clockwise, starting anywhere, with its first point repeated at its end; points
/// on the hull's sides between corners are left out. If all points lie in a line: its two
/// ends (then the first again). One point: that point twice. None: `out` empty. Called
/// often: no allocation beyond `out`'s growth.
pub fn convex_hull_into(points: &mut [Uv], out: &mut Vec<Uv>) {
    use std::cmp::Ordering::{Equal, Greater, Less};
    out.clear();
    let Some(&seed) = points.first() else { return };

    // The two extreme points in (u, then v) order: both are always corners of the hull.
    let (mut west, mut east) = (seed, seed);
    for q in points.iter() {
        if lex_order(q, &west) == Less {
            west = *q;
        }
        if lex_order(q, &east) == Greater {
            east = *q;
        }
    }
    if lex_order(&west, &east) == Equal {
        out.push(west);
        out.push(west);
        return;
    }

    // One cyclic counter-clockwise order of all points: first those on or to the right of
    // the directed line west → east, going eastwards; then those strictly to its left,
    // going westwards. `west` comes first, `east` ends the first group. In-place unstable
    // sort: no allocation.
    let left_of_base = |q: &Uv| turn(west, east, *q) > 0.0;
    points.sort_unstable_by(|a, b| match (left_of_base(a), left_of_base(b)) {
        (false, true) => Less,
        (true, false) => Greater,
        (false, false) => lex_order(a, b),
        (true, true) => lex_order(b, a),
    });

    // A single walk round that cyclic order, with `out` as the list of corners found so
    // far: a new point first removes every trailing corner it shows to be a non-corner
    // (no strict left turn). The two extremes are corners for sure and are never removed
    // (this also guards against rounding in nearly flat cases); repeated points are
    // skipped so that the extremes are never doubled.
    let drop_trailing = |out: &mut Vec<Uv>, q: Uv| {
        while let [.., before, corner] = out.as_slice() {
            if *corner == east || turn(*before, *corner, q) > 0.0 {
                break;
            }
            out.pop();
        }
    };
    for &q in points.iter() {
        if out.last() == Some(&q) {
            continue;
        }
        drop_trailing(&mut *out, q);
        out.push(q);
    }
    // Close the ring back to `west` (already at the start).
    drop_trailing(&mut *out, west);
    out.push(west);
}

/// The cyclic rotation of `(a, b, c)` starting with its lexicographically smallest point
/// (the first such, on ties). Keeps the orientation.
fn canonical_rotation(a: Uv, b: Uv, c: Uv) -> (Uv, Uv, Uv) {
    use std::cmp::Ordering::Less;
    let smallest = if lex_order(&b, &a) == Less {
        if lex_order(&c, &b) == Less {
            2
        } else {
            1
        }
    } else if lex_order(&c, &a) == Less {
        2
    } else {
        0
    };
    match smallest {
        0 => (a, b, c),
        1 => (b, c, a),
        _ => (c, a, b),
    }
}

/// I3. Whether `d` lies strictly inside the circle through the counter-clockwise triangle
/// `a b c`. Must be exact in sign for points well inside or outside, and consistent
/// (deterministic) near the circle.
pub fn in_circle(a: Uv, b: Uv, c: Uv, d: Uv) -> bool {
    let (a, b, c) = canonical_rotation(a, b, c);
    // Lift to the paraboloid relative to d: d is inside iff the lifted, d-relative points
    // a, b, c form a positively oriented tetrahedron with the origin.
    let (ax, ay) = (a[0] - d[0], a[1] - d[1]);
    let (bx, by) = (b[0] - d[0], b[1] - d[1]);
    let (cx, cy) = (c[0] - d[0], c[1] - d[1]);
    let lift_a = ax * ax + ay * ay;
    let lift_b = bx * bx + by * by;
    let lift_c = cx * cx + cy * cy;
    let det = lift_a * (bx * cy - by * cx) + lift_b * (cx * ay - cy * ax) + lift_c * (ax * by - ay * bx);
    det > 0.0
}

/// I4. How many times the closed ring of `points` winds round `p`, counter-clockwise
/// counted positive. The ring's sides join each point to the next, and the last point to
/// the first (if the last point repeats the first, that side has length zero). Points on
/// the ring may give any answer. (By quarters, as K. Weiler, "An Incremental Angle Point in
/// Polygon Test", Graphics Gems IV.)
pub fn winding(points: &[Uv], p: Uv) -> i64 {
    // The direction from p to each ring point is placed in one of four quarters of the
    // turn (see `quarter`). A straight side not through p sweeps less than half a turn,
    // so the change of quarter along it (mod 4) tells how many quarter boundaries it
    // passes: 0, +1 or −1; a change of 2 passes two boundaries, and the side's sense
    // (the sign of the cross product of the two directions) says which way. The quarter
    // boundaries passed add up to four per turn.
    let Some(&closing) = points.last() else { return 0 };
    let (mut dx, mut dy) = (closing[0] - p[0], closing[1] - p[1]);
    let mut at = quarter(dx, dy);
    let mut boundaries_passed = 0i64;
    for &q in points {
        let (ex, ey) = (q[0] - p[0], q[1] - p[1]);
        let next = quarter(ex, ey);
        boundaries_passed += match (next - at).rem_euclid(4) {
            0 => 0,
            1 => 1,
            3 => -1,
            _ if dx * ey - dy * ex > 0.0 => 2,
            _ => -2,
        };
        (dx, dy, at) = (ex, ey, next);
    }
    boundaries_passed / 4
}

/// The quarter of the turn holding direction `(dx, dy)`, counted counter-clockwise from
/// +u: 0 for angles in [0°, 90°), 1 for [90°, 180°), 2 for [180°, 270°), 3 for
/// [270°, 360°). Each quarter holds the ray it starts with. (The zero vector, a point on
/// the ring, gets 3; any answer is allowed there.)
fn quarter(dx: f64, dy: f64) -> i64 {
    if dx > 0.0 && dy >= 0.0 {
        0
    } else if dx <= 0.0 && dy > 0.0 {
        1
    } else if dx < 0.0 && dy <= 0.0 {
        2
    } else {
        3
    }
}

/// I5. Whether `p` is inside the region bounded by closed polygons whose sides are
/// `segments`, by the even-odd rule, looking only at the sides listed in `candidates` (the
/// caller lists every side the horizontal half-line from `p` towards +u could cross, and
/// possibly more; no index twice). Points within about 1e-9 of the size of the sides' box
/// from a side may go either way; others must be right, also when the half-line passes
/// through vertices. No allocation.
pub fn inside_listed(segments: &[(Uv, Uv)], candidates: &[u32], p: Uv) -> bool {
    let mut inside = false;
    for &index in candidates {
        let Some(&(a, b)) = segments.get(index as usize) else { continue };
        let a_above = a[1] > p[1];
        let b_above = b[1] > p[1];
        if a_above == b_above {
            continue;
        }
        let (low, high) = if b_above { (a, b) } else { (b, a) };
        if turn(low, high, p) > 0.0 {
            inside = !inside;
        }
    }
    inside
}

// ---------------------------------------------------------------------------------------
// J. A tree of boxes
// ---------------------------------------------------------------------------------------

/// A node of a tree of boxes: its box, and either (leaf, `count > 0`) the boxes
/// `order[first .. first + count]`, or (inner node, `count == 0`) the children at
/// `nodes[first]` and `nodes[first + 1]`. A node's box holds its children's or its boxes.
#[derive(Debug, Clone)]
pub struct Node {
    pub bbox: BoundingBox,
    pub first: usize,
    pub count: usize,
}

#[cfg(test)]
#[path = "set3_tests.rs"]
mod tests;
