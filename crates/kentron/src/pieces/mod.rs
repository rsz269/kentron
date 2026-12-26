//! Small plane-geometry, B-spline basis, curve-smoothness, chain-ordering and shape-check
//! routines, written in a clean room from behavioural requirements (2026-12-21).

use std::collections::HashMap;

use crate::geometry::curve2::Curve2;
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::Point;
use crate::topo::{AnyId, FaceId, Kind, LoopRole, Model, Ref};

/// Linear tolerance of the kernel: points closer than this are the same point.
pub const LINEAR: f64 = 1e-7;

// ---------------------------------------------------------------------------------------
// A. Points and polygons in the plane
// ---------------------------------------------------------------------------------------

/// A point in a parameter plane: `[u, v]`.
pub type Uv = [f64; 2];

/// Fraction of the polylines' size by which A1 lifts its ray (see NOTES.md, A1). Ends
/// closer than this in v are bridged; points farther than this from every polyline are
/// classified exactly. Kept below the required 1e-9 with a margin.
const LIFT: f64 = 3e-10;

/// How far above the asked point A1 casts its ray: `LIFT` times `size`, but at least two
/// ulps of `v` (so that the lift is not lost in rounding).
#[inline]
fn ray_lift(v: f64, size: f64) -> f64 {
    (LIFT * size).max(v.abs() * 4.5e-16)
}

/// The larger side of the bounding box of the finite points of `polylines` (0 if none).
fn extent<P: AsRef<[Uv]>>(polylines: &[P]) -> f64 {
    let (mut u_lo, mut u_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for line in polylines {
        for &[u, v] in line.as_ref() {
            if u.is_finite() && v.is_finite() {
                u_lo = u_lo.min(u);
                u_hi = u_hi.max(u);
                v_lo = v_lo.min(v);
                v_hi = v_hi.max(v);
            }
        }
    }
    let size = (u_hi - u_lo).max(v_hi - v_lo);
    if size.is_finite() {
        size
    } else {
        0.0
    }
}

/// A1. Whether `p` lies inside the region bounded by closed polylines, by the even-odd
/// rule (a point inside an odd number of them is inside). Each polyline is given as its
/// points with the last equal to the first (closed). Polylines are many and long; points
/// asked about are often level (same v) with polyline vertices, and adjacent polylines
/// often end at nearly (not exactly) the same point: the answer must not change because a
/// test ray happens to pass through such a vertex or such a pair of ends. Points exactly on
/// a polyline may go either way.
pub fn inside_polylines<P: AsRef<[Uv]>>(polylines: &[P], p: Uv) -> bool {
    // The ray is cast from p lifted by a tiny fraction of the polylines' size, so that two
    // ends nearly at the ray's level lie on the same side of it (both below). One pass
    // for the size, one for the crossings; no allocation.
    let level = p[1] + ray_lift(p[1], extent(polylines));
    let mut odd = false;
    for line in polylines {
        for pair in line.as_ref().windows(2) {
            if crosses_level(pair[0], pair[1], p[0], level) {
                odd = !odd;
            }
        }
    }
    odd
}

/// A2. Whether the segment `a`–`b` crosses the half-line from `p` towards +u (that is,
/// `{(p[0] + s, p[1]) : s > 0}`). Counted so that summing it over the segments of a closed
/// polyline gives an odd number exactly when `p` is inside it, also when the half-line
/// passes through vertices of the polyline (a vertex shared by two segments is counted for
/// at most one of them, in the way that gives the right parity). Horizontal segments never
/// cross.
#[inline]
pub fn crosses_ray(a: Uv, b: Uv, p: Uv) -> bool {
    crosses_level(a, b, p[0], p[1])
}

/// A3. Whether the segment `a`–`b` crosses the half-line from `(qx, y)` towards +x, with
/// the same counting rule as A2. (Same question as A2 with the point given in parts; the
/// kernel uses both forms.)
#[inline]
pub fn crosses_level(a: [f64; 2], b: [f64; 2], qx: f64, y: f64) -> bool {
    // An end counts as "above" only when strictly above the level; an end exactly on the
    // level is grouped with the ends below. A vertex on the level is then on the same side
    // for both segments that share it, so the pair is counted 0 or 2 times when the polyline
    // only touches the level there, and once when it passes through it.
    let a_above = a[1] > y;
    let b_above = b[1] > y;
    if a_above == b_above {
        return false;
    }
    let (low, high) = if a_above { (b, a) } else { (a, b) };
    // Positive when (qx, y) is to the left of the upward segment low → high, i.e. the
    // segment passes to the right of the point.
    let left = (high[0] - low[0]) * (y - low[1]) - (high[1] - low[1]) * (qx - low[0]);
    left > 0.0
}

/// A4. Whether `uv` is inside the closed loops whose segments are `segments`, by the
/// even-odd rule, counting only the segments whose indices are listed in `candidates` (the
/// caller lists every segment the horizontal half-line from `uv` towards +u could cross,
/// and possibly more). A segment with a NaN coordinate never counts. Same counting rule as
/// A2.
pub fn inside_segments(segments: &[(Uv, Uv)], candidates: &[usize], uv: Uv) -> bool {
    let mut odd = false;
    for &index in candidates {
        let Some(&(a, b)) = segments.get(index) else { continue };
        if a[0].is_nan() || a[1].is_nan() || b[0].is_nan() || b[1].is_nan() {
            continue;
        }
        if crosses_ray(a, b, uv) {
            odd = !odd;
        }
    }
    odd
}

/// A5. The closest points of the segments `a`–`b` and `c`–`d` in space: returns
/// `(b − a, d − c, s, r)` with `s, r` in [0, 1] such that `a + s (b − a)` and
/// `c + r (d − c)` are as close as any two points of the segments. Degenerate segments (a
/// point) and parallel segments must give a valid answer (for parallel ones, any closest
/// pair). Finite inputs never give NaN.
pub fn closest_on_segments(a: Point, b: Point, c: Point, d: Point) -> (crate::math::Vector, crate::math::Vector, f64, f64) {
    let e = b - a;
    let f = d - c;
    let w = a - c;
    // Squared gap g(s, r) = |w + s e − r f|², a convex quadratic on the unit square.
    let ee = e.dot(e);
    let ef = e.dot(f);
    let ff = f.dot(f);
    let ew = e.dot(w);
    let fw = f.dot(w);
    let gap = |s: f64, r: f64| {
        let g = w + e * s - f * r;
        g.dot(g)
    };

    // Its minimum on the square is the unconstrained minimum when that lies inside, or else
    // the minimum along one of the four sides. Every candidate is a valid pair of points, so
    // the smallest gap among them is the answer.
    let mut candidates = [(0.0, 0.0); 5];
    let mut count = 0;
    let mut push = |s: f64, r: f64| {
        candidates[count] = (unit(s), unit(r));
        count += 1;
    };
    let det = ee * ff - ef * ef;
    if det > 1e-12 * ee * ff {
        push((ef * fw - ff * ew) / det, (ee * fw - ef * ew) / det);
    }
    for side in [0.0, 1.0] {
        push(side, if ff > 0.0 { (fw + side * ef) / ff } else { 0.0 });
        push(if ee > 0.0 { (side * ef - ew) / ee } else { 0.0 }, side);
    }

    let mut best = candidates[0];
    let mut best_gap = gap(best.0, best.1);
    for &(s, r) in &candidates[1..count] {
        let g = gap(s, r);
        if g < best_gap || (best_gap.is_nan() && !g.is_nan()) {
            best = (s, r);
            best_gap = g;
        }
    }
    (e, f, best.0, best.1)
}

/// `x` clamped to [0, 1], with NaN taken as 0.
#[inline]
fn unit(x: f64) -> f64 {
    if x.is_nan() {
        0.0
    } else {
        x.clamp(0.0, 1.0)
    }
}

// ---------------------------------------------------------------------------------------
// B. B-spline basis functions
// ---------------------------------------------------------------------------------------
//
// Conventions for B1–B3. A B-spline of degree p has a non-decreasing sequence of "flat"
// knots k_0, k_1, ... (each knot repeated by its multiplicity). The basis functions
// N_{i,p} are the usual ones defined by these knots (N_{i,0} = 1 on [k_i, k_{i+1}),
// with the standard recurrence; 0/0 taken as 0). For a parameter t in the span
// [k_span, k_{span+1}) (the caller guarantees k_span < k_{span+1}, k_span ≤ t ≤ k_{span+1},
// and span ≥ p), the functions not zero at t are N_{span−p,p} ... N_{span,p}; results list
// them in that order (index j = 0 ..= p stands for N_{span−p+j,p}).
// `flat` holds the flat knots starting at knot number `offset`: `flat[i]` is k_{offset+i}.
// Every knot the computation needs (k_{span−p+1} ..= k_{span+p}) is inside `flat`.
//
// Implementation (see NOTES.md, B): two in-place operators on a slot array whose entry j
// stands for the function of the current degree r with index span − r + j.
//   * `raise` turns the values of degree r − 1 into those of degree r (Cox–de Boor).
//   * `differentiate` turns some derivative of the degree r − 1 functions into the next
//     derivative of the degree r functions, by the derivative formula of B-splines:
//     N'_{i,r} = r (N_{i,r−1} / (k_{i+r} − k_i) − N_{i+1,r−1} / (k_{i+r+1} − k_{i+1})),
//     which, being linear, also holds for every further derivative of both sides.
// The m-th derivatives of degree p are the degree p − m values passed through
// `differentiate` for degrees p − m + 1, ..., p.

/// Knot number `i`, read from `flat` which starts at knot number `offset` (0 outside it,
/// which the stated conditions rule out).
#[inline]
fn knot(flat: &[f64], offset: usize, i: usize) -> f64 {
    match i.checked_sub(offset) {
        Some(k) => flat.get(k).copied().unwrap_or(0.0),
        None => 0.0,
    }
}

/// `num / den` for a knot difference `den ≥ 0`, with the quotient taken as 0 when `den` is
/// 0 (the function it multiplies is then 0 too).
#[inline]
fn over(num: f64, den: f64) -> f64 {
    if den > 0.0 {
        num / den
    } else {
        0.0
    }
}

/// Slots 0 ..= r − 1 hold N_{span−r+1+j, r−1}(t); afterwards slots 0 ..= r hold
/// N_{span−r+j, r}(t). Needs `slots.len() > r` and `span ≥ r`.
#[inline]
fn raise(slots: &mut [f64], flat: &[f64], offset: usize, span: usize, t: f64, r: usize) {
    // Slot j of degree r draws on slots j − 1 and j of degree r − 1; going down from the top
    // reads each old slot before it is overwritten.
    for j in (0..=r).rev() {
        let mut value = 0.0;
        if j >= 1 {
            // N_{i,r−1} with i = span − r + j, over its support [k_i, k_{i+r}].
            let start = knot(flat, offset, span + j - r);
            let end = knot(flat, offset, span + j);
            value += over(t - start, end - start) * slots[j - 1];
        }
        if j < r {
            // N_{i+1,r−1}, over its support [k_{i+1}, k_{i+r+1}].
            let start = knot(flat, offset, span + j + 1 - r);
            let end = knot(flat, offset, span + j + 1);
            value += over(end - t, end - start) * slots[j];
        }
        slots[j] = value;
    }
}

/// Slots 0 ..= r − 1 hold some derivative of N_{span−r+1+j, r−1} at t; afterwards slots
/// 0 ..= r hold the next derivative of N_{span−r+j, r}. Needs `slots.len() > r`, `span ≥ r`.
#[inline]
fn differentiate(slots: &mut [f64], flat: &[f64], offset: usize, span: usize, r: usize) {
    let scale = r as f64;
    for j in (0..=r).rev() {
        let mut value = 0.0;
        if j >= 1 {
            let width = knot(flat, offset, span + j) - knot(flat, offset, span + j - r);
            value += over(slots[j - 1], width);
        }
        if j < r {
            let width = knot(flat, offset, span + j + 1) - knot(flat, offset, span + j + 1 - r);
            value -= over(slots[j], width);
        }
        slots[j] = scale * value;
    }
}

/// B1. The p + 1 basis functions not zero at `t` and, if `derivatives`, their first
/// derivatives (else zeros), in the first p + 1 entries of the arrays (the rest zero).
/// `N > p` is guaranteed. No allocation (called in inner loops).
pub fn basis_and_first<const N: usize>(flat: &[f64], offset: usize, span: usize, t: f64, p: usize, derivatives: bool) -> ([f64; N], [f64; N]) {
    let mut values = [0.0; N];
    let mut firsts = [0.0; N];
    if p >= N || span < p {
        return (values, firsts);
    }
    values[0] = 1.0;
    for r in 1..=p {
        if r == p && derivatives {
            firsts = values;
        }
        raise(&mut values, flat, offset, span, t, r);
    }
    if derivatives && p >= 1 {
        differentiate(&mut firsts, flat, offset, span, p);
    }
    (values, firsts)
}

/// B2. As B1, with values `[0]`, first derivatives `[1]` and second derivatives `[2]`
/// (all three always computed). No allocation.
pub fn basis_to_second<const N: usize>(flat: &[f64], offset: usize, span: usize, t: f64, p: usize) -> [[f64; N]; 3] {
    let mut values = [0.0; N];
    let mut firsts = [0.0; N];
    let mut seconds = [0.0; N];
    if p >= N || span < p {
        return [values, firsts, seconds];
    }
    values[0] = 1.0;
    for r in 1..=p {
        if r + 1 == p {
            seconds = values; // degree p − 2
        }
        if r == p {
            firsts = values; // degree p − 1
        }
        raise(&mut values, flat, offset, span, t, r);
    }
    if p >= 1 {
        differentiate(&mut firsts, flat, offset, span, p);
    }
    if p >= 2 {
        differentiate(&mut seconds, flat, offset, span, p - 1);
        differentiate(&mut seconds, flat, offset, span, p);
    }
    [values, firsts, seconds]
}

/// B3. The derivatives of orders 0 ..= `order` (order ≤ p) of the p + 1 basis functions not
/// zero at `t`: `result[k][j]` is the k-th derivative of N_{span−p+j,p}. Here `flat` starts
/// at knot 0 (offset 0).
pub fn basis_derivatives(flat: &[f64], span: usize, t: f64, p: usize, order: usize) -> Vec<Vec<f64>> {
    let width = p + 1;
    if span < p {
        return vec![vec![0.0; width]; order + 1];
    }
    // by_degree[q]: the values of the degree-q functions N_{span−q+j,q}, j = 0 ..= q.
    let mut by_degree = Vec::with_capacity(width);
    let mut slots = vec![0.0; width];
    slots[0] = 1.0;
    by_degree.push(slots.clone());
    for r in 1..=p {
        raise(&mut slots, flat, 0, span, t, r);
        by_degree.push(slots.clone());
    }
    (0..=order)
        .map(|m| {
            if m > p {
                return vec![0.0; width]; // a polynomial of degree p: higher derivatives vanish
            }
            let mut d = by_degree[p - m].clone();
            for r in p - m + 1..=p {
                differentiate(&mut d, flat, 0, span, r);
            }
            d
        })
        .collect()
}

// ---------------------------------------------------------------------------------------
// C. Smoothness of curves
// ---------------------------------------------------------------------------------------

/// How smooth a curve is required to be.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Continuity {
    C0,
    /// Tangent direction continuous (treat as C1 here).
    G1,
    C1,
    /// Curvature continuous (treat as C2 here).
    G2,
    C2,
    C3,
    /// Infinitely differentiable.
    CN,
}

impl Continuity {
    /// The number of continuous derivatives required (`i64::MAX` for CN).
    fn derivatives(self) -> i64 {
        match self {
            Continuity::C0 => 0,
            Continuity::G1 | Continuity::C1 => 1,
            Continuity::G2 | Continuity::C2 => 2,
            Continuity::C3 => 3,
            Continuity::CN => i64::MAX,
        }
    }
}

/// What C1 needs to know about a curve.
#[derive(Debug, Clone, PartialEq)]
pub enum CurveKind {
    /// Lines, circles, ellipses, hyperbolas, parabolas, single Bézier segments: infinitely
    /// differentiable everywhere.
    Smooth,
    /// A B-spline of `degree` with distinct knots `knots` (increasing) and their
    /// `multiplicities`. At an interior knot of multiplicity m the curve is C^(degree − m)
    /// (C^-1, a jump, if m > degree). A periodic B-spline repeats with period
    /// `knots.last − knots.first`; its first and last knots are the same point of the
    /// period, and the multiplicity there is that of the first knot.
    BSpline { degree: usize, knots: Vec<f64>, multiplicities: Vec<usize>, periodic: bool },
    /// A curve offset from `basis` (at a constant distance): one order less smooth than
    /// the basis wherever the basis is not infinitely smooth.
    Offset(Box<CurveKind>),
}

/// Where a curve is less than infinitely smooth.
struct Weak {
    /// Parameters with the order k of continuity there (C^k; −1 for a jump, lower still for
    /// offsets of jumps). For a periodic curve, one period's worth.
    points: Vec<(f64, i64)>,
    /// The period, for a periodic curve.
    period: Option<f64>,
    /// Magnitude of the knots, for the "same parameter" tolerance.
    scale: f64,
}

/// The weak points of a curve, or `None` if it is smooth everywhere.
fn weak_points(kind: &CurveKind) -> Option<Weak> {
    match kind {
        CurveKind::Smooth => None,
        CurveKind::Offset(basis) => weak_points(basis).map(|mut w| {
            for point in &mut w.points {
                point.1 -= 1;
            }
            w
        }),
        CurveKind::BSpline { degree, knots, multiplicities, periodic } => {
            let n = knots.len().min(multiplicities.len());
            let scale = knots[..n].iter().fold(0.0_f64, |m, k| m.max(k.abs()));
            let continuity = |i: usize| (i, *degree as i64 - multiplicities[i] as i64);
            let mut weak = Weak { points: Vec::new(), period: None, scale };
            if n < 2 {
                return Some(weak);
            }
            // Knots of multiplicity 0 are not knots and are skipped.
            let listed = |i: &usize| multiplicities[*i] > 0;
            if *periodic {
                let period = knots[n - 1] - knots[0];
                if period > 0.0 && period.is_finite() {
                    weak.period = Some(period);
                    weak.points = (0..n - 1).filter(listed).map(continuity).map(|(i, c)| (knots[i], c)).collect();
                }
            } else {
                weak.points = (1..n - 1).filter(listed).map(continuity).map(|(i, c)| (knots[i], c)).collect();
            }
            Some(weak)
        }
    }
}

/// C1. The increasing parameters `first`, then every parameter strictly between `first`
/// and `last` where the curve is less smooth than `continuity` requires, then `last`
/// (`first < last`; at least these two). The range may extend beyond a non-periodic
/// curve's knots (the curve is extended smoothly there) or over several periods of a
/// periodic one (breaks repeat every period). Parameters closer than 1e-12 (relative to the
/// knots' magnitude) to `first` or `last` are not listed twice.
pub fn intervals(kind: &CurveKind, first: f64, last: f64, continuity: Continuity) -> Vec<f64> {
    let mut result = vec![first];
    if let Some(weak) = weak_points(kind) {
        let need = continuity.derivatives();
        let near = 1e-12 * if weak.scale > 0.0 { weak.scale } else { 1.0 };
        let mut inside = Vec::new();
        let mut keep = |x: f64| {
            if x > first + near && x < last - near {
                inside.push(x);
            }
        };
        for &(at, has) in &weak.points {
            if has >= need {
                continue;
            }
            match weak.period {
                None => keep(at),
                Some(period) => {
                    // Copies at + n·period for every n that can land in the range.
                    let mut n = ((first - at) / period).floor();
                    let top = ((last - at) / period).ceil();
                    while n <= top {
                        keep(at + n * period);
                        n += 1.0;
                    }
                }
            }
        }
        inside.sort_by(f64::total_cmp);
        inside.dedup_by(|later, earlier| *later - *earlier <= near);
        result.extend(inside);
    }
    result.push(last);
    result
}

/// C2. The parameters where a curve of `kind` may be less smooth than elsewhere, for
/// algorithms that sample it: for a B-spline its interior knots (one period's worth for a
/// periodic one, without the period's ends), for an offset those of its basis, none for a
/// smooth curve.
pub fn breaks(kind: &CurveKind) -> Vec<f64> {
    match kind {
        CurveKind::Smooth => Vec::new(),
        CurveKind::Offset(basis) => breaks(basis),
        CurveKind::BSpline { knots, .. } => {
            if knots.len() < 3 {
                Vec::new()
            } else {
                knots[1..knots.len() - 1].to_vec()
            }
        }
    }
}

// ---------------------------------------------------------------------------------------
// D. Ordering the edges of a wire
// ---------------------------------------------------------------------------------------

/// One piece of a chain: the vertex it starts at and the one it ends at (vertex ids are
/// small integers; equal ids are the same vertex).
pub type Ends = (usize, usize);

/// The ordering engine shared by D1 and D2 (see NOTES.md, D).
///
/// `next(piece, busy)` picks a piece not `busy` that may follow `piece`; `previous(piece,
/// busy)` one that may come before it. Runs are seeded by the first piece in input order
/// not yet placed. From the seed the engine walks backwards until it finds no predecessor
/// (an open run: it starts at the piece reached) or comes back to the seed (a closed run:
/// it starts at the seed). It then lists the run from its start, and goes on from the seed
/// forwards while a successor exists.
fn order_runs(
    n: usize,
    mut next: impl FnMut(usize, &[bool]) -> Option<usize>,
    mut previous: impl FnMut(usize, &[bool]) -> Option<usize>,
) -> Vec<usize> {
    let mut busy = vec![false; n];
    let mut order = Vec::with_capacity(n);
    for seed in 0..n {
        if busy[seed] {
            continue;
        }
        // Backwards: path[0] is the seed, each further entry the predecessor of the one
        // before. Pieces on the path are busy (so the walk ends), except the seed, so that
        // reaching it again shows the run is closed.
        let mut path = vec![seed];
        let mut closed = false;
        while let Some(before) = previous(*path.last().unwrap_or(&seed), &busy) {
            if before == seed {
                closed = true;
                break;
            }
            busy[before] = true;
            path.push(before);
        }
        if closed {
            for &piece in &path[1..] {
                busy[piece] = false;
            }
            busy[seed] = true;
            order.push(seed);
        } else {
            busy[seed] = true;
            order.extend(path.iter().rev());
        }
        let mut current = seed;
        while let Some(after) = next(current, &busy) {
            busy[after] = true;
            order.push(after);
            current = after;
        }
    }
    order
}

/// D1. An order in which to travel `pieces` so that each ends where the next starts, as far
/// as possible: every maximal run of pieces meeting end to start is followed through; an
/// open run starts from its free end (a piece whose start no other piece ends at); a closed
/// run starts from the piece of it that comes first in `pieces`; runs are listed in the
/// order their first-listed piece comes in `pieces`. Pieces already in such an order keep
/// it (the result is then 0, 1, 2, ...). Returns a permutation of `0 .. pieces.len()`.
/// Deterministic.
pub fn connected_order(pieces: &[Ends]) -> Vec<usize> {
    // Pieces leaving / arriving at each vertex, in input order.
    let mut leaving: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut arriving: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, &(start, end)) in pieces.iter().enumerate() {
        leaving.entry(start).or_default().push(i);
        arriving.entry(end).or_default().push(i);
    }
    let first_free = |list: Option<&Vec<usize>>, busy: &[bool]| list.and_then(|l| l.iter().copied().find(|&j| !busy[j]));
    order_runs(
        pieces.len(),
        |i, busy| first_free(leaving.get(&pieces[i].1), busy),
        |i, busy| first_free(arriving.get(&pieces[i].0), busy),
    )
}

/// D2. As D1, for the pieces of one boundary loop read from a file, where ends that should
/// meet may be different vertices a little apart: a piece ending at vertex `a` may be
/// followed by one starting at vertex `b` when `a == b`, or else when their points are
/// within the larger of their tolerances (`position(id)` gives a vertex's point and
/// tolerance). Exact equality is preferred over nearness. When several pieces could follow
/// (two pieces leave one vertex, as around a seam), the one whose curve on the face
/// (`uv`: start and end in the face's parameters, when known) starts nearest to where the
/// current piece's ends is taken. Pieces already in order keep it.
pub fn travel_order(pieces: &[(Ends, Option<(Uv, Uv)>)], position: &dyn Fn(usize) -> (Point, f64)) -> Vec<usize> {
    // Each vertex's point and tolerance, asked once per vertex, in order of appearance.
    let mut places: HashMap<usize, (Point, f64)> = HashMap::new();
    for &((start, end), _) in pieces {
        for v in [start, end] {
            places.entry(v).or_insert_with(|| position(v));
        }
    }
    // 0: the same vertex; 1: vertices within tolerance; None: no meeting.
    let meeting = |a: usize, b: usize| -> Option<u8> {
        if a == b {
            return Some(0);
        }
        let (pa, ta) = places.get(&a)?;
        let (pb, tb) = places.get(&b)?;
        (pa.distance(*pb) <= ta.max(*tb)).then_some(1)
    };
    // Among the pieces j not busy that meet `vertex` at their end `side(j)`, the one with
    // the best (meeting, distance from `at` to `uv_side(j)`, index).
    let choose = |vertex: usize, at: Option<Uv>, busy: &[bool], leaving: bool| -> Option<usize> {
        let mut best: Option<(u8, f64, usize)> = None;
        for (j, &((start, end), uv)) in pieces.iter().enumerate() {
            if busy[j] {
                continue;
            }
            let (their_vertex, their_uv) = if leaving { (start, uv.map(|u| u.0)) } else { (end, uv.map(|u| u.1)) };
            let Some(tier) = meeting(vertex, their_vertex) else { continue };
            let distance = uv_distance(at, their_uv);
            let better = match best {
                None => true,
                Some((bt, bd, _)) => tier < bt || (tier == bt && distance.total_cmp(&bd).is_lt()),
            };
            if better {
                best = Some((tier, distance, j));
            }
        }
        best.map(|b| b.2)
    };
    order_runs(
        pieces.len(),
        |i, busy| choose(pieces[i].0 .1, pieces[i].1.map(|u| u.1), busy, true),
        |i, busy| choose(pieces[i].0 .0, pieces[i].1.map(|u| u.0), busy, false),
    )
}

/// Distance between two parameter points when both are known (else +∞; NaN counts as +∞).
fn uv_distance(a: Option<Uv>, b: Option<Uv>) -> f64 {
    match (a, b) {
        (Some(p), Some(q)) => {
            let d = (p[0] - q[0]).hypot(p[1] - q[1]);
            if d.is_nan() {
                f64::INFINITY
            } else {
                d
            }
        }
        _ => f64::INFINITY,
    }
}

// ---------------------------------------------------------------------------------------
// E. Checks on shapes (use the topology model's public operations)
// ---------------------------------------------------------------------------------------

/// E1. The faces at or below `shape` (each once) that have an inner loop not inside their
/// outer loop, judged in the face's surface parameters from the loops' 2D curves (each edge
/// use's 2D curve over its range, in the direction the loop travels it). A loop touching
/// the outer loop at points still counts as inside. Faces without an outer loop, or whose
/// loops lack 2D curves, are not reported. For a face on a closed surface (periodic in u or
/// v) loops may be shifted by a period: an inner loop inside the outer one after such a
/// shift is inside. Returns references to the faces, in the order the model lists them.
pub fn holes_outside(model: &Model, shape: Ref) -> Vec<Ref> {
    let Ok(faces) = model.ids_below(shape.id, Kind::Face) else { return Vec::new() };
    faces
        .into_iter()
        .filter(|&id| match id {
            AnyId::Face(face) => has_hole_outside(model, face),
            _ => false,
        })
        .map(Ref::to)
        .collect()
}

/// A loop drawn in a face's parameter plane: closed polyline, and how far its chords may
/// stray from the curves they stand for.
struct Outline {
    points: Vec<Uv>,
    chord_error: f64,
}

/// Parameter step for sampling 2D curves other than lines (1/256 of a turn for circles).
const ARC_STEP: f64 = std::f64::consts::PI / 128.0;

/// The loop's outline, or `None` if one of its uses has no 2D curve (or cannot be read).
fn outline(model: &Model, lp: &crate::topo::Loop) -> Option<Outline> {
    let mut points = Vec::new();
    let mut chord_error: f64 = 0.0;
    for &u in lp.uses() {
        let edge_use = model.edge_use(u).ok()?;
        let curve = edge_use.curve2()?;
        let (t0, t1) = model.edge_use_curve2_range(u).ok()?;
        let span = (t1 - t0).abs();
        let pieces = if let Curve2::Line(_) = curve {
            1
        } else {
            ((span / ARC_STEP).ceil() as usize).clamp(8, 4096)
        };
        if let Curve2::Circle(circle) = curve {
            let half = span / pieces as f64 / 2.0;
            chord_error = chord_error.max(circle.radius().abs() * (1.0 - half.cos()));
        }
        for k in 0..=pieces {
            let f = k as f64 / pieces as f64;
            let t = if edge_use.reversed() { t1 + (t0 - t1) * f } else { t0 + (t1 - t0) * f };
            let q = curve.point(t);
            points.push([q.x, q.y]);
        }
    }
    if let Some(&start) = points.first() {
        points.push(start);
    }
    Some(Outline { points, chord_error })
}

/// Whether the face has an inner loop outside its outer loop (false when it cannot be told).
fn has_hole_outside(model: &Model, face_id: FaceId) -> bool {
    let Ok(face) = model.face(face_id) else { return false };
    let mut outer = None;
    let mut inners = Vec::new();
    for &l in face.loops() {
        let Ok(lp) = model.loop_(l) else { return false };
        let Some(drawn) = outline(model, lp) else { return false };
        match lp.role() {
            LoopRole::Outer => {
                if outer.is_none() {
                    outer = Some(drawn);
                }
            }
            LoopRole::Inner => inners.push(drawn),
        }
    }
    let Some(outer) = outer else { return false };
    if outer.points.len() < 4 {
        return false; // fewer than three points around: no region to judge by
    }
    let surface = face.surface();
    let (period_u, period_v) = (surface.u_period(), surface.v_period());
    inners.iter().any(|inner| !inner.points.is_empty() && !inside_somehow(&outer, inner, period_u, period_v))
}

/// Whether `inner` lies inside `outer` (touching allowed), as it is or moved by whole periods
/// in the periodic directions.
fn inside_somehow(outer: &Outline, inner: &Outline, period_u: Option<f64>, period_v: Option<f64>) -> bool {
    let shifts = |period: Option<f64>, axis: usize| -> Vec<f64> {
        let mut ks = vec![0.0];
        let periodic = period.is_some();
        let period = period.unwrap_or(1.0);
        if periodic {
            let gap = middle(&outer.points, axis) - middle(&inner.points, axis);
            let k = (gap / period).round();
            for c in [k - 1.0, k, k + 1.0] {
                if c.is_finite() && !ks.contains(&c) {
                    ks.push(c);
                }
            }
        }
        ks.into_iter().map(|k| k * period).collect()
    };
    // Parameter planes have no fixed unit: the allowance for touching is relative to the
    // outer loop's size (as A1's), plus what the chords may cut off the curves.
    let size = extent(&[&outer.points]);
    let slack = outer.chord_error + inner.chord_error + (1e-9 * size).max(1e-14);
    let region = [outer.points.as_slice()];
    for du in shifts(period_u, 0) {
        for dv in shifts(period_v, 1) {
            let all_in = inner.points.iter().all(|q| {
                let q = [q[0] + du, q[1] + dv];
                inside_polylines(&region, q) || distance_to_polyline(&outer.points, q) <= slack
            });
            if all_in {
                return true;
            }
        }
    }
    false
}

/// Middle of the extent of `points` along `axis`.
fn middle(points: &[Uv], axis: usize) -> f64 {
    let (lo, hi) = points.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| (lo.min(q[axis]), hi.max(q[axis])));
    0.5 * (lo + hi)
}

/// Distance from `q` to the polyline through `points`.
fn distance_to_polyline(points: &[Uv], q: Uv) -> f64 {
    let mut best = f64::INFINITY;
    for pair in points.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let d = [b[0] - a[0], b[1] - a[1]];
        let len2 = d[0] * d[0] + d[1] * d[1];
        let f = if len2 > 0.0 { unit(((q[0] - a[0]) * d[0] + (q[1] - a[1]) * d[1]) / len2) } else { 0.0 };
        let gap = (a[0] + f * d[0] - q[0]).hypot(a[1] + f * d[1] - q[1]);
        if gap < best {
            best = gap;
        }
    }
    best
}

/// How serious a problem found by a shape check is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Severity {
    Error,
    Warning,
}

/// E2. True if no entry is an error (warnings are allowed; an empty list is valid).
pub fn is_valid(severities: &[Severity]) -> bool {
    !severities.contains(&Severity::Error)
}

#[cfg(test)]
mod tests;

pub(crate) mod set3;
pub(crate) mod set4a;
pub(crate) mod set4b;
pub(crate) mod set5;
pub(crate) mod set6;
pub(crate) mod set7;
pub(crate) mod set8;
pub(crate) mod set9;
pub(crate) mod set10;
pub(crate) mod set11;
pub(crate) mod set14;
pub(crate) mod set15;
pub(crate) mod set18;
pub(crate) mod set19;
pub(crate) mod set20;
pub(crate) mod set21;
pub(crate) mod set22;
pub(crate) mod set23;
pub(crate) mod set24;
pub(crate) mod set28;
pub(crate) mod set29;
pub(crate) mod set30;
pub(crate) mod set31;
pub(crate) mod set32;
pub(crate) mod set36;
pub(crate) mod set37;
pub(crate) mod set38;
pub(crate) mod set39;
pub(crate) mod set40;
pub(crate) mod set41;
pub(crate) mod set43;
pub(crate) mod set44;
pub(crate) mod set45;
pub(crate) mod set46;
