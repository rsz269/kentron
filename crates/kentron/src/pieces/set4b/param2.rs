//! The parameter plane of a face: coordinates by axis, where a 2D curve crosses a
//! parameter line, whether a curve runs along one, which side of one it lies on, and the
//! affine correspondence between two parameter ranges.
//!
//! Lines and circles are handled in closed form: a line meets the line
//! `coordinate = value` at most once (a linear equation); a circle meets it where
//! `A cos t + B sin t = D`, written as `R cos(t - phase) = D`.
//!
//! Every other kind (`Bezier2` stands for splines, ellipses, offsets...) is handled
//! through `Curve2::point` and `Curve2::d1` only; see [`searched_crossings`].

#[allow(unused_imports)]
use crate::geometry::{ParametricCurve, ParametricSurface};
use std::f64::consts::TAU;

use crate::geometry::curve2::Curve2;
use crate::math::Point2;
use crate::math::Vector2;

/// Two points of the parameter plane closer than this (in parameter units) are taken to be
/// the same point; a coordinate within this of a line's value is on the line; crossings of
/// one curve closer than this (in curve parameter) are one place.
pub(crate) const PARAM_TOL: f64 = 1e-9;

/// A 2D direction component below this counts as zero (the line is parallel to the axis).
const PARALLEL: f64 = 1e-12;

/// Most turns of a circle looked at in one range (guards against absurd ranges).
const MAX_TURNS: usize = 4096;

/// The search for crossings of a general curve: the range is first cut into this many
/// equal intervals, ...
const START_INTERVALS: usize = 64;
/// ... an interval is halved at most this many times, ...
const MAX_DEPTH: u32 = 60;
/// ... an interval narrower than this (in curve parameter) is not halved any more ...
const LEAF_WIDTH: f64 = 0.1 * PARAM_TOL;
/// ... and the whole search makes at most this many evaluations of the curve.
const EVAL_BUDGET: usize = 200_000;

/// How far the Hermite cubic of an interval may miss the curve's coordinate at the
/// quarter points, relative to the change of the coordinate over the interval, for the
/// interval to be taken as monotone.
const MODEL_TOL: f64 = 0.05;

/// Points sampled to decide whether a general curve runs along a line, and on which side
/// of a line it lies.
const ALONG_SAMPLES: usize = 128;
const SIDE_SAMPLES: usize = 16;

/// Coordinate `axis` of a point: 0 is u (x), 1 is v (y).
pub(crate) fn coord(p: Point2, axis: usize) -> f64 {
    if axis == 0 {
        p.x
    } else {
        p.y
    }
}

fn vcoord(v: Vector2, axis: usize) -> f64 {
    if axis == 0 {
        v.x
    } else {
        v.y
    }
}

/// The parameter in range `to` that corresponds to `s` in range `from` under the
/// increasing affine map between them; `s` itself when the ranges are equal.
pub(crate) fn map_param(s: f64, from: (f64, f64), to: (f64, f64)) -> f64 {
    if from == to {
        s
    } else {
        to.0 + (s - from.0) / (from.1 - from.0) * (to.1 - to.0)
    }
}

/// Parameters `t` with `lo < t < hi` at which `curve` crosses the line `coordinate axis =
/// value` from one side to the other, increasing. A curve that only touches the line
/// gives nothing there.
pub(crate) fn crossings(curve: &Curve2, (lo, hi): (f64, f64), axis: usize, value: f64) -> Vec<f64> {
    let mut out = Vec::new();
    match curve {
        Curve2::Line(l) => {
            let speed = if axis == 0 { l.direction.x() } else { l.direction.y() };
            if speed.abs() > PARALLEL {
                let t = (value - coord(l.origin, axis)) / speed;
                if t > lo && t < hi {
                    out.push(t);
                }
            }
        }
        Curve2::Circle(c) => {
            let (fx, fy) = (c.frame().x(), c.frame().y());
            let a = c.radius() * if axis == 0 { fx.x() } else { fx.y() };
            let b = c.radius() * if axis == 0 { fy.x() } else { fy.y() };
            let reach = a.hypot(b);
            let gap = value - coord(c.frame().origin(), axis);
            if reach > 0.0 && gap.abs() < reach * (1.0 - PARALLEL) {
                let phase = b.atan2(a);
                let half = (gap / reach).acos();
                for base in [phase - half, phase + half] {
                    let mut t = base + ((lo - base) / TAU).ceil() * TAU;
                    for _ in 0..MAX_TURNS {
                        // Also stops on a NaN `t` (not reachable for finite input).
                        if t >= hi || t.is_nan() {
                            break;
                        }
                        if t > lo {
                            out.push(t);
                        }
                        t += TAU;
                    }
                }
            }
            out.sort_by(f64::total_cmp);
            out.dedup_by(|x, y| (*x - *y).abs() <= PARAM_TOL);
        }
        _ => out = searched_crossings(curve, (lo, hi), axis, value),
    }
    out
}

/// Whether `curve`, over `range`, runs along the line `coordinate axis = value`: every
/// point of it within [`PARAM_TOL`] of the line.
pub(crate) fn lies_along(curve: &Curve2, (lo, hi): (f64, f64), axis: usize, value: f64) -> bool {
    match curve {
        Curve2::Line(l) => {
            let speed = if axis == 0 { l.direction.x() } else { l.direction.y() };
            speed.abs() <= PARALLEL && (coord(l.origin, axis) - value).abs() <= PARAM_TOL
        }
        Curve2::Circle(c) => c.radius() == 0.0 && (coord(c.frame().origin(), axis) - value).abs() <= PARAM_TOL,
        _ => (0..=ALONG_SAMPLES).all(|i| {
            let t = lo + (hi - lo) * i as f64 / ALONG_SAMPLES as f64;
            (coord(curve.point(t), axis) - value).abs() <= PARAM_TOL
        }),
    }
}

/// The signed distance (in the coordinate) from the line `coordinate axis = value` of the
/// point of `curve` over `range` farthest from it, among points sampled inside the range.
/// Its sign tells the side of a curve that does not cross the line, also when the curve
/// touches the line somewhere (at its middle, say).
pub(crate) fn side_offset(curve: &Curve2, (lo, hi): (f64, f64), axis: usize, value: f64) -> f64 {
    let mut best = 0.0f64;
    for i in 1..SIDE_SAMPLES {
        let t = lo + (hi - lo) * i as f64 / SIDE_SAMPLES as f64;
        let off = coord(curve.point(t), axis) - value;
        if off.abs() > best.abs() {
            best = off;
        }
    }
    best
}

// ---------------------------------------------------------------------------------------
// Crossings of a general smooth curve, from point and first derivative only
// ---------------------------------------------------------------------------------------

/// The function whose sign changes are wanted: `f(t) = coordinate(point(t)) - value` and
/// its derivative `g(t)`, counting evaluations.
struct Probe<'a> {
    curve: &'a Curve2,
    axis: usize,
    value: f64,
    evals: usize,
}

#[derive(Clone, Copy)]
struct Sample {
    t: f64,
    f: f64,
    g: f64,
}

impl Probe<'_> {
    fn at(&mut self, t: f64) -> Sample {
        self.evals += 1;
        let (p, d) = self.curve.d1(t);
        Sample { t, f: coord(p, self.axis) - self.value, g: vcoord(d, self.axis) }
    }
}

/// Which side of the line a value of `f` is on; zero counts with the positive side, so a
/// curve passing exactly through a sample point is seen crossing once, and one touching
/// it exactly from below gives two crossings at one place, which cancel (see
/// [`keep_odd_clusters`]).
fn above(f: f64) -> bool {
    f >= 0.0
}

/// Every crossing of a smooth curve with the line, found from `point` and `d1` only.
///
/// Method: the range is cut into [`START_INTERVALS`] intervals. An interval is accepted
/// as *monotone* when the derivative has one strict sign at its ends, its middle and its
/// quarter points, and the cubic fitted to the values and derivatives at its ends (Hermite
/// interpolation) matches the curve at the middle and quarter points; a monotone interval
/// holds a crossing exactly when `f` changes sign over it, and the crossing is found by
/// Newton steps kept inside a shrinking bracket. Any other interval is halved, so the
/// search closes in on every turning point of `f`, and two crossings around a turning
/// point fall into separate monotone intervals, however close they are, down to
/// [`LEAF_WIDTH`]. Halving stops there (or at [`MAX_DEPTH`] or when the
/// [`EVAL_BUDGET`] is spent), and a remaining interval is judged by the sign of `f` at
/// its ends alone. Finally crossings closer than [`PARAM_TOL`] are grouped: a group of
/// even size is a touch (the curve comes back), one of odd size is one crossing. And two
/// consecutive crossings between which the curve goes past the line by no more than
/// [`PARAM_TOL`] are a touch too (rounding can push a touching curve just past the line).
///
/// No method that only evaluates a curve can be certain for every smooth curve; this one
/// assumes that the curve does not turn more than once between the five samples of an
/// interval in a way the cubic does not show, which holds for the boundary curves of
/// faces at the sizes used here.
pub(crate) fn searched_crossings(curve: &Curve2, (lo, hi): (f64, f64), axis: usize, value: f64) -> Vec<f64> {
    if !lo.is_finite() || !hi.is_finite() || lo >= hi {
        return Vec::new();
    }
    let mut probe = Probe { curve, axis, value, evals: 0 };
    let mut roots = Vec::new();
    let n = START_INTERVALS;
    let starts: Vec<Sample> = (0..=n)
        .map(|i| {
            let t = if i == n { hi } else { lo + (hi - lo) * i as f64 / n as f64 };
            probe.at(t)
        })
        .collect();
    // Depth-first, last interval pushed first, so intervals are taken in order.
    let mut stack: Vec<(Sample, Sample, u32)> = starts.windows(2).rev().map(|w| (w[0], w[1], 0)).collect();
    while let Some((a, b, depth)) = stack.pop() {
        let changes = above(a.f) != above(b.f);
        let leaf = b.t - a.t <= LEAF_WIDTH || depth >= MAX_DEPTH || probe.evals >= EVAL_BUDGET;
        if leaf {
            if changes {
                roots.push(solve(&mut probe, a, b));
            }
            continue;
        }
        let w = b.t - a.t;
        let q1 = probe.at(a.t + 0.25 * w);
        let m = probe.at(a.t + 0.5 * w);
        let q3 = probe.at(a.t + 0.75 * w);
        if monotone(a, b, &[q1, m, q3]) {
            if changes {
                roots.push(solve(&mut probe, a, b));
            }
        } else {
            stack.push((m, b, depth + 1));
            stack.push((a, m, depth + 1));
        }
    }
    roots.sort_by(f64::total_cmp);
    let roots = keep_odd_clusters(&roots);
    drop_shallow_pairs(&mut probe, &roots)
}

/// Removes pairs of consecutive crossings between which the curve goes past the line by
/// no more than [`PARAM_TOL`] (in the coordinate): such a pair is a touch, made two
/// crossings only by rounding.
fn drop_shallow_pairs(probe: &mut Probe, roots: &[f64]) -> Vec<f64> {
    const PROBES: usize = 8;
    let mut out = Vec::with_capacity(roots.len());
    let mut i = 0;
    while i < roots.len() {
        if i + 1 < roots.len() {
            let (a, b) = (roots[i], roots[i + 1]);
            let deepest = (1..PROBES)
                .map(|k| probe.at(a + (b - a) * k as f64 / PROBES as f64).f.abs())
                .fold(0.0f64, f64::max);
            if deepest <= PARAM_TOL {
                i += 2;
                continue;
            }
        }
        out.push(roots[i]);
        i += 1;
    }
    out
}

/// Whether `f` may be taken as monotone over [a, b] (see [`searched_crossings`]).
fn monotone(a: Sample, b: Sample, inner: &[Sample]) -> bool {
    let positive = a.g > 0.0;
    let strict = |g: f64| if positive { g > 0.0 } else { g < 0.0 };
    if !strict(a.g) || !strict(b.g) || !inner.iter().all(|s| strict(s.g)) {
        return false;
    }
    let w = b.t - a.t;
    let tol = MODEL_TOL * (b.f - a.f).abs();
    inner.iter().all(|s| {
        let x = (s.t - a.t) / w;
        let (x2, x3) = (x * x, x * x * x);
        let cubic = (2.0 * x3 - 3.0 * x2 + 1.0) * a.f
            + (x3 - 2.0 * x2 + x) * w * a.g
            + (3.0 * x2 - 2.0 * x3) * b.f
            + (x3 - x2) * w * b.g;
        (cubic - s.f).abs() <= tol
    })
}

/// The crossing inside [a, b], where `f` changes side: Newton steps from the middle,
/// falling back to halving whenever a step would leave the bracket; the bracket shrinks
/// every step. Accurate to far better than [`PARAM_TOL`].
fn solve(probe: &mut Probe, mut a: Sample, mut b: Sample) -> f64 {
    if b.f == 0.0 {
        return b.t;
    }
    let mut t = 0.5 * (a.t + b.t);
    for _ in 0..200 {
        let s = probe.at(t);
        if s.f == 0.0 {
            return t;
        }
        if above(s.f) == above(a.f) {
            a = s;
        } else {
            b = s;
        }
        if b.t - a.t <= 1e-15 * a.t.abs().max(b.t.abs()).max(1.0) {
            break;
        }
        let newton = s.t - s.f / s.g;
        t = if s.g != 0.0 && newton > a.t && newton < b.t { newton } else { 0.5 * (a.t + b.t) };
    }
    0.5 * (a.t + b.t)
}

/// Groups crossings closer than [`PARAM_TOL`] (sorted input): an odd group is one
/// crossing (its middle member), an even group a touch (nothing).
fn keep_odd_clusters(roots: &[f64]) -> Vec<f64> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < roots.len() {
        let mut j = i + 1;
        while j < roots.len() && roots[j] - roots[j - 1] <= PARAM_TOL {
            j += 1;
        }
        if (j - i) % 2 == 1 {
            out.push(roots[i + (j - i) / 2]);
        }
        i = j;
    }
    out
}
