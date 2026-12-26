//! The Frenet frame of a spine piece: tangent `T`, principal normal `N` and binormal `B`,
//! the basis of every pipe frame law.
//!
//! A piece is a curve travelled from `first` to `last` (backwards when `last < first`); the
//! frame belongs to the curve as travelled, so tangents point the way of travel. Where the
//! textbook formula `B = C′ × C″ / |C′ × C″|` has no value, the frame is
//! [`crate::pieces::set37::frame_at`]'s limit, from the side of the stretch it is asked in:
//! the parameters where the curvature passes through zero are found once at construction and
//! split the curve's intervals. Along straight stretches the normal and binormal are the
//! default ones of the tangent ([`Frame::from_z`]: `N` its X axis, `B` its Y axis).

use crate::error::{Error, Result};
use crate::pieces::set37;
use crate::geometry::ranged::{RangedCurve, CurveKind, CurveOnRange};
use crate::geometry::curve::Curve;
use crate::geometry::{Continuity, ParametricCurve};
use crate::math::{Direction, Frame, Point, Vector};

/// Parameters closer than this are one point (singular points, and their distance to
/// interval bounds).
const SAME_PARAMETER: f64 = 1e-9;

/// A curve view of the piece as travelled, with the range of its parameter: the curve
/// itself from `first` to `last`, or, backwards, a reversed copy over the reversed range.
pub(super) fn travelled(curve: &Curve, first: f64, last: f64) -> (CurveOnRange, f64, f64) {
    if last >= first {
        return (CurveOnRange::new(curve, first, last), first, last);
    }
    let mut reversed = curve.clone();
    reversed.reverse();
    let (a, b) = (curve.reversed_parameter(first), curve.reversed_parameter(last));
    (CurveOnRange::new(&reversed, a, b), a, b)
}

/// The unit vector along `v`.
pub(super) fn unit(v: Vector) -> Vector {
    v * (1.0 / v.length())
}

/// `v` turned about the unit `axis` by `angle` (Rodrigues).
pub(super) fn rotate_about(v: Vector, axis: Vector, angle: f64) -> Vector {
    let (s, c) = angle.sin_cos();
    v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
}

/// `v` turned by the least rotation taking the unit vector `from` onto the unit vector
/// `to` (about `from × to`); unchanged where the two are parallel to the last bit.
pub(super) fn least_rotation(v: Vector, from: Vector, to: Vector) -> Vector {
    let axis = from.cross(to);
    let s = axis.length();
    if s == 0.0 {
        return v;
    }
    let c = from.dot(to);
    rotate_about(v, axis * (1.0 / s), s.atan2(c))
}

/// The angle turning `a` onto `b` about the unit `axis` (both perpendicular to it), in
/// `(−π, π]`.
pub(super) fn signed_angle(a: Vector, b: Vector, axis: Vector) -> f64 {
    axis.dot(a.cross(b)).atan2(a.dot(b))
}

/// The default normal and binormal of the unit tangent `t`: the X and Y axes of
/// [`Frame::from_z`].
pub(super) fn default_normal(t: Vector) -> (Vector, Vector) {
    let frame = Frame::from_z(Point::ORIGIN, Direction::from_vector(t));
    (Vector::from(frame.x()), Vector::from(frame.y()))
}

/// The unit tangent of `view` at `u`: along `C′`, or its limit where that is lost in rounding;
/// not a number where the curve stands still.
pub(super) fn unit_tangent(view: &CurveOnRange, u: f64) -> Vector {
    let jet = Jet::new(view, u);
    let span = (view.last_parameter() - view.first_parameter()).abs();
    let size = (jet.point - Point::ORIGIN).length() + jet.d2.length() * span * span;
    if jet.d1.length() * span > 1e-6 * size {
        return unit(jet.d1);
    }
    match set37::frame_at(&jet, u) {
        set37::Moving::Frame(f) => vector(f.tangent),
        set37::Moving::Straight(t) => vector(t),
        set37::Moving::Nowhere => Vector::new(f64::NAN, f64::NAN, f64::NAN),
    }
}

/// A curve view as the clean-room frame pieces see it, with its derivatives at one place
/// (which they ask for again and again).
pub(super) struct Jet<'a> {
    view: &'a CurveOnRange,
    u: f64,
    point: Point,
    d1: Vector,
    d2: Vector,
}

impl<'a> Jet<'a> {
    pub(super) fn new(view: &'a CurveOnRange, u: f64) -> Jet<'a> {
        let (point, d1, d2) = view.d2(u);
        Jet { view, u, point, d1, d2 }
    }
}

impl set37::Jet for Jet<'_> {
    fn derivative(&self, u: f64, n: u32) -> [f64; 3] {
        match n {
            0 if u == self.u => xyz(self.point - Point::ORIGIN),
            0 => xyz(self.view.value(u) - Point::ORIGIN),
            1 if u == self.u => xyz(self.d1),
            2 if u == self.u => xyz(self.d2),
            _ => xyz(self.view.dn(u, n)),
        }
    }

    fn range(&self) -> (f64, f64) {
        (self.view.first_parameter(), self.view.last_parameter())
    }
}

pub(super) fn xyz(v: Vector) -> [f64; 3] {
    [v.x, v.y, v.z]
}

pub(super) fn vector(a: [f64; 3]) -> Vector {
    Vector::new(a[0], a[1], a[2])
}

/// Whether `curve` is a straight line: a line, or a spline whose poles lie on one but for
/// rounding.
fn straight(curve: &Curve) -> bool {
    let poles = match curve {
        Curve::Line(_) => return true,
        Curve::BSpline(s) => s.poles(),
        Curve::Bezier(s) => s.poles(),
        _ => return false,
    };
    let far = poles.iter().map(|&p| (p - poles[0], (p - Point::ORIGIN).length())).fold((Vector::new(0.0, 0.0, 0.0), 0.0f64), |(v, size), (w, s)| {
        (if w.length() > v.length() { w } else { v }, size.max(s))
    });
    let (along, size) = far;
    along.length() > 1e-9 * size && poles.iter().all(|&p| (p - poles[0]).cross(unit(along)).length() <= 8.0 * f64::EPSILON * size)
}

/// A Frenet frame: unit tangent, normal and binormal.
#[derive(Clone, Copy, Debug)]
pub(super) struct Trihedron {
    pub t: Vector,
    pub n: Vector,
    pub b: Vector,
}

/// The Frenet frame along a travelled curve.
#[derive(Clone, Debug)]
pub(super) struct Frenet {
    curve: CurveOnRange,
    /// The C2 breaks merged with the singular points, from the first parameter to the last.
    intervals: Vec<f64>,
    /// Straight: the default frame everywhere.
    straight: bool,
}

impl Frenet {
    /// The frame along `curve` (a travelled view, see [`travelled`]), its singular points
    /// searched for unless it is a line or a conic.
    pub(super) fn new(curve: CurveOnRange) -> Frenet {
        Self::build(curve, true)
    }

    /// The frame without the search for singular points: for laws that ask only for
    /// tangents, or for the frame at the curve's ends.
    pub(super) fn without_singular_points(curve: CurveOnRange) -> Frenet {
        Self::build(curve, false)
    }

    fn build(curve: CurveOnRange, search: bool) -> Frenet {
        let kind = curve.kind();
        let straight = straight(curve.curve());
        let breaks = curve.intervals(Continuity::C2);
        let analytic = matches!(kind, CurveKind::Line | CurveKind::Circle | CurveKind::Ellipse | CurveKind::Hyperbola | CurveKind::Parabola);
        let mut intervals = breaks.clone();
        if search && !analytic && !straight {
            for w in breaks.windows(2) {
                intervals.extend(singular_points(&curve, w[0], w[1]));
            }
        }
        intervals.sort_by(f64::total_cmp);
        Frenet { curve, intervals, straight }
    }

    pub(super) fn first(&self) -> f64 {
        self.curve.first_parameter()
    }

    pub(super) fn last(&self) -> f64 {
        self.curve.last_parameter()
    }

    /// The bounds of the intervals the frame is smooth on.
    pub(super) fn intervals(&self) -> &[f64] {
        &self.intervals
    }

    /// The interval holding `u`: the first of two sharing it as a bound.
    pub(super) fn interval_from_left(&self, u: f64) -> usize {
        let n = self.intervals.len() - 1;
        self.intervals[1..].partition_point(|&b| b < u).min(n - 1)
    }

    /// The interval holding `u`: the one starting at it where it is a bound (the last at the
    /// end).
    #[cfg(test)]
    pub(super) fn interval_from_right(&self, u: f64) -> usize {
        let n = self.intervals.len() - 1;
        self.intervals.partition_point(|&a| a <= u).clamp(1, n) - 1
    }

    /// The parameter at fraction `s` of the way.
    pub(super) fn at_fraction(&self, s: f64) -> f64 {
        let (a, b) = (self.first(), self.last());
        if s == 1.0 { b } else { a + (b - a) * s }
    }

    /// The frame at `u` on the whole curve: the curve's own side at interior knots (the span
    /// starting there), inwards at the ends.
    #[cfg(test)]
    pub(super) fn frame(&self, u: f64) -> Trihedron {
        self.frame_in(u, self.interval_from_right(u)).expect("a frame")
    }

    /// The curve restricted to interval `i` (one-sided evaluation at its bounds).
    fn view(&self, i: usize) -> CurveOnRange {
        if self.intervals.len() == 2 {
            return self.curve.clone();
        }
        self.curve.trim(self.intervals[i], self.intervals[i + 1])
    }

    /// The frame at `u` seen from interval `i` (one-sided at its bounds). An error where the
    /// curve stands still.
    pub(super) fn frame_in(&self, u: f64, i: usize) -> Result<Trihedron> {
        let view = self.view(i);
        let along = |t: Vector| {
            let (n, b) = default_normal(t);
            Trihedron { t, n, b }
        };
        if self.straight {
            let t = unit_tangent(&view, u);
            return if t.length().is_finite() { Ok(along(t)) } else { Err(standing_still()) };
        }
        match set37::frame_at(&Jet::new(&view, u), u) {
            set37::Moving::Frame(f) => Ok(Trihedron { t: vector(f.tangent), n: vector(f.normal), b: vector(f.binormal) }),
            set37::Moving::Straight(t) => Ok(along(vector(t))),
            set37::Moving::Nowhere => Err(standing_still()),
        }
    }
}

fn standing_still() -> Error {
    Error::Failed("a pipe's spine with no tangent".into())
}

/// The interior zeros of `C′ × C″` on the C2 stretch `[a, b]` of `curve`, increasing.
///
/// `|C′ × C″|` is sampled densely (per knot span); at each local minimum of the samples the
/// cross product is projected on its change across the minimum, and a sign change of that
/// projection is solved for by bisection. A root where `|C′ × C″|` is not below `1e-9` of
/// its largest sampled value is not a zero (a space curve passing near one).
fn singular_points(curve: &CurveOnRange, a: f64, b: f64) -> Vec<f64> {
    let view = curve.trim(a, b);
    let spans = view.intervals(Continuity::CN);
    let per_span = match curve.curve() {
        Curve::BSpline(s) => (4 * s.degree()).max(12),
        Curve::Bezier(s) => (4 * s.degree()).max(16),
        _ => 24,
    };
    let mut us = Vec::with_capacity(per_span * (spans.len() - 1) + 1);
    for w in spans.windows(2) {
        for k in 0..per_span {
            us.push(w[0] + (w[1] - w[0]) * k as f64 / per_span as f64);
        }
    }
    us.push(b);
    let cross = |u: f64| {
        let (_, d1, d2) = view.d2(u);
        d1.cross(d2)
    };
    let xs: Vec<Vector> = us.iter().map(|&u| cross(u)).collect();
    let rs: Vec<f64> = xs.iter().map(|x| x.length()).collect();
    let largest = rs.iter().copied().fold(0.0, f64::max);
    if !(largest > 0.0) {
        return Vec::new();
    }
    let mut found: Vec<f64> = Vec::new();
    for k in 1..us.len() - 1 {
        if !(rs[k] <= rs[k - 1] && rs[k] <= rs[k + 1]) {
            continue;
        }
        let root = if rs[k] == 0.0 {
            Some(us[k])
        } else {
            let along = xs[k + 1] - xs[k - 1];
            let f = |u: f64| cross(u).dot(along);
            bisect(&f, us[k - 1], us[k + 1])
        };
        let Some(s) = root else { continue };
        if cross(s).length() > 1e-9 * largest {
            continue;
        }
        if s - a <= SAME_PARAMETER || b - s <= SAME_PARAMETER || found.last().is_some_and(|&p| s - p <= SAME_PARAMETER) {
            continue;
        }
        found.push(s);
    }
    found
}

/// A sign change of `f` in `[lo, hi]`, by bisection to the last bit; `None` without one.
fn bisect(f: &dyn Fn(f64) -> f64, lo: f64, hi: f64) -> Option<f64> {
    let (mut lo, mut hi) = (lo, hi);
    let (mut flo, fhi) = (f(lo), f(hi));
    if flo == 0.0 {
        return Some(lo);
    }
    if fhi == 0.0 {
        return Some(hi);
    }
    if flo.signum() == fhi.signum() {
        return None;
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        let fm = f(mid);
        if fm == 0.0 {
            return Some(mid);
        }
        if fm.signum() == flo.signum() {
            lo = mid;
            flo = fm;
        } else {
            hi = mid;
        }
    }
    Some(if flo.abs() <= f(hi).abs() { lo } else { hi })
}

/// The Frenet frame law of one spine piece (a pipe's Frenet mode).
#[derive(Clone, Debug)]
pub(super) struct FrenetLaw {
    frenet: Frenet,
}

impl FrenetLaw {
    /// The law along `curve` travelled from `first` to `last`.
    pub(super) fn new(curve: &Curve, first: f64, last: f64) -> FrenetLaw {
        let (view, _, _) = travelled(curve, first, last);
        FrenetLaw { frenet: Frenet::new(view) }
    }

    /// The tangent and normal at fraction `fraction` of the way, seen from the interval
    /// holding it (the one before where it is a bound).
    pub(super) fn at_fraction(&self, fraction: f64) -> Result<(Vector, Vector)> {
        let u = self.frenet.at_fraction(fraction);
        let f = self.frenet.frame_in(u, self.frenet.interval_from_left(u))?;
        Ok((f.t, f.n))
    }
}

#[cfg(test)]
#[path = "frenet_tests.rs"]
mod tests;
