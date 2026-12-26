//! A read-only view of a curve over a parameter range, for the algorithms that take any
//! curve (point–curve extrema, deflection sampling, arc length, curve–plane intersection,
//! sweep trihedra, composite curves), and small helpers on parameters.
//!
//! The view evaluates a B-spline one-sidedly at the ends of its range (the piece inside the
//! range, not the one beyond a knot at the end) and on the piece just ahead of a knot that a
//! parameter misses by a rounding step, and lists the pieces of a requested continuity.

use std::sync::Arc;

use crate::geometry::curve::Curve;
use crate::geometry::{Continuity, ParametricCurve};
use crate::math::{Point, Vector};

/// A curve viewed over a parameter range `[first_parameter, last_parameter]`.
///
/// `basis_curve` gives an algorithm the curve itself where there is one, so that it can use
/// the curve's own data (a line's direction, a circle's radius, a B-spline's knots).
pub(crate) trait RangedCurve {
    fn first_parameter(&self) -> f64;
    fn last_parameter(&self) -> f64;
    /// Increasing breakpoints from the first to the last parameter (at least those two)
    /// between which the curve is at least `continuity`-continuous.
    fn intervals(&self, continuity: Continuity) -> Vec<f64>;
    fn value(&self, u: f64) -> Point;
    fn d1(&self, u: f64) -> (Point, Vector);
    fn d2(&self, u: f64) -> (Point, Vector, Vector);
    fn d3(&self, u: f64) -> (Point, Vector, Vector, Vector);
    /// The `n`-th derivative, `n ≥ 1`.
    fn dn(&self, u: f64, n: u32) -> Vector;
    /// The curve viewed; `None` where the view is not of one of kentron's curves.
    fn basis_curve(&self) -> Option<&Curve> {
        None
    }
}

/// The kinds of curve a [`CurveOnRange`] can view.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CurveKind {
    Line,
    Circle,
    Ellipse,
    Hyperbola,
    Parabola,
    Bezier,
    BSpline,
    Offset,
}

/// One of kentron's curves (never a trimmed one: its basis is taken) over a range, which may
/// reach beyond the curve's own (evaluation then extends it as the curve itself does).
/// Cloning shares the curve.
#[derive(Clone, Debug)]
pub(crate) struct CurveOnRange {
    curve: Arc<Curve>,
    first: f64,
    last: f64,
}

impl CurveOnRange {
    pub(crate) fn new(curve: &Curve, first: f64, last: f64) -> CurveOnRange {
        let mut basis = curve;
        while let Curve::Trimmed(t) = basis {
            basis = t.basis();
        }
        CurveOnRange { curve: Arc::new(basis.clone()), first, last }
    }

    /// The curve viewed (a trimmed curve's basis).
    pub(crate) fn curve(&self) -> &Curve {
        &self.curve
    }

    /// The same curve over `[first, last]`.
    pub(crate) fn trim(&self, first: f64, last: f64) -> CurveOnRange {
        CurveOnRange { curve: Arc::clone(&self.curve), first, last }
    }

    pub(crate) fn kind(&self) -> CurveKind {
        match &*self.curve {
            Curve::Line(_) => CurveKind::Line,
            Curve::Circle(_) => CurveKind::Circle,
            Curve::Ellipse(_) => CurveKind::Ellipse,
            Curve::Hyperbola(_) => CurveKind::Hyperbola,
            Curve::Parabola(_) => CurveKind::Parabola,
            Curve::Bezier(_) => CurveKind::Bezier,
            Curve::BSpline(_) => CurveKind::BSpline,
            Curve::Offset(_) => CurveKind::Offset,
            Curve::Trimmed(_) => unreachable!("a view keeps a trimmed curve's basis"),
        }
    }

    /// The derivatives of orders `0..=order` at `u` as coordinates, taken from one side where
    /// `u` is an end of the range or a knot ([`crate::pieces::set36::one_sided_jet`]); `None`
    /// elsewhere, where the curve's own evaluation applies.
    fn piece_derivatives(&self, u: f64, order: usize) -> Option<Vec<[f64; 3]>> {
        let Curve::BSpline(b) = &*self.curve else { return None };
        struct Pieces<'a>(&'a crate::geometry::curve::BSplineCurve);
        impl crate::pieces::set36::PiecewiseCurve for Pieces<'_> {
            fn knots(&self) -> &[f64] {
                self.0.knots()
            }
            fn period(&self) -> Option<f64> {
                let k = self.0.knots();
                self.0.is_periodic().then(|| k[k.len() - 1] - k[0])
            }
            fn piece(&self, i: usize, u: f64, order: usize) -> Vec<[f64; 3]> {
                self.0.span_derivatives(u, i, order)
            }
        }
        let knots = b.knots();
        let &[k0, .., kn] = knots else { return None };
        // (Well inside a piece both ways agree.)
        let margin = 1e-11 * [k0, kn, u].iter().fold(1.0f64, |m, k| m.max(k.abs()));
        let w = if b.is_periodic() { in_period(u, k0, kn) } else { u };
        let i = knots.partition_point(|&k| k < w - margin);
        let at_knot = knots.get(i).is_some_and(|&k| k <= w + margin);
        // (Outside the range, as the curve goes on there.)
        let inside = u >= self.first - margin && u <= self.last + margin;
        let (first, last) = (unbounded(self.first), unbounded(self.last));
        (at_knot && inside).then(|| crate::pieces::set36::one_sided_jet(&Pieces(b), first, last, u, order))
    }
}

/// A bound of a range as the clean-room pieces take it: beyond any length, infinite.
pub(super) fn unbounded(bound: f64) -> f64 {
    if bound.abs() >= 1e99 { bound * f64::INFINITY } else { bound }
}

fn point_of(c: [f64; 3]) -> Point {
    Point::new(c[0], c[1], c[2])
}

fn vector_of(c: [f64; 3]) -> Vector {
    Vector::new(c[0], c[1], c[2])
}

impl RangedCurve for CurveOnRange {
    fn first_parameter(&self) -> f64 {
        self.first
    }

    fn last_parameter(&self) -> f64 {
        self.last
    }

    fn intervals(&self, continuity: Continuity) -> Vec<f64> {
        crate::pieces::intervals(&curve_kind(&self.curve), self.first, self.last, pieces_continuity(continuity))
    }

    fn value(&self, u: f64) -> Point {
        match self.piece_derivatives(u, 0) {
            Some(d) => point_of(d[0]),
            None => self.curve.point(u),
        }
    }

    fn d1(&self, u: f64) -> (Point, Vector) {
        match self.piece_derivatives(u, 1) {
            Some(d) => (point_of(d[0]), vector_of(d[1])),
            None => self.curve.d1(u),
        }
    }

    fn d2(&self, u: f64) -> (Point, Vector, Vector) {
        match self.piece_derivatives(u, 2) {
            Some(d) => (point_of(d[0]), vector_of(d[1]), vector_of(d[2])),
            None => self.curve.d2(u),
        }
    }

    fn d3(&self, u: f64) -> (Point, Vector, Vector, Vector) {
        match self.piece_derivatives(u, 3) {
            Some(d) => (point_of(d[0]), vector_of(d[1]), vector_of(d[2]), vector_of(d[3])),
            None => self.curve.d3(u),
        }
    }

    fn dn(&self, u: f64, n: u32) -> Vector {
        if let Some(d) = self.piece_derivatives(u, n as usize) {
            return vector_of(d[n as usize]);
        }
        if let (Curve::Offset(o), 3) = (&*self.curve, n) {
            if let Some(v) = crate::geometry::eval::offset_third_derivative(o, u) {
                return v;
            }
        }
        self.curve.dn(u, n)
    }

    fn basis_curve(&self) -> Option<&Curve> {
        Some(&self.curve)
    }
}

/// `u` shifted by whole periods `last − first` into `[first, last)`; unchanged for infinite
/// values or a degenerate period.
pub(crate) fn in_period(u: f64, first: f64, last: f64) -> f64 {
    crate::pieces::set40::wrap(u, first, last)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::bspline::BSplineCurve;
    use std::f64::consts::{PI, TAU};

    /// A degree-2 B-spline with a C0 knot at 0.5 (a corner).
    fn corner() -> Curve {
        let poles = vec![Point::new(0.0, 0.0, 0.0), Point::new(1.0, 1.0, 0.0), Point::new(2.0, 0.0, 0.0), Point::new(3.0, 2.0, 0.0), Point::new(4.0, 0.0, 0.0)];
        Curve::BSpline(BSplineCurve::new(poles, vec![0.0, 0.5, 1.0], vec![3, 2, 3], 2))
    }

    #[test]
    fn pieces_at_a_corner() {
        let c = corner();
        let Curve::BSpline(b) = &c else { unreachable!() };
        let left = b.span_derivatives(0.5, 0, 1)[1];
        let right = b.span_derivatives(0.5, 1, 1)[1];
        assert!((left[1] - right[1]).abs() > 1.0, "a corner: {left:?} {right:?}");
        let v = |a: Vector| [a.x, a.y, a.z];
        assert_eq!(v(CurveOnRange::new(&c, 0.0, 0.5).d1(0.5).1), left);
        assert_eq!(v(CurveOnRange::new(&c, 0.5, 1.0).d1(0.5).1), right);
        let just_below = 0.5f64.next_down();
        let d = CurveOnRange::new(&c, 0.0, 1.0).d1(just_below).1;
        let expected = b.span_derivatives(just_below, 1, 1)[1];
        assert_eq!(v(d), expected);
        // Further below, the left piece.
        let d = CurveOnRange::new(&c, 0.0, 1.0).d1(0.49).1;
        assert!((d.y - b.span_derivatives(0.49, 0, 1)[1][1]).abs() < 1e-12);
    }

    #[test]
    fn breakpoints_at_a_corner() {
        let c = corner();
        let whole = CurveOnRange::new(&c, 0.0, 1.0);
        assert_eq!(whole.intervals(Continuity::C1), [0.0, 0.5, 1.0]);
        assert_eq!(whole.intervals(Continuity::C0), [0.0, 1.0]);
        let half = CurveOnRange::new(&c, 0.5, 1.0);
        assert_eq!(half.intervals(Continuity::C1), [0.5, 1.0]);
        assert_eq!(whole.kind(), CurveKind::BSpline);
    }

    #[test]
    fn periodic_breakpoints_over_two_periods() {
        let poles: Vec<Point> = (0..6).map(|i| {
            let a = TAU * i as f64 / 6.0;
            Point::new(a.cos(), a.sin(), 0.0)
        }).collect();
        let knots: Vec<f64> = (0..=6).map(|i| i as f64).collect();
        let b = BSplineCurve::new_periodic(poles, knots, vec![1; 7], 3);
        let c = Curve::BSpline(b);
        let view = CurveOnRange::new(&c, 0.0, 12.0);
        let got = view.intervals(Continuity::CN);
        let expected: Vec<f64> = (0..=12).map(|i| i as f64).collect();
        assert_eq!(got, expected);
        // Within the knot period, as the curve itself.
        let p = view.value(1.3);
        let q = c.point(1.3);
        assert!((p - q).length() < 1e-14);
        let _ = PI;
    }

    #[test]
    fn trimmed_curves_unwrap() {
        let line = Curve::Line(crate::geometry::curve::Line::new(Point::ORIGIN, crate::math::Direction::new(1.0, 0.0, 0.0)));
        let a = CurveOnRange::new(&line, -1.0, 2.0);
        assert_eq!(a.intervals(Continuity::C2), [-1.0, 2.0]);
        assert_eq!(a.kind(), CurveKind::Line);
        let t = a.trim(0.0, 1.0);
        assert_eq!((t.first_parameter(), t.last_parameter()), (0.0, 1.0));
    }
}

/// What [`crate::pieces::intervals`] needs to know about a curve.
fn curve_kind(curve: &Curve) -> crate::pieces::CurveKind {
    use crate::pieces::CurveKind;
    match curve {
        Curve::BSpline(b) => CurveKind::BSpline { degree: b.degree(), knots: b.knots().to_vec(), multiplicities: b.multiplicities().to_vec(), periodic: b.is_periodic() },
        Curve::Offset(o) => CurveKind::Offset(Box::new(curve_kind(o.basis()))),
        Curve::Trimmed(t) => curve_kind(t.basis()),
        _ => CurveKind::Smooth,
    }
}

fn pieces_continuity(c: Continuity) -> crate::pieces::Continuity {
    use crate::pieces::Continuity as P;
    match c {
        Continuity::C0 => P::C0,
        Continuity::G1 => P::G1,
        Continuity::C1 => P::C1,
        Continuity::G2 => P::G2,
        Continuity::C2 => P::C2,
        Continuity::C3 => P::C3,
        Continuity::CN => P::CN,
    }
}
