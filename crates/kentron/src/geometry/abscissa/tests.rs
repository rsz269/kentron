//! Arc lengths and their inverse (and the arc-length reparametrisation built on them)
//! against closed forms and against references computed to a much finer tolerance.

use std::f64::consts::PI;
use crate::geometry::curve::Curve;

use super::*;
use crate::geometry::ranged::CurveOnRange;
use crate::geometry::curve::BSplineCurve;
use crate::math::{Point, Vector};

/// The helix `(r cos t, r sin t, h t)`, a view without a kind.
struct Helix {
    r: f64,
    h: f64,
    first: f64,
    last: f64,
}

impl RangedCurve for Helix {
    fn first_parameter(&self) -> f64 {
        self.first
    }
    fn last_parameter(&self) -> f64 {
        self.last
    }
    fn intervals(&self, _: Continuity) -> Vec<f64> {
        vec![self.first, self.last]
    }
    fn value(&self, t: f64) -> Point {
        Point::new(self.r * t.cos(), self.r * t.sin(), self.h * t)
    }
    fn d1(&self, t: f64) -> (Point, Vector) {
        (self.value(t), Vector::new(-self.r * t.sin(), self.r * t.cos(), self.h))
    }
    fn d2(&self, t: f64) -> (Point, Vector, Vector) {
        let (p, d1) = self.d1(t);
        (p, d1, Vector::new(-self.r * t.cos(), -self.r * t.sin(), 0.0))
    }
    fn d3(&self, t: f64) -> (Point, Vector, Vector, Vector) {
        let (p, d1, d2) = self.d2(t);
        (p, d1, d2, Vector::new(self.r * t.sin(), -self.r * t.cos(), 0.0))
    }
    fn dn(&self, t: f64, n: u32) -> Vector {
        match n {
            1 => self.d1(t).1,
            2 => self.d2(t).2,
            _ => self.d3(t).3,
        }
    }
}

fn whole(curve: &Curve) -> CurveOnRange {
    use crate::geometry::ParametricCurve;
    CurveOnRange::new(curve, curve.first_parameter(), curve.last_parameter())
}

/// A cubic B-spline over `[0, 4]` with a C1 knot at 1, a C0 corner at 2 and a C2 knot at 3.
fn cornered_cubic() -> Curve {
    let poles = vec![
        Point::new(0.0, 0.0, 0.0),
        Point::new(1.0, 2.0, 0.0),
        Point::new(2.0, 2.5, 0.5),
        Point::new(3.0, 1.0, 1.0),
        Point::new(4.0, 0.0, 1.0),
        Point::new(4.5, 1.5, 0.5),
        Point::new(5.0, 3.0, 0.0),
        Point::new(6.0, 2.0, -1.0),
        Point::new(7.0, 0.0, 0.0),
        Point::new(8.0, 1.0, 1.0),
    ];
    Curve::BSpline(BSplineCurve::new(poles, vec![0.0, 1.0, 2.0, 3.0, 4.0], vec![4, 2, 3, 1, 4], 3))
}

/// A quintic B-spline with single knots.
fn quintic() -> Curve {
    let poles: Vec<Point> = (0..9)
        .map(|i| {
            let t = i as f64;
            Point::new(t, (t * 1.3).sin() * 2.0, (t * 0.7).cos())
        })
        .collect();
    Curve::BSpline(BSplineCurve::new(poles, vec![0.0, 1.0, 2.0, 3.0, 4.0], vec![6, 1, 1, 1, 6], 5))
}

/// A periodic cubic B-spline over `[0, 6]`.
fn periodic() -> Curve {
    let poles: Vec<Point> = (0..6)
        .map(|i| {
            let t = i as f64 * PI / 3.0;
            Point::new(2.0 * t.cos(), t.sin(), 0.4 * (2.0 * t).sin())
        })
        .collect();
    Curve::BSpline(BSplineCurve::new_periodic(poles, (0..=6).map(|i| i as f64).collect(), vec![1; 7], 3))
}

#[test]
fn kronrod_rules_are_exact_for_polynomials() {
    for degree in 0..=22 {
        let f = |x: f64| x.powi(degree);
        let (a, b) = (-0.3f64, 1.7f64);
        let exact = (b.powi(degree + 1) - a.powi(degree + 1)) / (degree + 1) as f64;
        let (k, e) = kronrod(&f, a, b);
        assert!((k - exact).abs() <= 1e-14 * exact.abs().max(1.0), "degree {degree}: {k} vs {exact}");
        if degree <= 13 {
            assert!(e <= 1e-14 * exact.abs().max(1.0), "degree {degree}: Gauss off by {e}");
        }
    }
}

/// The complete elliptic integral of the second kind, by the arithmetic-geometric mean.
fn elliptic_e(k: f64) -> f64 {
    let (mut a, mut g) = (1.0f64, (1.0 - k * k).sqrt());
    let mut sum = 0.5 * k * k;
    let mut power = 0.5;
    for _ in 0..40 {
        let c = 0.5 * (a - g);
        let (na, ng) = (0.5 * (a + g), (a * g).sqrt());
        a = na;
        g = ng;
        power *= 2.0;
        sum += power * c * c;
        if c.abs() < 1e-17 {
            break;
        }
    }
    PI / (2.0 * a) * (1.0 - sum)
}

/// A reference length to `1e-13`.
fn reference(curve: &dyn RangedCurve, u1: f64, u2: f64) -> f64 {
    length_between(curve, u1, u2, Some(1e-13))
}

