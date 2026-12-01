//! Geom_TrimmedCurve_Test.cxx.
//!
//! OCCT's `TransformedParameter`/`ReversedParameter` are the identity for a circle and
//! `first + last - t` for a reversed trim: they are written out.

use std::f64::consts::{PI, TAU};

use kentron::geometry::curve::{Circle, Curve, TrimmedCurve};
use kentron::geometry::ParametricCurve;
use kentron::math::{Direction, Frame, Point, Transform, Transformable, Vector};
use occt_tests::assert_double_eq;

use crate::p;

/// `CopyPreservesAuthoredPeriodicRangesAndOwnership`: a clone keeps the range and is
/// independent of the original. A range longer than a period, (-8, 8), is kept by OCCT;
/// kentron keeps a trim of a periodic curve within one period (`last` moved by whole
/// periods into `(first, first + 2π]`, see GTEST_PORTING.md).
#[test]
fn copy_preserves_authored_periodic_ranges_and_ownership() {
    let circle = Curve::Circle(Circle::new(Frame::from_z(p(1.0, 2.0, 3.0), Direction::new(0.0, 0.3, 1.0)), 5.0));
    for (first, last) in [(-1.2, -0.2), (7.0, 11.0), (-8.0, 8.0), (7.0, 7.0 + 2.0 * PI)] {
        let expected_last = if last - first > TAU { first + (last - first) % TAU } else { last };
        let curve = TrimmedCurve::new(circle.clone(), first, last);
        let mut copy = curve.clone();
        assert_double_eq!(copy.first_parameter(), first);
        assert_double_eq!(copy.last_parameter(), expected_last);
        for t in [first, 0.5 * (first + expected_last), expected_last] {
            assert!(copy.point(t).distance(curve.point(t)) <= 1e-12, "{first}..{last}: t {t}");
        }
        let start = curve.start_point();
        copy = copy.transformed(&Transform::translation(Vector::new(3.0, 4.0, 5.0)));
        assert!(copy.start_point().distance(start) > 1.0);
        assert!(curve.start_point().distance(start) <= 1e-12);
    }
}

#[test]
fn transformed_preserves_authored_periodic_chart() {
    let curve = Curve::Trimmed(TrimmedCurve::new(Curve::Circle(Circle::new(Frame::WORLD, 5.0)), 7.0, 11.0));
    for transform in [
        Transform::IDENTITY,
        Transform::scaling(p(1.0, 2.0, 3.0), 2.5),
        Transform::mirror_plane(Point::ORIGIN, Direction::X),
    ] {
        let copy = curve.transformed(&transform);
        assert_double_eq!(copy.first_parameter(), 7.0);
        assert_double_eq!(copy.last_parameter(), 11.0);
        for t in [7.0, 9.0, 11.0] {
            let expected = curve.point(t).transformed(&transform);
            assert!(copy.point(t).distance(expected) <= 1e-12, "{transform:?}: t {t}");
        }
    }
    assert_double_eq!(curve.first_parameter(), 7.0);
    assert_double_eq!(curve.last_parameter(), 11.0);
}

#[test]
fn reversed_preserves_authored_periodic_chart() {
    let curve = Curve::Trimmed(TrimmedCurve::new(Curve::Circle(Circle::new(Frame::WORLD, 5.0)), 7.0, 11.0));
    let mut reversed = curve.clone();
    reversed.reverse();
    assert_double_eq!(reversed.first_parameter(), curve.reversed_parameter(11.0));
    assert_double_eq!(reversed.last_parameter(), curve.reversed_parameter(7.0));
    assert!(reversed.point(reversed.first_parameter()).distance(curve.end_point()) <= 1e-12);
    assert!(reversed.point(reversed.last_parameter()).distance(curve.start_point()) <= 1e-12);
}
