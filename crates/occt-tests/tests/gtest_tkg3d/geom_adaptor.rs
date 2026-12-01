//! GeomAdaptor_Test.cxx.
//!
//! `GeomAdaptor::MakeCurve` rebuilds a curve from an adaptor over a range; kentron has no
//! adaptor layer, its counterpart is the curve trimmed to that range, whose parameters must
//! stay those of the basis. A range longer than a period, (7, 21), is kept by OCCT; kentron
//! keeps a trim of a periodic curve within one period (see GTEST_PORTING.md).

use std::f64::consts::TAU;

use kentron::geometry::curve::{Circle, Curve, Ellipse, Line, TrimmedCurve};
use kentron::geometry::ParametricCurve;
use kentron::math::{Direction, Frame};
use occt_tests::assert_double_eq;

use crate::p;

#[test]
fn make_curve_periodic_intervals_preserve_parameter_chart() {
    let frame = Frame::from_z(p(2.0, -3.0, 1.0), Direction::new(1.0, 1.0, 1.0));
    let curves = [Curve::Circle(Circle::new(frame, 4.0)), Curve::Ellipse(Ellipse::new(frame, 5.0, 2.0))];
    let period = 2.0 * (-1.0f64).acos();
    for curve in &curves {
        for (first, last) in [(-8.0, -3.0), (5.0, 8.0), (7.0, 11.0), (0.0, period), (7.0, 7.0 + period), (7.0, 21.0)] {
            let expected_last = if last - first > TAU { first + (last - first) % TAU } else { last };
            let trim = TrimmedCurve::new(curve.clone(), first, last);
            assert_double_eq!(trim.first_parameter(), first);
            assert_double_eq!(trim.last_parameter(), expected_last);
            for t in [first, 0.5 * (first + expected_last), expected_last] {
                assert!(trim.point(t).distance(curve.point(t)) <= 1e-12, "{first}..{last}: t {t}");
                assert!((trim.d1(t).1 - curve.d1(t).1).length() <= 1e-12, "{first}..{last}: t {t}");
            }
        }
    }
}

#[test]
fn make_curve_bounded_line_preserves_interval() {
    let line = Curve::Line(Line::new(p(2.0, -3.0, 1.0), Direction::new(1.0, 2.0, 3.0)));
    let trim = TrimmedCurve::new(line.clone(), -5.0, 7.0);
    assert_double_eq!(trim.first_parameter(), -5.0);
    assert_double_eq!(trim.last_parameter(), 7.0);
    assert!(trim.point(-5.0).distance(line.point(-5.0)) <= 1e-12);
    assert!(trim.point(7.0).distance(line.point(7.0)) <= 1e-12);
}
