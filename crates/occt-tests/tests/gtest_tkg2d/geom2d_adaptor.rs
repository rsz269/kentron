//! Geom2dAdaptor_Test.cxx.
//!
//! `Geom2dAdaptor::MakeCurve` rebuilds a curve from an adaptor over a range; kentron has no
//! adaptor layer, its counterpart is the curve trimmed to that range, whose parameters must
//! stay those of the basis. A range longer than a period, (7, 21), is kept by OCCT; kentron
//! keeps a trim of a periodic curve within one period (see GTEST_PORTING.md).

use std::f64::consts::TAU;

use kentron::geometry::curve2::{Circle2, Curve2, Ellipse2, Line2, TrimmedCurve2};
use kentron::geometry::ParametricCurve;
use kentron::math::{Direction2, Frame2};
use occt_tests::assert_double_eq;

use crate::p2;

#[test]
fn make_curve_periodic_intervals_preserve_parameter_chart() {
    // OCCT's circle and ellipse here run clockwise (`isSense = false`).
    let frame = Frame2::new(p2(2.0, -3.0), Direction2::new(1.0, 2.0), false);
    let curves = [Curve2::Circle(Circle2::new(frame, 4.0)), Curve2::Ellipse(Ellipse2::new(frame, 5.0, 2.0))];
    let period = 2.0 * (-1.0f64).acos();
    for curve in &curves {
        for (first, last) in [(-8.0, -3.0), (5.0, 8.0), (7.0, 11.0), (0.0, period), (7.0, 7.0 + period), (7.0, 21.0)] {
            let expected_last = if last - first > TAU { first + (last - first) % TAU } else { last };
            let trim = TrimmedCurve2::new(curve.clone(), first, last);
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
    let line = Curve2::Line(Line2::new(p2(2.0, -3.0), Direction2::new(1.0, 2.0)));
    let trim = TrimmedCurve2::new(line.clone(), -5.0, 7.0);
    assert_double_eq!(trim.first_parameter(), -5.0);
    assert_double_eq!(trim.last_parameter(), 7.0);
    assert!(trim.point(-5.0).distance(line.point(-5.0)) <= 1e-12);
    assert!(trim.point(7.0).distance(line.point(7.0)) <= 1e-12);
}
