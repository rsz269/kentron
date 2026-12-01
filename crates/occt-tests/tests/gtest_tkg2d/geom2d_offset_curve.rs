//! Geom2d_OffsetCurve_Test.cxx and Adaptor2d_OffsetCurve_Test.cxx.

use kentron::geometry::convert::{self, CurveApproximationOptions};
use kentron::geometry::curve2::{BezierCurve2, Circle2, Curve2, Ellipse2, Line2, OffsetCurve2, TrimmedCurve2};
use kentron::geometry::{measure, Continuity, ParametricCurve};
use kentron::math::{Direction2, Frame2};
use kentron::tolerance;

use crate::{assert_point2_near, p2};

const TOL: f64 = tolerance::LINEAR;

fn line() -> Curve2 {
    Curve2::Line(Line2::new(p2(0.0, 0.0), Direction2::X))
}

#[test]
fn offset_value_and_setter() {
    let mut c = OffsetCurve2::new(Curve2::Circle(Circle2::new(Frame2::WORLD, 5.0)), 2.0);
    assert_eq!(c.offset(), 2.0);
    c.set_offset(10.0);
    assert_eq!(c.offset(), 10.0);
}

#[test]
fn offset_circle_properties() {
    let c = OffsetCurve2::new(Curve2::Circle(Circle2::new(Frame2::WORLD, 5.0)), 2.0);
    assert!(c.is_periodic() && c.is_closed());
    // Offsetting to the right of a counter-clockwise circle grows it (OCCT's
    // Geom2d_OffsetCurve: P + offset·(T.y, -T.x)/|T|).
    assert!((c.point(0.0).distance(p2(0.0, 0.0)) - 7.0).abs() <= TOL);
}

#[test]
fn offset_line_points() {
    // Right of a line along +X is -Y.
    assert_point2_near(OffsetCurve2::new(line(), 2.0).point(3.0), p2(3.0, -2.0), TOL);
    assert_point2_near(OffsetCurve2::new(line(), -2.0).point(3.0), p2(3.0, 2.0), TOL);
    assert_point2_near(OffsetCurve2::new(line(), 0.0).point(3.0), p2(3.0, 0.0), TOL);
    let (_, d1) = OffsetCurve2::new(line(), 2.0).d1(1.0);
    assert!((d1.x - 1.0).abs() <= TOL && d1.y.abs() <= TOL);
}

#[test]
fn offset_line_domain() {
    let c = OffsetCurve2::new(line(), 1.0);
    assert!(!c.is_closed() && !c.is_periodic());
    assert_eq!(c.basis(), &line());
    assert!((c.resolution(0.01) - 0.01).abs() <= 1.0e-12);
}

/// fclasses/bug31381: approximating an offset of a rational B-spline circle keeps its
/// length.
#[test]
fn rational_bspline_offset_approximation_keeps_length() {
    let circle = Curve2::Circle(Circle2::new(Frame2::WORLD, 1.0));
    let bspline = convert::curve2_to_bspline(&circle).unwrap();
    let offset = Curve2::Offset(OffsetCurve2::new(Curve2::BSpline(bspline), -0.5));
    let options = CurveApproximationOptions {
        tolerance: 1.0e-4,
        continuity: Continuity::C2,
        max_segments: 25,
        max_degree: 5,
    };
    let approximation = convert::approximate_curve2(&offset, &options).unwrap();
    let length = measure::length2(&Curve2::BSpline(approximation.curve));
    // The offset is a circle of radius 0.5. OCCT expects its own approximation's length,
    // 3.1415850499856011, within 1e-6; see GTEST_PORTING.md.
    assert!((length - std::f64::consts::PI).abs() <= 1.0e-5, "{length}");
}

// ---- Tests added upstream at OCCT 4dbfdcc ----

#[test]
fn trimmed_periodic_basis_preserves_captured_parameter_chart() {
    let circle = Curve2::Circle(Circle2::new(Frame2::WORLD, 5.0));
    for shift in [-8.0, 0.0, 8.0] {
        let (first, last) = (shift + 0.25, shift + 1.75);
        let source = Curve2::Trimmed(TrimmedCurve2::new(circle.clone(), first, last));
        let offset = OffsetCurve2::new(source, 1.0);
        assert_eq!(offset.first_parameter(), first);
        assert_eq!(offset.last_parameter(), last);
        assert_eq!(offset.basis().first_parameter(), first);
        assert_eq!(offset.basis().last_parameter(), last);
        for i in 0..=17 {
            let t = first + (last - first) * i as f64 / 17.0;
            let q = offset.point(t);
            assert!((q.x - 6.0 * t.cos()).abs() <= 1e-12 && (q.y - 6.0 * t.sin()).abs() <= 1e-12, "t = {t}: {q:?}");
        }
    }
}

/// `EvalD3_RegularAndSmallEllipse_AgreesWithLowerOrders` (OCCT's adaptor, a second
/// evaluation path, has no counterpart).
#[test]
fn eval_d3_regular_and_small_ellipse_agrees_with_lower_orders() {
    for scale in [1.0, 1.0e-45] {
        let ellipse = Curve2::Ellipse(Ellipse2::new(Frame2::WORLD, 2.0 * scale, scale));
        let offset = OffsetCurve2::new(ellipse, 0.25 * scale);
        for t in [0.0, 0.37, 1.2] {
            let (_, _, d2) = offset.d2(t);
            let (_, _, e2, _) = offset.d3(t);
            assert!((e2.x / scale - d2.x / scale).abs() <= 1e-12 && (e2.y / scale - d2.y / scale).abs() <= 1e-12, "scale {scale} t {t}");
        }
        let (_, _, d2, d3) = offset.d3(0.0);
        assert!((d2.x / scale + 3.0).abs() <= 1e-12, "scale {scale}: {d2:?}");
        assert!((d3.y / scale + 6.0).abs() <= 1e-12, "scale {scale}: {d3:?}");
    }
}

/// The offset of p(u) = (u, u²) by 1/4 at u = 1: the third derivative of the unit normal
/// (2u, -1)/√(4u² + 1) is (72, 48)/(25√5), a quarter of it here; the basis has none.
#[test]
fn eval_d3_parabolic_basis_matches_analytic_derivative() {
    let basis = Curve2::Bezier(BezierCurve2::new(vec![p2(0.0, 0.0), p2(0.5, 0.0), p2(1.0, 1.0)]));
    let (_, _, _, d3) = OffsetCurve2::new(basis, 0.25).d3(1.0);
    let denominator = 25.0 * 5f64.sqrt();
    assert!((d3.x - 18.0 / denominator).abs() <= 1e-12 && (d3.y - 12.0 / denominator).abs() <= 1e-12, "{d3:?}");
}

#[test]
fn scaled_parabola_has_finite_third_normal_derivative() {
    for scale in [1.0, 1.0e-45, 1.0e-53, 1.0e53] {
        let basis = Curve2::Bezier(BezierCurve2::new(vec![p2(0.0, 0.0), p2(0.5 * scale, 0.0), p2(scale, scale)]));
        let offset = OffsetCurve2::new(basis, 0.25);
        let (_, _, at_zero_d2, at_zero) = offset.d3(0.0);
        assert!((at_zero.x + 6.0).abs() <= 1e-12 && at_zero.y.abs() <= 1e-12, "scale {scale}: {at_zero:?}");
        let (_, _, _, at_one) = offset.d3(1.0);
        let denominator = 25.0 * 5f64.sqrt();
        assert!((at_one.x - 18.0 / denominator).abs() <= 1e-12 && (at_one.y - 12.0 / denominator).abs() <= 1e-12, "scale {scale}: {at_one:?}");
        let (_, _, d2) = offset.d2(0.0);
        assert!((at_zero_d2.y - d2.y).abs() <= 1e-12 * scale.max(1.0), "scale {scale}");
    }
}
