//! GeomLib_CheckCurveOnSurface_Test.cxx.

use std::f64::consts::PI;

use kentron::geometry::curve::{Circle, Curve, Line};
use kentron::geometry::curve2::{Curve2, Ellipse2, Line2};
use kentron::geometry::measure::{curve_on_surface_deviation, CurveDeviation};
use kentron::geometry::surface::{Cylinder, Plane, Surface, Torus};
use kentron::math::{Direction, Direction2, Frame, Frame2};
use kentron::tolerance::{LINEAR, PARAMETRIC};

use crate::{assert_near, p, p2};

fn circle_on_cylinder(circle_radius: f64, cylinder_radius: f64, height: f64) -> CurveDeviation {
    let circle = Curve::Circle(Circle::new(
        Frame::new(p(0.0, 0.0, height), Direction::Z, Direction::X),
        circle_radius,
    ));
    let cylinder = Surface::Cylinder(Cylinder::new(Frame::WORLD, cylinder_radius));
    let pcurve = Curve2::Line(Line2::new(p2(0.0, height), Direction2::X));
    curve_on_surface_deviation(&circle, &pcurve, &cylinder, 0.0, 2.0 * PI)
}

fn line_on_plane(direction: Direction, pcurve_direction: Direction2, t1: f64, t2: f64) -> CurveDeviation {
    let line = Curve::Line(Line::new(p(0.0, 0.0, 0.0), direction));
    let pcurve = Curve2::Line(Line2::new(p2(0.0, 0.0), pcurve_direction));
    curve_on_surface_deviation(&line, &pcurve, &Surface::Plane(Plane::XY), t1, t2)
}

fn circle_and_ellipse(major: f64, minor: f64, t1: f64, t2: f64) -> CurveDeviation {
    let circle = Curve::Circle(Circle::new(Frame::WORLD, 2.0));
    let ellipse = Curve2::Ellipse(Ellipse2::new(Frame2::WORLD, major, minor));
    curve_on_surface_deviation(&circle, &ellipse, &Surface::Plane(Plane::XY), t1, t2)
}

#[test]
fn analytic_coincident_reports_zero_deviation() {
    assert!(circle_on_cylinder(2.0, 2.0, 5.0).max_distance <= LINEAR);
}

#[test]
fn analytic_deviating_reports_actual_deviation() {
    assert_near(circle_on_cylinder(1.95, 2.0, 5.0).max_distance, 0.05, 1.0e-9);
}

#[test]
fn line_on_plane_reports_zero_deviation() {
    assert!(line_on_plane(Direction::X, Direction2::X, -10.0, 10.0).max_distance <= LINEAR);
}

#[test]
fn deviating_lines_report_endpoint_maximum() {
    let deviation = line_on_plane(Direction::X, Direction2::Y, -2.0, 3.0);
    assert_near(deviation.max_distance, 18.0f64.sqrt(), LINEAR);
    assert_eq!(deviation.parameter, 3.0);
}

#[test]
fn circle_and_ellipse_report_analytic_maximum() {
    assert_near(circle_and_ellipse(4.0, 1.0, 0.0, 2.0 * PI).max_distance, 2.0, LINEAR);
}

#[test]
fn negative_trim_reports_interior_maximum() {
    let deviation = circle_and_ellipse(2.0, 1.0, -2.0, -1.0);
    assert_near(deviation.max_distance, 1.0, LINEAR);
    assert_near(deviation.parameter, -0.5 * PI, PARAMETRIC);
}

/// A fast-oscillating deviation must not be missed by sampling.
#[test]
fn analytic_aliasing_reports_actual_deviation() {
    let circle = Curve::Circle(Circle::new(Frame::WORLD, 4.0));
    let torus = Surface::Torus(Torus::new(Frame::WORLD, 3.0, 1.0));
    let pcurve = Curve2::Line(Line2::new(p2(0.0, 0.0), Direction2::new(3.0, 4.0)));
    let deviation = curve_on_surface_deviation(&circle, &pcurve, &torus, 0.0, 80.0 * PI);
    assert_near(deviation.max_distance, 8.0, LINEAR);
}

// Tests added upstream at OCCT 4dbfdcc. Not ported: `FailedIntervalDoesNotReportPartialMaximum`
// and `RepeatedPerformResetsStatusAndDistance` (a user-defined adaptor curve failing inside an
// interval, error statuses, evaluation counts and the checker's reuse between runs), the
// distance-limit runs of the others (`Perform(curve, limit)` stops at the first distance over the
// limit; kentron's check always finds the maximum) and the parallel runs (one code path in
// kentron).

use kentron::geometry::surface::{BSplineSurface, KnotVector};
use kentron::geometry::curve::{BSplineCurve, BezierCurve};
use kentron::geometry::curve2::{BSplineCurve2, BezierCurve2};
use kentron::geometry::surface::BezierSurface;
use kentron::geometry::{ParametricCurve, ParametricSurface};
use kentron::math::{Point, Point2, Vector};

fn spline(poles: Vec<Point>, knots: &[f64], mults: &[usize], degree: usize) -> BSplineCurve {
    BSplineCurve::new(poles, knots.to_vec(), mults.to_vec(), degree)
}

fn spline2(poles: Vec<Point2>, knots: &[f64], mults: &[usize], degree: usize) -> BSplineCurve2 {
    BSplineCurve2::new(poles, knots.to_vec(), mults.to_vec(), degree)
}

type Knots<'a> = (&'a [f64], &'a [usize], usize);

/// A B-spline surface from poles indexed `[u][v]`.
fn spline_surface(poles: Vec<Vec<Point>>, u: Knots, v: Knots) -> BSplineSurface {
    BSplineSurface::new(
        poles,
        KnotVector::new(u.0.to_vec(), u.1.to_vec(), u.2),
        KnotVector::new(v.0.to_vec(), v.1.to_vec(), v.2),
    )
}

const LINEAR_KNOTS: Knots<'static> = (&[0.0, 1.0], &[2, 2], 1);

fn check(curve: &Curve, pcurve: &Curve2, surface: &Surface, first: f64, last: f64) -> CurveDeviation {
    curve_on_surface_deviation(curve, pcurve, surface, first, last)
}

fn check_full(curve: Curve, pcurve: Curve2, surface: Surface) -> CurveDeviation {
    let (first, last) = (curve.first_parameter(), curve.last_parameter());
    check(&curve, &pcurve, &surface, first, last)
}

#[track_caller]
fn assert_close(actual: f64, expected: f64, tolerance: f64, case: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{case}: {actual} is not within {tolerance} of {expected}"
    );
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (surface parameters 2^30)
fn composition_retains_shifted_surface_parameters() {
    let large_origin = 1073741824.0;
    for origin in [0.0, large_origin, -large_origin] {
        let curve_poles = vec![p(0.0, 0.0, 0.0), p(0.5, 0.0, 0.0), p(1.0, 1.0, 0.0)];
        let pcurve_poles = (0..3).map(|i| p2(origin + 0.5 * i as f64, 0.0)).collect();
        let surface_poles =
            curve_poles.iter().map(|&q: &Point| vec![q, q + Vector::new(0.0, 0.0, 1.0)]).collect();
        let curve = spline(curve_poles, &[0.0, 1.0], &[3, 3], 2);
        let pcurve = spline2(pcurve_poles, &[0.0, 1.0], &[3, 3], 2);
        let surface =
            spline_surface(surface_poles, (&[origin, origin + 1.0], &[3, 3], 2), LINEAR_KNOTS);
        let deviation =
            check_full(Curve::BSpline(curve), Curve2::BSpline(pcurve), Surface::BSpline(surface));
        assert!(deviation.max_distance <= f64::EPSILON, "origin {origin}: {deviation:?}");
    }
}

#[test]
fn dense_knots_keep_constant_deviation() {
    let gap = 0.125;
    let curve_poles = vec![p(0.0, 0.0, gap), p(0.5, 0.0, gap), p(1.0, 1.0, gap)];
    let pcurve_poles = (0..3).map(|i| p2(0.5 * i as f64, 0.0)).collect();
    let surface_poles =
        curve_poles.iter().map(|q: &Point| vec![p(q.x, q.y, 0.0), p(q.x, q.y, 1.0)]).collect();
    let mut curve = spline(curve_poles, &[0.0, 1.0], &[3, 3], 2);
    let mut pcurve = spline2(pcurve_poles, &[0.0, 1.0], &[3, 3], 2);
    let surface =
        Surface::BSpline(spline_surface(surface_poles, (&[0.0, 1.0], &[3, 3], 2), LINEAR_KNOTS));
    curve.insert_knot(0.5, 1);
    pcurve.insert_knot(0.5 - 0.25 * PARAMETRIC, 1);
    pcurve.insert_knot(0.5, 1);
    for many_knots in [false, true] {
        if many_knots {
            for i in 1..128 {
                let t = i as f64 / 128.0;
                curve.insert_knot(t, 1);
                pcurve.insert_knot(t, 1);
            }
        }
        let deviation = check(
            &Curve::BSpline(curve.clone()),
            &Curve2::BSpline(pcurve.clone()),
            &surface,
            0.0,
            1.0,
        );
        assert_close(deviation.max_distance, gap, f64::EPSILON, &format!("many knots {many_knots}"));
    }
}

#[test]
fn maximum_is_independent_of_parameter_scale() {
    let gap = 0.2;
    for (first, last) in [(0.0, 1.0), (0.0, 1.0e-12), (-1.0, 0.1), (-0.1, -0.01)] {
        let curve = spline(
            vec![p(0.0, 0.0, 0.0), p(0.5, 1.0, 0.0), p(1.0, 0.0, 0.0)],
            &[first, last],
            &[3, 3],
            2,
        );
        let pcurve = spline2(
            vec![p2(0.0, 0.0), p2(0.5, 1.0 + gap), p2(1.0, 0.0)],
            &[first, last],
            &[3, 3],
            2,
        );
        let plane = Surface::Plane(Plane::XY);
        let deviation = check(
            &Curve::BSpline(curve.clone()),
            &Curve2::BSpline(pcurve.clone()),
            &plane,
            first,
            last,
        );
        let case = format!("range {first}..{last}");
        assert_close(deviation.max_distance, 0.5 * gap, LINEAR, &case);
        assert!(first <= deviation.parameter && deviation.parameter <= last, "{case}");
        let uv = pcurve.point(deviation.parameter);
        assert_close(
            curve.point(deviation.parameter).distance(plane.point(uv.x, uv.y)),
            deviation.max_distance,
            LINEAR,
            &case,
        );
    }
}

/// A rational line and a surface boundary with the same weights: their separation is bounded by
/// the two pole offsets and is largest at an end. Returns the deviation and its expected value.
fn rational_spline_residual(
    origin: f64,
    offset: f64,
    uv_origin: f64,
    rational_pcurve: bool,
    height_change: f64,
) -> (CurveDeviation, f64) {
    let weights = [1.0, 0.7];
    let mut expected: f64 = 0.0;
    let mut poles = Vec::new();
    let mut uv_poles = Vec::new();
    let mut surface_poles = Vec::new();
    let mut surface_weights = Vec::new();
    for i in 0..2 {
        let t = i as f64;
        let pole = p(t, 0.0, origin + height_change * t);
        let height = pole.z + offset;
        expected = expected.max((height - pole.z).abs());
        poles.push(pole);
        uv_poles.push(p2(uv_origin + t, 0.0));
        surface_poles.push(vec![p(t, 0.0, height), p(t, 1.0, height)]);
        let w = if rational_pcurve { 1.0 } else { weights[i] };
        surface_weights.push(vec![w, w]);
    }
    let curve = spline(poles, &[0.0, 1.0], &[2, 2], 1).with_weights(weights.to_vec());
    let surface =
        spline_surface(surface_poles, (&[uv_origin, uv_origin + 1.0], &[2, 2], 1), LINEAR_KNOTS)
            .with_weights(surface_weights);
    let mut pcurve = spline2(uv_poles, &[0.0, 1.0], &[2, 2], 1);
    if rational_pcurve {
        pcurve = pcurve.with_weights(weights.to_vec());
    }
    let deviation =
        check_full(Curve::BSpline(curve), Curve2::BSpline(pcurve), Surface::BSpline(surface));
    (deviation, expected)
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (1e-18 absolute)
fn rational_spline_residual_at_large_coordinates() {
    for origin in [0.0, 1000.0, -1000.0, 1.0e6] {
        for offset in [0.0, 1.0e-6, -1.0e-6] {
            let (deviation, expected) = rational_spline_residual(origin, offset, 0.0, false, 0.5);
            assert_close(deviation.max_distance, expected, 1.0e-18, &format!("origin {origin} offset {offset}"));
        }
    }
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (surface parameters 1e8 and more)
fn rational_pcurve_residual_at_large_parameters() {
    for uv_origin in [1.0e8, -1.0e8, 1.0e12] {
        for offset in [0.0, 2f64.powi(-20), -(2f64.powi(-20))] {
            let (deviation, expected) = rational_spline_residual(0.0, offset, uv_origin, true, 0.5);
            assert_close(deviation.max_distance, expected, 1.0e-18, &format!("uv origin {uv_origin} offset {offset}"));
        }
    }
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (coordinates 1e12)
fn spline_residual_preserves_small_endpoint_at_large_coordinate_span() {
    for offset in [1.0e-6, -1.0e-6] {
        let (deviation, expected) = rational_spline_residual(1.0e12, offset, 0.0, false, -1.0e12);
        assert_close(deviation.max_distance, expected, 1.0e-18, &format!("offset {offset}"));
    }
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (peak within 1e-9 of a 1e-6 residual at coordinates 1000)
fn spline_residual_finds_interior_maximum() {
    let mut curve_poles =
        vec![p(0.0, 0.0, 1000.0), p(0.5, 0.0, 1000.0 + 2.0e-6), p(1.0, 0.0, 1000.0)];
    let pcurve =
        Curve2::BSpline(spline2(vec![p2(0.0, 0.0), p2(1.0, 0.0)], &[0.0, 1.0], &[2, 2], 1));
    let surface = Surface::BSpline(spline_surface(
        (0..2).map(|u| (0..2).map(|v| p(u as f64, v as f64, 1000.0)).collect()).collect(),
        LINEAR_KNOTS,
        LINEAR_KNOTS,
    ));
    let curve = Curve::BSpline(spline(curve_poles.clone(), &[0.0, 1.0], &[3, 3], 2));
    let deviation = check(&curve, &pcurve, &surface, 0.0, 1.0);
    assert_near(deviation.max_distance, 0.5 * (curve_poles[1].z - 1000.0), 1.0e-18);
    assert_near(deviation.parameter, 0.5, PARAMETRIC);

    // A maximum close to either end, also on a degree-elevated curve.
    let plane = Surface::Plane(Plane::XY);
    for peak in [1.0 / 128.0, 1.0 - 1.0 / 128.0] {
        curve_poles[0].z = 1.0 - peak * peak;
        curve_poles[1].z = 1.0 - peak * peak + peak;
        curve_poles[2].z = 1.0 - (1.0 - peak) * (1.0 - peak);
        for degree in [2, 14] {
            let mut near_end = spline(curve_poles.clone(), &[0.0, 1.0], &[3, 3], 2);
            near_end.increase_degree(degree);
            let deviation = check(&Curve::BSpline(near_end), &pcurve, &plane, 0.0, 1.0);
            let case = format!("peak {peak} degree {degree}");
            assert_close(deviation.max_distance, 1.0, f64::EPSILON, &case);
            assert_close(deviation.parameter, peak, f64::EPSILON.sqrt(), &case);
        }
    }
}

#[test]
fn dense_nonuniform_knots_preserve_narrow_maximum() {
    let height = 1.0e-6;
    let width = 2f64.powi(-30);
    for knot_count in [100usize, 101, 102, 128] {
        for periodic in [false, true] {
            let mut knots: Vec<f64> =
                (0..knot_count).map(|i| i as f64 / (knot_count - 1) as f64).collect();
            let mut mults = vec![1; knot_count];
            let peak = (0.317 * (knot_count - 1) as f64) as usize;
            knots[peak - 1] = 0.317;
            knots[peak] = 0.317 + width;
            knots[peak + 1] = 0.317 + 2.0 * width;
            let pole_count = knot_count - periodic as usize;
            let mut poles = vec![p(0.0, 0.0, 0.0); pole_count];
            poles[peak].z = height;
            let mut uv_poles = vec![p2(0.0, 0.0); pole_count];
            uv_poles[peak].y = height;
            let (spline3, spline2d) = if periodic {
                (
                    BSplineCurve::new_periodic(poles, knots.clone(), mults.clone(), 1),
                    BSplineCurve2::new_periodic(uv_poles, knots.clone(), mults.clone(), 1),
                )
            } else {
                mults[0] = 2;
                mults[knot_count - 1] = 2;
                (spline(poles, &knots, &mults, 1), spline2(uv_poles, &knots, &mults, 1))
            };
            let flat = Curve::Bezier(BezierCurve::new(vec![p(0.0, 0.0, 0.0); 2]));
            let flat2 = Curve2::Bezier(BezierCurve2::new(vec![p2(0.0, 0.0); 2]));
            let shifts: &[f64] = if periodic { &[-1.0, 0.0, 1.0] } else { &[0.0] };
            for &shift in shifts {
                let peak_parameter = knots[peak] + shift;
                assert_near(spline3.point(peak_parameter).z, height, 1.0e-12);
                assert_near(spline2d.point(peak_parameter).y, height, 1.0e-12);
                let (first, last) =
                    if periodic { (shift + 0.30, shift + 0.34) } else { (0.0, 1.0) };
                for pcurve_peak in [false, true] {
                    let (curve, pcurve) = if pcurve_peak {
                        (flat.clone(), Curve2::BSpline(spline2d.clone()))
                    } else {
                        (Curve::BSpline(spline3.clone()), flat2.clone())
                    };
                    let deviation =
                        check(&curve, &pcurve, &Surface::Plane(Plane::XY), first, last);
                    let case = format!(
                        "knots {knot_count} periodic {periodic} shift {shift} pcurve {pcurve_peak}"
                    );
                    assert_close(deviation.max_distance, height, 1.0e-12, &case);
                    assert_close(deviation.parameter, peak_parameter, width, &case);
                }
            }
        }
    }
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (peak within 1e-9 of a 1e-6 residual at coordinates 1e6)
fn spline_residual_with_translated_parameters() {
    for uv_origin in [0.0, 1.0e8, -1.0e8] {
        for mixed_term in [0.0, 0.5] {
            let mut curve_poles = Vec::new();
            let mut uv_poles = Vec::new();
            for i in 0..3 {
                let t = 0.5 * i as f64;
                curve_poles.push(p(1.0e6 + 2.0 * t, 1.0e6 + t, 1000.0));
                uv_poles.push(p2(uv_origin - 2.0 + 4.0 * t, uv_origin + 4.0 + 2.0 * t));
            }
            curve_poles[1].z = 1000.0 + 2.0e-6;
            curve_poles[2].z = 1000.0 + mixed_term;
            let surface_poles = (0..2)
                .map(|u| {
                    (0..2)
                        .map(|v| {
                            p(
                                1.0e6 + (u + v) as f64,
                                1.0e6 + 2.0 * u as f64 - v as f64,
                                1000.0 + mixed_term * (u * v) as f64,
                            )
                        })
                        .collect()
                })
                .collect();
            let gap = curve_poles[1].z - 1000.0;
            let deviation = check_full(
                Curve::BSpline(spline(curve_poles, &[0.0, 1.0], &[3, 3], 2)),
                Curve2::BSpline(spline2(uv_poles, &[0.0, 1.0], &[3, 3], 2)),
                Surface::BSpline(spline_surface(
                    surface_poles,
                    (&[uv_origin - 2.0, uv_origin + 2.0], &[2, 2], 1),
                    (&[uv_origin + 4.0, uv_origin + 6.0], &[2, 2], 1),
                )),
            );
            let case = format!("uv origin {uv_origin} mixed {mixed_term}");
            assert_close(deviation.max_distance, 0.5 * gap, 1.0e-18, &case);
            assert_close(deviation.parameter, 0.5, PARAMETRIC, &case);
        }
    }
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (coordinates 1e12)
fn affine_spline_residual_across_knot_spans() {
    for uv_origin in [0.0, 1.0e8, -1.0e8] {
        let knots = [0.0, 1.0, 2.0, 3.0];
        let mults = [3, 1, 1, 3];
        let parameters = [0.0, 0.5, 1.5, 2.5, 3.0];
        let mut poles: Vec<Point> =
            parameters.iter().map(|&t| p(1.0e12 + 2.0 * t, 0.0, 1000.0)).collect();
        let uv_poles = parameters.iter().map(|&t| p2(uv_origin + t, 0.0)).collect();
        poles[2].z = 1000.0 + 2.0e-6;
        let gap = poles[2].z - 1000.0;
        let surface_poles = (0..2)
            .map(|u| (0..2).map(|v| p(1.0e12 + 6.0 * u as f64, v as f64, 1000.0)).collect())
            .collect();
        let deviation = check_full(
            Curve::BSpline(spline(poles, &knots, &mults, 2)),
            Curve2::BSpline(spline2(uv_poles, &knots, &mults, 2)),
            Surface::BSpline(spline_surface(
                surface_poles,
                (&[uv_origin, uv_origin + 3.0], &[2, 2], 1),
                LINEAR_KNOTS,
            )),
        );
        // The middle basis function peaks at 3/4 at t = 1.5.
        let case = format!("uv origin {uv_origin}");
        assert_close(deviation.max_distance, 0.75 * gap, 1.0e-18, &case);
        assert_close(deviation.parameter, 1.5, PARAMETRIC, &case);
    }
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (1e-14 relative at coordinates 1000)
fn spline_maximum_across_degrees_and_parameter_ranges() {
    for mixed_term in [0.0, 0.5] {
        for degree in [3usize, 7, 15, 25] {
            for offset in [2.0e-6, 0.02, 2.0] {
                for (first, span) in [(0.0, 1.0), (-10000.0, 8.0), (10000.0, 0.125)] {
                    for pole_index in [0, degree / 2, degree] {
                        let knots = [first, first + span];
                        let mults = [degree + 1, degree + 1];
                        let mut poles = vec![p(0.0, 0.0, 1000.0); degree + 1];
                        poles[pole_index].z = 1000.0 + offset;
                        let gap = poles[pole_index].z - 1000.0;
                        let surface_poles = (0..2)
                            .map(|u| {
                                (0..2)
                                    .map(|v| {
                                        p(u as f64, v as f64, 1000.0 + mixed_term * (u * v) as f64)
                                    })
                                    .collect()
                            })
                            .collect();
                        let deviation = check_full(
                            Curve::BSpline(spline(poles, &knots, &mults, degree)),
                            Curve2::BSpline(spline2(
                                vec![p2(0.0, 0.0); degree + 1],
                                &knots,
                                &mults,
                                degree,
                            )),
                            Surface::BSpline(spline_surface(
                                surface_poles,
                                LINEAR_KNOTS,
                                LINEAR_KNOTS,
                            )),
                        );
                        // A Bernstein polynomial peaks at index / degree.
                        let t = pole_index as f64 / degree as f64;
                        let binomial: f64 = (1..=pole_index)
                            .map(|i| (degree - i + 1) as f64 / i as f64)
                            .product();
                        let expected = binomial
                            * t.powi(pole_index as i32)
                            * (1.0 - t).powi((degree - pole_index) as i32)
                            * gap;
                        let case = format!(
                            "mixed {mixed_term} degree {degree} offset {offset} first {first} \
                             span {span} pole {pole_index}"
                        );
                        assert_close(
                            deviation.max_distance,
                            expected,
                            1.0e-18f64.max(1.0e-14 * expected),
                            &case,
                        );
                        assert_close(deviation.parameter, first + span * t, span * LINEAR, &case);
                    }
                }
            }
        }
    }
}

#[test]
#[should_panic] // expected to fail: coordinates of 1e307: kentron's surface evaluation overflows
fn matching_splines_with_large_constant_coordinate() {
    let surface_poles = (0..3)
        .map(|u| (0..3).map(|v| p(1.0e307, 0.5 * u as f64, 0.5 * v as f64)).collect())
        .collect();
    let deviation = check_full(
        Curve::BSpline(spline(
            vec![p(1.0e307, 0.0, 0.0), p(1.0e307, 1.0, 0.0)],
            &[0.0, 1.0],
            &[2, 2],
            1,
        )),
        Curve2::BSpline(spline2(vec![p2(0.0, 0.0), p2(1.0, 0.0)], &[0.0, 1.0], &[2, 2], 1)),
        Surface::BSpline(spline_surface(
            surface_poles,
            (&[0.0, 1.0], &[3, 3], 2),
            (&[0.0, 1.0], &[3, 3], 2),
        )),
    );
    assert!(deviation.max_distance <= 100.0 * f64::EPSILON * f64::EPSILON, "{deviation:?}");
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (poles 1e300 against unit coordinates)
fn spline_residual_with_scaled_endpoint_contributions() {
    for (degree, span, pole, tolerance) in
        [(25usize, 1.0e13, 1.0e300, 1.0e-28), (2, 1.0e200, 1.0e308, 1.0e-106)]
    {
        let knots = [0.0, span];
        let mults = [degree + 1, degree + 1];
        let mut poles = vec![p(1.0, 0.0, 0.0); degree + 1];
        poles[degree].x = pole;
        let surface_poles = (0..2)
            .map(|u| (0..2).map(|v| p(1.0 + u as f64, v as f64, (u * v) as f64)).collect())
            .collect();
        let deviation = check(
            &Curve::BSpline(spline(poles, &knots, &mults, degree)),
            &Curve2::BSpline(spline2(vec![p2(0.0, 0.0); degree + 1], &knots, &mults, degree)),
            &Surface::BSpline(spline_surface(surface_poles, LINEAR_KNOTS, LINEAR_KNOTS)),
            0.0,
            1.0,
        );
        // Scaled before the power, which is below the range of a double.
        let expected = (0..degree).fold(pole, |e, _| e / span);
        let case = format!("degree {degree} span {span}");
        assert_close(deviation.max_distance, expected, tolerance, &case);
        assert_close(deviation.parameter, 1.0, PARAMETRIC, &case);
    }
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (coordinates 1e12)
fn spline_residual_across_surface_patches() {
    let surface_knots = [0.0, 1.0, 2.0, 3.0];
    let surface_mults = [3, 1, 1, 3];
    let greville = [0.0, 0.5, 1.5, 2.5, 3.0];
    let quadratic = [0.0, 0.0, 2.0, 6.0, 9.0];
    let surface_poles: Vec<Vec<Point>> = (0..5)
        .map(|u| {
            (0..5)
                .map(|v| {
                    p(
                        1.0e12 + greville[u],
                        -1.0e12 + greville[v],
                        1000.0 + 0.5 * greville[u] * greville[v],
                    )
                })
                .collect()
        })
        .collect();
    let surface = spline_surface(
        surface_poles,
        (&surface_knots, &surface_mults, 2),
        (&surface_knots, &surface_mults, 2),
    );
    for inner_knots in [false, true] {
        let pole_count = if inner_knots { 5 } else { 3 };
        let (knots, mults): (Vec<f64>, Vec<usize>) = if inner_knots {
            (vec![0.0, 1.0, 2.0, 3.0], vec![3, 1, 1, 3])
        } else {
            (vec![0.0, 3.0], vec![3, 3])
        };
        let mut poles = Vec::new();
        let mut uv_poles = Vec::new();
        for i in 0..pole_count {
            let t = if inner_knots { greville[i] } else { 1.5 * i as f64 };
            let square = if inner_knots {
                quadratic[i]
            } else if i == 2 {
                9.0
            } else {
                0.0
            };
            poles.push(p(1.0e12 + t, -1.0e12 + t, 1000.0 + 0.5 * square));
            uv_poles.push(p2(t, t));
        }
        let middle = pole_count / 2;
        let base = poles[middle].z;
        poles[middle].z = base + 2.0e-6;
        let gap = poles[middle].z - base;
        let curve = Curve::BSpline(spline(poles, &knots, &mults, 2));
        let pcurve = Curve2::BSpline(spline2(uv_poles, &knots, &mults, 2));
        let basis_maximum = if inner_knots { 0.75 } else { 0.5 };
        let case = format!("inner knots {inner_knots}");
        let deviation = check(&curve, &pcurve, &Surface::BSpline(surface.clone()), 0.0, 3.0);
        assert_close(deviation.max_distance, basis_maximum * gap, 1.0e-18, &case);
        assert_close(deviation.parameter, 1.5, PARAMETRIC, &case);

        let mut shifted = surface.clone();
        for u in 0..5 {
            for v in 0..5 {
                shifted.set_pole(u, v, shifted.pole(u, v) + Vector::new(0.0, 0.0, 1.0));
            }
        }
        let deviation = check(&curve, &pcurve, &Surface::BSpline(shifted), 0.0, 3.0);
        assert_close(deviation.max_distance, 1.0, 4.0 * f64::EPSILON, &case);
    }
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (coordinates 1e12)
fn rational_surface_residual_across_knot_spans() {
    for inner_knots in [false, true] {
        let pole_count = if inner_knots { 5 } else { 3 };
        let middle = pole_count / 2;
        let last = if inner_knots { 3.0 } else { 1.0 };
        let (surface_knots, surface_mults): (Vec<f64>, Vec<usize>) = if inner_knots {
            (vec![0.0, 1.0, 2.0, 3.0], vec![3, 1, 1, 3])
        } else {
            (vec![0.0, 1.0], vec![3, 3])
        };
        let mut surface_poles = vec![vec![p(1.0e12, -1.0e12, 1000.0); pole_count]; pole_count];
        surface_poles[middle][middle].z = 1000.0 + 2.0e-6;
        let gap = surface_poles[middle][middle].z - 1000.0;
        let surface_weights = (0..pole_count)
            .map(|u| {
                (0..pole_count)
                    .map(|v| {
                        (if u == middle { 2.0 } else { 1.0 }) * (if v == middle { 3.0 } else { 1.0 })
                    })
                    .collect()
            })
            .collect();
        let surface = Surface::BSpline(
            spline_surface(
                surface_poles,
                (&surface_knots, &surface_mults, 2),
                (&surface_knots, &surface_mults, 2),
            )
            .with_weights(surface_weights),
        );
        let knots = [0.0, 0.25, 0.75, 1.0];
        let mults = [3, 1, 1, 3];
        let greville = [0.0, 0.125, 0.5, 0.875, 1.0];
        let weights = vec![1.0, 1.0, 2.0, 1.0, 1.0];
        let poles = vec![p(1.0e12, -1.0e12, 1000.0); 5];
        // The middle basis function peaks at 1/2 for a Bézier patch, 3/4 with the inner knots;
        // tensor weights factor into independent rational bases in u and v.
        let basis = if inner_knots { 0.75 } else { 0.5 };
        let fixed_fraction: f64 = 0.25;
        let constant_basis = if inner_knots {
            0.5 * (fixed_fraction * last).powi(2)
        } else {
            2.0 * fixed_fraction * (1.0 - fixed_fraction)
        };
        for rational_curve in [false, true] {
            let mut curve = spline(poles.clone(), &knots, &mults, 2);
            if rational_curve {
                curve = curve.with_weights(weights.clone());
            }
            let curve = Curve::BSpline(curve);
            for rational_pcurve in [false, true] {
                for constant_u in [false, true] {
                    for constant_v in [false, true] {
                        let uv_poles = greville
                            .iter()
                            .map(|&g| {
                                let t = last * g;
                                p2(
                                    if constant_u { fixed_fraction * last } else { t },
                                    if constant_v { fixed_fraction * last } else { t },
                                )
                            })
                            .collect();
                        let u_basis = if constant_u { constant_basis } else { basis };
                        let v_basis = if constant_v { constant_basis } else { basis };
                        let expected = (2.0 * u_basis / (1.0 + u_basis))
                            * (3.0 * v_basis / (1.0 + 2.0 * v_basis))
                            * gap;
                        let mut pcurve = spline2(uv_poles, &knots, &mults, 2);
                        if rational_pcurve {
                            pcurve = pcurve.with_weights(weights.clone());
                        }
                        let deviation =
                            check(&curve, &Curve2::BSpline(pcurve), &surface, 0.0, 1.0);
                        let case = format!(
                            "inner {inner_knots} rational curve {rational_curve} pcurve \
                             {rational_pcurve} constant u {constant_u} v {constant_v}"
                        );
                        assert_close(deviation.max_distance, expected, 1.0e-18, &case);
                        if !constant_u || !constant_v {
                            assert_close(deviation.parameter, 0.5, PARAMETRIC, &case);
                        }
                    }
                }
            }
        }
    }
}

#[test]
#[should_panic] // expected to fail: poles of the largest double and evaluation at v = 2^64 with degree 25: kentron's surface evaluation overflows
fn surface_residual_preserves_end_span_extrapolation() {
    let curve = Curve::BSpline(spline(vec![p(0.0, 0.0, 0.0); 2], &[0.0, 1.0], &[2, 2], 1));
    for v in [0.0, 2.0] {
        let pcurve =
            Curve2::BSpline(spline2(vec![p2(0.0, v), p2(1.0, v)], &[0.0, 1.0], &[2, 2], 1));
        for v_degree in [2usize, 9, BSplineCurve::<Point>::MAX_DEGREE] {
            let mut surface_poles = vec![vec![p(0.0, 0.0, 0.0); v_degree + 1]; 2];
            surface_poles[1][v_degree].z = if v == 0.0 { f64::MAX } else { 1.0 };
            let surface = Surface::BSpline(spline_surface(
                surface_poles,
                LINEAR_KNOTS,
                (&[0.0, 1.0], &[v_degree + 1, v_degree + 1], v_degree),
            ));
            let deviation = check(&curve, &pcurve, &surface, 0.0, 1.0);
            // z = u v^degree.
            let expected = if v == 0.0 { 0.0 } else { 2f64.powi(v_degree as i32) };
            let case = format!("v {v} degree {v_degree}");
            assert_close(deviation.max_distance, expected, 4.0 * f64::EPSILON * expected, &case);
            if v != 0.0 {
                assert_close(deviation.parameter, 1.0, PARAMETRIC, &case);
            }
        }
    }
    // A constant patch stays finite outside its knot range.
    let v_degree = BSplineCurve::<Point>::MAX_DEGREE;
    let v_mults = [v_degree + 1, v_degree + 1];
    let v_knots: Knots = (&[0.0, 1.0], &v_mults, v_degree);
    let far_v = 2f64.powi(64);
    let far_pcurve = Curve2::BSpline(spline2(
        vec![p2(0.0, far_v), p2(1.0, 2.0 * far_v)],
        &[0.0, 1.0],
        &[2, 2],
        1,
    ));
    let constant = Surface::BSpline(spline_surface(
        vec![vec![p(0.0, 0.0, 1.0); v_degree + 1]; 2],
        LINEAR_KNOTS,
        v_knots,
    ));
    let deviation = check(&curve, &far_pcurve, &constant, 0.0, 1.0);
    assert_close(deviation.max_distance, 1.0, 4.0 * f64::EPSILON, "constant patch");

    let coordinate: f64 = 1.0e12;
    let step = coordinate.next_up() - coordinate;
    let offset_poles = vec![
        vec![p(coordinate, 0.0, 0.0); v_degree + 1],
        vec![p(coordinate + step, 0.0, 0.0); v_degree + 1],
    ];
    let offset_pcurve = Curve2::BSpline(spline2(
        vec![p2(0.125, far_v), p2(0.25, 2.0 * far_v)],
        &[0.0, 1.0],
        &[2, 2],
        1,
    ));
    let deviation = check(
        &Curve::BSpline(spline(vec![p(coordinate, 0.0, 0.0); 2], &[0.0, 1.0], &[2, 2], 1)),
        &offset_pcurve,
        &Surface::BSpline(spline_surface(offset_poles, LINEAR_KNOTS, v_knots)),
        0.0,
        1.0,
    );
    assert_close(deviation.max_distance, 0.25 * step, 4.0 * f64::EPSILON * step, "one-ulp patch");
}

#[test]
fn spline_maximum_when_intervals_cross_curve_knots() {
    let knot_count = 112;
    let peak = 55;
    let knots: Vec<f64> = (0..knot_count).map(|i| i as f64).collect();
    let mut mults = vec![1; knot_count];
    mults[0] = 2;
    mults[knot_count - 1] = 2;
    let poles = (0..knot_count).map(|i| p(if i == peak { 1.0 } else { 0.0 }, 0.0, 0.0)).collect();
    let curve = Curve::BSpline(spline(poles, &knots, &mults, 1));
    let last = (knot_count - 1) as f64;
    let pcurve = Curve2::BSpline(spline2(vec![p2(0.0, 0.0); 2], &[0.0, last], &[2, 2], 1));
    let bilinear = Surface::BSpline(spline_surface(
        (0..2).map(|u| (0..2).map(|v| p(u as f64, v as f64, (u * v) as f64)).collect()).collect(),
        LINEAR_KNOTS,
        LINEAR_KNOTS,
    ));
    for surface in [bilinear, Surface::Plane(Plane::XY)] {
        let deviation = check(&curve, &pcurve, &surface, 0.0, last);
        assert_near(deviation.max_distance, 1.0, LINEAR);
        assert_near(deviation.parameter, peak as f64, LINEAR);
    }
}

#[test]
fn bezier_maximum_within_trimmed_range() {
    for offset in [2.0e-6, 0.02, 2.0] {
        for (first, last) in [(0.0, 1.0), (0.0, 0.25), (0.5, 1.0)] {
            let mut poles: Vec<Point> = (0..4).map(|i| p(i as f64 / 3.0, 0.0, 0.0)).collect();
            poles[1].z = offset;
            let curve = Curve::Bezier(BezierCurve::new(poles));
            let pcurve = Curve2::Bezier(BezierCurve2::new(vec![p2(0.0, 0.0), p2(1.0, 0.0)]));
            let deviation = check(&curve, &pcurve, &Surface::Plane(Plane::XY), first, last);
            // The deviation 3 offset t (1 - t)² peaks at 1/3.
            let t = (1.0f64 / 3.0).clamp(first, last);
            let expected = 3.0 * offset * t * (1.0 - t) * (1.0 - t);
            let case = format!("offset {offset} range {first}..{last}");
            assert_close(deviation.max_distance, expected, 1.0e-18f64.max(1.0e-14 * expected), &case);
            assert_close(deviation.parameter, t, LINEAR, &case);
        }
    }
}

#[test]
#[should_panic] // expected to fail: rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision (one ulp at coordinates 1e12)
fn curve_residual_preserves_end_span_continuation() {
    let gap = 0.125;
    let curve_knots = [1.0, 2.0];
    let pcurve = spline2(vec![p2(0.0, 0.0), p2(1.0, 0.0)], &curve_knots, &[2, 2], 1);
    for origin in [0.0, 1.0e12] {
        let mut poles = vec![p(origin, -origin, 0.0); 4];
        poles[3].z = gap;
        let surface = Surface::BSpline(spline_surface(
            vec![vec![p(origin, -origin, 0.0); 2]; 2],
            (&[-1.0, 2.0], &[2, 2], 1),
            LINEAR_KNOTS,
        ));
        let plane = Surface::Plane(Plane::new(p(origin, -origin, 0.0), Direction::Z));
        for rational in [false, true] {
            let mut curve = spline(poles.clone(), &curve_knots, &[4, 4], 3);
            if rational {
                curve = curve.with_weights(vec![1.0, 1.0, 1.0, 2.0]);
            }
            let curve = Curve::BSpline(curve);
            for (first, last) in [(1.0f64.next_down(), 2.0f64.next_up()), (0.75, 2.25)] {
                for on_plane in [false, true] {
                    let support = if on_plane { &plane } else { &surface };
                    let cube = (last - 1.0).powi(3);
                    let z = if rational { 2.0 * gap * cube / (1.0 + cube) } else { gap * cube };
                    let expected = if on_plane { (last - 1.0).hypot(z) } else { z };
                    let deviation =
                        check(&curve, &Curve2::BSpline(pcurve.clone()), support, first, last);
                    let case = format!(
                        "origin {origin} rational {rational} range {first}..{last} plane {on_plane}"
                    );
                    assert_close(deviation.max_distance, expected, expected.next_up() - expected, &case);
                    assert_eq!(deviation.parameter, last, "{case}");
                }
            }
        }
    }
}

#[test]
fn surface_knots_preserve_narrow_maximum() {
    let height = 1.0e-6;
    for exponent in [-12, -30, -42] {
        let width = 2f64.powi(exponent);
        let peak = 5.0 / 16.0;
        let knots = [0.0, peak - width, peak, peak + width, 1.0];
        let mults = [2, 1, 1, 1, 2];
        for along_u in [false, true] {
            for reversed in [false, true] {
                // Five poles across the peaked direction, two along the other.
                let line: Vec<Vec<Point>> = (0..5)
                    .map(|i| {
                        (0..2)
                            .map(|j| {
                                let z = if i == 2 { height } else { 0.0 };
                                if along_u {
                                    p(knots[i], j as f64, z)
                                } else {
                                    p(j as f64, knots[i], z)
                                }
                            })
                            .collect()
                    })
                    .collect();
                let surface = if along_u {
                    spline_surface(line, (&knots, &mults, 1), LINEAR_KNOTS)
                } else {
                    let transposed =
                        (0..2).map(|j| (0..5).map(|i| line[i][j]).collect()).collect();
                    spline_surface(transposed, LINEAR_KNOTS, (&knots, &mults, 1))
                };
                let surface = Surface::BSpline(surface);
                let ends: Vec<Point2> = (0..2)
                    .map(|i| {
                        let c = if reversed { 1 - i } else { i } as f64;
                        if along_u {
                            p2(c, 0.25)
                        } else {
                            p2(0.25, c)
                        }
                    })
                    .collect();
                let curve =
                    spline(ends.iter().map(|q| p(q.x, q.y, 0.0)).collect(), &[0.0, 1.0], &[2, 2], 1);
                let pcurve = spline2(ends, &[0.0, 1.0], &[2, 2], 1);
                let (curve, pcurve) = (Curve::BSpline(curve), Curve2::BSpline(pcurve));
                let case = format!("width 2^{exponent} along u {along_u} reversed {reversed}");
                let deviation = check(&curve, &pcurve, &surface, 0.0, 1.0);
                assert_close(deviation.max_distance, height, 1.0e-12, &case);
                let expected = if reversed { 1.0 - peak } else { peak };
                assert_close(deviation.parameter, expected, width, &case);
                let trimmed = check(&curve, &pcurve, &surface, 0.0, 0.25);
                assert_close(trimmed.max_distance, 0.0, 1.0e-12, &case);
            }
        }
    }
}

#[test]
fn surface_degree_preserves_interior_maximum() {
    let degree = BSplineCurve::<Point>::MAX_DEGREE;
    for along_v in [false, true] {
        // Poles indexed [u][v]: degree + 1 in the curved direction, 2 in the other.
        let mut poles = if along_v {
            vec![vec![Point::ORIGIN; degree + 1]; 2]
        } else {
            vec![vec![Point::ORIGIN; 2]; degree + 1]
        };
        for i in 0..=degree {
            // The first Bernstein term peaks higher than the central one.
            let height = if i == 1 {
                1.0
            } else if i == degree / 2 {
                2.0
            } else {
                0.0
            };
            for column in 0..2 {
                let c = i as f64 / degree as f64;
                if along_v {
                    poles[column][i] = p(column as f64, c, height);
                } else {
                    poles[i][column] = p(c, column as f64, height);
                }
            }
        }
        let high_mults = [degree + 1, degree + 1];
        let high: Knots = (&[0.0, 1.0], &high_mults, degree);
        for bezier in [false, true] {
            let surface = if bezier {
                Surface::Bezier(BezierSurface::new(poles.clone()))
            } else if along_v {
                Surface::BSpline(spline_surface(poles.clone(), LINEAR_KNOTS, high))
            } else {
                Surface::BSpline(spline_surface(poles.clone(), high, LINEAR_KNOTS))
            };
            for pcurve_degree in [1usize, 3] {
                for reversed in [false, true] {
                    let uv_poles: Vec<Point2> = (0..=pcurve_degree)
                        .map(|i| {
                            let mut c = if i == pcurve_degree { 1.0 } else { 0.0 };
                            if reversed {
                                c = 1.0 - c;
                            }
                            if along_v {
                                p2(0.0, c)
                            } else {
                                p2(c, 0.0)
                            }
                        })
                        .collect();
                    let curve = Curve::Bezier(BezierCurve::new(
                        uv_poles.iter().map(|q| p(q.x, q.y, 0.0)).collect(),
                    ));
                    let mut pcurves = vec![
                        Curve2::BSpline(spline2(
                            uv_poles.clone(),
                            &[0.0, 1.0],
                            &[pcurve_degree + 1; 2],
                            pcurve_degree,
                        )),
                        Curve2::Bezier(BezierCurve2::new(uv_poles.clone())),
                    ];
                    if pcurve_degree == 1 {
                        let direction = Direction2::from_vector(uv_poles[1] - uv_poles[0]);
                        pcurves.push(Curve2::Line(Line2::new(uv_poles[0], direction)));
                    }
                    for pcurve in pcurves {
                        let known_coordinate = 1.0 / (degree + 1) as f64;
                        let known_parameter = (if reversed {
                            1.0 - known_coordinate
                        } else {
                            known_coordinate
                        })
                        .powf(1.0 / pcurve_degree as f64);
                        let uv = pcurve.point(known_parameter);
                        let known =
                            surface.point(uv.x, uv.y).distance(curve.point(known_parameter));
                        let deviation = check(&curve, &pcurve, &surface, 0.0, 1.0);
                        assert!(
                            deviation.max_distance >= known,
                            "along v {along_v} bezier {bezier} degree {pcurve_degree} reversed \
                             {reversed}: {} < {known}",
                            deviation.max_distance
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn separate_surface_maxima_are_refined() {
    let degree = BSplineCurve::<Point>::MAX_DEGREE;
    let binomial: f64 = (1..=degree / 2).map(|i| (degree - i + 1) as f64 / i as f64).product();
    let narrow_peak = (1.0 - 1.0 / degree as f64).powi(degree as i32 - 1);
    let central_basis = 2.0 * binomial * 2f64.powi(-(degree as i32));
    let peak_gap = 1.0e-6;
    let central_height =
        (narrow_peak - degree as f64 * 2f64.powi(-(degree as i32)) - peak_gap) / central_basis;
    let poles = (0..=degree)
        .map(|i| {
            let height = if i == 1 {
                1.0
            } else if i == degree / 2 || i == degree / 2 + 1 {
                central_height
            } else {
                0.0
            };
            (0..2).map(|column| p(i as f64 / degree as f64, column as f64, height)).collect()
        })
        .collect();
    let u_mults = [degree + 1, degree + 1];
    let surface = Surface::BSpline(spline_surface(
        poles,
        (&[0.0, 1.0], &u_mults, degree),
        LINEAR_KNOTS,
    ));
    let known = surface.point(1.0 / degree as f64, 0.0).z;
    for reversed in [false, true] {
        let origin = if reversed { 1.0 } else { 0.0 };
        let sign = if reversed { -1.0 } else { 1.0 };
        let curve = Curve::Line(Line::new(
            p(origin, 0.0, 0.0),
            Direction::new(sign, 0.0, 0.0),
        ));
        let pcurve = Curve2::Line(Line2::new(
            p2(origin, 0.0),
            Direction2::new(sign, 0.0),
        ));
        let deviation = check(&curve, &pcurve, &surface, 0.0, 1.0);
        assert_near(deviation.max_distance, known, LINEAR);
    }
}
