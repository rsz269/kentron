//! BRepCheck_Test.cxx
//!
//! `BRepCheck_Edge`'s distance between an edge's curve and its curve on a face is, in
//! kentron, `measure::curve_on_surface_deviation` of the edge's curve and pcurve (on a plane
//! without a stored pcurve, `Model::pcurve_on_plane`), and the face check
//! `validity::check`, which reports a `Geometry` problem where they part by more than the
//! edge's and face's tolerances together. OCCT's exact/approximate methods are one method in
//! kentron. Not ported: `ParallelFaceChecksMatchSerialForSharedBSplineEdge` (the checker's
//! parallel mode); `BRepLib_ValidateEdge`'s early exit (`SetExitIfToleranceExceeded`), whose
//! outcome is checked through the deviation instead.

use kentron::geometry::curve::{BSplineCurve, BezierCurve, Curve, Line, OffsetCurve};
use kentron::geometry::curve2::{BezierCurve2, Curve2, Line2};
use kentron::geometry::measure::curve_on_surface_deviation;
use kentron::geometry::surface::{Plane, Surface};
use kentron::geometry::{ParametricCurve, ParametricSurface};
use kentron::make;
use kentron::math::{Direction, Direction2, Frame, Point, Point2};
use kentron::tolerance::{LINEAR, PARAMETRIC};
use kentron::topology::{Model, Shape};
use kentron::validity::{self, ProblemKind};

use crate::face_with_edge;

/// Whether `validity::check` finds the face's curves apart.
fn curves_apart(model: &Model, face: Shape) -> bool {
    validity::check(model, face).problems.iter().any(|p| p.kind == ProblemKind::Geometry)
}

/// The deviation of an edge made of `curve` over `[first, last]` from its curve on `plane`.
fn plane_deviation(curve: Curve, first: f64, last: f64, plane: Plane) -> f64 {
    let mut model = Model::new();
    let edge = make::edge_from_curve_range(&mut model, curve.clone(), first, last).unwrap();
    let (pcurve, first, last) = model.pcurve_on_plane(edge, &plane).expect("no curve on the plane");
    curve_on_surface_deviation(&curve, &pcurve, &Surface::Plane(plane), first, last).max_distance
}

#[test]
#[should_panic] // expected to fail: rounding-level: kentron's plane parameters of points 1e9 to 1e10 from the plane's origin carry errors above the 1e-7 tolerance
fn plane_without_pcurve_is_independent_of_surface_origin() {
    let slope = 1.0e-6;
    let normal = Direction::new(0.0, slope, 1.0);
    let x_axis = Direction::new(0.0, -1.0, slope);
    let tolerance = LINEAR;
    let cases = [
        (0.0, 0.0),
        (0.5 * tolerance, 0.0),
        (2.0 * tolerance, 0.0),
        (0.0, 2.0 * tolerance),
        (2.0 * tolerance, -2.0 * tolerance),
        (-2.0 * tolerance, 2.0 * tolerance),
    ];
    for origin in [0.0, 1.0e9, -1.0e9, 1.0e10, -1.0e10] {
        for (gap, rise) in cases {
            let plane = Plane::from_frame(Frame::new(Point::new(0.0, origin, 0.0), normal, x_axis));
            let line = Line::new(
                Point::new(0.0, 0.0, origin * slope + gap / normal.z()),
                Direction::new(1.0, 0.0, rise / normal.z()),
            );
            let deviation = plane_deviation(Curve::Line(line), 0.0, 1.0, plane);
            let valid = gap.abs().max((gap + rise).abs()) < tolerance;
            assert_eq!(deviation <= tolerance, valid, "origin {origin} gap {gap} rise {rise}: {deviation}");
        }
    }
}

#[test]
fn stored_pcurve_on_plane_retains_tangential_distance_check() {
    let line = Curve::Line(Line::new(Point::ORIGIN, Direction::X));
    let pcurve = Curve2::Line(Line2::new(Point2::new(0.0, 2.0 * LINEAR), Direction2::X));
    let deviation = curve_on_surface_deviation(&line, &pcurve, &Surface::Plane(Plane::XY), 0.0, 1.0);
    assert!(deviation.max_distance > LINEAR, "{deviation:?}");
}

#[test]
#[should_panic] // expected to fail: rounding-level: pcurve poles near -2^48 are 1/16 apart, and kentron evaluates them in plain double precision
fn exact_plane_distance_is_independent_of_parameter_origin() {
    let large = 281474976710656.0;
    for origin in [0.0, large, -large] {
        for gap in [0.0, 0.01] {
            for rational in [false, true] {
                for bspline in [false, true] {
                    let poles = vec![Point::new(0.0, 0.0, gap), Point::new(1.0, 0.0, gap)];
                    let poles2 = vec![Point2::new(-origin, 0.0), Point2::new(-origin + 1.0, 0.0)];
                    let (bezier, bezier2) = if rational {
                        (BezierCurve::rational(poles, vec![1.0, 2.0]), BezierCurve2::rational(poles2, vec![1.0, 2.0]))
                    } else {
                        (BezierCurve::new(poles), BezierCurve2::new(poles2))
                    };
                    let (curve, pcurve) = if bspline {
                        (Curve::BSpline(bezier.to_bspline()), Curve2::BSpline(bezier2.to_bspline()))
                    } else {
                        (Curve::Bezier(bezier), Curve2::Bezier(bezier2))
                    };
                    let plane = Surface::Plane(Plane::new(Point::new(origin, 0.0, 0.0), Direction::Z));
                    let deviation = curve_on_surface_deviation(&curve, &pcurve, &plane, 0.0, 1.0).max_distance;
                    let case = format!("origin {origin} gap {gap} rational {rational} bspline {bspline}");
                    assert!((deviation - gap).abs() <= f64::EPSILON, "{case}: {deviation}");
                }
            }
        }
    }
}

#[test]
fn spline_tolerance_does_not_hide_representable_gap() {
    let large = 65537.0f64;
    let gap = 0.25;
    let resolution = large.next_up() - large;
    for coordinate in [0.0, large, -large] {
        for bspline in [false, true] {
            let poles = vec![Point::new(coordinate + gap, 0.0, 0.0), Point::new(coordinate + gap, 1.0, 0.0)];
            let curve = if bspline {
                Curve::BSpline(BSplineCurve::new(poles, vec![0.0, 1.0], vec![2, 2], 1))
            } else {
                Curve::Bezier(BezierCurve::new(poles))
            };
            let pcurve = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Direction2::X));
            let plane = Surface::Plane(Plane::from_frame(Frame::new(
                Point::new(coordinate, 0.0, 0.0),
                Direction::X,
                Direction::Y,
            )));
            let deviation = curve_on_surface_deviation(&curve, &pcurve, &plane, 0.0, 1.0).max_distance;
            let case = format!("coordinate {coordinate} bspline {bspline}: {deviation}");
            // Over a tolerance just under the gap (by half the coordinates' resolution), within
            // one just over it.
            assert!(deviation > gap - 0.5 * resolution, "{case}");
            assert!(deviation <= gap + resolution, "{case}");
        }
    }
}

#[test]
fn planar_offset_without_stored_pcurve() {
    let bezier = BezierCurve::new(vec![
        Point::new(0.0, 0.0, 0.0),
        Point::new(1.0, 2.0, 0.0),
        Point::new(2.0, 2.0, 0.0),
        Point::new(3.0, 0.0, 0.0),
    ]);
    let curve = Curve::Offset(OffsetCurve::new(Curve::Bezier(bezier), 0.2, Direction::Z));
    let mut model = Model::new();
    let (face, edge) = face_with_edge(&mut model, Surface::Plane(Plane::XY), curve.clone(), 0.0, 1.0, LINEAR);
    let (pcurve, first, last) = model.pcurve_on_plane(edge.into(), &Plane::XY).expect("no curve on the plane");
    for i in 0..=64 {
        let t = first + (last - first) * i as f64 / 64.0;
        let uv = pcurve.point(t);
        assert!(curve.point(t).distance(Plane::XY.point(uv.x, uv.y)) <= PARAMETRIC, "t = {t}");
    }
    assert!(!curves_apart(&model, face));
}

/// A face on a plane `height` above z = 0 (its normal off z by 1e-16, as a computed one may
/// be) bounded by the offset of `basis` by 0.1 along z.
fn offset_on_plane(model: &mut Model, basis: Curve, height: f64) -> Shape {
    let curve = Curve::Offset(OffsetCurve::new(basis, 0.1, Direction::Z));
    let plane = Plane::new(Point::new(0.0, 0.0, height), Direction::new(1.0e-16, 0.0, 1.0));
    face_with_edge(model, Surface::Plane(plane), curve, 0.01, 0.99, LINEAR).0
}

#[test]
fn plane_without_pcurve_uses_accurate_offset_projection() {
    let bezier = BezierCurve::new(vec![
        Point::new(0.0, 0.0, 0.0),
        Point::new(1.0, 2.0, 0.0),
        Point::new(2.0, -2.0, 0.0),
        Point::new(3.0, 0.0, 0.0),
    ]);
    for height in [0.0, 1.0e-5] {
        let mut model = Model::new();
        let face = offset_on_plane(&mut model, Curve::Bezier(bezier.clone()), height);
        assert_eq!(curves_apart(&model, face), height != 0.0, "height {height}");
    }
}

#[test]
fn plane_without_pcurve_at_offset_curvature_jump() {
    let poles = vec![
        Point::new(0.0, 0.0, 0.0),
        Point::new(1.0, 2.0, 0.0),
        Point::new(2.0, 0.0, 0.0),
        Point::new(3.0, -2.0, 0.0),
        Point::new(4.0, 0.0, 0.0),
        Point::new(5.0, 0.0, 0.0),
    ];
    for join in [0.1, 0.5, 0.9] {
        let basis = Curve::BSpline(BSplineCurve::new(poles.clone(), vec![0.0, join, 1.0], vec![4, 2, 4], 3));
        let mut model = Model::new();
        let face = offset_on_plane(&mut model, basis, 0.0);
        assert!(!curves_apart(&model, face), "join {join}");
    }
}
