//! Extrema_ExtCS_Test.cxx (curve/surface extrema are `extrema::curve_surface`).
//!
//! OCCT's tests check that `Points` throws for an out-of-range index, for the parallel case
//! (which has no points) and before `Perform`: kentron returns a `Parallel` variant without
//! points and its extrema as a `Vec`, so only the distances and points are checked.
//! `Points_NotDone_Throws` has no counterpart (there is no search object to query before it
//! runs).

use std::f64::consts::{FRAC_PI_2, PI};

use kentron::geometry::curve::{Curve, Line, TrimmedCurve};
use kentron::geometry::extrema::{curve_surface, CurveSurfaceExtrema};
use kentron::geometry::surface::{Plane, Sphere, Surface, TrimmedSurface};
use kentron::math::{Direction, Frame, Point};
use kentron::tolerance::LINEAR;

use crate::{assert_near, p};

fn x_segment(origin: Point) -> Curve {
    Curve::Trimmed(TrimmedCurve::new(Curve::Line(Line::new(origin, Direction::X)), -10.0, 10.0))
}

/// `Points_ParallelLineAndPlane_Throws`.
#[test]
fn points_parallel_line_and_plane() {
    let plane = Surface::Trimmed(TrimmedSurface::new(
        Surface::Plane(Plane::new(Point::ORIGIN, Direction::Z)),
        -10.0,
        10.0,
        -10.0,
        10.0,
    ));
    match curve_surface(&x_segment(p(0.0, 0.0, 5.0)), &plane) {
        CurveSurfaceExtrema::Parallel { distance } => assert_near(distance, 5.0, LINEAR),
        other => panic!("not parallel: {other:?}"),
    }
}

/// `Points_LineAndSphere_ReturnsExtrema`.
#[test]
fn points_line_and_sphere_returns_extrema() {
    let sphere = Surface::Trimmed(TrimmedSurface::new(
        Surface::Sphere(Sphere::new(Frame::WORLD, 3.0)),
        0.0,
        2.0 * PI,
        -FRAC_PI_2,
        FRAC_PI_2,
    ));
    let CurveSurfaceExtrema::Isolated(extrema) = curve_surface(&x_segment(p(0.0, 0.0, 40.0)), &sphere) else {
        panic!("parallel");
    };
    assert!(!extrema.is_empty());
    for e in &extrema {
        assert_near(e.curve_point.distance(e.surface_point), e.distance, LINEAR);
    }
    let min = extrema.iter().map(|e| e.distance).fold(f64::INFINITY, f64::min);
    assert_near(min, 37.0, LINEAR);
}
