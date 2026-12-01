//! BRepLib_CheckCurveOnSurface_Test.cxx
//!
//! `BRepLib_CheckCurveOnSurface` on an edge of a face is, in kentron,
//! `measure::curve_on_surface_deviation` of the edge's curve and each of its pcurves on the
//! face (both for a seam). Not ported: the checker's reuse after `Init`, its parallel mode and
//! error status for a pcurve of NaN coordinates.

use std::f64::consts::PI;

use kentron::geometry::curve::{Curve, Line};
use kentron::geometry::curve2::{Curve2, Line2};
use kentron::geometry::measure::curve_on_surface_deviation;
use kentron::geometry::surface::{Cylinder, Surface};
use kentron::math::{Direction, Direction2, Frame, Point, Point2};
use kentron::tolerance::LINEAR;

/// The largest deviation of `curve` from the vertical lines `u = c` of `surface` over
/// `[0, 1]`, as for an edge with those pcurves.
fn max_deviation(curve: &Curve, surface: &Surface, us: &[f64]) -> f64 {
    us.iter()
        .map(|&u| {
            let pcurve = Curve2::Line(Line2::new(Point2::new(u, 0.0), Direction2::Y));
            curve_on_surface_deviation(curve, &pcurve, surface, 0.0, 1.0).max_distance
        })
        .fold(0.0, f64::max)
}

#[test]
fn both_seam_pcurves_and_reuse() {
    let (large, small) = (0.2, 0.1);
    let surface = Surface::Cylinder(Cylinder::new(Frame::WORLD, 1.0));
    let curve = Curve::Line(Line::new(Point::new(1.0, 0.0, 0.0), Direction::Z));
    for large_first in [false, true] {
        let (a, b) = if large_first { (large, small) } else { (small, large) };
        // Both seam pcurves count: the larger angle's chord.
        let deviation = max_deviation(&curve, &surface, &[a, 2.0 * PI + b]);
        assert!((deviation - 2.0 * (0.5 * large).sin()).abs() <= LINEAR, "large first {large_first}: {deviation}");
        // The open edge on its line u = 0.
        assert!(max_deviation(&curve, &surface, &[0.0]) <= LINEAR);
    }
}
