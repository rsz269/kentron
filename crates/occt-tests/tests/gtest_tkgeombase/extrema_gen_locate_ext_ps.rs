//! Extrema_GenLocateExtPS_Test.cxx (a local point/surface projection from a starting point
//! is `extrema::nearest_on_surface` with a start).

use std::f64::consts::PI;

use kentron::geometry::extrema::nearest_on_surface;
use kentron::geometry::surface::{Cylinder, Surface, TrimmedSurface};
use kentron::geometry::{convert, ParametricSurface};
use kentron::math::Frame;
use kentron::tolerance::LINEAR;

/// `ClosedSplineNormalizesStartingParameter`: a start a whole number of periods away on a
/// closed but not periodic B-spline still gives a solution inside the parameter range.
#[test]
fn closed_spline_normalizes_starting_parameter() {
    for exchanged in [false, true] {
        let patch = Surface::Trimmed(TrimmedSurface::new(
            Surface::Cylinder(Cylinder::new(Frame::WORLD, 2.0)),
            0.0,
            2.0 * PI,
            -1.0,
            1.0,
        ));
        let mut spline = convert::surface_to_bspline(&patch).expect("no B-spline");
        spline.set_u_not_periodic();
        if exchanged {
            spline.exchange_uv();
        }
        let surface = Surface::BSpline(spline);
        assert!(if exchanged { surface.is_v_closed() } else { surface.is_u_closed() });
        assert!(!if exchanged { surface.is_v_periodic() } else { surface.is_u_periodic() });
        let (u0, u1, v0, v1) = surface.bounds();
        for parameter in [0.2, 2.0 * PI - 0.2] {
            for shift in [-2.0, -1.0, 0.0, 1.0, 2.0] {
                let start = parameter + shift * 2.0 * PI;
                let (u, v) = if exchanged { (0.3, parameter) } else { (parameter, 0.3) };
                let q = surface.point(u, v);
                let seed = if exchanged { (u, start) } else { (start, v) };
                let (ru, rv, distance) = nearest_on_surface(q, &surface, Some(seed));
                let case = format!("exchanged {exchanged} parameter {parameter} shift {shift}: ({ru}, {rv})");
                assert!(distance <= LINEAR, "{case}: distance {distance}");
                assert!(u0 <= ru && ru <= u1 && v0 <= rv && rv <= v1, "{case}");
            }
        }
    }
}
