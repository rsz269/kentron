//! GeomAdaptor_Surface_Test.cxx.
//!
//! `AlternatingSpansAfterLoadAndCopy` checks that OCCT's adaptor, reloaded and copied,
//! keeps no stale span cache. Kentron has no adaptor; its B-spline surfaces cache spans
//! themselves, so a surface and its clone are evaluated alternately with another surface
//! and compared with a fresh clone, evaluated once per point.

use kentron::geometry::surface::{BSplineSurface, KnotVector, Surface};
use kentron::geometry::ParametricSurface;

use crate::p;

const TOLERANCE: f64 = 1e-10;

fn create_surface(offset: f64) -> Surface {
    let poles = (0..6).map(|u| (0..6).map(|v| p(u as f64, v as f64, offset + ((u + v) as f64).sin())).collect()).collect();
    let weights = (0..6).map(|u| (0..6).map(|v| 1.0 + 0.05 * (u + v) as f64).collect()).collect();
    let knots = || KnotVector::new(vec![0.0, 1.0, 2.0, 3.0], vec![4, 1, 1, 4], 3);
    Surface::BSpline(BSplineSurface::new(poles, knots(), knots()).with_weights(weights))
}

fn check_derivatives(evaluated: &Surface, reference: &Surface) {
    let parameters = [
        (0.5, 0.5),
        (1.5, 0.5),
        (0.5, 0.5),
        (2.5, 2.5),
        (1.5, 0.5),
        (2.5, 2.5),
        (1.0, 2.0),
        (1.0f64.next_down(), 2.0f64.next_up()),
        (1.0f64.next_up(), 2.0f64.next_down()),
    ];
    for (u, v) in parameters {
        let fresh = reference.clone().d2(u, v);
        assert!(evaluated.point(u, v).distance(fresh.point) <= TOLERANCE, "({u}, {v})");
        let (q, du, dv) = evaluated.d1(u, v);
        assert!(q.distance(fresh.point) <= TOLERANCE, "({u}, {v})");
        assert!((du - fresh.du).length() <= TOLERANCE && (dv - fresh.dv).length() <= TOLERANCE, "({u}, {v})");
        let d2 = evaluated.d2(u, v);
        assert!(d2.point.distance(fresh.point) <= TOLERANCE, "({u}, {v})");
        for (a, b) in [(d2.du, fresh.du), (d2.dv, fresh.dv), (d2.duu, fresh.duu), (d2.dvv, fresh.dvv), (d2.duv, fresh.duv)] {
            assert!((a - b).length() <= TOLERANCE, "({u}, {v}): {a:?} vs {b:?}");
        }
    }
}

#[test]
fn alternating_spans_after_load_and_copy() {
    let surface = create_surface(0.0);
    let another = create_surface(7.0);
    check_derivatives(&surface, &surface);
    let copy = surface.clone();
    check_derivatives(&another, &another);
    check_derivatives(&copy, &surface);
    check_derivatives(&surface, &surface);
}
