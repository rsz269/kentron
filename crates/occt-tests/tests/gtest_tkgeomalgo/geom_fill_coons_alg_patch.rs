//! GeomFill_CoonsAlgPatch_Test.cxx.
//!
//! OCCT's algorithmic Coons patch of four boundaries is kentron's B-spline Coons patch of four
//! B-spline curves (`fill::coons_surface`): the boundaries are straight segments (degree-1
//! B-splines on the ranges OCCT gives them), the loop runs B1, B2, B3 reversed, B4 reversed,
//! so u runs along B1 and v along B2, on their ranges.

use kentron::fill::coons_surface;
use kentron::geometry::curve::BSplineCurve;
use kentron::geometry::{ParametricCurve, ParametricSurface};
use kentron::math::{Point, Vector};
use kentron::tolerance::LINEAR;

use crate::p;

/// The segment from `a` to `b` on the parameter range `[first, last]`.
fn segment(a: Point, b: Point, first: f64, last: f64) -> BSplineCurve {
    BSplineCurve::new(vec![a, b], vec![first, last], vec![2, 2], 1)
}

fn reversed(mut c: BSplineCurve) -> BSplineCurve {
    c.reverse();
    c
}

/// The patch of the boundaries `b1` (v = v_min, along u), `b2` (u = u_max, along v), `b3`
/// (v = v_max, along u) and `b4` (u = u_min, along v).
fn patch(b1: BSplineCurve, b2: BSplineCurve, b3: BSplineCurve, b4: BSplineCurve) -> kentron::geometry::surface::BSplineSurface {
    coons_surface(&[b1, b2, reversed(b3), reversed(b4)]).expect("no Coons patch")
}

#[track_caller]
fn assert_close(actual: Point, expected: Point) {
    assert!(actual.distance(expected) <= LINEAR, "{actual:?} is not {expected:?}");
}

#[test]
fn value_uses_u_for_the_u_direction_boundaries() {
    let (p00, p10, p11, p01) = (p(0., 0., 0.), p(10., 0., 0.), p(10., 10., 0.), p(0., 10., 0.));
    // Segments on their arc length, as OCCT's boundaries.
    let s = patch(segment(p00, p10, 0., 10.), segment(p10, p11, 0., 10.), segment(p01, p11, 0., 10.), segment(p00, p01, 0., 10.));
    let (u0, u1, v0, v1) = s.bounds();
    assert_eq!((u0, u1, v0, v1), (0., 10., 0., 10.));
    assert_close(s.point(u0, v0), p00);
    assert_close(s.point(u1, v0), p10);
    assert_close(s.point(u1, v1), p11);
    assert_close(s.point(u0, v1), p01);
    let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
    assert_close(s.point(u1, vm), p(10., 5., 0.));
    assert_close(s.point(u0, vm), p(0., 5., 0.));
    assert_close(s.point(um, v0), p(5., 0., 0.));
    assert_close(s.point(um, v1), p(5., 10., 0.));
    assert_close(s.point(3., 7.), p(3., 7., 0.));
}

#[test]
fn value_uses_independent_u_and_v_ranges() {
    let s = patch(
        segment(p(-3., 2., 5.), p(7., 2., 5.), 2., 5.),
        segment(p(7., 2., 5.), p(7., 6., 5.), -3., -1.),
        segment(p(-3., 6., 5.), p(7., 6., 5.), 2., 5.),
        segment(p(-3., 2., 5.), p(-3., 6., 5.), -3., -1.),
    );
    let (u0, u1, v0, v1) = s.bounds();
    assert_eq!((u0, u1, v0, v1), (2., 5., -3., -1.));
    for u in [2., 2.9, 5.] {
        for v in [-3., -1.6, -1.] {
            assert_close(s.point(u, v), p(-3. + 10. * (u - 2.) / 3., 2. + 4. * (v + 3.) / 2., 5.));
        }
    }
}

#[test]
fn value_agrees_with_partial_derivatives() {
    let s = patch(
        segment(p(0., 0., 0.), p(10., 0., 2.), 0., 1.),
        segment(p(10., 0., 2.), p(10., 10., 0.), 0., 1.),
        segment(p(0., 10., 1.), p(10., 10., 0.), 0., 1.),
        segment(p(0., 0., 0.), p(0., 10., 1.), 0., 1.),
    );
    // For straight boundaries the patch is bilinear: (10 u, 10 v, 2 u + v - 3 u v).
    let (step, tolerance) = (1e-5, 1e-7);
    for u in [0.2, 0.3, 0.8] {
        for v in [0.1, 0.7, 0.9] {
            assert_close(s.point(u, v), p(10. * u, 10. * v, 2. * u + v - 3. * u * v));
            let numeric_u = (s.point(u + step, v) - s.point(u - step, v)) * (0.5 / step);
            let numeric_v = (s.point(u, v + step) - s.point(u, v - step)) * (0.5 / step);
            let (_, du, dv) = s.d1(u, v);
            assert!((numeric_u - du).length() <= tolerance && (numeric_v - dv).length() <= tolerance, "({u}, {v})");
            assert!((du - Vector::new(10., 0., 2. - 3. * v)).length() <= tolerance, "({u}, {v}): {du:?}");
            assert!((dv - Vector::new(0., 10., 1. - 3. * u)).length() <= tolerance, "({u}, {v}): {dv:?}");
        }
    }
}
