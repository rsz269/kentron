//! ElSLib_Test.cxx (the torus functions of ElSLib are `Torus` evaluation and
//! `Torus::parameters`).

use std::f64::consts::{FRAC_PI_2, PI};

use kentron::geometry::surface::Torus;
use kentron::geometry::ParametricSurface;
use kentron::math::{Direction, Frame, Point, Vector};
use occt_tests::{assert_double_eq, assert_near};

const TOLERANCE: f64 = 1.0e-13;

fn torus(major: f64, minor: f64) -> Torus {
    Torus::new(Frame::WORLD, major, minor)
}

fn assert_vector_near(actual: Vector, expected: Vector, tolerance: f64) {
    assert!((actual - expected).length() <= tolerance * 3f64.sqrt(), "{actual:?} vs {expected:?}");
}

fn periodic_difference(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(2.0 * PI);
    if d > PI { d - 2.0 * PI } else { d }
}

#[test]
fn torus_quadrants_evaluate_stored_parameters() {
    let t = torus(8.0, 4.0);
    let q = t.point(FRAC_PI_2, 0.0);
    assert_double_eq!(q.x, 12.0 * FRAC_PI_2.cos());
    assert_double_eq!(q.y, 12.0);
    assert_double_eq!(q.z, 0.0);
    let q = t.point(0.0, FRAC_PI_2);
    assert_double_eq!(q.x, 8.0);
    assert_double_eq!(q.y, 0.0);
    assert_double_eq!(q.z, 4.0);
    let q = t.point(PI, PI);
    assert_double_eq!(q.x, -4.0);
    assert_double_eq!(q.y, 4.0 * PI.sin());
    assert_double_eq!(q.z, 4.0 * PI.sin());
    let q = t.point(2.0 * PI, 2.0 * PI);
    assert_double_eq!(q.x, 12.0);
    assert_double_eq!(q.y, 12.0 * (2.0 * PI).sin());
    assert_double_eq!(q.z, 4.0 * (2.0 * PI).sin());
}

#[test]
fn torus_near_quadrant_is_not_snapped() {
    let u = FRAC_PI_2 + 1.0e-12;
    let q = torus(8.0, 4.0).point(u, 0.0);
    assert_ne!(q.x, 0.0);
    assert_near!(q.x, 12.0 * u.cos(), 1.0e-22);
    assert_near!(q.y, 12.0 * u.sin(), 1.0e-14);
}

#[test]
fn torus_horn_singularity_is_canonical() {
    let (q, du, _) = torus(4.0, 4.0).d1(0.731, PI);
    assert_near!(q.x, 0.0, TOLERANCE);
    assert_near!(q.y, 0.0, TOLERANCE);
    assert_double_eq!(q.z, 4.0 * PI.sin());
    assert_near!(du.x, 0.0, TOLERANCE);
    assert_near!(du.y, 0.0, TOLERANCE);
    assert_double_eq!(du.z, 0.0);
}

#[test]
fn torus_spindle_singularity_is_stable() {
    let (q, du, _) = torus(3.0, 5.0).d1(1.137, (-3.0f64 / 5.0).acos());
    assert_near!(q.x, 0.0, TOLERANCE);
    assert_near!(q.y, 0.0, TOLERANCE);
    assert_near!(q.z, 4.0, 1.0e-14);
    assert_near!(du.x, 0.0, TOLERANCE);
    assert_near!(du.y, 0.0, TOLERANCE);
    assert_double_eq!(du.z, 0.0);
}

#[test]
fn torus_near_spindle_singularity_is_not_collapsed() {
    let (q, du, _) = torus(3.0, 5.0).d1(1.137, (-3.0f64 / 5.0).acos() + 1.0e-12);
    assert!(du.length() > 1.0e-13);
    assert_ne!(q.x, 0.0);
    assert_ne!(q.y, 0.0);
}

#[test]
fn torus_derivative_evaluators_are_consistent() {
    let t = torus(8.0, 4.0);
    let (u, v) = (0.371, 1.213);
    let value = t.point(u, v);
    let (p1, du1, dv1) = t.d1(u, v);
    let d2 = t.d2(u, v);
    let d3 = t.d3(u, v);
    for q in [p1, d2.point, d3.point] {
        assert_double_eq!(q.x, value.x);
        assert_double_eq!(q.y, value.y);
        assert_double_eq!(q.z, value.z);
    }
    assert_vector_near(du1, d2.du, TOLERANCE);
    assert_vector_near(du1, d3.du, TOLERANCE);
    assert_vector_near(dv1, d2.dv, TOLERANCE);
    assert_vector_near(dv1, d3.dv, TOLERANCE);
    assert_vector_near(d2.duu, d3.duu, TOLERANCE);
    assert_vector_near(d2.dvv, d3.dvv, TOLERANCE);
    assert_vector_near(d2.duv, d3.duv, TOLERANCE);
    assert_vector_near(du1, t.dn(u, v, 1, 0), TOLERANCE);
    assert_vector_near(dv1, t.dn(u, v, 0, 1), TOLERANCE);
    assert_vector_near(d2.duu, t.dn(u, v, 2, 0), TOLERANCE);
    assert_vector_near(d2.dvv, t.dn(u, v, 0, 2), TOLERANCE);
    assert_vector_near(d2.duv, t.dn(u, v, 1, 1), TOLERANCE);
    assert_vector_near(d3.duuu, t.dn(u, v, 3, 0), TOLERANCE);
    assert_vector_near(d3.dvvv, t.dn(u, v, 0, 3), TOLERANCE);
    assert_vector_near(d3.duuv, t.dn(u, v, 2, 1), TOLERANCE);
    assert_vector_near(d3.duvv, t.dn(u, v, 1, 2), TOLERANCE);
}

#[test]
fn torus_parameters_round_trip_ring_and_spindle() {
    for (major, minor, u, v) in [(8.0, 4.0, 0.37, 1.21), (8.0, 4.0, 5.71, 4.02), (3.0, 5.0, 0.70, 0.60), (3.0, 5.0, 0.70, 2.50)] {
        let t = torus(major, minor);
        let (cu, cv) = t.parameters(t.point(u, v));
        let case = format!("{major}, {minor}, {u}, {v}: ({cu}, {cv})");
        assert!(periodic_difference(cu, u).abs() <= 2.0e-13, "{case}");
        assert!(periodic_difference(cv, v).abs() <= 2.0e-13, "{case}");
    }
}

#[test]
fn torus_parameters_round_trip_transformed_frame() {
    let frame = Frame::new(Point::new(3.0, -2.0, 5.0), Direction::Y, Direction::X);
    let t = Torus::new(frame, 8.0, 4.0);
    let (u, v) = (5.17, 2.31);
    let (cu, cv) = t.parameters(t.point(u, v));
    assert!(periodic_difference(cu, u).abs() <= 2.0e-13, "{cu}");
    assert!(periodic_difference(cv, v).abs() <= 2.0e-13, "{cv}");
}

#[test]
fn torus_uniform_small_scale_is_preserved() {
    let t = torus(1.0e-100, 4.0e-101);
    let (u, v) = (0.37, 0.91);
    let q = t.point(u, v);
    assert!(q.x != 0.0 && q.y != 0.0 && q.z != 0.0, "{q:?}");
    let (cu, cv) = t.parameters(q);
    assert!(periodic_difference(cu, u).abs() <= 2.0e-13, "{cu}");
    assert!(periodic_difference(cv, v).abs() <= 2.0e-13, "{cv}");
}

#[test]
fn torus_small_parameter_with_large_radius_keeps_physical_component() {
    let q = torus(1.0e16, 1.0).point(1.0e-16, 0.0);
    assert_near!(q.y, 1.0, 1.0e-15);
}

#[test]
fn torus_near_horn_keeps_nonzero_section_radius() {
    let minor = 4.0f64;
    let major = minor.next_up();
    let (q, du, _) = torus(major, minor).d1(0.0, PI);
    assert_double_eq!(q.x, major - minor);
    assert_double_eq!(du.y, major - minor);
    assert!(du.y > 0.0);
}
