use crate::pieces::set36::{limit_normal, LocalSurface, P3};
use std::f64::consts::{FRAC_PI_2, PI};

/// A surface from its value and first derivatives.
struct Surface<F: Fn(f64, f64) -> (P3, P3, P3)> {
    bounds: (f64, f64, f64, f64),
    d1: F,
}

impl<F: Fn(f64, f64) -> (P3, P3, P3)> LocalSurface for Surface<F> {
    fn bounds(&self) -> (f64, f64, f64, f64) {
        self.bounds
    }
    fn d1(&self, u: f64, v: f64) -> (P3, P3, P3) {
        (self.d1)(u, v)
    }
}

fn assert_normal(found: Option<P3>, expected: P3, tolerance: f64) {
    let n = found.expect("a normal");
    assert!((0..3).all(|i| (n[i] - expected[i]).abs() <= tolerance), "{n:?} is not {expected:?}");
}

const INF: f64 = f64::INFINITY;

fn sphere(radius: f64, centre: P3) -> impl LocalSurface {
    let d1 = move |u: f64, v: f64| {
        let ((su, cu), (sv, cv)) = (u.sin_cos(), v.sin_cos());
        (
            [centre[0] + radius * cv * cu, centre[1] + radius * cv * su, centre[2] + radius * sv],
            [-radius * cv * su, radius * cv * cu, 0.0],
            [-radius * sv * cu, -radius * sv * su, radius * cv],
        )
    };
    Surface { bounds: (0.0, 2.0 * PI, -FRAC_PI_2, FRAC_PI_2), d1 }
}

/// A cone round z with its apex at v = apex; one parameter unit is `unit` long.
fn cone(half_angle: f64, apex: f64, unit: f64, v_range: (f64, f64)) -> impl LocalSurface {
    let (s, c) = half_angle.sin_cos();
    let d1 = move |u: f64, v: f64| {
        let r = unit * (v - apex);
        ([r * s * u.cos(), r * s * u.sin(), r * c], [-r * s * u.sin(), r * s * u.cos(), 0.0], [unit * s * u.cos(), unit * s * u.sin(), unit * c])
    };
    Surface { bounds: (0.0, 2.0 * PI, v_range.0, v_range.1), d1 }
}

#[test]
fn spheres_of_every_size() {
    for radius in [1e-6, 1.0, 1e6] {
        for centre in [[0.0; 3], [3.0 * radius, -radius, 20.0 * radius]] {
            let s = sphere(radius, centre);
            for u in [0.0, 1.0, 4.0, 2.0 * PI] {
                for miss in [0.0, 1e-16, 1e-15, 1e-13] {
                    assert_normal(limit_normal(&s, u, FRAC_PI_2 - miss), [0.0, 0.0, 1.0], 1e-12);
                    assert_normal(limit_normal(&s, u, -FRAC_PI_2 + miss), [0.0, 0.0, -1.0], 1e-12);
                }
                assert_normal(limit_normal(&s, u, FRAC_PI_2 + 1e-15), [0.0, 0.0, 1.0], 1e-12);
                for v in [-1.5f64, 0.0, 0.7, FRAC_PI_2 - 1e-6] {
                    assert_normal(limit_normal(&s, u, v), [v.cos() * u.cos(), v.cos() * u.sin(), v.sin()], 1e-12);
                }
            }
        }
    }
}

#[test]
fn centre_of_a_plane_in_polar_coordinates() {
    let d1 = |u: f64, r: f64| ([r * u.cos(), r * u.sin(), 5.0], [-r * u.sin(), r * u.cos(), 0.0], [u.cos(), u.sin(), 0.0]);
    for outer in [1e-5, 1.0, INF] {
        let plane = Surface { bounds: (0.0, 2.0 * PI, 0.0, outer), d1 };
        assert_normal(limit_normal(&plane, 1.0, 0.0), [0.0, 0.0, -1.0], 1e-12);
    }
    // With negative radii too, the normal is up on one side and down on the other.
    let both = Surface { bounds: (0.0, 2.0 * PI, -1.0, 1.0), d1 };
    assert_eq!(limit_normal(&both, 1.0, 0.0), None);
}

#[test]
fn an_apex_has_no_normal() {
    for unit in [1e-6, 1.0, 1e6] {
        for (apex, range) in [(0.0, (0.0, 1.0)), (0.0, (-1.0, 1.0)), (-2.5, (-INF, INF)), (0.0, (0.0, INF)), (3.0, (0.0, 3.0))] {
            let c = cone(0.4, apex, unit, range);
            for u in [0.0, 2.0, 2.0 * PI] {
                for miss in [-1e-15, 0.0, 1e-15] {
                    assert_eq!(limit_normal(&c, u, apex + miss), None);
                }
                // S_u × S_v = r sin a (cos u cos a, sin u cos a, −sin a), and r changes its sign at the apex.
                let v = if range.1 > apex { apex + 0.5 } else { apex - 0.5 };
                let side = (v - apex).signum();
                let (s, k) = 0.4f64.sin_cos();
                assert_normal(limit_normal(&c, u, v), [side * u.cos() * k, side * u.sin() * k, -side * s], 1e-12);
            }
        }
    }
}

#[test]
fn scale_of_the_parameters_does_not_matter() {
    for unit in [1e-6f64, 1e-3, 1e3, 1e6] {
        // Meridian parameter in units of `unit`: v = unit · angle.
        let d1 = move |u: f64, v: f64| {
            let ((su, cu), (sv, cv)) = (u.sin_cos(), (v / unit).sin_cos());
            ([cv * cu, cv * su, sv], [-cv * su, cv * cu, 0.0], [-sv * cu / unit, -sv * su / unit, cv / unit])
        };
        let s = Surface { bounds: (0.0, 2.0 * PI, 0.0, FRAC_PI_2 * unit), d1 };
        assert_normal(limit_normal(&s, 1.0, FRAC_PI_2 * unit), [0.0, 0.0, 1.0], 1e-12);
        assert_normal(limit_normal(&s, 1.0, 0.0), [1.0f64.cos(), 1.0f64.sin(), 0.0], 1e-12);
    }
}

#[test]
fn stationary_parametrisations_of_a_plane() {
    let square = (0.0, 1.0, 0.0, 1.0);
    let around = (-1.0, 1.0, -1.0, 1.0);
    // (u³, v): S_u is zero on a line, of second order, and the normal is up on both sides.
    let cubed = Surface { bounds: around, d1: |u: f64, v: f64| ([u * u * u, v, 0.0], [3.0 * u * u, 0.0, 0.0], [0.0, 1.0, 0.0]) };
    assert_normal(limit_normal(&cubed, 0.0, 0.3), [0.0, 0.0, 1.0], 1e-12);
    // (u², v²) in the corner of a quadrant, where both derivatives are zero.
    let squared = |u: f64, v: f64| ([u * u, v * v, 0.0], [2.0 * u, 0.0, 0.0], [0.0, 2.0 * v, 0.0]);
    assert_normal(limit_normal(&Surface { bounds: square, d1: squared }, 0.0, 0.0), [0.0, 0.0, 1.0], 1e-12);
    // Seen from all four quadrants the sign changes.
    assert_eq!(limit_normal(&Surface { bounds: around, d1: squared }, 0.0, 0.0), None);
    // A triangle as a patch with one side shrunk to a point.
    let triangle = Surface { bounds: square, d1: |u: f64, v: f64| ([u * v, v, 0.0], [v, 0.0, 0.0], [u, 1.0, 0.0]) };
    assert_normal(limit_normal(&triangle, 0.2, 0.0), [0.0, 0.0, 1.0], 1e-12);
}

#[test]
fn undecidable() {
    let curve = Surface { bounds: (0.0, 1.0, 0.0, 1.0), d1: |u: f64, v: f64| ([u + v, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0]) };
    assert_eq!(limit_normal(&curve, 0.5, 0.5), None);
    assert_eq!(limit_normal(&sphere(1.0, [0.0; 3]), f64::NAN, 0.0), None);
}
