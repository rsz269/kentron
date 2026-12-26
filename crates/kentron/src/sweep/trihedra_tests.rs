
use super::*;
use super::super::corrected::CorrectedFrenet;
use crate::sweep::frenet::unit;
use crate::geometry::curve::BSplineCurve;
use crate::geometry::ParametricCurve;
use crate::math::{Axis, Direction, Point, Transform, Transformable};
use super::super::frenet::FrenetLaw;

fn p(x: f64, y: f64, z: f64) -> Point {
    Point::new(x, y, z)
}

fn cubic(poles: Vec<Point>, knots: Vec<f64>, mults: Vec<usize>) -> Curve {
    Curve::BSpline(BSplineCurve::new(poles, knots, mults, 3))
}

fn planar_s() -> Curve {
    cubic(vec![p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.0), p(2.0, 2.0, 0.0), p(3.0, -2.0, 0.0), p(4.0, -2.0, 0.0), p(5.0, 0.0, 0.0)], vec![0.0, 1.0, 2.0, 3.0], vec![4, 1, 1, 4])
}

fn twisted_s() -> Curve {
    cubic(vec![p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.5), p(2.0, 2.0, 1.0), p(3.0, -2.0, 1.5), p(4.0, -2.0, 2.0), p(5.0, 0.0, 2.5)], vec![0.0, 1.0, 2.0, 3.0], vec![4, 1, 1, 4])
}

/// The constant-binormal frame keeps `T × N = D` with `T` leaning the spine's way; along a
/// helix about its axis `D`, `T` is level and `N` is `D × T`.
#[test]
fn a_constant_binormal_frame_keeps_its_binormal() {
    let helix = super::super::corrected::tests::helix(2.0, 0.6, 1.5, 90);
    let Curve::BSpline(h) = &helix else { unreachable!() };
    let d = Vector::new(0.0, 0.0, 1.0);
    for (curve, first, last, binormal) in [(&helix, h.first_parameter(), h.last_parameter(), d), (&twisted_s(), 3.0, 0.0, Vector::new(0.3, 0.2, 1.0))] {
        let law = ConstantBinormalLaw::new(curve, first, last, binormal);
        let frenet = FrenetLaw::new(curve, first, last);
        let unit_d = unit(binormal);
        for i in 0..=40 {
            let f = i as f64 / 40.0;
            let (t, n) = law.at_fraction(f).unwrap();
            assert!((t.cross(n) - unit_d).length() < 1e-12, "at {f}");
            assert!(t.dot(frenet.at_fraction(f).unwrap().0) > 0.0);
            if binormal == d {
                assert!(t.z.abs() < 1e-12 && (n - d.cross(t)).length() < 1e-12);
            }
        }
    }
}

#[test]
fn discrete_transport_preserves_lean_on_planar_paths() {
    let straight = cubic(vec![p(1.0, 1.0, 1.0), p(2.0, 3.0, 4.0), p(3.0, 5.0, 7.0), p(4.0, 7.0, 10.0), p(6.0, 11.0, 16.0)], vec![0.0, 0.5, 2.0], vec![4, 1, 4]);
    let law = CorrectedFrenet::discrete(&straight, 0.0, 2.0).unwrap();
    let (t0, n0) = law.at_fraction(0.0);
    for i in 0..=20 {
        let (t, n) = law.at_fraction(i as f64 / 20.0);
        assert!((t - t0).length() < 1e-12 && (n - n0).length() < 1e-12);
    }
    let tilt = Transform::rotation(Axis::new(Point::ORIGIN, Direction::from_vector(Vector::new(1.0, -2.0, 0.5))), 0.9);
    let s = planar_s().transformed(&tilt);
    let plane_normal = Vector::new(0.0, 0.0, 1.0).transformed(&tilt);
    let law = CorrectedFrenet::discrete(&s, 3.0, 0.0).unwrap();
    let (t0, n0) = law.at_fraction(0.0);
    let lean = t0.cross(n0).dot(plane_normal);
    for i in 0..=30 {
        let (t, n) = law.at_fraction(i as f64 / 30.0);
        assert!((t.cross(n).dot(plane_normal) - lean).abs() < 1e-12);
    }
    // (Untilted: the normal keeps its height out of the plane, whichever way it starts.)
    let law = CorrectedFrenet::discrete(&planar_s(), 3.0, 0.0).unwrap();
    let rise = law.at_fraction(0.0).1.z;
    for i in 0..=30 {
        let (t, n) = law.at_fraction(i as f64 / 30.0);
        assert!(t.z.abs() < 1e-12 && (n.z - rise).abs() < 1e-12, "at {i}: {t:?} {n:?}");
    }
}
