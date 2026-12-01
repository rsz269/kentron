//! Geom2d_BSplineCurve_Test.cxx.
//!
//! Not ported: copy tests and `WeightsArray_*` (see geom2d_bezier_curve).

use kentron::geometry::curve2::BSplineCurve2;
use kentron::geometry::ParametricCurve;
use kentron::math::{Point2, Transform2, Transformable2, Vector2};
use kentron::tolerance::ANGULAR;

use crate::{assert_point2_near, p2};

/// The cubic Bezier-like B-spline of the OCCT fixture.
fn cubic() -> BSplineCurve2 {
    BSplineCurve2::new(
        vec![p2(0.0, 0.0), p2(1.0, 1.0), p2(2.0, 1.0), p2(3.0, 0.0)],
        vec![0.0, 1.0],
        vec![4, 4],
        3,
    )
}

fn rational_quadratic(poles: [Point2; 3], weights: [f64; 3]) -> BSplineCurve2 {
    BSplineCurve2::new(poles.to_vec(), vec![0.0, 1.0], vec![3, 3], 2).with_weights(weights.to_vec())
}

fn pentagon() -> BSplineCurve2 {
    let poles = vec![p2(1.0, 0.0), p2(0.309, 0.951), p2(-0.809, 0.588), p2(-0.809, -0.588), p2(0.309, -0.951)];
    BSplineCurve2::new_periodic(poles, (0..6).map(|i| i as f64 * 0.2).collect(), vec![1; 6], 3)
}

#[test]
fn evaluation() {
    let c = cubic();
    assert_point2_near(c.point(0.0), p2(0.0, 0.0), 1e-10);
    assert_point2_near(c.point(1.0), p2(3.0, 0.0), 1e-10);
    assert!(c.d1(0.5).1.length() > 0.0);
    assert!(c.d2(0.5).1.length() > 0.0);
    assert!(c.dn(0.5, 1).length() > 0.0);
    assert!(c.dn(0.5, 4).length() <= 1e-10);
    assert_point2_near(c.start_point(), p2(0.0, 0.0), 1e-10);
    assert_point2_near(c.end_point(), p2(3.0, 0.0), 1e-10);
}

#[test]
fn properties() {
    let c = cubic();
    assert_eq!(c.degree(), 3);
    assert!(!c.is_periodic() && !c.is_rational() && !c.is_closed());
    assert!(c.is_cn(3));
    assert_eq!(c.weights(), None);
    assert_eq!((c.knot(0), c.knot(1)), (0.0, 1.0));
    assert_eq!(c.knots().len(), 2);
    assert_eq!(c.multiplicities(), &[4, 4]);
}

#[test]
fn set_pole_and_weight() {
    let mut c = cubic();
    c.set_pole(1, p2(1.0, 5.0));
    assert_eq!(c.pole(1), p2(1.0, 5.0));
    assert_point2_near(c.start_point(), p2(0.0, 0.0), 1e-10);
    let mut r = rational_quadratic([p2(0.0, 0.0), p2(1.0, 1.0), p2(2.0, 0.0)], [1.0, 1.0, 1.0]);
    let before = r.point(0.5);
    r.set_weight(1, 5.0);
    assert_eq!(r.weight(1), 5.0);
    assert!(r.is_rational());
    assert!(r.point(0.5).distance(before) > 1e-6);
}

#[test]
fn knot_operations_keep_shape() {
    let mut c = cubic();
    let before = c.point(0.5);
    c.increase_degree(5);
    assert_eq!(c.degree(), 5);
    assert_point2_near(c.point(0.5), before, 1e-10);

    let mut c = cubic();
    c.insert_knot(0.5, 1);
    assert_eq!(c.knots().len(), 3);
    assert_point2_near(c.point(0.5), before, 1e-10);
    let quarter = c.point(0.25);
    assert!(c.remove_knot(1, 0, 1e-6));
    assert_eq!(c.knots().len(), 2);
    assert_point2_near(c.point(0.25), quarter, 1e-6);

    let mut c = cubic();
    c.insert_knots(&[(0.25, 1), (0.75, 1)]);
    assert_eq!(c.knots().len(), 4);
    assert_point2_near(c.point(0.5), before, 1e-10);
}

#[test]
fn segment_and_reverse() {
    let mut c = cubic();
    let (a, b) = (c.point(0.25), c.point(0.75));
    c.segment(0.25, 0.75);
    assert_point2_near(c.start_point(), a, 1e-6);
    assert_point2_near(c.end_point(), b, 1e-6);
    let mut c = cubic();
    let (s, e) = (c.start_point(), c.end_point());
    c.reverse();
    assert_point2_near(c.start_point(), e, 1e-10);
    assert_point2_near(c.end_point(), s, 1e-10);
    let mut r = rational_quadratic([p2(1.0, 0.0), p2(1.0, 1.0), p2(0.0, 1.0)], [1.0, 0.5_f64.sqrt(), 1.0]);
    let mid = r.point(0.5);
    r.segment(0.25, 0.75);
    assert_point2_near(r.point(0.5), mid, 1e-6);
    assert!(r.is_rational());
}

#[test]
fn resolution_and_transform() {
    assert!(cubic().resolution(1.0) > 0.0);
    let c = cubic();
    let moved = c.transformed(&Transform2::translation(Vector2::new(10.0, 20.0)));
    let (a, b) = (c.point(0.5), moved.point(0.5));
    assert!((b.x - a.x - 10.0).abs() <= 1e-10 && (b.y - a.y - 20.0).abs() <= 1e-10);
}

#[test]
fn periodic_curve() {
    let mut c = pentagon();
    assert!(c.is_periodic());
    let before = c.point(0.5);
    c.set_not_periodic();
    assert!(!c.is_periodic());
    assert_point2_near(c.point(0.5), before, 1e-10);
}

#[test]
fn move_point() {
    let mut c = cubic();
    let target = p2(1.5, 0.8);
    let last = c.poles().len() - 1;
    let modified = c.move_point(0.5, target, 0, last).expect("move failed");
    assert!(modified.0 <= modified.1);
    assert_point2_near(c.point(0.5), target, 1e-6);
}

#[test]
fn locate() {
    let mut c = cubic();
    c.insert_knot(0.5, 1);
    let (i1, i2) = c.locate(0.25, 1e-10);
    assert!(i2 < c.knots().len());
    assert!(c.knot(i1) <= 0.25 + 1e-10 && c.knot(i2) >= 0.25 - 1e-10);
}

#[test]
fn local_d1_matches_global() {
    let mut c = cubic();
    c.insert_knot(0.5, 1);
    let (p, d) = c.d1(0.25);
    let (pl, dl) = c.local_d1(0.25, 0, 1);
    assert_point2_near(p, pl, 1e-10);
    assert!((d.x - dl.x).abs() <= 1e-10 && (d.y - dl.y).abs() <= 1e-10);
}

#[test]
fn closed_curve() {
    let c = BSplineCurve2::new(vec![p2(0.0, 0.0), p2(1.0, 1.0), p2(2.0, 0.0), p2(0.0, 0.0)], vec![0.0, 1.0], vec![4, 4], 3);
    assert!(c.is_closed());
}

#[test]
fn invalid_data_is_rejected() {
    // 4 poles need multiplicities summing to 4 + degree + 1.
    assert!(BSplineCurve2::try_new(vec![p2(0.0, 0.0); 4], vec![0.0, 1.0], vec![3, 3], 3).is_err());
    assert!(BSplineCurve2::try_new(vec![p2(0.0, 0.0); 4], vec![1.0, 0.0], vec![4, 4], 3).is_err());
}

// ---- Tests added upstream at OCCT 4dbfdcc ----

/// The point of a (rational) 2D B-spline at `t` by the Cox–de Boor recursion over its flat
/// knots, spans half-open on the right (the last one closed): an evaluation independent of
/// kentron's.
fn cox_de_boor_point(c: &BSplineCurve2, t: f64) -> Point2 {
    let flat = c.flat_knots();
    let p = c.degree();
    let last_span = (0..flat.len() - 1).rev().find(|&i| flat[i] < flat[i + 1]).unwrap();
    let basis = |i: usize| -> f64 {
        let mut values: Vec<f64> = (0..=p)
            .map(|j| {
                let k = i + j;
                let inside = flat[k] <= t && t < flat[k + 1];
                if inside || (k == last_span && t == flat[k + 1]) { 1.0 } else { 0.0 }
            })
            .collect();
        for d in 1..=p {
            for j in 0..=p - d {
                let k = i + j;
                let left = if flat[k + d] > flat[k] { (t - flat[k]) / (flat[k + d] - flat[k]) * values[j] } else { 0.0 };
                let right = if flat[k + d + 1] > flat[k + 1] {
                    (flat[k + d + 1] - t) / (flat[k + d + 1] - flat[k + 1]) * values[j + 1]
                } else {
                    0.0
                };
                values[j] = left + right;
            }
        }
        values[0]
    };
    let (mut x, mut y, mut weight) = (0.0, 0.0, 0.0);
    for i in 0..c.poles().len() {
        let b = basis(i) * c.weight(i);
        x += c.pole(i).x * b;
        y += c.pole(i).y * b;
        weight += b;
    }
    p2(x / weight, y / weight)
}

/// `FlatKnotsMatchCompressedKnots`: OCCT compares its evaluation over flat knots with the
/// one over knots and multiplicities (both internal); here the point is compared with an
/// independent Cox–de Boor evaluation, and the derivatives of every entry point with one
/// another, at and next to the knots.
#[test]
fn flat_knots_match_compressed_knots() {
    let poles: Vec<Point2> = (0..10).map(|i| p2(i as f64, (i as f64).sin())).collect();
    let weights: Vec<f64> = (1..=10).map(|i| 1.0 + 0.1 * (i % 3) as f64).collect();
    let c = BSplineCurve2::new(poles, vec![0.0, 0.2, 0.5, 0.75, 1.0], vec![4, 1, 2, 3, 4], 3).with_weights(weights);
    let parameters = [
        0.0, 0.1, 0.2f64.next_down(), 0.2, 0.2f64.next_up(), 0.5f64.next_down(), 0.5, 0.75f64.next_down(), 0.75, 0.9, 1.0,
    ];
    for t in parameters {
        let reference = cox_de_boor_point(&c, t);
        let (point, d1, d2, d3) = c.d3(t);
        assert_point2_near(c.point(t), reference, 1e-12);
        assert_point2_near(point, reference, 1e-12);
        let (p1, e1) = c.d1(t);
        let (q2, f1, f2) = c.d2(t);
        assert_point2_near(p1, reference, 1e-12);
        assert_point2_near(q2, reference, 1e-12);
        for (a, b) in [(e1, d1), (f1, d1), (f2, d2), (c.dn(t, 1), d1), (c.dn(t, 2), d2), (c.dn(t, 3), d3)] {
            assert!((a - b).length() <= 1e-12, "t = {t}: {a:?} vs {b:?}");
        }
    }
}

/// The part added to `PeriodicCurve`: OCCT compares with its other evaluation path; here
/// the point and derivatives are compared with those a period away, inside the knot range.
#[test]
fn periodic_curve_evaluates_outside_its_knot_range() {
    let c = pentagon();
    for t in [-0.1f64, 0.0, 0.2, 0.5, 1.0, 1.1] {
        let inside = t - t.div_euclid(1.0);
        let (q, d1, d2, d3) = c.d3(t);
        let (r, e1, e2, e3) = c.d3(inside);
        assert_point2_near(q, r, 1e-12);
        // (The cubic's third derivative jumps at the knots, 0.0, 0.2 and 1.0 among these.)
        let at_knot = [0.0, 0.2, 1.0].contains(&t);
        for (a, b) in [(d1, e1), (d2, e2)].into_iter().chain((!at_knot).then_some((d3, e3))) {
            assert!((a - b).length() <= 1e-12 * b.length().max(1.0), "t = {t}: {a:?} vs {b:?}");
        }
    }
}

#[test]
fn is_g1_periodic_translated_intervals_check_corners_and_the_seam() {
    let square = BSplineCurve2::new_periodic(
        vec![p2(0.0, 0.0), p2(4.0, 0.0), p2(4.0, 4.0), p2(0.0, 4.0)],
        (0..5).map(|i| i as f64).collect(),
        vec![1; 5],
        1,
    );
    for shift in [-8.0, 0.0, 4.0, 12.0] {
        assert!(square.is_g1(shift + 0.25, shift + 0.75, ANGULAR), "shift {shift}");
        assert!(!square.is_g1(shift + 0.25, shift + 1.75, ANGULAR), "shift {shift}");
        assert!(!square.is_g1(shift - 0.25, shift + 0.25, ANGULAR), "shift {shift}");
        assert!(!square.is_g1(shift + 0.25, shift + 4.25, ANGULAR), "shift {shift}");
    }
    assert_eq!(square.first_parameter(), 0.0);
    assert_eq!(square.last_parameter(), 4.0);
}
