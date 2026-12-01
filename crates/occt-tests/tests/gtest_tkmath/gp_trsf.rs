//! gp_Trsf_Test.cxx (gp_Trsf is `Transform`)

use kentron::math::{Axis, Direction, Point, Point2, Transform, Transform2, Transformable, Transformable2};
use kentron::tolerance;

/// OCC23361: applying a composed transformation equals applying its factors in turn.
#[test]
fn occ23361_transformation_composition() {
    let p = Point::new(0.0, 0.0, 2.0);
    let t1 = Transform::rotation(Axis::new(p, Direction::Y), -0.49328285294022267);
    let t2 = Transform::rotation(Axis::new(p, Direction::Z), 0.87538474718473880);

    let p1 = Point::new(10.0, 3.0, 4.0);
    let p2 = p1.transformed(&(t2 * t1));
    let p3 = p1.transformed(&t1).transformed(&t2);

    assert!(p2.approx_eq(p3, tolerance::LINEAR));
}

// ---- Tests added upstream at OCCT 4dbfdcc ----

#[test]
fn point_mirror_at_nonzero_center_is_its_own_inverse() {
    for center in [Point::new(0.0, 0.0, 0.0), Point::new(2.0, -1.0, 3.0), Point::new(-4.0, 5.0, 0.5)] {
        let mirror = Transform::mirror_point(center);
        let inverse = mirror.inverse();
        for (a, b) in inverse.rows().iter().flatten().zip(mirror.rows().iter().flatten()) {
            occt_tests::assert_double_eq!(*a, *b);
        }
        for q in [Point::new(3.0, 2.0, 1.0), Point::new(-7.0, 4.0, -2.0), center] {
            assert_eq!(q.transformed(&mirror).transformed(&inverse).distance(q), 0.0);
            assert_eq!(q.transformed(&(mirror * inverse)).distance(q), 0.0);
        }
    }
}

/// The 2D case (OCCT also embeds the 2D mirror in 3D: kentron has no such conversion).
#[test]
fn point_mirror2d_at_nonzero_center_is_its_own_inverse() {
    for center in [Point2::new(0.0, 0.0), Point2::new(2.0, -1.0), Point2::new(-4.0, 0.5)] {
        let mirror = Transform2::mirror_point(center);
        let inverse = mirror.inverse();
        for (a, b) in inverse.matrix().iter().flatten().zip(mirror.matrix().iter().flatten()) {
            occt_tests::assert_double_eq!(*a, *b);
        }
        let (u, v) = (inverse.translation_part(), mirror.translation_part());
        occt_tests::assert_double_eq!(u.x, v.x);
        occt_tests::assert_double_eq!(u.y, v.y);
        for q in [Point2::new(3.0, 2.0), Point2::new(-7.0, 4.0), center] {
            assert_eq!(q.transformed(&mirror).transformed(&inverse).distance(q), 0.0);
            assert_eq!(q.transformed(&(mirror * inverse)).distance(q), 0.0);
        }
    }
}
