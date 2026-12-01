//! ChFi3d_IsTangentFaces_Test.cxx
//!
//! Only the two tests that build fillets are ported. Not ported: the twenty tests of the
//! `ChFi3d::IsTangentFaces` predicate itself (whether two faces are tangent along an edge,
//! with stored regularity, representations, tolerances), which has no counterpart in kentron.
//! OCCT's fillet propagation angle (`SetParams`) and contour counts have none either.

use kentron::blend::{chamfer, fillet};
use kentron::loft::{loft, LoftOptions};
use kentron::math::{Point, Vector};
use kentron::topology::{Model, NodeKind, Shape};
use kentron::{make, sweep, validity};

#[track_caller]
fn assert_valid(model: &Model, shape: Shape) {
    let report = validity::check(model, shape);
    assert!(report.problems.is_empty(), "{report:?}");
}

fn polygon(model: &mut Model, points: &[Point]) -> Shape {
    let vertices: Vec<Shape> = points.iter().map(|&p| make::vertex(model, p)).collect();
    let n = vertices.len();
    let edges: Vec<Shape> = (0..n).map(|k| make::edge(model, vertices[k], vertices[(k + 1) % n]).unwrap()).collect();
    make::wire(model, &edges).unwrap()
}

/// The edge of `shape` from `a` to `b` (either way).
fn edge_between(model: &Model, shape: Shape, a: Point, b: Point) -> Shape {
    model
        .unique_subshapes(shape, NodeKind::Edge)
        .into_iter()
        .find(|&e| {
            let (u, v) = model.edge_vertices(e);
            let (u, v) = (model.point(u), model.point(v));
            (u.distance(a) < 1e-7 && v.distance(b) < 1e-7) || (u.distance(b) < 1e-7 && v.distance(a) < 1e-7)
        })
        .expect("no such edge")
}

/// Creases of 0.005 to 0.05 radians (OCCT also takes 0.001: see the next test).
#[test]
fn shallow_crease_fillet_and_chamfer() {
    shallow_crease(&[0.005, 0.02, 0.05]);
}

#[test]
#[should_panic] // expected to fail: a known gap in kentron: faces meeting at under about 1.4e-3 radians (normals' dot product within 1e-6 of 1) count as tangent, and their edge is not filleted
fn shallow_crease_fillet_and_chamfer_at_a_milliradian() {
    shallow_crease(&[0.001]);
}

fn shallow_crease(angles: &[f64]) {
    for &angle in angles {
        let mut model = Model::new();
        let wire = polygon(
            &mut model,
            &[
                Point::new(-10.0, 0.0, 0.0),
                Point::new(0.0, 0.0, 0.0),
                Point::new(10.0, -10.0 * f64::tan(angle), 0.0),
                Point::new(10.0, -10.0, 0.0),
                Point::new(-10.0, -10.0, 0.0),
            ],
        );
        let face = make::planar_face(&mut model, wire).unwrap();
        let shape = sweep::extrude(&mut model, face, Vector::new(0.0, 0.0, 10.0)).unwrap().shape;
        assert_valid(&model, shape);
        let crease = edge_between(&model, shape, Point::ORIGIN, Point::new(0.0, 0.0, 10.0));
        let rounded = fillet(&mut model, shape, &[crease], 0.5).unwrap_or_else(|e| panic!("angle {angle}: {e:?}"));
        assert_valid(&model, rounded);
        let bevelled = chamfer(&mut model, shape, &[crease], 0.5).unwrap_or_else(|e| panic!("angle {angle}: {e:?}"));
        assert_valid(&model, bevelled);
    }
}

#[test]
fn shallow_crease_continues_across_tangent_guide_edges() {
    for angle in [0.005, 0.02] {
        let mut model = Model::new();
        let side = -10.0 * f64::tan(0.5 * angle);
        let sections: Vec<Shape> = (0..3)
            .map(|i| {
                let z = 5.0 * i as f64;
                polygon(
                    &mut model,
                    &[
                        Point::new(-10.0, -5.0, z),
                        Point::new(10.0, -5.0, z),
                        Point::new(10.0, side, z),
                        Point::new(0.0, 0.0, z),
                        Point::new(-10.0, side, z),
                    ],
                )
            })
            .collect();
        let shape = loft(&mut model, &sections, &LoftOptions { solid: true, ruled: true, ..Default::default() }).unwrap().shape;
        assert_valid(&model, shape);
        // The first of the two collinear guide edges: the fillet continues along the second.
        let guide = edge_between(&model, shape, Point::ORIGIN, Point::new(0.0, 0.0, 5.0));
        let result = fillet(&mut model, shape, &[guide], 0.5).unwrap_or_else(|e| panic!("angle {angle}: {e:?}"));
        assert_eq!(model.unique_subshapes(result, NodeKind::Solid).len(), 1, "angle {angle}");
        assert_valid(&model, result);
    }
}
