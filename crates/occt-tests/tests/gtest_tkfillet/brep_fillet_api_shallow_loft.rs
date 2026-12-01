//! BRepFilletAPI_ShallowLoft_Test.cxx
//!
//! The `Reused` instances of the parametrized tests are the `Fresh` ones in kentron, whose
//! operations leave their input unchanged. Not ported: the `ChFi3d::IsTangentFaces` checks
//! and `GeneratedSmoothBoundariesAreNotNewContours` (face regularity and fillet contour
//! counts, no counterpart in kentron).

use kentron::blend::{chamfer, fillet};
use kentron::loft::{loft, LoftOptions};
use kentron::make;
use kentron::math::Point;
use kentron::topology::{Model, NodeKind, Shape};
use kentron::boolean::{classify_point, PointLocation};
use kentron::validity;

/// A shallow ridge between spline faces, along a curved guide: a smooth loft through three
/// pentagons.
fn shallow_loft(model: &mut Model, angle: f64) -> Shape {
    let sections: Vec<Shape> = (0..3)
        .map(|i| {
            let (z, y) = (20.0 * i as f64, if i == 1 { 0.5 } else { 0.0 });
            let points = [
                Point::new(-20.0, y, z),
                Point::new(0.0, y, z),
                Point::new(20.0, y - 20.0 * angle.tan(), z),
                Point::new(20.0, y - 20.0, z),
                Point::new(-20.0, y - 20.0, z),
            ];
            let vertices: Vec<Shape> = points.iter().map(|&p| make::vertex(model, p)).collect();
            let edges: Vec<Shape> = (0..5).map(|k| make::edge(model, vertices[k], vertices[(k + 1) % 5]).unwrap()).collect();
            make::wire(model, &edges).unwrap()
        })
        .collect();
    loft(model, &sections, &LoftOptions { solid: true, ..Default::default() }).unwrap().shape
}

/// The edge along x = 0 from the first section to the last.
fn ridge_edge(model: &Model, shape: Shape) -> Shape {
    model
        .unique_subshapes(shape, NodeKind::Edge)
        .into_iter()
        .find(|&e| {
            let (a, b) = model.edge_vertices(e);
            let (a, b) = (model.point(a), model.point(b));
            a.x.abs() < 1e-7 && b.x.abs() < 1e-7 && (b.z - a.z).abs() > 39.0
        })
        .expect("no ridge edge")
}

#[track_caller]
fn assert_valid_solid(model: &Model, shape: Shape) {
    let report = validity::check(model, shape);
    assert!(report.problems.is_empty(), "{report:?}");
    let solids = model.unique_subshapes(shape, NodeKind::Solid);
    assert_eq!(solids.len(), 1);
    // Oriented outwards: a point far away is outside.
    let far = Point::new(1.0e6, 1.0e6, 1.0e6);
    assert_eq!(classify_point(model, solids[0], far).unwrap(), PointLocation::Outside);
}

#[test]
fn fillet_fresh() {
    for angle in [0.005, 0.02] {
        for radius in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0] {
            let mut model = Model::new();
            let shape = shallow_loft(&mut model, angle);
            assert!(validity::check(&model, shape).problems.is_empty());
            let edge = ridge_edge(&model, shape);
            let faces = model.subshape_ancestors(shape, NodeKind::Edge, NodeKind::Face);
            assert_eq!(faces.iter().find(|(e, _)| e.node == edge.node).map(|(_, f)| f.len()), Some(2));
            let result = fillet(&mut model, shape, &[edge], radius)
                .unwrap_or_else(|e| panic!("angle {angle} radius {radius}: {e:?}"));
            assert_valid_solid(&model, result);
        }
    }
}

#[test]
fn chamfer_fresh() {
    // Nearby angles give narrow corner plates rounded differently.
    for angle in [0.005, 0.004999999999999994, 0.0050000000000000062, 0.02] {
        for distance in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0] {
            let mut model = Model::new();
            let shape = shallow_loft(&mut model, angle);
            let edge = ridge_edge(&model, shape);
            let result = chamfer(&mut model, shape, &[edge], distance)
                .unwrap_or_else(|e| panic!("angle {angle} distance {distance}: {e:?}"));
            assert_valid_solid(&model, result);
        }
    }
}
