//! ChFi3d_Builder_0_Test.cxx
//!
//! Not ported: the three `ChFi3d_PerformElSpineTest` cases (the multiplicity at the closure of
//! OCCT's internal approximated guide, `ChFiDS_ElSpine`). OCCT's `ChFi3d_Rational` option and
//! `SetParams`/`SetContinuity` tuning have no counterpart.

use kentron::blend::fillet;
use kentron::geometry::surface::Surface;
use kentron::geometry::curve::Curve;
use kentron::loft::{loft, LoftOptions};
use kentron::make;
use kentron::math::Point;
use kentron::primitives::{Cone, Cylinder};
use kentron::topology::{Model, NodeKind, Shape};
use kentron::validity;

#[track_caller]
fn assert_valid(model: &Model, shape: Shape) {
    let report = validity::check(model, shape);
    assert!(report.problems.is_empty(), "{report:?}");
}

#[test]
fn periodic_analytic_spine_keeps_particular_surface() {
    for (index, build) in [
        (|m: &mut Model| Cylinder::new(20.0, 50.0).build(m).unwrap()) as fn(&mut Model) -> Shape,
        |m: &mut Model| Cone::new(25.0, 12.0, 50.0).build(m).unwrap(),
    ]
    .into_iter()
    .enumerate()
    {
        let mut probe = Model::new();
        let shape = build(&mut probe);
        let circles: Vec<usize> = probe
            .unique_subshapes(shape, NodeKind::Edge)
            .into_iter()
            .enumerate()
            .filter(|(_, e)| matches!(probe.edge_curve(*e), Some((Curve::Circle(_), _, _))))
            .map(|(i, _)| i)
            .collect();
        assert_eq!(circles.len(), 2, "shape {index}");
        for i in circles {
            let mut model = Model::new();
            let shape = build(&mut model);
            let edge = model.unique_subshapes(shape, NodeKind::Edge)[i];
            let result = fillet(&mut model, shape, &[edge], 4.0).unwrap();
            assert_valid(&model, result);
            let faces = model.unique_subshapes(result, NodeKind::Face);
            let count = |f: fn(&Surface) -> bool| faces.iter().filter(|&&face| model.surface(face).is_some_and(f)).count();
            assert_eq!(count(|s| matches!(s, Surface::Torus(_))), 1, "shape {index} edge {i}");
            assert_eq!(count(|s| matches!(s, Surface::BSpline(_))), 0, "shape {index} edge {i}");
        }
    }
}

/// The closed wire of the `width` x `depth` rectangle centred on the z axis at height `z`.
fn rectangle(model: &mut Model, width: f64, depth: f64, z: f64) -> Shape {
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let vertices: Vec<Shape> =
        corners.iter().map(|&(a, b)| make::vertex(model, Point::new(a * width / 2.0, b * depth / 2.0, z))).collect();
    let edges: Vec<Shape> = (0..4).map(|i| make::edge(model, vertices[i], vertices[(i + 1) % 4]).unwrap()).collect();
    make::wire(model, &edges).unwrap()
}

/// The z range of an edge's vertices.
fn z_range(model: &Model, edge: Shape) -> (f64, f64) {
    let (a, b) = model.edge_vertices(edge);
    let (a, b) = (model.point(a).z, model.point(b).z);
    (a.min(b), a.max(b))
}

/// Whether a face's B-spline surface has an inner knot of full multiplicity (a crease).
fn is_c0_bspline(surface: &Surface) -> bool {
    let Surface::BSpline(s) = surface else { return false };
    let inner = |m: &[usize], degree: usize| m.len() > 2 && m[1..m.len() - 1].iter().any(|&k| k >= degree);
    inner(s.u_multiplicities(), s.u_degree()) || inner(s.v_multiplicities(), s.v_degree())
}

#[test]
fn periodic_spine_tangent_curvature_jump_does_not_create_c0_surface() {
    let height = 30.0;
    let growth = 2.0 * height * 10.0f64.to_radians().tan();
    let mut model = Model::new();
    let sections = [rectangle(&mut model, 50.0, 70.0, 0.0), rectangle(&mut model, 50.0 + growth, 70.0 + growth, height)];
    let tapered = loft(&mut model, &sections, &LoftOptions { solid: true, ruled: true, ..Default::default() }).unwrap().shape;
    let vertical: Vec<Shape> = model
        .unique_subshapes(tapered, NodeKind::Edge)
        .into_iter()
        .filter(|&e| {
            let (lo, hi) = z_range(&model, e);
            lo < 1e-7 && hi > height - 1e-7
        })
        .collect();
    assert_eq!(vertical.len(), 4);
    let rounded = fillet(&mut model, tapered, &vertical, 10.0).unwrap();
    let bottom: Vec<Shape> = model
        .unique_subshapes(rounded, NodeKind::Edge)
        .into_iter()
        .filter(|&e| {
            let (lo, hi) = z_range(&model, e);
            lo.abs() < 1e-7 && hi.abs() < 1e-7
        })
        .collect();
    assert_eq!(bottom.len(), 8);
    for (seed, &edge) in bottom.iter().enumerate() {
        // The bottom edges continue each other tangentially: one seed rounds them all.
        let result = fillet(&mut model, rounded, &[edge], 5.0).unwrap();
        assert_valid(&model, result);
        let faces = model.unique_subshapes(result, NodeKind::Face);
        assert_eq!(faces.len(), 18, "seed {seed}");
        assert_eq!(model.unique_subshapes(result, NodeKind::Edge).len(), 40, "seed {seed}");
        let c0 = faces.iter().filter(|&&f| model.surface(f).is_some_and(is_c0_bspline)).count();
        assert_eq!(c0, 0, "seed {seed}");
    }
}
