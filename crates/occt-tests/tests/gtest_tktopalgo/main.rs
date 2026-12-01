//! Hand translations of OCCT's TKTopAlgo GTests (src/ModelingAlgorithms/TKTopAlgo/GTests).
//!
//! See GTEST_PORTING.md for the files that are not ported.

mod brep_check;
mod brep_lib_check_curve_on_surface;

use kentron::geometry::curve::Curve;
use kentron::geometry::surface::Surface;
use kentron::geometry::ParametricCurve;
use kentron::topology::{EdgeId, Model, NodeKind, Orientation, Shape};

/// A face on `surface` (tolerance `tolerance`) bounded by one wire of the single edge of
/// `curve` over `[first, last]`, without pcurve (OCCT's `BRep_Builder` face with a wire
/// holding one edge). Returns the face and the coedge's edge.
pub fn face_with_edge(model: &mut Model, surface: Surface, curve: Curve, first: f64, last: f64, tolerance: f64) -> (Shape, EdgeId) {
    let a = model.add_vertex(curve.point(first), tolerance);
    let b = model.add_vertex(curve.point(last), tolerance);
    let edge = model.add_edge(a, b, tolerance).unwrap();
    model.set_edge_curve(edge.into(), curve, tolerance).unwrap();
    model.set_edge_range(edge.into(), first, last).unwrap();
    let coedge = model.add_coedge(edge, Orientation::Forward).unwrap();
    let wire = model.add_wire(&[coedge]).unwrap();
    let face = model.new_empty(NodeKind::Face);
    model.set_face_surface(face, surface, tolerance).unwrap();
    model.add(face, wire.into()).unwrap();
    (face, edge)
}
