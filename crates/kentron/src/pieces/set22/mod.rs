//! Faces from a triangle mesh, written in a clean room from behavioural requirements (2026-12-22).

use crate::math::Point;
use crate::topo::{Model, Ref, Result};

mod mesh;

/// Linear tolerance of the kernel: points closer than this are the same point.
pub(crate) const LINEAR: f64 = crate::tolerance::LINEAR;

/// M1. The triangles of a mesh (`nodes`, and `triangles` naming three nodes each by index)
/// as planar faces, in a compound: one face per triangle, the faces sharing a vertex per
/// node and an edge per pair of nodes (whichever triangles use them), each face on the plane
/// through its triangle and bounded by one loop running round the triangle as its nodes are
/// given (so that the face's outward side is along `(n1 − n0) × (n2 − n0)`), with a straight
/// edge per side (on a line, over the side's length; 2D curves of the loop's uses in the
/// plane's coordinates). Triangles naming a node twice, or with two nodes at exactly the
/// same point, are left out, as are those whose sides are parallel (no plane). Err where two
/// nodes of a kept triangle lie apart by no more than `LINEAR` (an edge cannot join them),
/// or a triangle names a node that does not exist. Vertices, edges and faces have tolerance
/// `LINEAR`. An empty compound where no triangle is kept.
pub(crate) fn shape_on_mesh(model: &mut Model, nodes: &[Point], triangles: &[[usize; 3]]) -> Result<Ref> {
    mesh::build(model, nodes, triangles)
}
