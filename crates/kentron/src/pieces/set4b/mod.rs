//! Splitting edges everywhere they are used, and faces closed by a seam, written in a
//! clean room from behavioural requirements (2026-12-21).

#[allow(unused_imports)]
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::topo::{EdgeId, Model, Ref, Result, VertexId};

mod edge_split;
mod param2;
mod seam_split;

#[cfg(test)]
mod tests;

/// Linear tolerance of the kernel: points closer than this are the same point.
pub const LINEAR: f64 = 1e-7;

/// L1. Splits `edge` at curve parameter `parameter` (strictly inside its range) into two
/// new edges meeting at `vertex` (which the caller has made, at the curve's point there):
/// start..vertex and vertex..end, on the same 3D curve over the two parts of the range,
/// with the edge's tolerance. Every loop and every wire anywhere in the model that uses
/// `edge` then uses both halves in its place, in its own direction of travel (a reversed
/// use gets the second half first). Each half's use in a loop keeps the old use's 2D
/// curve, over its part of the old use's 2D range (the 2D curves run in the edge's
/// direction, so the split point in 2D is where the old use's 2D curve was at the matching
/// fraction of its range, mapped as the 3D range maps; where the 2D range equals the 3D
/// range, simply at `parameter`). Embedded (internal) uses of `edge` are left unchanged.
/// `edge` itself stays in the model, unused by those loops and wires. Returns the two
/// halves (start half first). Takes time proportional to the model's edge uses plus wires,
/// not more. Errors (from the topology crate) for a parameter outside the range or a
/// vertex that does not exist.
pub fn split_edge(model: &mut Model, edge: EdgeId, vertex: VertexId, parameter: f64) -> Result<(EdgeId, EdgeId)> {
    edge_split::split_everywhere(model, edge, vertex, parameter)
}

/// L2. Splits in two every face at or below `shape` that a seam closes, in place, and
/// returns `shape`.
///
/// A seam is an edge that one loop of the face uses twice, once in each direction, with
/// 2D curves one period apart in u or in v of the face's surface (`Surface::periods`):
/// the face wraps round the surface in that direction. Such a face is cut along the
/// parameter line (`Surface::u_iso` / `v_iso`) midway between the seam's two sides (for a
/// full cylinder with its seam at u = 0 and u = 2π: along u = π), from boundary to
/// boundary:
/// - new edges on that iso-curve (one per stretch of it inside the face), each used by both
///   new faces (once each, in opposite directions) with 2D lines on both;
/// - boundary edges the cut crosses are split there with [`split_edge`] (so that other
///   faces using those edges, such as a cylinder's end caps, follow), at new vertices;
/// - the two new faces lie on the same surface (same orientation), and every shell or
///   other holder of the old face holds both in its place;
/// - a face wrapping in both directions (a whole torus) is cut along both, into four;
/// - a face whose boundary on one side of the seam is a single point (a pole, as on a
///   cone's apex or a sphere's poles: a degenerate edge with no 3D curve) is cut from the
///   pole as well.
///
/// Afterwards `check_below(shape)` reports nothing it did not report before, the faces'
/// areas add up to the old face's (to rounding), and no face of the result is closed by a
/// seam. Faces not closed by a seam, and shapes without such faces, are left unchanged.
pub fn split_closed_faces(model: &mut Model, shape: Ref) -> Result<Ref> {
    seam_split::split_closed_faces(model, shape)
}
