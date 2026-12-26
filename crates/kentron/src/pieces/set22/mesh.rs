//! M1: planar faces from the triangles of a mesh, sharing vertices and edges.
//!
//! Two passes. The first looks at every triangle and decides whether it is kept, left out
//! or refused, touching nothing; the second creates the entities. A refused mesh therefore
//! leaves the model as it was.

use std::collections::HashMap;

use crate::geometry::curve::Curve;
use crate::geometry::curve2::Curve2;
use crate::math::Direction;
use crate::math::Direction2;
use crate::math::Frame;
use crate::geometry::curve::Line;
use crate::geometry::curve2::Line2;
use crate::geometry::surface::Plane;
use crate::math::Point;
use crate::math::Point2;
use crate::geometry::surface::Surface;
use crate::math::Vector;
#[allow(unused_imports)]
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::topo::{EdgeId, Error, LoopRole, Model, Ref, Result, VertexId};

use super::LINEAR;

/// Two sides whose directions make an angle with a sine up to this are parallel: about the
/// rounding error left in a cross product of unit vectors, with some room.
const PARALLEL: f64 = 1e-12;

/// A triangle that becomes a face, with the direction of its outward side.
struct Kept {
    corners: [usize; 3],
    normal: Direction,
}

/// Length and direction of `v`, scaled by its largest component first so that neither very
/// large nor very small vectors overflow or vanish on squaring. `None` for a zero vector.
fn polar(v: Vector) -> Option<(f64, Vector)> {
    let largest = v.x.abs().max(v.y.abs()).max(v.z.abs());
    if largest == 0.0 {
        return None;
    }
    let scaled = Vector::new(v.x / largest, v.y / largest, v.z / largest);
    let l = scaled.length();
    Some((largest * l, scaled * (1.0 / l)))
}

/// Judges one triangle: `Ok(None)` if it is left out.
fn judge(nodes: &[Point], corners: [usize; 3]) -> Result<Option<Kept>> {
    let mut p = [Point::ORIGIN; 3];
    for (slot, &n) in p.iter_mut().zip(&corners) {
        let q = *nodes.get(n).ok_or(Error::IndexOutOfRange { index: n, len: nodes.len() })?;
        if !(q.x.is_finite() && q.y.is_finite() && q.z.is_finite()) {
            return Err(Error::InvalidValue("a mesh node has a coordinate that is not finite"));
        }
        *slot = q;
    }
    let [a, b, c] = corners;
    if a == b || b == c || c == a {
        return Ok(None);
    }
    // sides[k] runs from corner k to the next one.
    let mut sides = [(0.0, Vector::ZERO); 3];
    for k in 0..3 {
        match polar(p[(k + 1) % 3] - p[k]) {
            None => return Ok(None),
            Some(s) if !s.0.is_finite() => {
                return Err(Error::InvalidValue("a mesh triangle is too large"));
            }
            Some(s) => sides[k] = s,
        }
    }
    // By the law of sines the sine is largest at the corner facing the longest side; the
    // triangle has a plane exactly when that one does not vanish. The cross product of the
    // sides leaving a corner, taken in order, points the same way at all three corners.
    let mut longest = 0;
    for k in 1..3 {
        if sides[k].0 > sides[longest].0 {
            longest = k;
        }
    }
    let leaving = sides[(longest + 2) % 3].1;
    let arriving = sides[(longest + 1) % 3].1;
    let across = leaving.cross(-arriving);
    if across.length() <= PARALLEL {
        return Ok(None);
    }
    if sides.iter().any(|s| s.0 <= LINEAR) {
        return Err(Error::InvalidValue("two nodes of a mesh triangle are too close to be joined by an edge"));
    }
    Ok(Some(Kept { corners, normal: Direction::from_vector(across) }))
}

pub(crate) fn build(model: &mut Model, nodes: &[Point], triangles: &[[usize; 3]]) -> Result<Ref> {
    let mut kept = Vec::with_capacity(triangles.len());
    for &t in triangles {
        kept.extend(judge(nodes, t)?);
    }

    let mut vertex_of: HashMap<usize, VertexId> = HashMap::new();
    // The edge joining two nodes (lower index first), and the node it starts from.
    let mut edge_of: HashMap<(usize, usize), (EdgeId, usize)> = HashMap::new();
    let mut faces = Vec::with_capacity(kept.len());
    for Kept { corners, normal } in kept {
        for n in corners {
            if let std::collections::hash_map::Entry::Vacant(free) = vertex_of.entry(n) {
                free.insert(model.add_vertex(nodes[n], LINEAR)?);
            }
        }
        let origin = nodes[corners[0]];
        let along = Direction::from_vector(direction(origin, nodes[corners[1]])?);
        let frame = Frame::new(origin, normal, along);
        let (x, y) = (Vector::from(frame.x()), Vector::from(frame.y()));

        let mut uses = Vec::with_capacity(3);
        for k in 0..3 {
            let (from, to) = (corners[k], corners[(k + 1) % 3]);
            let pair = (from.min(to), from.max(to));
            let (edge, first) = match edge_of.get(&pair) {
                Some(&known) => known,
                None => {
                    let (length, d) = polar(nodes[to] - nodes[from]).ok_or(NO_SIDE)?;
                    let line = Curve::Line(Line::new(nodes[from], Direction::from_vector(d)));
                    let e = model.add_edge(vertex_of[&from], vertex_of[&to], Some(line), (0.0, length), LINEAR)?;
                    edge_of.insert(pair, (e, from));
                    (e, from)
                }
            };
            // The 2D line runs as the edge does, whichever way this triangle travels it.
            let last = if first == from { to } else { from };
            let start = nodes[first] - origin;
            let d = direction(nodes[first], nodes[last])?;
            let line2 = Line2::new(Point2::new(start.dot(x), start.dot(y)), Direction2::new(d.dot(x), d.dot(y)));
            uses.push(model.add_edge_use(edge, first != from, Some(Curve2::Line(line2)))?);
        }
        let boundary = model.add_loop(&uses, LoopRole::Outer)?;
        let surface = Surface::Plane(Plane::from_frame(frame));
        faces.push(Ref::to(model.add_face(surface, LINEAR, false, &[boundary])?));
    }
    Ok(Ref::to(model.add_compound(&faces)?))
}

/// Not reachable for kept triangles, whose nodes are apart.
const NO_SIDE: Error = Error::InvalidValue("a side of a mesh triangle has no direction");

fn direction(a: Point, b: Point) -> Result<Vector> {
    polar(b - a).map(|s| s.1).ok_or(NO_SIDE)
}

#[cfg(test)]
mod tests {
    use super::super::{shape_on_mesh, LINEAR};
    use crate::primitives::faces::NaturalNormal;
    #[allow(unused_imports)]
    use crate::math::*;
    #[allow(unused_imports)]
    use crate::geometry::curve::*;
    #[allow(unused_imports)]
    use crate::geometry::curve2::*;
    #[allow(unused_imports)]
    use crate::geometry::surface::*;
    #[allow(unused_imports)]
    use crate::geometry::{ParametricCurve, ParametricSurface};
    use crate::math::Point;
use crate::math::Vector;
    use std::collections::HashMap;
    use crate::topo::{EdgeId, Error, FaceId, Kind, Model, VertexId};

    fn corners() -> Vec<Point> {
        vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(2.0, 0.0, 0.0),
            Point::new(0.0, 3.0, 0.0),
            Point::new(0.0, 0.0, 4.0),
        ]
    }

    const TETRA: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];

    #[test]
    fn tetrahedron_shares_edges_and_vertices() {
        let mut m = Model::new();
        let nodes = corners();
        let shape = shape_on_mesh(&mut m, &nodes, &TETRA).unwrap();
        assert_eq!(shape.kind(), Kind::Compound);
        assert_eq!(m.check_below(shape.id).unwrap(), vec![]);
        let faces: Vec<FaceId> = m.below(shape.id).unwrap();
        assert_eq!(faces.len(), 4);
        assert_eq!(m.below::<EdgeId>(shape.id).unwrap().len(), 6);
        assert_eq!(m.below::<VertexId>(shape.id).unwrap().len(), 4);

        let mut ways: HashMap<EdgeId, Vec<bool>> = HashMap::new();
        for (f, t) in faces.iter().zip(&TETRA) {
            let face = m.face(*f).unwrap();
            assert!(!face.flipped());
            assert_eq!(face.tolerance(), LINEAR);
            let want = (nodes[t[1]] - nodes[t[0]]).cross(nodes[t[2]] - nodes[t[0]]).normalized();
            let n = Vector::from(face.surface().normal(0.0, 0.0).unwrap());
            assert!((n - want).length() < 1e-6);
            assert_eq!(face.loops().len(), 1);
            for (k, &u) in m.loop_(face.loops()[0]).unwrap().uses().iter().enumerate() {
                let eu = m.edge_use(u).unwrap();
                let e = m.edge(eu.edge()).unwrap();
                ways.entry(eu.edge()).or_default().push(eu.reversed());
                let start = m.edge_use_ends(u).unwrap().0;
                assert_eq!(m.vertex(start).unwrap().point(), nodes[t[k]]);
                let (a, b) = e.range();
                assert_eq!(a, 0.0);
                for s in [a, 0.5 * (a + b), b] {
                    let q = eu.curve2().unwrap().point(s);
                    let on_face = face.surface().point(q.x, q.y);
                    assert!(on_face.distance(e.curve().unwrap().point(s)) < 1e-12);
                }
                assert!(e.curve().unwrap().point(b).distance(m.vertex(e.end()).unwrap().point()) < 1e-12);
            }
        }
        assert!(ways.values().all(|w| w.len() == 2 && w[0] != w[1]));
    }

    #[test]
    fn degenerate_triangles_are_left_out() {
        let mut m = Model::new();
        let mut nodes = corners();
        nodes.push(nodes[1]); // 4: the same point as 1
        nodes.push(Point::new(1.0, 0.0, 0.0)); // 5: between 0 and 1
        nodes.push(Point::new(1e-9, 0.0, 0.0)); // 6: on the same line, very near 0
        let all = [[0, 0, 1], [0, 1, 4], [0, 5, 1], [0, 6, 1], [0, 1, 2]];
        let shape = shape_on_mesh(&mut m, &nodes, &all).unwrap();
        assert_eq!(m.below::<FaceId>(shape.id).unwrap().len(), 1);
        assert_eq!(m.count(Kind::Vertex), 3);
        let none = shape_on_mesh(&mut m, &nodes, &all[..4]).unwrap();
        assert_eq!(none.kind(), Kind::Compound);
        assert_eq!(m.child_count(none.id).unwrap(), 0);
        let empty = shape_on_mesh(&mut m, &[], &[]).unwrap();
        assert_eq!(m.child_count(empty.id).unwrap(), 0);
    }

    #[test]
    fn needle_keeps_its_plane() {
        let mut m = Model::new();
        let nodes = [Point::new(0.0, 0.0, 0.0), Point::new(1e6, 0.0, 0.0), Point::new(1e6, 2e-7, 0.0)];
        let shape = shape_on_mesh(&mut m, &nodes, &[[0, 1, 2]]).unwrap();
        let f: Vec<FaceId> = m.below(shape.id).unwrap();
        assert_eq!(f.len(), 1);
    }

    #[test]
    fn refusals_create_nothing() {
        let mut m = Model::new();
        let mut nodes = corners();
        nodes.push(Point::new(0.0, 0.5e-7, 0.0)); // 4: too near 0
        let short = shape_on_mesh(&mut m, &nodes, &[[0, 1, 2], [0, 1, 4]]);
        assert!(matches!(short, Err(Error::InvalidValue(_))));
        let missing = shape_on_mesh(&mut m, &nodes, &[[0, 1, 2], [0, 1, 9]]);
        assert_eq!(missing, Err(Error::IndexOutOfRange { index: 9, len: 5 }));
        assert!(shape_on_mesh(&mut m, &nodes, &[[7, 7, 7]]).is_err());
        nodes[3].z = f64::NAN;
        assert!(shape_on_mesh(&mut m, &nodes, &[[0, 1, 3]]).is_err());
        assert_eq!(m.live_ids(), vec![]);
    }
}
