//! Draft angles: faces tilted against a pull direction, as moulded parts need to leave
//! their mould.
//!
//! A drafted face keeps its place on a neutral plane and tilts by the draft angle relative
//! to the pull direction: a plane turns about its line on the neutral plane, a cylinder or
//! cone about the pull direction becomes the cone through its circle on the neutral plane.
//! Faces meeting a drafted one tangentially are drafted with it (those that can be). The shape keeps its
//! topology: its edges and vertices are found again where the new surfaces meet.
//!
//! Faces moved rigidly ([`move_faces`]) are the same direct edit: the moved faces' surfaces
//! carried by the motion, the faces round them kept on theirs and met again.

use std::collections::HashMap;

use crate::error::{Error, Result};
use crate::geometry::surface::{Plane, Surface};
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Direction, Point, Point2, Transform, Transformable, Vector};
use crate::tolerance::{ANGULAR, LINEAR};
use crate::topo::{AnyId, EdgeId, FaceId, Kind, Model, Ref, TypedId, VertexId};

/// A face to draft: by `angle` (radians) to the pull direction, staying in place where it
/// meets `neutral`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DraftedFace {
    pub face: Ref,
    pub angle: f64,
    pub neutral: Plane,
}

/// `shape` with `faces` drafted against the pull `direction` (and the faces tangent to them
/// drafted alike). Faces with a zero (within angular tolerance) angle stay as they are.
pub fn draft(model: &mut Model, shape: Ref, direction: Direction, faces: &[DraftedFace]) -> Result<Ref> {
    // (Drafted by a right angle a face lies square to the pull, and past it it leans the other
    // way: no draft.)
    if let Some(f) = faces.iter().find(|f| !(f.angle.abs() < std::f64::consts::FRAC_PI_2)) {
        return Err(Error::InvalidInput(format!("a draft by {} radians: a right angle or more", f.angle)));
    }
    match drafted(model, shape, direction, faces, true) {
        Ok(drafted) => Ok(drafted),
        Err(e) => cut_by_drafted_planes(model, shape, direction, faces)?.ok_or(e),
    }
}

/// Planar faces drafted so far that they close over the part, their tilted planes meeting
/// one another or another face before the part ends (a ridge, an apex), which the draft
/// keeping the part's topology cannot follow: where each face's plane bounds the whole part
/// (the part lies on its inner side) and the draft moves the face inwards all over it, the
/// draft takes away just what lies beyond the tilted planes, the faces round them trimmed
/// where they meet them: the part cut by the tilted planes. `None` where that does not hold
/// (a face not a plane, or drafted with faces tangent to it; a part with curved faces, which
/// may bulge past a plane between its vertices; a plane not bounding the part; a face moved
/// outwards somewhere, as below its neutral plane).
fn cut_by_drafted_planes(model: &mut Model, shape: Ref, direction: Direction, faces: &[DraftedFace]) -> Result<Option<Ref>> {
    let faces: Vec<&DraftedFace> = faces.iter().filter(|f| f.angle.abs() > crate::tolerance::ANGULAR).collect();
    let neighbours = tangent_neighbours(model, shape);
    if faces.is_empty() || faces.iter().any(|f| neighbours.get(&f.face.id).is_some_and(|n| !n.is_empty())) {
        return Ok(None);
    }
    let placed = |model: &Model, f: Ref| model.placed_surface(&f).ok();
    let planar = |s: &Surface| {
        let mut s = s;
        while let Surface::Trimmed(t) = s {
            s = t.basis();
        }
        matches!(s, Surface::Plane(_))
    };
    if !model.occurrences(&shape, Kind::Face)?.into_iter().all(|f| placed(model, f).is_some_and(|s| planar(&s))) {
        return Ok(None);
    }
    let corners = model.occurrences(&shape, Kind::Vertex)?.iter().map(|v| model.placed_point(v)).collect::<crate::topo::Result<Vec<Point>>>()?;
    // A face's outward normal on `surface` (a plane, the face's or its drafted one) and a point
    // of it.
    let outward = |surface: &Surface, face: Ref| {
        let (o, du, dv) = surface.d1(0.0, 0.0);
        let n = du.cross(dv).normalized();
        (o, if model.outward_against_normal(&face).unwrap_or(false) { -n } else { n })
    };
    let mut tools = Vec::new();
    for f in faces {
        let Some(surface) = placed(model, f.face) else { return Ok(None) };
        let (o, n) = outward(&surface, f.face);
        if corners.iter().any(|&p| (p - o).dot(n) > LINEAR) {
            return Ok(None);
        }
        let Some(tilted) = drafted_surface(&surface, model.outward_against_normal(&f.face)?, direction, f.angle, &f.neutral) else { return Ok(None) };
        let (o, n) = outward(&tilted, f.face);
        let own = model.occurrences(&f.face, Kind::Vertex)?.iter().map(|v| model.placed_point(v)).collect::<crate::topo::Result<Vec<Point>>>()?;
        // (Moved inwards: the face as it was lies on or beyond its tilted plane.)
        if own.iter().any(|&p| (p - o).dot(n) < -LINEAR) {
            return Ok(None);
        }
        tools.push((tilted, o - n));
    }
    let mut cut = shape;
    for (plane, inside) in tools {
        let face = Ref::to(model.add_face(plane, LINEAR, false, &[])?);
        let half = crate::primitives::half_space(model, face, inside)?;
        cut = crate::boolean::intersection(model, cut, half)?;
    }
    Ok(Some(cut))
}

/// `draft`; `ordered`: a straight edge the draft turns round (its faces' new planes meeting
/// past its ends, as where drafted sides close over a face) fails it. A drafted prism,
/// longer than the part of it a feature keeps, lets its far end turn round.
pub(crate) fn drafted(model: &mut Model, shape: Ref, direction: Direction, faces: &[DraftedFace], ordered: bool) -> Result<Ref> {
    // Each face to draft (by node), with its settings: the given faces, then those tangent
    // to them.
    // (And whether the face's outward side is against its surface's normal.)
    let mut drafted: HashMap<AnyId, (f64, Plane, bool)> = HashMap::new();
    // A face with a negligible angle is left as it is.
    let mut queue: Vec<(Ref, f64, Plane)> = faces.iter().filter(|f| f.angle.abs() > crate::tolerance::ANGULAR).map(|f| (f.face, f.angle, f.neutral)).collect();
    let neighbours = tangent_neighbours(model, shape);
    while let Some((face, angle, neutral)) = queue.pop() {
        if drafted.contains_key(&face.id) {
            continue;
        }
        drafted.insert(face.id, (angle, neutral, model.outward_against_normal(&face)?));
        for &next in neighbours.get(&face.id).into_iter().flatten() {
            // Only neighbours that can be drafted: one that cannot would make the whole
            // fail.
            let draftable = model.placed_surface(&next).is_ok_and(|s| {
                drafted_surface(&s, model.outward_against_normal(&next).unwrap_or(false), direction, angle, &neutral).is_some()
            });
            if draftable {
                queue.push((next, angle, neutral));
            }
        }
    }
    let new_surface = |face: Ref, surface: &Surface| -> Result<Surface> {
        match drafted.get(&face.id) {
            None => Ok(surface.clone()),
            Some(&(angle, neutral, against)) => {
                drafted_surface(surface, against, direction, angle, &neutral)
                    .ok_or_else(|| Error::Failed("a face that cannot be drafted (not a plane, or a cylinder or cone about the pull direction)".into()))
            }
        }
    };
    let drafted = crate::offset::shape::with_surfaces(model, shape, &new_surface, ordered, false)?;
    // (A loop the draft moves over a seam: the seam moved off it.)
    crate::heal::move_crossed_seams(model, drafted)?;
    Ok(drafted)
}

/// `shape` with `faces` moved rigidly by `motion` (`p ↦ R·p + t`, `R` a rotation), as a
/// direct edit: the moved faces' surfaces carried by the motion, the faces round them kept
/// on their surfaces, extended or trimmed to meet them, the edges and vertices found again
/// where the surfaces meet. A hole's face moved across a plate moves the hole; a plane
/// moved along itself stays the plane it was.
///
/// `faces` must name one face of `shape` or more, and `motion` be rigid (InvalidInput
/// otherwise); where the faces round the moved ones cannot meet them, it fails.
pub fn move_faces(model: &mut Model, shape: Ref, faces: &[Ref], motion: &Transform) -> Result<Ref> {
    if faces.is_empty() {
        return Err(Error::InvalidInput("no faces to move".into()));
    }
    let own: Vec<AnyId> = model.occurrences(&shape, Kind::Face)?.into_iter().map(|f| f.id).collect();
    if let Some(f) = faces.iter().find(|f| f.kind() != Kind::Face || !own.contains(&f.id)) {
        return Err(Error::InvalidInput(format!("{:?} is not a face of the shape", f.id)));
    }
    if !is_rigid(motion) {
        return Err(Error::InvalidInput("a face move is rigid: a rotation and a translation".into()));
    }
    let moved: Vec<AnyId> = faces.iter().map(|f| f.id).collect();
    if let Some(result) = slid(model, shape, &moved, motion)? {
        return Ok(result);
    }
    let new_surface = |face: Ref, surface: &Surface| -> Result<Surface> {
        if !moved.contains(&face.id) {
            return Ok(surface.clone());
        }
        let carried = surface.transformed(motion);
        // A plane moved along itself is the same plane.
        if let (Surface::Plane(old), Surface::Plane(new)) = (surface, &carried) {
            let along = Vector::from(old.normal()).dot(Vector::from(new.normal())) >= 1.0 - ANGULAR;
            if along && (new.origin() - old.origin()).dot(Vector::from(old.normal())).abs() <= LINEAR {
                return Ok(surface.clone());
            }
        }
        Ok(carried)
    };
    // Each edge between a moved face and one kept is the section of their surfaces: where
    // they have none (a plane turned parallel to the plane it met), the edit fails.
    let faces_of_edge = faces_of_edges(model, shape);
    let placed = |f: Ref| model.placed_surface(&f).ok();
    for pair in faces_of_edge.values() {
        let [a, b] = pair[..] else { continue };
        if moved.contains(&a.id) == moved.contains(&b.id) {
            continue;
        }
        let (Some(sa), Some(sb)) = (placed(a), placed(b)) else { continue };
        let (na, nb) = (new_surface(a, &sa)?, new_surface(b, &sb)?);
        use crate::geometry::intersect::{quadrics, QuadricIntersection as Q};
        if matches!(quadrics(&na, &nb, LINEAR), Q::Empty | Q::Points(_)) {
            return Err(Error::Failed("a face round the moved ones cannot reach them (their surfaces do not meet)".into()));
        }
    }
    // (Where the surfaces round a moved face do not reach it, no vertex or edge is found:
    // the edit fails.)
    let moved = crate::offset::shape::with_surfaces(model, shape, &new_surface, true, true).map_err(|e| match e {
        Error::InvalidInput(m) | Error::Failed(m) => Error::Failed(format!("the faces round the moved ones do not meet them: {m}")),
    })?;
    crate::heal::move_crossed_seams(model, moved)?;
    Ok(moved)
}

/// `shape` with a feature slid over planes: where the faces `moved` meet the others only
/// along whole loops of planar faces, planes the motion maps onto themselves (a hole through
/// a plate moved across it, a boss moved over the face it stands on), their surfaces, edges
/// and vertices are all carried by the motion, exactly, however far. `None` for other moves,
/// and where the feature would not stay clear of the solid's other loops and faces.
fn slid(model: &mut Model, shape: Ref, moved: &[AnyId], motion: &Transform) -> Result<Option<Ref>> {
    let faces = model.occurrences(&shape, Kind::Face)?;
    let is_moved: Vec<bool> = faces.iter().map(|f| moved.contains(&f.id)).collect();
    let mut edges: std::collections::HashSet<AnyId> = Default::default();
    let mut vertices: std::collections::HashSet<AnyId> = Default::default();
    for (&face, _) in faces.iter().zip(&is_moved).filter(|(_, &m)| m) {
        edges.extend(model.occurrences(&face, Kind::Edge)?.iter().map(|e| e.id));
        vertices.extend(model.occurrences(&face, Kind::Vertex)?.iter().map(|v| v.id));
    }
    // (No other edge at the feature's vertices: nothing to extend or cut back.)
    for edge in model.occurrences(&shape, Kind::Edge)? {
        if !edges.contains(&edge.id) && model.occurrences(&edge, Kind::Vertex)?.iter().any(|v| vertices.contains(&v.id)) {
            return Ok(None);
        }
    }
    let mut around = Vec::new();
    let mut others = Vec::new();
    for (k, &face) in faces.iter().enumerate().filter(|(k, _)| !is_moved[*k]) {
        if !model.occurrences(&face, Kind::Edge)?.iter().any(|e| edges.contains(&e.id)) {
            others.push(face);
            continue;
        }
        let Ok(Surface::Plane(plane)) = model.placed_surface(&face) else { return Ok(None) };
        let (normal, carried) = (Vector::from(plane.normal()), Surface::Plane(plane.clone()).transformed(motion));
        let Surface::Plane(carried) = carried else { return Ok(None) };
        if Vector::from(carried.normal()).dot(normal) < 1.0 - ANGULAR || (carried.origin() - plane.origin()).dot(normal).abs() > LINEAR {
            return Ok(None);
        }
        around.push(k);
    }
    // The moved feature stays clear of the faces it did not meet.
    for (&face, _) in faces.iter().zip(&is_moved).filter(|(_, &m)| m) {
        let there = face.placed(motion);
        for &other in &others {
            if crate::distance::distance(model, there, other)?.value <= LINEAR {
                return Ok(None);
            }
        }
    }
    // On each plane round it, the moved loops stay where the face has room: inside its
    // outer loop, clear of its other loops.
    for &k in &around {
        let face = faces[k];
        let Ok(Surface::Plane(plane)) = model.placed_surface(&face) else { return Ok(None) };
        let mut moving = Vec::new();
        let mut staying = Vec::new();
        let face_id = FaceId::from_any(face.id).ok_or_else(|| Error::InvalidInput("not a face".into()))?;
        for &l in model.face(face_id)?.loops().to_vec().iter() {
            let uses: Vec<Ref> = model.loop_edges(l)?.into_iter().map(|d| Ref { reversed: d.reversed, placement: face.placement, ..Ref::to(d.id) }).collect();
            let carried = uses.iter().filter(|e| edges.contains(&e.id)).count();
            if carried != 0 && carried != uses.len() {
                return Ok(None);
            }
            let mut polygon = Vec::new();
            for e in uses {
                let Some((curve, (first, last))) = model.placed_curve(&e)? else { continue };
                for i in 0..64 {
                    let s = i as f64 / 64.0;
                    let t = if e.reversed { last - (last - first) * s } else { first + (last - first) * s };
                    let mut p = curve.point(t);
                    if carried != 0 {
                        p = p.transformed(motion);
                    }
                    let (u, v) = plane.parameters(p);
                    polygon.push(Point2::new(u, v));
                }
            }
            if carried != 0 { moving.push(polygon) } else { staying.push(polygon) }
        }
        let area = |p: &[Point2]| (0..p.len()).map(|i| p[i].x * p[(i + 1) % p.len()].y - p[(i + 1) % p.len()].x * p[i].y).sum::<f64>().abs();
        let Some(outer) = (0..staying.len()).max_by(|&a, &b| area(&staying[a]).total_cmp(&area(&staying[b]))) else { return Ok(None) };
        for m in &moving {
            if area(m) >= area(&staying[outer]) {
                return Ok(None);
            }
            for (i, other) in staying.iter().enumerate() {
                let inside = point_in_polygon(m[0], other);
                if polygons_cross(m, other) || inside != (i == outer) || (i != outer && point_in_polygon(other[0], m)) {
                    return Ok(None);
                }
            }
        }
    }
    let copy = crate::modify::copy_unplaced(model, shape, &[])?.0;
    let copies = model.occurrences(&copy, Kind::Face)?;
    if copies.len() != faces.len() {
        return Ok(None);
    }
    let mut carried_edges: Vec<EdgeId> = Vec::new();
    let mut carried_vertices: Vec<VertexId> = Vec::new();
    for (&face, _) in copies.iter().zip(&is_moved).filter(|(_, &m)| m) {
        for e in model.distinct::<EdgeId>(&face)? {
            if !carried_edges.contains(&e) {
                carried_edges.push(e);
            }
        }
        for v in model.distinct::<VertexId>(&face)? {
            if !carried_vertices.contains(&v) {
                carried_vertices.push(v);
            }
        }
    }
    for (&face, _) in copies.iter().zip(&is_moved).filter(|(_, &m)| m) {
        let id = FaceId::from_any(face.id).ok_or_else(|| Error::InvalidInput("not a face".into()))?;
        let surface = model.face(id)?.surface().transformed(motion);
        model.set_face_surface(id, surface)?;
    }
    for &e in &carried_edges {
        let (curve, range) = model.curve_and_range(e)?;
        if let Some(curve) = curve.map(|c| c.transformed(motion)) {
            model.set_edge_curve(e, Some(curve), range)?;
        }
    }
    for &v in &carried_vertices {
        let point = model.point(v)?;
        model.set_vertex_point(v, point.transformed(motion))?;
    }
    // (The planes' pcurves of the carried edges, made again from the curves.)
    for &k in &around {
        let Some(id) = FaceId::from_any(copies[k].id) else { return Ok(None) };
        for c in model.face_uses(id) {
            if carried_edges.contains(&model.edge_use(c)?.edge()) {
                model.set_edge_use_curve2(c, None)?;
                model.set_edge_use_curve2_range(c, None)?;
            }
        }
    }
    Ok(Some(copy))
}

fn point_in_polygon(p: Point2, polygon: &[Point2]) -> bool {
    let ring: Vec<[f64; 2]> = polygon.iter().map(|q| [q.x, q.y]).collect();
    crate::pieces::set3::winding(&ring, [p.x, p.y]) % 2 != 0
}

fn polygons_cross(a: &[Point2], b: &[Point2]) -> bool {
    let side = |p: Point2, q: Point2, r: Point2| (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
    (0..a.len()).any(|i| {
        let (p, q) = (a[i], a[(i + 1) % a.len()]);
        (0..b.len()).any(|j| {
            let (r, s) = (b[j], b[(j + 1) % b.len()]);
            side(p, q, r) * side(p, q, s) <= 0.0 && side(r, s, p) * side(r, s, q) <= 0.0 && side(p, q, r) != side(p, q, s)
        })
    })
}

/// Whether `t` moves rigidly: no scale, no reflection, and its matrix a rotation (`RᵀR = I`
/// to the angular tolerance).
fn is_rigid(t: &Transform) -> bool {
    let rows = t.rows();
    let column = |c: usize| Vector::new(rows[0][c], rows[1][c], rows[2][c]);
    let orthonormal = (0..3).all(|i| (0..3).all(|j| (column(i).dot(column(j)) - if i == j { 1.0 } else { 0.0 }).abs() <= ANGULAR));
    orthonormal && !t.is_negative()
}

/// For each edge of `shape`, the faces using it (each once).
fn faces_of_edges(model: &Model, shape: Ref) -> HashMap<AnyId, Vec<Ref>> {
    let mut faces_of_edge: HashMap<AnyId, Vec<Ref>> = HashMap::new();
    for face in model.occurrences(&shape, Kind::Face).unwrap_or_default() {
        for edge in model.occurrences(&face, Kind::Edge).unwrap_or_default() {
            let list = faces_of_edge.entry(edge.id).or_default();
            if !list.iter().any(|f| f.id == face.id) {
                list.push(face);
            }
        }
    }
    faces_of_edge
}

/// For each face of `shape`, the faces meeting it tangentially along an edge.
fn tangent_neighbours(model: &Model, shape: Ref) -> HashMap<AnyId, Vec<Ref>> {
    let faces_of_edge = faces_of_edges(model, shape);
    let mut out: HashMap<AnyId, Vec<Ref>> = HashMap::new();
    for (edge, faces) in &faces_of_edge {
        let [a, b] = faces[..] else { continue };
        let edge_shape = Ref::to(*edge);
        let Ok(Some((curve, (first, last)))) = model.placed_curve(&edge_shape) else { continue };
        use crate::geometry::ParametricCurve;
        let p = curve.point(0.5 * (first + last));
        let normal = |face: Ref| -> Option<Vector> {
            let surface = model.placed_surface(&face).ok()?;
            let (u, v, _) = crate::geometry::extrema::nearest_on_surface(p, &surface, None);
            let (_, du, dv) = surface.d1(u, v);
            let n = du.cross(dv);
            let n = n * (1.0 / n.length());
            Some(if model.outward_against_normal(&face).ok()? { -n } else { n })
        };
        let (Some(na), Some(nb)) = (normal(a), normal(b)) else { continue };
        // Tangent (G1): the same outward normal.
        if na.dot(nb) >= 1.0 - 1e-6 {
            out.entry(a.id).or_default().push(b);
            out.entry(b.id).or_default().push(a);
        }
    }
    out
}

/// The surface of a face drafted by `angle` against the pull `direction`, staying in place
/// where it meets `neutral` (`reversed`: the face uses its surface reversed): a plane turned
/// about its line on the neutral plane so that its outward normal makes `sin angle` with the
/// pull; a cylinder or cone about the pull direction the cone through its circle on the
/// neutral plane, leaning by `angle` (a cone back to a cylinder at no angle). The frame of
/// the result is the input's (a plane's turned with it). `None` where the face cannot be
/// drafted: another kind of surface, a plane parallel to the neutral plane or hinged along
/// the pull, an angle no plane through the hinge makes, a cylinder or cone not about the
/// pull direction or the neutral plane's normal.
fn drafted_surface(surface: &Surface, reversed: bool, direction: Direction, angle: f64, neutral: &Plane) -> Option<Surface> {
    use crate::geometry::surface::{Cone, Cylinder};
    use crate::math::Frame;
    use crate::pieces::set10;
    let dir = |d: Direction| [d.x(), d.y(), d.z()];
    let frame = |f: &Frame| {
        let o = f.origin();
        set10::Frame { origin: [o.x, o.y, o.z], x: dir(f.x()), y: dir(f.y()), z: dir(f.z()) }
    };
    let given = match surface {
        Surface::Plane(p) => set10::Surface::Plane { frame: frame(p.frame()) },
        Surface::Cylinder(c) => set10::Surface::Cylinder { frame: frame(c.frame()), radius: c.radius() },
        Surface::Cone(c) => set10::Surface::Cone { frame: frame(c.frame()), semi_angle: c.semi_angle(), radius: c.radius() },
        _ => return None,
    };
    let neutral = set10::Surface::Plane { frame: frame(neutral.frame()) };
    let back = |f: &set10::Frame| {
        let d = |v: [f64; 3]| Direction::try_new(v[0], v[1], v[2]);
        Some(Frame::from_axes_unchecked(Point::new(f.origin[0], f.origin[1], f.origin[2]), d(f.x)?, d(f.y)?, d(f.z)?))
    };
    match set10::drafted_surface(&given, reversed, dir(direction), angle, &neutral)? {
        set10::Surface::Plane { frame } => Some(Surface::Plane(Plane::from_frame(back(&frame)?))),
        set10::Surface::Cylinder { frame, radius } => Some(Surface::Cylinder(Cylinder::new(back(&frame)?, radius))),
        set10::Surface::Cone { frame, semi_angle, radius } if semi_angle != 0.0 && semi_angle.abs() < std::f64::consts::FRAC_PI_2 && radius >= 0.0 => Some(Surface::Cone(Cone::new(back(&frame)?, semi_angle, radius))),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use crate::math::Axis;
    use super::*;
    use crate::primitives::{Cuboid, Cylinder as CylinderPrimitive};
    use crate::properties::volume;

    fn valid(model: &Model, s: Ref) {
        let problems: Vec<String> = crate::validity::check(model, s).errors().map(|p| p.description.clone()).collect();
        assert!(problems.is_empty(), "{problems:?}");
    }

    /// The face of `shape` on a plane through `x`-coordinate `x` (parallel to YZ).
    fn face_at_x(model: &Model, shape: Ref, x: f64) -> Ref {
        model
            .occurrences(&shape, Kind::Face).unwrap()
            .into_iter()
            .find(|&f| matches!(model.placed_surface(&f), Ok(Surface::Plane(p)) if (p.origin().x - x).abs() < 1e-9 && p.normal().x().abs() > 0.5))
            .expect("a face at x")
    }

    /// The face of `shape` on a plane through `y`-coordinate `y` (parallel to XZ).
    fn face_at_y(model: &Model, shape: Ref, y: f64) -> Ref {
        model
            .occurrences(&shape, Kind::Face).unwrap()
            .into_iter()
            .find(|&f| matches!(model.placed_surface(&f), Ok(Surface::Plane(p)) if (p.origin().y - y).abs() < 1e-9 && p.normal().y().abs() > 0.5))
            .expect("a face at y")
    }

    /// Sides drafted so far that they meet before the top: the part closes along a ridge
    /// (two opposite sides) or at a point (all four), the top gone. Its volume, the
    /// integral of the section `(w − nx·τz)(d − ny·τz)` up to where it closes.
    #[test]
    fn sides_drafted_past_meeting_close_the_part() {
        let (w, d, h) = (4.0, 6.0, 5.0);
        let angle = 0.6f64;
        let tau = angle.tan();
        let integral = |nx: f64, ny: f64| {
            let top = [(nx, w), (ny, d)].iter().filter(|(n, _)| *n > 0.0).map(|(n, l)| l / (n * tau)).fold(h, f64::min);
            w * d * top - (w * ny + d * nx) * tau * top * top / 2.0 + nx * ny * tau * tau * top.powi(3) / 3.0
        };
        let bottom = Plane::new(Point::ORIGIN, Direction::Z);
        for (sides, nx, ny) in [(vec![0, 1], 2.0, 0.0), (vec![0, 1, 2, 3], 2.0, 2.0), (vec![0, 2], 1.0, 1.0)] {
            let mut model = Model::new();
            let b = Cuboid::new(w, d, h).build(&mut model).unwrap();
            let faces: Vec<DraftedFace> = sides
                .iter()
                .map(|&i| {
                    let face = match i {
                        0 => face_at_x(&model, b, 0.0),
                        1 => face_at_x(&model, b, w),
                        2 => face_at_y(&model, b, 0.0),
                        _ => face_at_y(&model, b, d),
                    };
                    DraftedFace { face, angle, neutral: bottom }
                })
                .collect();
            let drafted = draft(&mut model, b, Direction::Z, &faces).unwrap();
            let expected = integral(nx, ny);
            let got = volume(&model, drafted).mass;
            assert!((got - expected).abs() < 1e-9 * expected, "{sides:?}: {got} against {expected}");
            valid(&model, drafted);
        }
    }

    #[test]
    fn a_box_side_leans_in() {
        let mut model = Model::new();
        let b = Cuboid::new(10.0, 20.0, 30.0).build(&mut model).unwrap();
        let side = face_at_x(&model, b, 10.0);
        let bottom = Plane::new(Point::ORIGIN, Direction::Z);
        let drafted = draft(&mut model, b, Direction::Z, &[DraftedFace { face: side, angle: 5f64.to_radians(), neutral: bottom }]).unwrap();
        // The side stays at x = 10 on the bottom and leans in going up.
        let expected = 20.0 * (300.0 - 0.5 * 30.0 * 30.0 * 5f64.to_radians().tan());
        assert!((volume(&model, drafted).mass - expected).abs() < 1e-6 * expected, "{}", volume(&model, drafted).mass);
        valid(&model, drafted);
    }

    /// A drafted box recorded: each of its faces makes one face of the result, the drafted
    /// side the leaning one.
    #[test]
    fn drafts_record_their_faces() {
        let mut model = Model::new();
        let b = Cuboid::new(10.0, 20.0, 30.0).build(&mut model).unwrap();
        let side = face_at_x(&model, b, 10.0);
        let bottom = Plane::new(Point::ORIGIN, Direction::Z);
        crate::boolean::record_begin(&model);
        let drafted = draft(&mut model, b, Direction::Z, &[DraftedFace { face: side, angle: 5f64.to_radians(), neutral: bottom }]).unwrap();
        let history: Vec<_> = crate::boolean::record_end(&model, drafted).into_iter().filter_map(|r| Some((r.input, r.output?))).collect();
        for face in model.occurrences(&b, Kind::Face).unwrap() {
            assert_eq!(history.iter().filter(|(from, _)| *from == face.id).count(), 1);
        }
        let &(_, leaning) = history.iter().find(|(from, _)| *from == side.id).unwrap();
        let area = crate::properties::area(&model, Ref::to(leaning)).mass;
        assert!((area - 20.0 * 30.0 / 5f64.to_radians().cos()).abs() < 1e-6 * area, "{area}");
    }

    #[test]
    fn a_cylinder_becomes_a_cone() {
        let mut model = Model::new();
        let c = CylinderPrimitive::new(5.0, 10.0).build(&mut model).unwrap();
        let side = model
            .occurrences(&c, Kind::Face).unwrap()
            .into_iter()
            .find(|&f| matches!(model.placed_surface(&f), Ok(Surface::Cylinder(_))))
            .unwrap();
        let bottom = Plane::new(Point::ORIGIN, Direction::Z);
        let drafted = draft(&mut model, c, Direction::Z, &[DraftedFace { face: side, angle: 5f64.to_radians(), neutral: bottom }]).unwrap();
        // A frustum from radius 5 at the bottom.
        let top = 5.0 - 10.0 * 5f64.to_radians().tan();
        let expected = std::f64::consts::PI * 10.0 / 3.0 * (25.0 + 5.0 * top + top * top);
        assert!((volume(&model, drafted).mass - expected).abs() < 1e-6 * expected, "{}", volume(&model, drafted).mass);
        valid(&model, drafted);
    }

    /// The outline through `corners` in the plane z = 0 extruded `h` up, its sides drafted
    /// `degrees` about its floor, inward as they rise.
    fn sides_drafted(model: &mut Model, corners: &[(f64, f64)], h: f64, degrees: f64) -> Result<Ref> {
        let n = corners.len();
        let edges: Vec<Ref> = (0..n)
            .map(|i| {
                let ((x0, y0), (x1, y1)) = (corners[i], corners[(i + 1) % n]);
                crate::make::edge_between(model, Point::new(x0, y0, 0.0), Point::new(x1, y1, 0.0)).unwrap()
            })
            .collect();
        let wire = crate::make::wire(model, &edges).unwrap();
        let floor = crate::make::planar_face(model, wire).unwrap();
        let block = crate::sweep::extrude(model, floor, Vector::new(0.0, 0.0, h)).unwrap().shape;
        let bottom = Plane::new(Point::ORIGIN, Direction::Z);
        let sides: Vec<DraftedFace> = model
            .occurrences(&block, Kind::Face).unwrap()
            .into_iter()
            .filter(|&f| matches!(model.placed_surface(&f), Ok(Surface::Plane(p)) if p.normal().z().abs() < 0.5))
            .map(|face| DraftedFace { face, angle: degrees.to_radians(), neutral: bottom })
            .collect();
        assert_eq!(sides.len(), n);
        draft(model, block, Direction::Z, &sides)
    }

    /// A box's sides drafted until its top is nearly gone: the long sides meet at 5√3, just
    /// above the top at 8; the section at height z is (a − 2zt)(b − 2zt), t = tan 30°.
    #[test]
    fn a_box_drafted_to_a_narrow_top() {
        let mut model = Model::new();
        let (a, b, h) = (30.0, 10.0, 8.0);
        let drafted = sides_drafted(&mut model, &[(0.0, 0.0), (a, 0.0), (a, b), (0.0, b)], h, 30.0).unwrap();
        valid(&model, drafted);
        let t = 30f64.to_radians().tan();
        let expected = a * b * h - (a + b) * t * h * h + 4.0 * t * t * h * h * h / 3.0;
        assert!((volume(&model, drafted).mass - expected).abs() < 1e-6 * expected, "{}", volume(&model, drafted).mass);
    }

    /// The same box 10 high: its long sides meet at 5√3, below the top, whose short edges the
    /// draft would turn round. Keeping the topology would make a solid inside out at the top:
    /// the box is cut by the tilted planes instead, closing along a ridge where the long sides
    /// meet (the volume, the integral of the section `(a − 2τz)(b − 2τz)` up to there).
    #[test]
    fn a_box_drafted_until_its_top_is_gone_closes_along_a_ridge() {
        let mut model = Model::new();
        let (a, b) = (30.0, 10.0);
        let drafted = sides_drafted(&mut model, &[(0.0, 0.0), (a, 0.0), (a, b), (0.0, b)], 10.0, 30.0).unwrap();
        valid(&model, drafted);
        let t = 30f64.to_radians().tan();
        let top = b / (2.0 * t);
        let expected = a * b * top - (a + b) * t * top * top + 4.0 * t * t * top.powi(3) / 3.0;
        assert!((volume(&model, drafted).mass - expected).abs() < 1e-9 * expected, "{}", volume(&model, drafted).mass);
    }

    /// An L-block 8 high, its arms 5 wide, its sides drafted 30°: they close over each arm at
    /// 2.5/tan 30° ≈ 4.33, below the top: no drafted prism (kentron once made a wrong solid of
    /// it).
    #[test]
    fn an_l_block_drafted_until_its_arms_close_is_refused() {
        let mut model = Model::new();
        let outline = [(0.0, 0.0), (20.0, 0.0), (20.0, 5.0), (5.0, 5.0), (5.0, 15.0), (0.0, 15.0)];
        assert!(sides_drafted(&mut model, &outline, 8.0, 30.0).is_err());
    }

    /// The face of `shape` whose surface passes through `p` (on the shape's boundary).
    fn face_through(model: &Model, shape: Ref, p: Point) -> Ref {
        model
            .occurrences(&shape, Kind::Face).unwrap()
            .into_iter()
            .find(|&f| {
                let s = model.placed_surface(&f).unwrap();
                let (u, v, _) = crate::geometry::extrema::nearest_on_surface(p, &s, None);
                s.point(u, v).distance(p) < 1e-9 && crate::boolean::classify_point(model, f, p).unwrap() == crate::boolean::PointLocation::Boundary
            })
            .expect("a face through the point")
    }

    fn locate(model: &Model, s: Ref, x: f64, y: f64, z: f64) -> crate::boolean::PointLocation {
        crate::boolean::classify_point(model, s, Point::new(x, y, z)).unwrap()
    }

    /// A box's top raised 3 and slid sideways along itself: the box 3 taller.
    #[test]
    fn a_box_top_moved_up() {
        let mut model = Model::new();
        let b = Cuboid::new(10.0, 20.0, 30.0).build(&mut model).unwrap();
        let top = face_through(&model, b, Point::new(5.0, 10.0, 30.0));
        let moved = move_faces(&mut model, b, &[top], &Transform::translation(Vector::new(1.0, -2.0, 3.0))).unwrap();
        valid(&model, moved);
        let v = volume(&model, moved).mass;
        assert!((v - 6000.0 - 200.0 * 3.0).abs() < 1e-6, "{v}");
    }

    /// A box's side x = 10 turned by θ about its bottom edge (x = 10, z = 0): the side leans,
    /// the box a prism under a trapezoid of top 10 + h·tan θ.
    #[test]
    fn a_box_side_turned_about_its_bottom_edge_leans() {
        let (w, d, h) = (10.0, 20.0, 30.0);
        for theta in [0.2f64, -0.25] {
            let mut model = Model::new();
            let b = Cuboid::new(w, d, h).build(&mut model).unwrap();
            let side = face_at_x(&model, b, w);
            // (A turn by θ about +y carries +z toward +x: the top edge out to w + h·tan θ.)
            let edge = Axis::new(Point::new(w, 0.0, 0.0), Direction::Y);
            let moved = move_faces(&mut model, b, &[side], &Transform::rotation(edge, theta)).unwrap();
            valid(&model, moved);
            let expected = d * h * (w + 0.5 * h * theta.tan());
            let v = volume(&model, moved).mass;
            assert!((v - expected).abs() < 1e-6 * expected, "{theta}: {v} vs {expected}");
        }
    }

    /// A plate's through hole moved across it: the plate's volume unchanged, the hole at its
    /// new place.
    #[test]
    fn a_hole_moved_across_a_plate() {
        let mut model = Model::new();
        let (w, d, h, r) = (12.0, 8.0, 2.0, 1.5);
        let plate = Cuboid::new(w, d, h).build(&mut model).unwrap();
        let drill = CylinderPrimitive::new(r, 4.0).with_frame(crate::math::Frame::from_z(Point::new(4.0, 4.0, -1.0), Direction::Z)).build(&mut model).unwrap();
        let holed = crate::boolean::difference(&mut model, plate, drill).unwrap();
        let before = volume(&model, holed).mass;
        let wall = face_through(&model, holed, Point::new(4.0 + r, 4.0, 1.0));
        let moved = move_faces(&mut model, holed, &[wall], &Transform::translation(Vector::new(4.5, -1.5, 0.0))).unwrap();
        valid(&model, moved);
        let v = volume(&model, moved).mass;
        assert!((v - before).abs() < 1e-6 * before, "{v} vs {before}");
        use crate::boolean::PointLocation::*;
        assert_eq!(locate(&model, moved, 4.0, 4.0, 1.0), Inside);
        assert_eq!(locate(&model, moved, 8.5, 2.5, 1.0), Outside);
        assert_eq!(locate(&model, moved, 8.5 + r, 2.5, 1.0), Boundary);
        assert_eq!(locate(&model, moved, 8.5, 2.5 - r - 0.1, 1.0), Inside);
    }

    /// A notch through a block's side y = d (x from 2 to 4, 3 deep), its three faces moved 5
    /// along the side: the notch from 7 to 9.
    #[test]
    fn a_notch_moved_along_a_side() {
        let mut model = Model::new();
        let (w, d, h) = (12.0, 8.0, 3.0);
        let block = Cuboid::new(w, d, h).build(&mut model).unwrap();
        let cut = Cuboid::from_corners(Point::new(2.0, d - 3.0, -1.0), Point::new(4.0, d + 1.0, h + 1.0)).build(&mut model).unwrap();
        let notched = crate::boolean::difference(&mut model, block, cut).unwrap();
        let faces: Vec<Ref> = [Point::new(2.0, d - 1.5, 1.5), Point::new(4.0, d - 1.5, 1.5), Point::new(3.0, d - 3.0, 1.5)]
            .into_iter()
            .map(|p| face_through(&model, notched, p))
            .collect();
        let moved = move_faces(&mut model, notched, &faces, &Transform::translation(Vector::new(5.0, 0.0, 0.0))).unwrap();
        valid(&model, moved);
        let v = volume(&model, moved).mass;
        let expected = w * d * h - 2.0 * 3.0 * h;
        assert!((v - expected).abs() < 1e-6 * expected, "{v} vs {expected}");
        use crate::boolean::PointLocation::*;
        assert_eq!(locate(&model, moved, 3.0, d - 1.0, 1.5), Inside);
        assert_eq!(locate(&model, moved, 8.0, d - 1.0, 1.5), Outside);
        assert_eq!(locate(&model, moved, 8.0, d - 3.5, 1.5), Inside);
    }

    /// A box's top slid and turned along itself: the same plane, the same box.
    #[test]
    fn a_plane_moved_along_itself_is_unchanged() {
        let mut model = Model::new();
        let b = Cuboid::new(10.0, 20.0, 30.0).build(&mut model).unwrap();
        let top = face_through(&model, b, Point::new(5.0, 10.0, 30.0));
        let turn = Transform::rotation(Axis::new(Point::new(1.0, 2.0, 0.0), Direction::Z), 0.3) * Transform::translation(Vector::new(2.0, 1.0, 0.0));
        let moved = move_faces(&mut model, b, &[top], &turn).unwrap();
        valid(&model, moved);
        let new_top = face_through(&model, moved, Point::new(5.0, 10.0, 30.0));
        assert_eq!(model.placed_surface(&new_top).unwrap(), model.placed_surface(&top).unwrap());
        assert!((volume(&model, moved).mass - 6000.0).abs() < 1e-6);
    }

    #[test]
    fn face_moves_are_refused_or_fail() {
        let mut model = Model::new();
        let b = Cuboid::new(10.0, 20.0, 30.0).build(&mut model).unwrap();
        let top = face_through(&model, b, Point::new(5.0, 10.0, 30.0));
        let shift = Transform::translation(Vector::new(0.0, 0.0, 1.0));
        assert!(matches!(move_faces(&mut model, b, &[], &shift), Err(Error::InvalidInput(_))));
        let scaled = Transform::scaling(Point::ORIGIN, 2.0);
        assert!(matches!(move_faces(&mut model, b, &[top], &scaled), Err(Error::InvalidInput(_))));
        let mirrored = Transform::mirror_plane(Point::new(0.0, 0.0, 15.0), Direction::Z);
        assert!(matches!(move_faces(&mut model, b, &[top], &mirrored), Err(Error::InvalidInput(_))));
        let sheared = Transform::from_rows([[1.0, 0.5, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]).unwrap();
        assert!(matches!(move_faces(&mut model, b, &[top], &sheared), Err(Error::InvalidInput(_))));
        // The top stood upright, parallel to the sides x = 0 and x = 10: they cannot meet it.
        let upright = Transform::rotation(Axis::new(Point::new(5.0, 10.0, 30.0), Direction::Y), std::f64::consts::FRAC_PI_2);
        assert!(matches!(move_faces(&mut model, b, &[top], &upright), Err(Error::Failed(_))));
    }

    #[test]
    fn a_tiny_angle_changes_nothing() {
        let mut model = Model::new();
        let b = Cuboid::new(10.0, 20.0, 30.0).build(&mut model).unwrap();
        let side = face_at_x(&model, b, 10.0);
        let bottom = Plane::new(Point::ORIGIN, Direction::Z);
        let drafted = draft(&mut model, b, Direction::Z, &[DraftedFace { face: side, angle: 1e-13, neutral: bottom }]).unwrap();
        assert!((volume(&model, drafted).mass - 6000.0).abs() < 1e-6);
    }

    /// A hole slid across a plate by more than its width, past where it was: moved exactly,
    /// its edges the old ones carried (traced from where they were, they came out wrong).
    /// The same in a plate turned in space.
    #[test]
    fn a_hole_slid_far_across_a_plate() {
        let turned = Transform::rotation(crate::math::Axis::new(Point::new(1.0, 2.0, 3.0), Direction::new(1.0, 1.0, 1.0)), 1.1);
        for motion in [Transform::IDENTITY, turned] {
            let mut model = Model::new();
            let plate = Cuboid::new(12.0, 6.0, 2.0).build(&mut model).unwrap();
            let frame = crate::math::Frame::new(Point::new(8.0, 3.0, -1.0), Direction::Z, Direction::X);
            let drill = CylinderPrimitive::new(1.0, 4.0).with_frame(frame).build(&mut model).unwrap();
            let drilled = crate::boolean::difference(&mut model, plate, drill).unwrap();
            let drilled = crate::modify::copy_unplaced(&mut model, drilled.placed(&motion), &[]).unwrap().0;
            let walls: Vec<Ref> = model.occurrences(&drilled, Kind::Face).unwrap().into_iter().filter(|&f| matches!(model.placed_surface(&f), Ok(Surface::Cylinder(_)))).collect();
            // (From x = 8 to x = 2, in the plate's own directions.)
            let slide = Point::new(-6.0, 0.0, 0.0).transformed(&motion) - Point::ORIGIN.transformed(&motion);
            let slid = move_faces(&mut model, drilled, &walls, &Transform::translation(slide)).unwrap();
            valid(&model, slid);
            let v = volume(&model, slid);
            let pi = std::f64::consts::PI;
            assert!((v.mass - (144.0 - 2.0 * pi)).abs() < 1e-9, "{}", v.mass);
            let x = (144.0 * 6.0 - 2.0 * pi * 2.0) / (144.0 - 2.0 * pi);
            let centre = Point::new(x, 3.0, 1.0).transformed(&motion);
            assert!(v.center_of_mass.distance(centre) < 1e-9, "{:?} {centre:?}", v.center_of_mass);
        }
    }

    /// A block 40 × 30 × 10, one edge of its top rounded 3, its top and the round moved
    /// together up (or down): the round carried along the side it meets, which runs on to meet
    /// it where it now is (the side and the round tangent along their edge before and after),
    /// the block a box as high as the top now is with that edge rounded. (The edge on the
    /// kept side was traced at the side's points of the old edge, where the round no longer
    /// touches it; its ends, where the tangent faces meet, found only to 5e-4; and the arcs on
    /// the ends, moved down past the old arcs' centre, traced along the old arcs turned round.)
    #[test]
    fn a_rounded_top_moved_carries_its_round() {
        let (w, d, h, r) = (40.0, 30.0, 10.0, 3.0);
        let k = r * (1.0 - 0.5f64.sqrt());
        let pi = std::f64::consts::PI;
        // (The edge's midpoint, its length, a point of the round, the rise.)
        let cases = [
            (Point::new(20.0, d, h), w, Point::new(20.0, d - k, h - k), 6.0),
            (Point::new(20.0, d, h), w, Point::new(20.0, d - k, h - k), -4.0),
            (Point::new(w, 15.0, h), d, Point::new(w - k, 15.0, h - k), 2.5),
        ];
        for (middle, length, on_round, rise) in cases {
            let mut model = Model::new();
            let block = Cuboid::from_corners(Point::ORIGIN, Point::new(w, d, h)).build(&mut model).unwrap();
            let edge = model
                .occurrences(&block, Kind::Edge).unwrap()
                .into_iter()
                .find(|&e| model.placed_curve(&e).ok().flatten().is_some_and(|(c, (a, b))| c.point(0.5 * (a + b)).distance(middle) < 1e-9))
                .unwrap();
            let rounded = crate::blend::fillet(&mut model, block, &[edge], r).unwrap();
            let round = face_through(&model, rounded, on_round);
            let top = face_through(&model, rounded, Point::new(10.0, 10.0, h));
            let moved = move_faces(&mut model, rounded, &[top, round], &Transform::translation(Vector::new(0.0, 0.0, rise))).unwrap();
            valid(&model, moved);
            let height = h + rise;
            let corner = (1.0 - pi / 4.0) * r * r;
            let expected_volume = w * d * height - corner * length;
            let expected_area = 2.0 * (w * d + w * height + d * height) - 2.0 * r * length + pi / 2.0 * r * length - 2.0 * corner;
            let (v, a) = (volume(&model, moved).mass, crate::properties::area(&model, moved).mass);
            assert!((v - expected_volume).abs() < 1e-9 * expected_volume, "{rise}: {v} vs {expected_volume}");
            assert!((a - expected_area).abs() < 1e-9 * expected_area, "{rise}: {a} vs {expected_area}");
        }
    }

    /// A face drafted by a right angle or more has no slope to take: refused.
    #[test]
    fn a_draft_by_a_right_angle_or_more_is_refused() {
        for angle in [std::f64::consts::FRAC_PI_2, 1.6, -2.0] {
            let mut model = Model::new();
            let block = Cuboid::from_corners(Point::ORIGIN, Point::new(4.0, 4.0, 4.0)).build(&mut model).unwrap();
            let face = face_through(&model, block, Point::new(4.0, 2.0, 2.0));
            let drafted = DraftedFace { face, angle, neutral: Plane::new(Point::ORIGIN, Direction::Z) };
            assert!(draft(&mut model, block, Direction::Z, &[drafted]).is_err(), "{angle}");
        }
    }
}
