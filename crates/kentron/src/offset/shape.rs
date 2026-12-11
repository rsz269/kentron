//! Offsets of solids and shells, keeping their topology.
//!
//! Each face moves along its outward normal: its surface is replaced by the offset surface
//! (a plane shifted, a cylinder, sphere, cone or torus with its radius changed). Where faces
//! meet, the new edge is where their offset surfaces meet (joined by intersection), traced
//! point by point in the faces' parameters from the old edge and extended or cut back to the
//! new vertices, each found where its faces' offset surfaces meet. Offsets small enough to
//! leave every face in place are supported, and faces shrinking to nothing just as the faces
//! round them meet (an edge's ends brought together, a step pushed level, a slot's wall
//! pushed onto the other): those edges go, and the faces they leave enclosing no area drop
//! out where the offset is regularized. Faces vanishing past that, or new ones appearing (as
//! offsets grow past features), are not.

use std::collections::HashMap;

use crate::error::{Error, Result};
use crate::geometry::curve::{Curve, Line};
use crate::geometry::curve2::{BSplineCurve2, Curve2};
use crate::geometry::extrema::nearest_on_curve;
use crate::geometry::fit;
use crate::geometry::surface::{OffsetSurface, Surface};
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Direction, Frame, Point, Point2, Transformable, Vector};
use crate::topology::{ByOccurrence, CoEdgeId, EdgeId, Model, NodeId, NodeKind, Orientation, Shape, VertexId};

use super::within::Made;
use super::Join;

/// `shape` (a solid or shell) with each face moved `distance` along its outward normal
/// (inwards for a negative distance), its faces meeting where their offsets intersect.
#[doc(alias = "BRepOffsetAPI_MakeOffsetShape")]
#[doc(alias = "BRepOffset_MakeOffset")]
pub fn shape(model: &mut Model, shape: Shape, distance: f64, join: Join) -> Result<Shape> {
    shape_with_faces(model, shape, distance, &[], join)
}

/// [`shape`] with some faces (of `shape`) moved by distances of their own.
#[doc(alias = "BRepOffset_MakeOffset::SetOffsetOnFace")]
#[doc(alias = "offsetonface")]
pub fn shape_with_faces(model: &mut Model, shape: Shape, distance: f64, faces: &[(Shape, f64)], join: Join) -> Result<Shape> {
    let own: Vec<(NodeId, f64)> = faces.iter().map(|(f, d)| (f.node, *d)).collect();
    if let Some(passed) = passing_beyond(model, shape, distance, &own) {
        return Err(Error::InvalidInput(passed));
    }
    // (A convex polyhedron, or a right prism growing regularly, grown with rounded joins:
    // built directly, see super::grown.)
    if join == Join::Arc && own.is_empty() && distance > 0.0 {
        if let Ok(Some(grown)) = super::grown::polyhedron_grown(model, shape, distance) {
            return Ok(grown);
        }
    }
    // (A partial solid of revolution whose side planes move off a pole or apex on its axis.)
    if join == Join::Intersection {
        let distance_of = |n: NodeId| own.iter().find(|(m, _)| *m == n).map_or(distance, |&(_, d)| d);
        if let Some(found) = super::revolved::offset(model, shape, &distance_of)? {
            return Ok(found);
        }
    }
    if let Some(stepped) = stepped(model, shape, distance, &own, join)? {
        return Ok(stepped);
    }
    let rounded = moved_then_rounded(model, shape, distance, &own, join);
    // (Joined by intersection, as by arcs where no edge is sharp: no faces' offsets part; and
    // inwards, a prism by its profile's offset, either way.)
    if own.is_empty() && (join == Join::Arc || distance < 0.0 || smooth_everywhere(model, shape)) {
        let result = or_fallbacks(model, rounded, shape, distance, Made::Offset, join)?;
        if join == Join::Arc && own.is_empty() && distance > 0.0 {
            return round_apexes(model, shape, result, distance);
        }
        return Ok(result);
    }
    let rounded = rounded.and_then(|r| r.finished(model));
    // Outwards by intersection, a solid of planar faces with concave edges: also as the
    // space its pieces cover (super::cells), taken where moving its faces one by one fails
    // or encloses another volume (a notch closed or a face vanished, its neighbours' offsets
    // passing through one another unnoticed).
    if join == Join::Intersection && own.is_empty() && distance > 0.0 {
        if let Ok(Some(covered)) = super::cells::offset(model, shape, distance) {
            let agree = rounded.as_ref().is_ok_and(|&(r, _)| {
                let (a, b) = (crate::properties::volume(model, r).mass, crate::properties::volume(model, covered).mass);
                (a - b).abs() <= 1e-6 * a.abs().max(b.abs()).max(1.0)
            });
            if !agree {
                return Ok(covered);
            }
        }
    }
    rounded.map(|(r, _)| r)
}

/// `grown` (the faces of `original` moved out by `distance`) with the tips left sharp at
/// `original`'s apexes rounded: a cone's convex apex belongs to no edge to round, and the
/// points within `distance` of it are a ball about it, meeting the moved cone tangentially.
/// The moved cone's tip past that circle is cut away and the ball united.
fn round_apexes(model: &mut Model, original: Shape, grown: Shape, distance: f64) -> Result<Shape> {
    let mut apexes: Vec<(Point, Direction, f64, f64)> = Vec::new();
    for face in model.unique_subshapes(original, NodeKind::Face) {
        let Some(Surface::Cone(cone)) = model.surface(face).map(|s| s.transformed(&face.placement)) else { continue };
        let axis = Vector::from(cone.frame().z());
        let apex = cone.frame().origin() + axis * (-cone.radius() / cone.semi_angle().tan());
        let tolerance = 1e-7 * (1.0 + (apex - Point::ORIGIN).length());
        if !model.unique_subshapes(face, NodeKind::Vertex).iter().any(|&v| model.point(v).distance(apex) <= tolerance) {
            continue;
        }
        let (u0, u1, v0, v1) = model.face_uv_bounds(Shape { orientation: Orientation::Forward, ..face });
        let (point, du, dv) = Surface::Cone(cone).d1(0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let mut normal = du.cross(dv).normalized();
        if face.orientation == Orientation::Reversed {
            normal = normal * -1.0;
        }
        let along = if (apex - point).dot(axis) > 0.0 { axis } else { axis * -1.0 };
        let radial = point - apex - axis * (point - apex).dot(axis);
        // (Convex: the face looks away from its axis, and so past its tip.)
        let (height, rise) = (distance * normal.dot(along), normal.dot(radial.normalized()));
        if height > 1e-6 * distance && rise > 1e-6 && !apexes.iter().any(|a| a.0.distance(apex) <= tolerance) {
            apexes.push((apex, Direction::new(along.x, along.y, along.z), height, rise));
        }
    }
    let mut result = grown;
    for (apex, along, height, rise) in apexes {
        // The sharp tip: from the tangent circle (`height` past the old apex, of radius
        // `distance * rise`) to the moved cone's apex, `distance / rise'` past the old one.
        let frame = Frame::new(apex + Vector::from(along) * height, along, perpendicular(along));
        let tip = distance * distance / height;
        let cut = crate::primitives::Cylinder::new(1.5 * distance * rise, 1.5 * (tip - height)).with_frame(frame).build(model)?;
        let flat = crate::boolean::difference(model, result, cut)?;
        let ball = crate::primitives::Sphere::new(distance).with_frame(Frame::new(apex, along, perpendicular(along))).build(model)?;
        let joined = crate::boolean::union(model, flat, ball)?;
        result = crate::unify::unify_same_domain(model, joined)?;
    }
    Ok(result)
}

fn perpendicular(d: Direction) -> Direction {
    let v = Vector::from(d);
    let other = if v.x.abs() < 0.9 { Vector::new(1.0, 0.0, 0.0) } else { Vector::new(0.0, 1.0, 0.0) };
    let p = v.cross(other).normalized();
    Direction::new(p.x, p.y, p.z)
}

/// Why moving the faces `own` (by their distances, the others by `distance`) passes a planar
/// face beyond a planar face it meets that stays where it is: the moved face's plane carried
/// past every point of that face, as a step's lower top raised past the upper or a box's top
/// pushed in past its bottom. (Carried just onto its far side, the face between shrinks to
/// nothing and goes, the two on either side of it merging; past it, the faces round it no
/// longer meet the moved face.) `None` where no face passes so. OCCT's
/// `BRepOffset_MakeOffset` has no such check; this is the direct edit's condition.
fn passing_beyond(model: &Model, shape: Shape, distance: f64, own: &[(NodeId, f64)]) -> Option<String> {
    let distance_of = |n: NodeId| own.iter().find(|(m, _)| *m == n).map_or(distance, |&(_, d)| d);
    let faces = model.unique_subshapes(shape, NodeKind::Face);
    let plane_of = |f: Shape| -> Option<(Point, Vector)> {
        let Surface::Plane(p) = model.surface(f)?.transformed(&f.placement) else { return None };
        let n = Vector::from(p.normal());
        Some((p.origin(), if f.orientation == Orientation::Reversed { -n } else { n }))
    };
    for &(node, d) in own {
        let Some(&face) = faces.iter().find(|f| f.node == node) else { continue };
        let Some((origin, n)) = plane_of(face) else { continue };
        if d == 0.0 {
            continue;
        }
        let way = n * d.signum();
        let edges: Vec<NodeId> = model.unique_subshapes(face, NodeKind::Edge).into_iter().map(|e| e.node).collect();
        for &other in &faces {
            if other.node == node || distance_of(other.node) != 0.0 || plane_of(other).is_none() {
                continue;
            }
            let other_edges = model.unique_subshapes(other, NodeKind::Edge);
            if !other_edges.iter().any(|e| edges.contains(&e.node)) {
                continue;
            }
            // How far the face reaches the way the moved face goes, from its plane.
            let reach = other_edges
                .iter()
                .flat_map(|&e| match model.edge_curve(Shape { orientation: Orientation::Forward, ..e }) {
                    Some((curve, first, last)) => (0..=32).map(|i| curve.point(first + (last - first) * i as f64 / 32.0)).collect(),
                    None => Vec::new(),
                })
                .map(|p| (p - origin).dot(way))
                .fold(f64::NEG_INFINITY, f64::max);
            if reach > crate::tolerance::LINEAR && d.abs() > reach + crate::tolerance::LINEAR {
                return Some(format!("a face moved {d} past a face it meets, which reaches {reach} that way"));
            }
        }
    }
    None
}

/// [`shape_with_faces`] where faces side by side on one plane (facing the same way) move by
/// different distances: their offsets are parallel planes, meeting nowhere, joined by steps
/// (as OCCT's are). Each such group moved by the least of its distances first; then each face
/// moved further raised by a prism of the rest along its normal, its sides square to the
/// plane (where the faces round the group are square to it, as OCCT's are then too), and the
/// faces left on one plane by the prisms' sides merged. `None` where there are no such faces.
fn stepped(model: &mut Model, shape: Shape, distance: f64, own: &[(NodeId, f64)], join: Join) -> Result<Option<Shape>> {
    if own.is_empty() {
        return Ok(None);
    }
    let distance_of = |node: NodeId| own.iter().find(|(n, _)| *n == node).map_or(distance, |(_, d)| *d);
    // Planar faces, with their planes (by outward normal).
    let faces = model.unique_subshapes(shape, NodeKind::Face);
    let plane_of = |model: &Model, f: Shape| -> Option<(Point, Vector)> {
        let Surface::Plane(p) = model.surface(f)?.transformed(&f.placement) else { return None };
        let n = Vector::from(p.normal());
        Some((p.origin(), if f.orientation == Orientation::Reversed { -n } else { n }))
    };
    let planes: Vec<Option<(Point, Vector)>> = faces.iter().map(|&f| plane_of(model, f)).collect();
    let same_plane = |a: (Point, Vector), b: (Point, Vector)| a.1.dot(b.1) >= 1.0 - crate::tolerance::ANGULAR && (b.0 - a.0).dot(a.1).abs() <= crate::tolerance::LINEAR;
    // Groups of planar faces side by side (sharing an edge) on one plane.
    let mut group: Vec<usize> = (0..faces.len()).collect();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            group[i] = group[group[i]];
            i = group[i];
        }
        i
    }
    let edges_of: Vec<Vec<NodeId>> = faces.iter().map(|&f| model.unique_subshapes(f, NodeKind::Edge).into_iter().map(|e| e.node).collect()).collect();
    for i in 0..faces.len() {
        for j in i + 1..faces.len() {
            let (Some(a), Some(b)) = (planes[i], planes[j]) else { continue };
            if same_plane(a, b) && edges_of[i].iter().any(|e| edges_of[j].contains(e)) {
                let (ra, rb) = (root(&mut group, i), root(&mut group, j));
                group[ra.max(rb)] = ra.min(rb);
            }
        }
    }
    // Each face's group's least distance, where the group's faces move by different ones.
    let roots: Vec<usize> = (0..faces.len()).map(|i| root(&mut group, i)).collect();
    let mut least: HashMap<usize, (f64, f64)> = HashMap::new();
    for (i, &r) in roots.iter().enumerate() {
        let d = distance_of(faces[i].node);
        let e = least.entry(r).or_insert((d, d));
        *e = (e.0.min(d), e.1.max(d));
    }
    let raised: Vec<(usize, f64)> = (0..faces.len())
        .filter(|&i| planes[i].is_some())
        .filter_map(|i| {
            let (lo, hi) = least[&roots[i]];
            let d = distance_of(faces[i].node);
            (hi > lo && d > lo).then_some((i, lo))
        })
        .collect();
    if raised.is_empty() {
        return Ok(None);
    }
    // The base: each such group moved by its least distance.
    let mut base_own: Vec<(NodeId, f64)> = own.to_vec();
    for (i, &r) in roots.iter().enumerate() {
        let (lo, hi) = least[&r];
        if hi > lo {
            base_own.retain(|(n, _)| *n != faces[i].node);
            base_own.push((faces[i].node, lo));
        }
    }
    let unmoved = distance == 0.0 && base_own.iter().all(|(_, d)| *d == 0.0);
    // (Every face moved alike: as a plain offset, which also closes notches it fills.)
    let alike = base_own.iter().all(|(_, d)| *d == distance);
    let mut result = if unmoved {
        shape
    } else if alike {
        shape_with_faces(model, shape, distance, &[], join)?
    } else {
        moved_and_rounded(model, shape, distance, &base_own, join)?.0
    };
    // Each face moved further: a prism of the rest along its normal, from where the base has
    // it (the face of the base on its plane moved by the least distance holding a point inside
    // it, moved so; else the face itself moved so).
    let options = crate::meshing::MeshOptions { deflection: 1e-3, angle: 0.5, relative: true };
    let triangles = |model: &mut Model, f: Shape| -> Vec<[Point; 3]> {
        match crate::meshing::triangulate(model, f, options) {
            Ok((nodes, tris)) => tris.iter().map(|t| [nodes[t[0] as usize], nodes[t[1] as usize], nodes[t[2] as usize]]).collect(),
            Err(_) => Vec::new(),
        }
    };
    let inside = |tri: &[Point; 3], p: Point, n: Vector| {
        let side = |a: Point, b: Point| (b - a).cross(p - a).dot(n);
        let (s0, s1, s2) = (side(tri[0], tri[1]), side(tri[1], tri[2]), side(tri[2], tri[0]));
        (s0 >= 0.0 && s1 >= 0.0 && s2 >= 0.0) || (s0 <= 0.0 && s1 <= 0.0 && s2 <= 0.0)
    };
    let base_faces = model.unique_subshapes(result, NodeKind::Face);
    let mut walls: Vec<(Point, Vector)> = Vec::new();
    for &(i, lo) in &raised {
        let (origin, n) = planes[i].expect("planar");
        let rest = distance_of(faces[i].node) - lo;
        let own_triangles = triangles(model, faces[i]);
        let inner = own_triangles
            .iter()
            .max_by(|a, b| (a[1] - a[0]).cross(a[2] - a[0]).length().total_cmp(&(b[1] - b[0]).cross(b[2] - b[0]).length()))
            .map(|t| Point::new((t[0].x + t[1].x + t[2].x) / 3.0, (t[0].y + t[1].y + t[2].y) / 3.0, (t[0].z + t[1].z + t[2].z) / 3.0) + n * lo);
        let mut image = None;
        if let Some(p) = inner {
            for &g in &base_faces {
                if plane_of(model, g).is_some_and(|q| same_plane((origin + n * lo, n), q)) && triangles(model, g).iter().any(|t| inside(t, p, n)) {
                    image = Some(g);
                    break;
                }
            }
        }
        let prism = match image {
            Some(g) => crate::sweep::extrude(model, Shape { orientation: Orientation::Forward, ..g }, n * rest)?.shape,
            None => {
                let face = Shape { orientation: Orientation::Forward, ..faces[i] };
                let prism = crate::sweep::extrude(model, face, n * rest)?.shape;
                prism.moved(&crate::math::Transform::translation(n * lo))
            }
        };

        for f in model.unique_subshapes(prism, NodeKind::Face) {
            if let Some((o, m)) = plane_of(model, f) {
                if m.dot(n).abs() <= crate::tolerance::ANGULAR {
                    walls.push((o, m));
                }
            }
        }
        let _ = origin;
        result = crate::boolean::union(model, result, prism)?;
    }
    // Where two faces moved further meet along a straight edge (two walls of a box raised,
    // at their corner), the corner between their prisms filled along it (as their offsets
    // meet there): a block of the edge's length, across it each one's rest along its normal.
    for (k, &(i, lo_i)) in raised.iter().enumerate() {
        for &(j, lo_j) in &raised[k + 1..] {
            if roots[i] == roots[j] {
                continue;
            }
            let ((_, ni), (_, nj)) = (planes[i].expect("planar"), planes[j].expect("planar"));
            let (ri, rj) = (distance_of(faces[i].node) - lo_i, distance_of(faces[j].node) - lo_j);
            let shared: Vec<Shape> = model.unique_subshapes(faces[i], NodeKind::Edge).into_iter().filter(|e| edges_of[j].contains(&e.node)).collect();
            for e in shared {
                let Some((Curve::Line(_), _, _)) = model.edge_curve(e) else { continue };
                let (a, b) = model.edge_vertices(e);
                let (p0, p1) = (model.point(a) + ni * lo_i + nj * lo_j, model.point(b) + ni * lo_i + nj * lo_j);
                let corners = [p0, p0 + ni * ri, p0 + ni * ri + nj * rj, p0 + nj * rj];
                let sides: Vec<Shape> = (0..4).map(|q| crate::make::edge_between(model, corners[q], corners[(q + 1) % 4])).collect::<Result<_>>()?;
                let wire = crate::make::wire(model, &sides)?;
                let quad = crate::make::planar_face(model, wire)?;
                let block = crate::sweep::extrude(model, quad, p1 - p0)?.shape;
                result = crate::boolean::union(model, result, block)?;
            }
        }
    }
    // The faces on the prisms' sides' planes merged with those beside them there.
    let kept: crate::hashing::FastSet<NodeId> = model
        .unique_subshapes(result, NodeKind::Face)
        .into_iter()
        .filter(|&f| !plane_of(model, f).is_some_and(|p| walls.iter().any(|&w| same_plane(w, p))))
        .map(|f| f.node)
        .collect();
    let merged = crate::unify::unify_same_domain_keeping(model, result, crate::unify::UnifyOptions { faces: true, edges: false, same_surface_only: false }, &kept)?;
    Ok(Some(merged))
}

/// [`shape_with_faces`] by its faces moved one by one, and the edges where they part
/// rounded; with whether that is suspect (strained, a face turned inside out).
pub(super) fn moved_and_rounded(model: &mut Model, shape: Shape, distance: f64, own: &[(NodeId, f64)], join: Join) -> Result<(Shape, bool)> {
    moved_then_rounded(model, shape, distance, own, join)?.finished(model)
}

/// An offset made by moving the faces one by one, the edges where they part then rounded
/// and the result regularized: done where it is sound so far; where it is strained (some
/// faces' offsets meeting in no one point), the rounding left to be done only if wanted
/// (taken last, after the other ways of finding the offset: see [`or_fallbacks`]).
enum Rounding {
    /// The offset, and whether it is strained.
    Done(Shape, bool),
    /// The faces moved (in `shape`, a solid or shell), the edges where they part (of
    /// `moved`) still to round by `radius`, the result to be regularized: strained.
    Strained { shape: Shape, moved: Moved, radius: f64 },
}

impl Rounding {
    /// The offset made.
    fn finished(self, model: &mut Model) -> Result<(Shape, bool)> {
        match self {
            Rounding::Done(shape, strained) => Ok((shape, strained)),
            Rounding::Strained { shape, moved, radius } => {
                let rounded = round_parting(model, shape, &moved, radius)?;
                Ok((super::regularize::regularized(model, rounded)?, true))
            }
        }
    }
}

/// [`moved_and_rounded`] with its rounding left undone where the offset is strained.
fn moved_then_rounded(model: &mut Model, shape: Shape, distance: f64, own: &[(NodeId, f64)], join: Join) -> Result<Rounding> {
    let moved = offset_faces(model, shape, distance, own, &[], join)?;
    let result = rebuild(model, shape, &moved.faces, &moved.new_faces)?;
    let radius = moved.parting.first().map_or(0.0, |&(a, _)| own.iter().find(|(n, _)| *n == moved.faces[a].shape.node).map_or(distance, |(_, d)| *d).abs());
    if moved.strained {
        return Ok(Rounding::Strained { shape: result, moved, radius });
    }
    let result = round_parting(model, result, &moved, radius)?;
    Ok(Rounding::Done(super::regularize::regularized(model, result)?, false))
}

/// `shape` (a solid) hollowed out to walls of `thickness`, open where `removed` (faces of
/// it) were: the walls grow outwards for a positive thickness, inwards for a negative one.
///
/// The walls are bounded by the solid's faces and their offsets (the removed faces staying
/// where they are), and closed at each removed face by a rim: of the face and its moved
/// version, the larger with the other cut out.
#[doc(alias = "BRepOffsetAPI_MakeThickSolid")]
#[doc(alias = "thickshell")]
pub fn thick_solid(model: &mut Model, shape: Shape, removed: &[Shape], thickness: f64, join: Join) -> Result<Shape> {
    let result = thick_solid_as_made(model, shape, removed, thickness, join)?;
    if thickness < 0.0 && walls_meet(model, shape, removed, result, -thickness)? {
        return Err(Error::InvalidInput(format!("walls {} thick meeting inside the solid (a shell as thick as the part)", -thickness)));
    }
    // Walls more than the part: a floor past the opening, the cavity inside out and its volume
    // added. And with faces moved to meet where they cross (`Intersection`), nothing hollowed
    // out: the moved faces passing through one another bound no cavity, and no walls. (With
    // `Arc`, the walls are the points within `thickness` of the closed faces, which past that
    // limit are the whole part: so it is returned.)
    if thickness < 0.0 {
        let part = crate::properties::volume(model, shape).mass.abs();
        let most = if join == Join::Intersection { 1.0 - 1e-9 } else { 1.0 + 1e-9 };
        if crate::properties::volume(model, result).mass >= part * most {
            return Err(Error::InvalidInput(format!("walls {} thick leaving no cavity (a shell as thick as the part)", -thickness)));
        }
    }
    Ok(result)
}

/// Whether the walls of `hollowed`, `shape` hollowed inwards to walls `thickness` thick (open
/// at `removed`), meet all round, as in a shell as thick as the part: every corner of the
/// cavity lies nearer than `thickness` to a planar face of `shape` that stays closed. Where
/// the faces moved inwards bound a cavity, each such plane moved bounds it or lies beyond it,
/// so its corners lie at least `thickness` inside those faces; where opposite walls pass
/// through each other, the faces moved bound none, and the corners where they meet lie nearer
/// to the faces across. (A planar face shrinking to nothing as it moves, a narrow chamfer,
/// lies beyond the corner its neighbours' offsets leave. A curved one need not: a convex round
/// no larger than the thickness leaves a sharp corner nearer to it, so curved faces are not
/// measured. Corners on the solid's faces, the walls' outsides and the rims at the openings,
/// are not the cavity's.) Walls meeting in part only, a cavity left elsewhere, are not told
/// here. OCCT's `BRepOffsetAPI_MakeThickSolid` has no such check; this is the walls'
/// definition.
fn walls_meet(model: &mut Model, shape: Shape, removed: &[Shape], hollowed: Shape, thickness: f64) -> Result<bool> {
    let (closed, all) = (model.new_empty(NodeKind::Compound), model.new_empty(NodeKind::Compound));
    for face in model.unique_subshapes(shape, NodeKind::Face) {
        model.add(all, face)?;
        if !removed.iter().any(|r| r.node == face.node) && matches!(model.surface(face), Some(Surface::Plane(_))) {
            model.add(closed, face)?;
        }
    }
    if model.unique_subshapes(closed, NodeKind::Face).is_empty() {
        return Ok(false);
    }
    let slack = 1e-6 * thickness + 10.0 * crate::tolerance::LINEAR;
    let mut corners = 0;
    for vertex in model.unique_subshapes(hollowed, NodeKind::Vertex) {
        // (A corner on the solid's faces, of a wall's outside or a rim: not the cavity's.)
        if crate::distance::distance_within(model, vertex, all, 2.0 * slack)?.value <= slack {
            continue;
        }
        corners += 1;
        if crate::distance::distance_within(model, vertex, closed, thickness)?.value >= thickness - slack {
            return Ok(false);
        }
    }
    Ok(corners > 0)
}

/// [`thick_solid`] as made, its walls not yet checked.
fn thick_solid_as_made(model: &mut Model, shape: Shape, removed: &[Shape], thickness: f64, join: Join) -> Result<Shape> {
    // A compound of one solid: that solid.
    let solids = model.unique_subshapes(shape, NodeKind::Solid);
    let shells = model.unique_subshapes(shape, NodeKind::Shell);
    let shape = match (shape.kind(), &solids[..], &shells[..]) {
        (NodeKind::Solid, _, _) => shape,
        (_, [solid], _) => *solid,
        // (One closed shell, no solid: the solid it bounds, as OCCT takes it.)
        (_, [], [shell]) if crate::boolean::closed_shells(model, *shell) => {
            let solid = model.new_empty(NodeKind::Solid);
            model.add(solid, *shell)?;
            if crate::properties::volume(model, solid).mass >= 0.0 {
                solid
            } else {
                let turned = model.new_empty(NodeKind::Solid);
                model.add(turned, shell.reversed())?;
                turned
            }
        }
        _ => return Err(Error::InvalidInput("a thick solid of a shape that is not one solid".into())),
    };
    // The walls reuse the solid's faces: placed faces are first moved where they are.
    if shape.placement != crate::math::Transform::IDENTITY {
        let unplaced = Shape { placement: crate::math::Transform::IDENTITY, ..shape };
        let baked = crate::modify::transform(model, unplaced, &shape.placement, Default::default())?;
        let removed: Vec<Shape> = removed
            .iter()
            .map(|f| corresponding_face(model, shape, baked, *f))
            .collect::<Result<_>>()?;
        return thick_solid_as_made(model, baked, &removed, thickness, join);
    }
    let kept: Vec<NodeId> = removed.iter().map(|f| f.node).collect();
    // (A partial solid of revolution whose side planes move off a pole or apex on its axis:
    // the walls between it and its offset, found by a boolean.)
    if join == Join::Intersection {
        let distance_of = |n: NodeId| if kept.contains(&n) { 0.0 } else { thickness };
        if let Some(moved) = super::revolved::offset(model, shape, &distance_of)? {
            let walls = if thickness > 0.0 { crate::boolean::difference(model, moved, shape) } else { crate::boolean::difference(model, shape, moved) };
            if let Ok(walls) = walls {
                if crate::validity::check(model, walls).is_valid() {
                    return Ok(walls);
                }
            }
        }
    }
    let rounded = hollowed(model, shape, &kept, thickness, join);
    or_fallbacks(model, rounded, shape, thickness, Made::Thick { removed: &kept }, join)
}

/// Whether every edge of `shape` is smooth, its faces tangent along it (or degenerate, a pole).
fn smooth_everywhere(model: &Model, shape: Shape) -> bool {
    model.unique_subshapes(shape, NodeKind::Edge).into_iter().all(|e| model.edge_curve(e).is_none() || crate::blend::smooth(model, shape, e))
}

/// [`thick_solid`] of a solid in place by its faces moved one by one (but the removed ones,
/// `kept` where they are), and the edges where they part rounded.
fn hollowed(model: &mut Model, shape: Shape, kept: &[NodeId], thickness: f64, join: Join) -> Result<Rounding> {
    let moved = offset_faces(model, shape, thickness, &[], kept, join)?;
    // (A removed face whose outline, where its neighbours' offsets meet it, crosses itself
    // (where its own does not) or winds the other way round from its own: those offsets close on one another before they
    // reach it, and no rim is there. Suspect.)
    let mut strained = moved.strained;
    for (i, face) in moved.faces.iter().enumerate().filter(|(_, f)| kept.contains(&f.shape.node)) {
        let outline = |model: &Model, f: Shape| -> Option<Vec<Vec<Point2>>> {
            let loops = crate::heal::face_loops(model, Shape { orientation: Orientation::Forward, ..f })?;
            Some(loops.iter().map(|l| l.iter().flat_map(|u| (0..32).map(move |k| u.at(k as f64 / 32.0))).collect()).collect())
        };
        let (Some(old), Some(new)) = (outline(model, face.shape), outline(model, moved.new_faces[i])) else { continue };
        let area = |loops: &[Vec<Point2>]| loops.iter().map(|l| super::regularize::signed_area(l)).sum::<f64>();
        let crosses = |loops: &[Vec<Point2>]| super::regularize::crosses_itself(loops);
        strained |= (crosses(&new) && !crosses(&old)) || (area(&old) > 0.0) != (area(&new) > 0.0);
    }
    let outwards = thickness > 0.0;
    let shell = model.new_empty(NodeKind::Shell);
    // (With no face removed, the walls' insides bound a cavity: a shell of their own.)
    let cavity = if kept.is_empty() { model.new_empty(NodeKind::Shell) } else { shell };
    for (i, face) in moved.faces.iter().enumerate() {
        let old = face.shape;
        let new = Shape { orientation: old.orientation, ..moved.new_faces[i] };
        if !kept.contains(&old.node) {
            // The wall's outside and inside.
            let (outside, inside) = if outwards { (new, old) } else { (old, new) };
            model.add(shell, outside)?;
            model.add(cavity, inside.reversed())?;
            continue;
        }
        // The rim: the larger face, the smaller one cut out of it.
        let (larger, smaller) = if outwards { (moved.new_faces[i], Shape { orientation: Orientation::Forward, ..old }) } else {
            let copy = model.new_empty(NodeKind::Face);
            model.set_face_surface(copy, face.surface.clone(), model.tolerance(old))?;
            for wire in copy_wires(model, Shape { orientation: Orientation::Forward, ..old }, false)? {
                model.add(copy, wire.into())?;
            }
            (copy, moved.new_faces[i])
        };
        for hole in copy_wires(model, smaller, true)? {
            model.add(larger, hole.into())?;
        }
        model.add(shell, Shape { orientation: old.orientation, ..larger })?;
    }
    let solid = model.new_empty(NodeKind::Solid);
    model.add(solid, shell)?;
    if cavity != shell {
        model.add(solid, cavity)?;
    }
    if strained {
        return Ok(Rounding::Strained { shape: solid, moved, radius: thickness.abs() });
    }
    let solid = round_parting(model, solid, &moved, thickness.abs())?;
    Ok(Rounding::Done(super::regularize::regularized(model, solid)?, false))
}

/// [`shape`] grown with rounded joins the general way, never built directly (to compare
/// with super::grown).
#[cfg(test)]
pub(super) fn grown_the_general_way(model: &mut Model, shape: Shape, distance: f64) -> Result<Shape> {
    let rounded = moved_then_rounded(model, shape, distance, &[], Join::Arc);
    or_fallbacks(model, rounded, shape, distance, Made::Offset, Join::Arc)
}

/// `rounded` (an offset of `shape`, its faces moved and the edges where they part rounded)
/// where that is sound; otherwise, inwards, a prism's by its profile's offset
/// (super::prism), or the offset found as the points within the distance (joined by arcs,
/// or by intersection where no edge is sharp), where either can be.
fn or_fallbacks(model: &mut Model, rounded: Result<Rounding>, shape: Shape, distance: f64, made: Made, join: Join) -> Result<Shape> {
    // (Unless it is strained: some faces' offsets meeting in no one point, as a face vanishing.
    // Then rounded only where it is wanted after all, last.)
    let rounded = match rounded {
        Ok(Rounding::Done(r, false)) if crate::validity::check(model, r).errors().next().is_none() => return Ok(r),
        other => other,
    };
    let by_profile = match made {
        Made::Offset => super::prism::offset(model, shape, distance, join),
        Made::Thick { removed } => super::prism::thick(model, shape, removed, distance, join),
    };
    if let Ok(Some(found)) = by_profile {
        if crate::validity::check(model, found).errors().next().is_none() {
            return Ok(found);
        }
    }
    if join != Join::Arc && !smooth_everywhere(model, shape) {
        return rounded.and_then(|r| r.finished(model)).map(|(r, _)| r);
    }
    match super::within::offset(model, shape, distance, made) {
        Ok(Some(found)) => Ok(found),
        _ => rounded.and_then(|r| r.finished(model)).map(|(r, _)| r),
    }
}

/// The face of `copy` (`original` moved where it is placed) standing for `face` of
/// `original`: the one at the same position in the order of their faces.
fn corresponding_face(model: &Model, original: Shape, copy: Shape, face: Shape) -> Result<Shape> {
    let faces = model.unique_subshapes(original, NodeKind::Face);
    let i = faces
        .iter()
        .position(|f| f.node == face.node)
        .ok_or_else(|| Error::InvalidInput("a removed face not of the solid".into()))?;
    model.unique_subshapes(copy, NodeKind::Face).get(i).copied().ok_or_else(|| Error::InvalidInput("a face lost moving the solid".into()))
}

/// New wires through the edges of `face`'s wires (as it is used: forward), run backwards if
/// `reverse` (to cut the face out of another one on the same surface).
fn copy_wires(model: &mut Model, face: Shape, reverse: bool) -> Result<Vec<crate::topology::WireId>> {
    let mut wires = Vec::new();
    for wire in model.children(face).collect::<Vec<_>>() {
        let mut order: Vec<Shape> = model.children(wire).collect();
        if wire.orientation == Orientation::Reversed {
            order.reverse();
        }
        let mut coedges = Vec::with_capacity(order.len());
        for coedge in order {
            let id = CoEdgeId::try_from(coedge.node).expect("a wire holds coedges");
            let orientation = model[id].orientation.compose(coedge.orientation);
            let edge = model[id].edge;
            let (pcurve, first, last) = model.effective_pcurve(id).ok_or_else(|| Error::InvalidInput("a face without pcurves".into()))?;
            let new = model.add_coedge(edge, if reverse { orientation.reversed() } else { orientation })?;
            model.set_pcurve_with_range(new, pcurve, first, last)?;
            coedges.push(new);
        }
        if reverse {
            coedges.reverse();
        }
        wires.push(model.add_wire(&coedges)?);
    }
    Ok(wires)
}

/// The faces of a shape and their offsets (forward), in the same order.
struct Moved {
    faces: Vec<OldFace>,
    new_faces: Vec<Shape>,
    /// The faces (by index) of the edges whose faces' offsets part, joined by arcs: their
    /// offsets meet sharply first, the edge rounded after.
    parting: Vec<(usize, usize)>,
    /// Whether some new vertex lies clearly off the offsets of the faces round it: more than
    /// three faces' offsets meeting in no one point, as where a face vanishes (a chamfered
    /// box's corner triangle, offset inwards past its neighbours'). The offset is then
    /// suspect though it may be sound.
    strained: bool,
}

/// A face's use of an edge: the face (by index), the coedge and its curve in the face.
struct Use {
    face: usize,
    pcurve: Curve2,
    orientation: Orientation,
}

struct OldEdge {
    shape: Shape,
    curve: Option<Curve>,
    first: f64,
    last: f64,
    start: usize,
    end: usize,
    uses: Vec<Use>,
}

struct OldFace {
    shape: Shape,
    surface: Surface,
    offset: Surface,
    /// For a cone, the side of its apex the face is on (the sign of the radius over it).
    nappe: f64,
    /// The face's parameter bounds.
    bounds: (f64, f64, f64, f64),
    /// Whether its new surface is the old one moved rigidly (or kept), as in a face move:
    /// not an offset or a draft.
    rigid: bool,
}

/// The offset of every face of `shape` (by `distance`, or by its own in `own`) but those in
/// `kept` (which keep their surfaces), with the same topology.
fn offset_faces(model: &mut Model, shape: Shape, distance: f64, own: &[(NodeId, f64)], kept: &[NodeId], join: Join) -> Result<Moved> {
    if distance == 0.0 && own.is_empty() {
        return Err(Error::InvalidInput("an offset by zero".into()));
    }
    let distance_of = |node: NodeId| -> f64 {
        if kept.contains(&node) {
            return 0.0;
        }
        own.iter().find(|(n, _)| *n == node).map_or(distance, |(_, d)| *d)
    };
    // (Faces of tori whose tubes, moved, pass their axis within the faces' bounds: the
    // moved face would close on the axis there and pass through itself.)
    let mut across_axis: Vec<NodeId> = Vec::new();
    // (Each face's parameter bounds: an offset may be a simpler surface over the face alone.)
    let mut bounds_of: Vec<(NodeId, (f64, f64, f64, f64))> = Vec::new();
    for face in model.unique_subshapes(shape, NodeKind::Face) {
        let Some(surface) = model.surface(face) else { continue };
        bounds_of.push((face.node, model.face_uv_bounds(Shape { orientation: Orientation::Forward, ..face })));
        let d = distance_of(face.node);
        let along = if face.orientation == Orientation::Reversed { -d } else { d };
        if let Some((minor, major)) = moved_tube(surface, along) {
            let (_, _, v0, v1) = model.face_uv_bounds(Shape { orientation: Orientation::Forward, ..face });
            if d != 0.0 && passes_axis(major, minor, v0, v1) {
                across_axis.push(face.node);
            }
        }
    }
    let new_surface = |face: Shape, surface: &Surface| -> Result<Surface> {
        let d = distance_of(face.node);
        let along = if face.orientation == Orientation::Reversed { -d } else { d };
        if across_axis.contains(&face.node) {
            return Err(Error::InvalidInput("an offset carrying a face of a torus across its axis".into()));
        }
        let bounds = bounds_of.iter().find(|(n, _)| *n == face.node).map(|&(_, b)| b);
        if d == 0.0 { Ok(surface.clone()) } else { offset_surface(surface, along, bounds) }
    };
    // Joined by arcs, faces whose offsets part (at convex edges going out, concave ones going
    // in) are joined by rolling-ball faces; elsewhere arcs and intersections agree. The
    // offsets meet sharply there first, and the edges are rounded after (by the ball's
    // radius: its centre then runs along the old edge, as the arc join's does).
    let parting = std::cell::RefCell::new(Vec::new());
    let check = |faces: &[OldFace], edges: &[OldEdge]| -> Result<()> {
        if join == Join::Arc {
            for e in edges.iter().filter(|e| parts(faces, e, &distance_of)) {
                let (a, b) = (e.uses[0].face, e.uses[1].face);
                if distance_of(faces[a].shape.node) != distance_of(faces[b].shape.node) {
                    todo!("offsets joined by arcs between faces moved by different distances");
                }
                parting.borrow_mut().push((a, b));
            }
        }
        Ok(())
    };
    let scale = own.iter().map(|(_, d)| d.abs()).fold(distance.abs(), f64::max);
    let mut moved = replace_surfaces(model, shape, &new_surface, &check, scale, false, false)?;
    moved.parting = parting.into_inner();
    Ok(moved)
}

/// `shape` (holding `moved`'s new faces) with the edges where the offsets of parting faces
/// meet rounded by `radius`.
fn round_parting(model: &mut Model, shape: Shape, moved: &Moved, radius: f64) -> Result<Shape> {
    if moved.parting.is_empty() {
        return Ok(shape);
    }
    let edges_of = |model: &Model, face: Shape| -> Vec<NodeId> { model.unique_subshapes(face, NodeKind::Edge).into_iter().map(|e| e.node).collect() };
    let mut wanted: Vec<NodeId> = Vec::new();
    for &(a, b) in &moved.parting {
        let (ea, eb) = (edges_of(model, moved.new_faces[a]), edges_of(model, moved.new_faces[b]));
        for n in ea {
            if eb.contains(&n) && !wanted.contains(&n) {
                wanted.push(n);
            }
        }
    }
    // (The edges as the result holds them.)
    let edges: Vec<Shape> = model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|e| wanted.contains(&e.node)).collect();
    if edges.is_empty() {
        return Ok(shape);
    }
    // Closed shells outside solids are rounded as the solids they bound (the fillets cut
    // and add material), and given back as shells; an open shell alone as the solid it
    // bounds with its offset back (the rounds ending at its free edges, as a sheet's).
    let shells = model.unique_subshapes(shape, NodeKind::Shell);
    let closed = |s: Shape| crate::topology::ShellId::try_from(s.node).is_ok_and(|id| model.is_closed_shell(id));
    if let ([shell], true) = (&shells[..], model.unique_subshapes(shape, NodeKind::Solid).is_empty()) {
        if !closed(*shell) {
            return crate::blend::fillet_all_on_open_shell(model, *shell, &edges, radius);
        }
    }
    if model.unique_subshapes(shape, NodeKind::Solid).is_empty() {
        let compound = model.new_empty(NodeKind::Compound);
        for shell in shells {
            let solid = model.new_empty(NodeKind::Solid);
            model.add(solid, shell)?;
            model.add(compound, solid)?;
        }
        let rounded = crate::blend::fillet_all(model, compound, &edges, radius)?;
        let shells = model.unique_subshapes(rounded, NodeKind::Shell);
        return match (shape.kind(), &shells[..]) {
            (NodeKind::Shell, [one]) => Ok(*one),
            _ => {
                let out = model.new_empty(NodeKind::Compound);
                for s in shells {
                    model.add(out, s)?;
                }
                Ok(out)
            }
        };
    }
    crate::blend::fillet_all(model, shape, &edges, radius)
}

/// `shape` with its faces' surfaces replaced by `new_surface` (given each face as the shape
/// uses it and its surface, placed), keeping the topology: the vertices and edges found
/// again where the new surfaces meet. `ordered`: a straight edge whose new vertices come in
/// the other order fails it.
///
/// `rigid`: every new surface is the old one moved rigidly or kept (a face move), so that an
/// edge whose face is carried with it may be traced along that face's carried curve.
pub(crate) fn with_surfaces(model: &mut Model, shape: Shape, new_surface: &dyn Fn(Shape, &Surface) -> Result<Surface>, ordered: bool, rigid: bool) -> Result<Shape> {
    let moved = replace_surfaces(model, shape, new_surface, &|_, _| Ok(()), 0.0, ordered, rigid)?;
    rebuild(model, shape, &moved.faces, &moved.new_faces)
}

/// The faces of `shape` on the surfaces `new_surface` gives them, with the same topology:
/// `check` sees the faces and edges before anything is built; `scale` is a length the
/// tolerances grow with (beside the shape's size); `ordered`: a straight edge whose new
/// vertices come in the other order fails it (as Draft_Modification fails it).
fn replace_surfaces(
    model: &mut Model,
    shape: Shape,
    new_surface: &dyn Fn(Shape, &Surface) -> Result<Surface>,
    check: &dyn Fn(&[OldFace], &[OldEdge]) -> Result<()>,
    scale: f64,
    ordered: bool,
    rigid: bool,
) -> Result<Moved> {
    // Faces and their new surfaces.
    let mut faces: Vec<OldFace> = Vec::new();
    for face in model.unique_subshapes(shape, NodeKind::Face) {
        let surface = model.surface(face).ok_or_else(|| Error::InvalidInput("a face without a surface".into()))?.transformed(&face.placement);
        let offset = new_surface(face, &surface)?;
        let nappe = match &offset {
            Surface::Cone(c) => {
                let (_, _, v0, v1) = model.face_uv_bounds(face);
                (c.radius() + 0.5 * (v0 + v1) * c.semi_angle_sin_cos().0).signum()
            }
            _ => 0.0,
        };
        let bounds = model.face_uv_bounds(Shape { orientation: Orientation::Forward, ..face });
        faces.push(OldFace { shape: face, surface, offset, nappe, bounds, rigid });
    }
    // Edges, with their uses by the faces; vertices.
    let mut vertices: Vec<(Shape, Point)> = Vec::new();
    let mut vertex_of: ByOccurrence<usize> = ByOccurrence::default();
    let mut edges: Vec<OldEdge> = Vec::new();
    let mut edge_of: ByOccurrence<usize> = ByOccurrence::default();
    for (fi, face) in faces.iter().enumerate() {
        let forward = Shape { orientation: Orientation::Forward, ..face.shape };
        for wire in model.children(forward) {
            let mut order: Vec<Shape> = model.children(wire).collect();
            if wire.orientation == Orientation::Reversed {
                order.reverse();
            }
            for coedge in order {
                let id = CoEdgeId::try_from(coedge.node).expect("a wire holds coedges");
                let edge_shape = Shape { placement: coedge.placement, ..Shape::from(model[id].edge) };
                let index = match edge_of.get(&edge_shape) {
                    Some(&i) => i,
                    None => {
                        let (a, b) = model.edge_vertices(edge_shape);
                        let mut vertex = |v: Shape| match vertex_of.get(&v) {
                            Some(&i) => i,
                            None => {
                                vertices.push((v, model.point(v)));
                                vertex_of.insert(&v, vertices.len() - 1);
                                vertices.len() - 1
                            }
                        };
                        let (start, end) = (vertex(a), vertex(b));
                        let (curve, first, last) = match model.edge_curve(edge_shape) {
                            Some((c, f, l)) => (Some(c), f, l),
                            None => (None, 0.0, 0.0),
                        };
                        edges.push(OldEdge { shape: edge_shape, curve, first, last, start, end, uses: Vec::new() });
                        edge_of.insert(&edge_shape, edges.len() - 1);
                        edges.len() - 1
                    }
                };
                let (pcurve, first, last) = model
                    .effective_pcurve(id)
                    .ok_or_else(|| Error::InvalidInput("an offset of a face without pcurves".into()))?;
                if edges[index].curve.is_none() {
                    (edges[index].first, edges[index].last) = (first, last);
                }
                let orientation = model[id].orientation.compose(coedge.orientation);
                edges[index].uses.push(Use { face: fi, pcurve, orientation });
            }
        }
    }
    check(&faces, &edges)?;
    // The new vertices: where the new surfaces of their faces meet.
    let mut around: Vec<Vec<(usize, Point2)>> = vec![Vec::new(); vertices.len()];
    for edge in &edges {
        for u in &edge.uses {
            for (v, t) in [(edge.start, edge.first), (edge.end, edge.last)] {
                let p = u.pcurve.point(t);
                if !around[v].iter().any(|&(f, q)| f == u.face && q.distance(p) <= 1e-9) {
                    around[v].push((u.face, p));
                }
            }
        }
    }
    let scale = vertices.iter().map(|(_, p)| p.distance(vertices[0].1)).fold(scale, f64::max);
    let new_points: Vec<Point> = (0..vertices.len())
        .map(|v| {
            // A vertex of a cone face alone at its apex goes to the offset cone's apex (a
            // vertex of the face alone elsewhere, on a frustum's rim where its seam starts,
            // moves with the face like any other).
            let mut on: Vec<usize> = around[v].iter().map(|&(f, _)| f).collect();
            on.dedup();
            let apex = |c: &crate::geometry::surface::Cone| c.frame().origin() + Vector::from(c.frame().z()) * (-c.radius() / c.semi_angle().tan());
            if let ([f], Surface::Cone(old), Surface::Cone(c)) = (&on[..], &faces[around[v][0].0].surface, &faces[around[v][0].0].offset) {
                let _ = f;
                if vertices[v].1.distance(apex(old)) <= 1e-9 * scale.max(1.0) {
                    return Ok(apex(c));
                }
            }
            // A pole of a face of revolution alone (its meridian meeting the axis at an angle):
            // where the offset's meridian meets the axis, short of the old pole where the
            // offset passes it.
            if let [f] = on[..] {
                if let Some(p) = axis_crossing(&faces[f].offset, faces[f].bounds, vertices[v].1, around[v][0].1, scale) {
                    return Ok(p);
                }
            }
            meet(&faces, &around[v], scale)
        })
        .collect::<Result<_>>()?;
    let tolerance = 1e-7 * scale.max(1.0);
    // (Each vertex's tolerance covering how far it lies from the faces round it: where more
    // than three faces' offsets would meet, they meet in no one point.)
    let mut strained = false;
    // Edges the new surfaces shrink to a point (their ends' new points within the tolerance
    // of each other, where they were apart: a slot's floor at its ends, its walls brought
    // together): gone, their ends one vertex. (The faces they leave enclosing no area drop
    // out after, where the offset is regularized.)
    let shrunk: Vec<bool> = edges
        .iter()
        .map(|e| e.curve.is_some() && e.start != e.end && new_points[e.start].distance(new_points[e.end]) <= tolerance && vertices[e.start].1.distance(vertices[e.end].1) > tolerance)
        .collect();
    let mut joined: Vec<usize> = (0..vertices.len()).collect();
    fn root(joined: &mut [usize], mut i: usize) -> usize {
        while joined[i] != i {
            joined[i] = joined[joined[i]];
            i = joined[i];
        }
        i
    }
    for (e, _) in edges.iter().zip(&shrunk).filter(|(_, &s)| s) {
        let (a, b) = (root(&mut joined, e.start), root(&mut joined, e.end));
        joined[a.max(b)] = a.min(b);
    }
    let mut new_vertices: Vec<Option<VertexId>> = vec![None; vertices.len()];
    for v in 0..vertices.len() {
        let r = root(&mut joined, v);
        if new_vertices[r].is_none() {
            let p = new_points[r];
            let off = around[r].iter().map(|&(f, uv)| p.distance(foot_on(&faces[f].offset, p, uv, faces[f].nappe).1)).fold(0.0, f64::max);
            strained |= off > 1e-5 * scale.max(1.0);
            new_vertices[r] = Some(model.add_vertex(p, tolerance.max(off * (1.0 + 1e-6))));
        }
        new_vertices[v] = new_vertices[r];
    }
    let new_vertices: Vec<VertexId> = new_vertices.into_iter().map(|v| v.expect("a vertex for each")).collect();
    let new_points: Vec<Point> = (0..vertices.len()).map(|v| new_points[root(&mut joined, v)]).collect();
    // The new edges, with their pcurves on the faces using them.
    let mut new_edges: Vec<(EdgeId, Vec<(Curve2, f64, f64)>)> = Vec::with_capacity(edges.len());
    for (edge, &gone) in edges.iter().zip(&shrunk) {
        if gone {
            // (No pcurves: left out of the wires.)
            let v = new_vertices[edge.start];
            new_edges.push((model.add_edge(v, v, tolerance)?, Vec::new()));
            continue;
        }
        new_edges.push(trace_edge(model, &faces, edge, &new_points, &new_vertices, tolerance, ordered)?);
        // (Each new face and edge from the one it replaces, for the history.)
        crate::boolean::record(model.uid(), edge.shape.node, new_edges[new_edges.len() - 1].0.into());
    }
    // The faces, wired as before.
    let mut use_index: HashMap<usize, usize> = HashMap::new();
    let mut new_faces: Vec<Shape> = Vec::with_capacity(faces.len());
    for (fi, face) in faces.iter().enumerate() {
        let new = model.new_empty(NodeKind::Face);
        crate::boolean::record(model.uid(), face.shape.node, new.node);
        model.set_face_surface(new, face.offset.clone(), tolerance)?;
        let forward = Shape { orientation: Orientation::Forward, ..face.shape };
        for wire in model.children(forward).collect::<Vec<_>>() {
            let mut coedges = Vec::new();
            // A wire used reversed runs through its coedges backwards.
            let mut order: Vec<Shape> = model.children(wire).collect();
            if wire.orientation == Orientation::Reversed {
                order.reverse();
            }
            for coedge in order {
                let id = CoEdgeId::try_from(coedge.node).expect("a wire holds coedges");
                let ei = *edge_of.get(&Shape { placement: coedge.placement, ..Shape::from(model[id].edge) }).expect("edge");
                // This face's next use of the edge (a seam is used twice).
                let k = use_index.entry(ei).or_insert(0);
                let uses: Vec<usize> = (0..edges[ei].uses.len()).filter(|&i| edges[ei].uses[i].face == fi).collect();
                let which = uses[*k % uses.len()];
                if uses.len() > 1 {
                    *k += 1;
                }
                let (edge_id, pcurves) = &new_edges[ei];
                if pcurves.is_empty() {
                    continue; // a degenerate edge gone (its face no longer reaches the pole)
                }
                let (pcurve, first, last) = pcurves[which].clone();
                let new_coedge = model.add_coedge(*edge_id, edges[ei].uses[which].orientation)?;
                model.set_pcurve_with_range(new_coedge, pcurve, first, last)?;
                coedges.push(new_coedge);
            }
            use_index.retain(|&e, _| !edges[e].uses.iter().all(|u| u.face == fi));
            let new_wire = model.add_wire(&coedges)?;
            model.add(new, new_wire.into())?;
        }
        new_faces.push(new);
    }
    // (A face moved past its centre of curvature turns inside out: its offset is still the
    // image of its points, the parameters running back along it, but no longer bounds what
    // the faces round it bound. Suspect too.)
    for face in &faces {
        let (u0, u1, v0, v1) = model.face_uv_bounds(Shape { orientation: Orientation::Forward, ..face.shape });
        let (u, v) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let ((_, du, dv), (_, offset_du, offset_dv)) = (face.surface.d1(u, v), face.offset.d1(u, v));
        strained |= du.dot(offset_du) < 0.0 || dv.dot(offset_dv) < 0.0;
    }
    Ok(Moved { faces, new_faces, parting: Vec::new(), strained })
}

/// Whether the offsets of an edge's two (moved) faces part, leaving a gap there: at a convex
/// edge for an outward offset, a concave one for an inward one.
fn parts(faces: &[OldFace], edge: &OldEdge, distance_of: &dyn Fn(NodeId) -> f64) -> bool {
    let Some(curve) = &edge.curve else { return false };
    let [u1, u2] = &edge.uses[..] else { return false };
    let (d1, d2) = (distance_of(faces[u1.face].shape.node), distance_of(faces[u2.face].shape.node));
    if u1.face == u2.face || d1 == 0.0 || d2 == 0.0 || (d1 > 0.0) != (d2 > 0.0) {
        return false;
    }
    let distance = d1;
    // Outward normals, and the edge's direction along the first face's boundary, at `t`.
    let outward = |u: &Use, t: f64| {
        let f = &faces[u.face];
        let uv = u.pcurve.point(t);
        let (_, du, dv) = f.surface.d1(uv.x, uv.y);
        let n = du.cross(dv);
        if f.shape.orientation == Orientation::Reversed { -n } else { n }
    };
    let reversed = (u1.orientation == Orientation::Reversed) != (faces[u1.face].shape.orientation == Orientation::Reversed);
    // How the faces turn along the edge, where they turn most.
    let (turn, along) = (0..=8)
        .map(|i| {
            let t = edge.first + (edge.last - edge.first) * i as f64 / 8.0;
            let turn = outward(u1, t).normalized().cross(outward(u2, t).normalized());
            let along = curve.d1(t).1;
            (turn, if reversed { -along } else { along })
        })
        .fold((Vector::ZERO, Vector::ZERO), |best, x| if x.0.length() > best.0.length() { x } else { best });
    // Tangent faces, or so nearly that their offsets meeting sharply stray from an arc's
    // join by no more than the tolerance (the arc would be a sliver).
    let angle = turn.length().min(1.0).asin();
    if distance.abs() * (1.0 / (0.5 * angle).cos() - 1.0) <= crate::tolerance::LINEAR {
        return false;
    }
    let convex = turn.dot(along) > 0.0;
    convex == (distance > 0.0)
}

/// The containers of the new faces, nested like the old ones.
fn rebuild(model: &mut Model, shape: Shape, faces: &[OldFace], new_faces: &[Shape]) -> Result<Shape> {
    let face_index = |s: &Shape| faces.iter().position(|f| f.shape.node == s.node && f.shape.placement == s.placement);
    let mut shells = Vec::new();
    for shell in model.unique_subshapes(shape, NodeKind::Shell) {
        let new_shell = model.new_empty(NodeKind::Shell);
        // Each face as the shell uses it.
        let forward = Shape { orientation: Orientation::Forward, ..shell };
        for face in model.children(forward).collect::<Vec<_>>() {
            let i = face_index(&face).ok_or_else(|| Error::InvalidInput("a shell's face not offset".into()))?;
            model.add(new_shell, Shape { orientation: face.orientation, ..new_faces[i] })?;
        }
        shells.push((shell, new_shell));
    }
    match shape.kind() {
        NodeKind::Solid => {
            let solid = model.new_empty(NodeKind::Solid);
            for shell in model.children(shape).collect::<Vec<_>>() {
                let (_, new_shell) = shells.iter().find(|(s, _)| s.node == shell.node).ok_or_else(|| Error::InvalidInput("a solid without shells".into()))?;
                model.add(solid, Shape { orientation: shell.orientation, ..*new_shell })?;
            }
            Ok(solid)
        }
        NodeKind::Shell => Ok(shells[0].1),
        NodeKind::Face => Ok(Shape { orientation: faces[0].shape.orientation, ..new_faces[0] }),
        _ => {
            // A compound: of its solids (or shells).
            let compound = model.new_empty(NodeKind::Compound);
            for solid in model.unique_subshapes(shape, NodeKind::Solid) {
                let new_solid = model.new_empty(NodeKind::Solid);
                for shell in model.children(solid).collect::<Vec<_>>() {
                    if let Some((_, new_shell)) = shells.iter().find(|(s, _)| s.node == shell.node) {
                        model.add(new_solid, Shape { orientation: shell.orientation, ..*new_shell })?;
                    }
                }
                model.add(compound, new_solid)?;
            }
            // The shells in no solid.
            let in_solids: Vec<NodeId> = model.unique_subshapes(shape, NodeKind::Solid).into_iter().flat_map(|s| model.children(s).map(|c| c.node).collect::<Vec<_>>()).collect();
            for (shell, new_shell) in &shells {
                if !in_solids.contains(&shell.node) {
                    model.add(compound, Shape { orientation: shell.orientation, ..*new_shell })?;
                }
            }
            Ok(compound)
        }
    }
}

/// The surface `distance` away along its normal `∂u × ∂v`, parametrized like it (each point
/// of the offset at the parameters of the point it comes from): a plane, quadric or torus
/// where the offset is one, a general offset surface otherwise.
/// (`bounds`, where given, are the face's parameter bounds: the offset over them alone.)
fn offset_surface(surface: &Surface, distance: f64, bounds: Option<(f64, f64, f64, f64)>) -> Result<Surface> {
    let offset = OffsetSurface::new(surface.clone(), distance);
    let analytic = |s: &Surface| matches!(s, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_));
    let elementary = match surface {
        Surface::Trimmed(t) => analytic(t.basis()),
        s => analytic(s),
    };
    // A torus moved through its tube's middle circle, short of its axis: the general offset,
    // as OCCT's `BRepOffset::Surface` makes for a reversed torus (no torus is parametrized
    // like it). Moved onto or past its axis, its points meet there, as a cylinder's do.
    if tube_turned_inside_out(surface, distance) {
        return Ok(Surface::Offset(offset));
    }
    match offset.equivalent_surface().or_else(|| bounds.and_then(|b| offset.equivalent_surface_over(Some(b)))) {
        Some(s) => Ok(s),
        None if spindle(surface, distance).is_some() => Ok(spindle(surface, distance).expect("a spindle torus")),
        None if elementary => Err(Error::InvalidInput("an offset collapsing a face to its axis".into())),
        None => Ok(Surface::Offset(offset)),
    }
}

/// `surface` (a torus, or one trimmed) moved `distance` along its normal `∂u × ∂v` where its
/// tube grows past its axis: the spindle torus (as OCCT's `BRepOffset::Surface` keeps it,
/// though `Geom_OffsetSurface::Surface` gives none), parametrized like the offset.
fn spindle(surface: &Surface, distance: f64) -> Option<Surface> {
    match surface {
        Surface::Trimmed(t) => {
            let (u1, u2, v1, v2) = t.bounds();
            Some(Surface::Trimmed(crate::geometry::surface::TrimmedSurface::new(spindle(t.basis(), distance)?, u1, u2, v1, v2)))
        }
        Surface::Torus(t) => {
            let (minor, major) = moved_tube(surface, distance)?;
            (minor > major).then(|| Surface::Torus(crate::geometry::surface::Torus::new(*t.frame(), major, minor)))
        }
        _ => None,
    }
}

/// Whether a torus's tube of (signed) radius `minor` about its middle circle of radius
/// `major` passes its axis between the tube's angles `v0` and `v1`: its circles' radii,
/// `major + minor cos v`, turn negative there. (A tube reaching the axis just there, a
/// horn torus's, its circle at the axis a point, does not pass through itself.)
fn passes_axis(major: f64, minor: f64, v0: f64, v1: f64) -> bool {
    let pi = std::f64::consts::PI;
    let mut angles = vec![v0, v1];
    let mut k = (v0 / pi).ceil();
    while k * pi < v1 {
        angles.push(k * pi);
        k += 1.0;
    }
    angles.iter().any(|&v| major + minor * v.cos() < -crate::tolerance::LINEAR)
}

/// Whether `surface` (a torus, or one trimmed) moved `distance` along its normal `∂u × ∂v`
/// passes through its tube's middle circle and stops short of its axis: the tube's radius,
/// signed, between minus the middle circle's radius and nothing.
fn tube_turned_inside_out(surface: &Surface, distance: f64) -> bool {
    moved_tube(surface, distance).is_some_and(|(minor, major)| minor < -crate::tolerance::LINEAR && -minor < major - crate::tolerance::LINEAR)
}

/// For a torus (or one trimmed) moved `distance` along its normal `∂u × ∂v`: its tube's radius,
/// signed (negative past the tube's middle circle), and its middle circle's.
pub(super) fn moved_tube(surface: &Surface, distance: f64) -> Option<(f64, f64)> {
    let basis = match surface {
        Surface::Trimmed(t) => t.basis(),
        s => s,
    };
    let Surface::Torus(t) = basis else { return None };
    let (p, du, dv) = basis.d1(0.0, 0.0);
    let f = t.frame();
    let middle = f.origin() + Vector::from(f.x()) * t.major_radius();
    let minor = t.minor_radius() + if du.cross(dv).dot(p - middle) > 0.0 { distance } else { -distance };
    Some((minor, t.major_radius()))
}

/// The point of `surface` nearest `p`, by Gauss-Newton steps from `uv`: its parameters, the
/// point and the unit normal there.
fn foot(surface: &Surface, p: Point, uv: Point2) -> (Point2, Point, Vector) {
    foot_on(surface, p, uv, 0.0)
}

/// [`foot`], staying on one side of a cone's apex (`nappe`, the sign of the radius; 0 for
/// either side).
fn foot_on(surface: &Surface, p: Point, mut uv: Point2, nappe: f64) -> (Point2, Point, Vector) {
    let keep = |uv: Point2| match surface {
        Surface::Cone(c) if nappe != 0.0 => {
            let apex = -c.radius() / c.semi_angle_sin_cos().0;
            let on = (c.radius() + uv.y * c.semi_angle_sin_cos().0) * nappe;
            if on < 0.0 { Point2::new(uv.x, apex + nappe.signum() * c.semi_angle_sin_cos().0.signum() * 1e-6 * (1.0 + apex.abs())) } else { uv }
        }
        _ => uv,
    };
    // Closed-form parameters where the surface has them (exact at poles, where steps on
    // the parameters stall), moved by whole periods next to the previous ones.
    if let Some((u, v)) = surface.parameters(p) {
        let near = |x: f64, previous: f64, period: Option<f64>| match period {
            Some(t) => x + ((previous - x) / t).round() * t,
            None => x,
        };
        let found = Point2::new(near(u, uv.x, surface.u_period()), near(v, uv.y, surface.v_period()));
        // (At a pole, where one parameter does not move the point, that one kept as it was:
        // the closed form's is any, by the rounding of the point's place about the axis.)
        let (_, du, dv) = surface.d1(found.x, found.y);
        uv = if du.length() <= 1e-9 * dv.length() {
            Point2::new(uv.x, found.y)
        } else if dv.length() <= 1e-9 * du.length() {
            Point2::new(found.x, uv.y)
        } else {
            found
        };
    }
    uv = keep(uv);
    for _ in 0..50 {
        let (q, du, dv) = surface.d1(uv.x, uv.y);
        let r = q - p;
        let (a, b, c) = (du.dot(du), du.dot(dv), dv.dot(dv));
        let (g1, g2) = (r.dot(du), r.dot(dv));
        let det = a * c - b * b;
        // At a pole (one derivative vanishing) only the other parameter moves the point.
        let (x, y) = if det.abs() > 1e-12 * a.max(c).powi(2) {
            ((-g1 * c + g2 * b) / det, (-g2 * a + g1 * b) / det)
        } else if c > a && c > 0.0 {
            (0.0, -g2 / c)
        } else if a > 0.0 {
            (-g1 / a, 0.0)
        } else {
            break;
        };
        uv = keep(Point2::new(uv.x + x, uv.y + y));
        if x.abs() + y.abs() <= 1e-15 * (1.0 + uv.x.abs() + uv.y.abs()) {
            break;
        }
    }
    let (q, du, dv) = surface.d1(uv.x, uv.y);
    let n = du.cross(dv);
    let n = if n.length() > 0.0 { n.normalized() } else { n };
    (uv, q, n)
}

/// Where the meridian of `surface` (a surface of revolution, as offset) meets its axis
/// short of `uv` (its parameters at `old`, a point on the axis), if it passes the axis
/// there: the meridian on the far side of the axis at `uv`, back towards the middle of the
/// face's range (`bounds`, its parameter bounds) it comes back to its own side.
fn axis_crossing(surface: &Surface, bounds: (f64, f64, f64, f64), old: Point, uv: Point2, scale: f64) -> Option<Point> {
    let Surface::Revolution(r) = surface else { return None };
    let axis = r.axis();
    let (o, z) = (axis.origin, Vector::from(axis.direction));
    let radial = |q: Point| { let d = q - o; d - z * d.dot(z) };
    if radial(old).length() > 1e-9 * scale.max(1.0) {
        return None;
    }
    let (_, _, v0, v1) = bounds;
    if !(v0.is_finite() && v1.is_finite()) {
        return None;
    }
    // (The middle of the face's range: its own side of the axis.)
    let middle = 0.5 * (v0 + v1);
    let side = radial(surface.point(uv.x, middle));
    let signed = |v: f64| radial(surface.point(uv.x, v)).dot(side) / side.length();
    // (Where the offset's meridian ends on the axis, as one moved along the normal at a
    // smooth pole does, it does not pass it.)
    if side.length() <= 1e-9 * scale.max(1.0) || signed(uv.y) >= -1e-9 * scale.max(1.0) {
        return None;
    }
    // From the pole back towards the middle, the first point on its own side.
    let n = 64;
    let back = (1..=n).map(|k| uv.y + (middle - uv.y) * k as f64 / n as f64).find(|&v| signed(v) > 0.0)?;
    let (mut lo, mut hi) = (back, uv.y);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if signed(mid) > 0.0 { lo = mid } else { hi = mid }
    }
    let q = surface.point(uv.x, 0.5 * (lo + hi));
    Some(o + z * (q - o).dot(z))
}

/// Where the offset surfaces of a vertex's faces meet, from its parameters on each: the point
/// on all of them (least squares on their tangent planes, nearest the start where they leave
/// it free).
fn meet(faces: &[OldFace], around: &[(usize, Point2)], scale: f64) -> Result<Point> {
    let mut uvs: Vec<(usize, Point2)> = around.to_vec();
    let starts: Vec<Point> = uvs.iter().map(|&(f, uv)| faces[f].offset.point(uv.x, uv.y)).collect();
    let mean = Point::ORIGIN + starts.iter().fold(Vector::ZERO, |acc, p| acc + (*p - Point::ORIGIN)) / starts.len() as f64;
    // (Where one face's point there lies on all the new surfaces and the mean does not, that
    // one: faces tangent there, one carried along the other, meet it only to the square root
    // of the precision from elsewhere, the steps pulled back towards the start.)
    let off = |p: Point| uvs.iter().map(|&(f, uv)| p.distance(foot_on(&faces[f].offset, p, uv, faces[f].nappe).1)).fold(0.0, f64::max);
    let on_all = 1e-12 * scale.max(1.0);
    let mut x = if off(mean) <= on_all { mean } else { starts.iter().copied().find(|&p| off(p) <= on_all).unwrap_or(mean) };
    let x0 = x;
    let weight = 1e-12;
    for _ in 0..60 {
        // Normal equations of Σ (n·(x + δ - q))² + w |x + δ - x0|².
        let mut m = [[0.0; 3]; 3];
        let mut rhs = [0.0; 3];
        for (f, uv) in uvs.iter_mut() {
            let (new_uv, q, n) = foot_on(&faces[*f].offset, x, *uv, faces[*f].nappe);
            *uv = new_uv;
            let n = [n.x, n.y, n.z];
            let r = (q - x).dot(Vector::new(n[0], n[1], n[2]));
            for i in 0..3 {
                for j in 0..3 {
                    m[i][j] += n[i] * n[j];
                }
                rhs[i] += n[i] * r;
            }
        }
        let back = x0 - x;
        for i in 0..3 {
            m[i][i] += weight;
        }
        rhs[0] += weight * back.x;
        rhs[1] += weight * back.y;
        rhs[2] += weight * back.z;
        let delta = solve3(m, rhs).ok_or_else(|| Error::InvalidInput("an offset vertex not found".into()))?;
        x = x + delta;
        if delta.length() <= 1e-13 * scale.max(1.0) {
            break;
        }
    }
    Ok(x)
}

fn solve3(m: [[f64; 3]; 3], r: [f64; 3]) -> Option<Vector> {
    let det = |a: [[f64; 3]; 3]| {
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    };
    let d = det(m);
    if d.abs() <= 1e-300 {
        return None;
    }
    let column = |k: usize| {
        let mut a = m;
        for i in 0..3 {
            a[i][k] = r[i];
        }
        det(a) / d
    };
    Some(Vector::new(column(0), column(1), column(2)))
}

/// The new edge standing for `edge`: between its new vertices, on the offset surfaces of its
/// faces (where they meet, or along the face for a seam or between tangent faces), with a
/// pcurve per use.
fn trace_edge(
    model: &mut Model,
    faces: &[OldFace],
    edge: &OldEdge,
    points: &[Point],
    vertices: &[VertexId],
    tolerance: f64,
    ordered: bool,
) -> Result<(EdgeId, Vec<(Curve2, f64, f64)>)> {
    let (a, b) = (points[edge.start], points[edge.end]);
    let id = model.add_edge(vertices[edge.start], vertices[edge.end], tolerance)?;
    let Some(curve) = &edge.curve else {
        // Degenerate (a pole or apex): where the new vertex is on each face, across the same
        // range of the other parameter; gone (no pcurves) where the face no longer reaches
        // its surface's pole (the offsets of the neighbouring faces meet away from it).
        let singular = edge.uses.iter().all(|u| {
            let (uv, _, _) = foot(&faces[u.face].offset, a, u.pcurve.point(edge.first));
            let (_, du, dv) = faces[u.face].offset.d1(uv.x, uv.y);
            du.length().min(dv.length()) <= 1e-6 * du.length().max(dv.length())
        });
        if !singular {
            return Ok((id, Vec::new()));
        }
        let pcurves = edge
            .uses
            .iter()
            .map(|u| {
                let (p0, p1) = (u.pcurve.point(edge.first), u.pcurve.point(edge.last));
                let (uv, _, _) = foot(&faces[u.face].offset, a, p0);
                let (s, t) = if (p1.x - p0.x).abs() >= (p1.y - p0.y).abs() {
                    (Point2::new(p0.x, uv.y), Point2::new(p1.x, uv.y))
                } else {
                    (Point2::new(uv.x, p0.y), Point2::new(uv.x, p1.y))
                };
                (segment2(s, t, edge.first, edge.last), edge.first, edge.last)
            })
            .collect();
        return Ok((id, pcurves));
    };
    // The curve the new edge is traced along, over the old edge's parameters: the old curve
    // (`None`), or a use's (`Some`), its face's new surface along the old pcurve, where the
    // new vertices lie on that and not on the old curve (the face carried rigidly with the
    // edge, as a round moved with the face it rounds, the face it meets staying: the edge
    // the round's, carried; traced along the old curve, its ends' parameters there, the feet
    // of the new vertices, could come in either order, as where the round moves past the
    // old edge's centre of curvature).
    let along = |k: Option<usize>, t: f64| -> (Point, Vector) {
        match k {
            None => curve.d1(t),
            Some(k) => {
                let u = &edge.uses[k];
                let (uv, duv) = u.pcurve.d1(t);
                let (q, su, sv) = faces[u.face].offset.d1(uv.x, uv.y);
                (q, su * duv.x + sv * duv.y)
            }
        }
    };
    // Near the old end: the foot of the perpendicular from the new vertex on the curve,
    // found by Newton steps from the old end, within a few times the distance moved, in
    // parameter (a closed curve comes back to the point a period away). (Not the nearest
    // point there: an edge moved past its centre of curvature, a bend's offset turned inside
    // out, lies nearest the far side of the old curve, while its vertices stand over the old
    // ones.)
    let near = |p: Point, t: f64, k: Option<usize>| {
        let (start, tangent) = along(k, t);
        let speed = tangent.length().max(1e-300);
        let reach = 4.0 * p.distance(start) / speed + 1e-9 * (1.0 + t.abs());
        let mut s = t;
        for _ in 0..50 {
            // (Along a use's surface, Gauss-Newton steps: the vertices on it, they converge.)
            let (q, d1, d2) = match k {
                None => curve.d2(s),
                Some(_) => {
                    let (q, d1) = along(k, s);
                    (q, d1, Vector::ZERO)
                }
            };
            let slope = d1.dot(d1) + (q - p).dot(d2);
            if slope.abs() <= 1e-300 {
                break;
            }
            let step = (q - p).dot(d1) / slope;
            let next = (s - step).clamp(t - reach, t + reach);
            let moved = (next - s).abs();
            s = next;
            if moved <= 1e-15 * (1.0 + s.abs()) {
                break;
            }
        }
        s
    };
    // (How far the new vertices lie from the curve, at their feet there.)
    let feet = |k: Option<usize>| {
        let (s0, s1) = if edge.start == edge.end { (edge.first, edge.last) } else { (near(a, edge.first, k), near(b, edge.last, k)) };
        (s0, s1, along(k, s0).0.distance(a).max(along(k, s1).0.distance(b)))
    };
    let old = feet(None);
    // (Only where the faces were moved rigidly: an offset's or a draft's new surfaces are no
    // face carried with its edge, and their edges are traced along the old curve.)
    let reference = if old.2 <= tolerance || !edge.uses.iter().any(|u| faces[u.face].rigid) {
        None
    } else {
        (0..edge.uses.len()).find(|&k| {
            let (s0, s1, off) = feet(Some(k));
            off <= tolerance && (edge.start == edge.end || s0 < s1)
        })
    };
    // The parameters where the new vertices are (beyond the old ends where the edge grows); a
    // closed edge keeps its range.
    let (t0, t1) = if reference.is_some() {
        let (s0, s1, _) = feet(reference);
        (s0, s1)
    } else {
        (old.0, old.1)
    };
    let distinct: Vec<usize> = {
        let mut f: Vec<usize> = edge.uses.iter().map(|u| u.face).collect();
        f.sort_unstable();
        f.dedup();
        f
    };
    // (A trimmed plane is a plane: the face bounds it.)
    let plane = |s: &Surface| match s {
        Surface::Trimmed(t) => matches!(t.basis(), Surface::Plane(_)),
        s => matches!(s, Surface::Plane(_)),
    };
    let straight = matches!(curve, Curve::Line(_)) && distinct.iter().all(|&f| plane(&faces[f].offset));
    // Per sample: the point and the parameters on each use's face.
    let sample = |t: f64| -> (Point, Vec<Point2>) {
        // Each use's parameters: those of the old pcurve (offsets keep the parametrization),
        // corrected where two faces' offsets cross.
        let mut on: Vec<Point2> = edge.uses.iter().map(|u| u.pcurve.point(t)).collect();
        let x = if distinct.len() == 2 {
            let i = edge.uses.iter().position(|u| u.face == distinct[0]).expect("use");
            let j = edge.uses.iter().position(|u| u.face == distinct[1]).expect("use");
            let (fi, fj) = (&faces[distinct[0]].offset, &faces[distinct[1]].offset);
            let (p, d) = along(reference, t);
            // Faces tangent along the edge: their offsets touch along it moved along the
            // common normal, the point of either offset at the old parameters (which they
            // keep). (Their sections there are singular: steps towards them stray, the more
            // where an offset has passed its centre of curvature.)
            let normal = |f: &OldFace, uv: Point2| {
                let (_, du, dv) = f.surface.d1(uv.x, uv.y);
                du.cross(dv) * if f.shape.orientation == Orientation::Reversed { -1.0 } else { 1.0 }
            };
            let (ni, nj) = (normal(&faces[distinct[0]], on[i]), normal(&faces[distinct[1]], on[j]));
            if ni.cross(nj).length() <= 1e-9 * ni.length() * nj.length() && ni.dot(nj) > 0.0 {
                // Where the new surfaces moved apart (one face carried along the other, as a
                // round moved with the face it rounds along the face it meets, which stays):
                // the point of the one whose point there lies on the other, at its foot there
                // on the other. (Not the kept face's point, the old edge's: the round touches
                // the face it meets where it was carried to.)
                let (xi, xj) = (fi.point(on[i].x, on[i].y), fj.point(on[j].x, on[j].y));
                if xi.distance(xj) <= tolerance {
                    return (xi, on);
                }
                let ((uj, qj, _), (ui, qi, _)) = (foot(fj, xi, on[j]), foot(fi, xj, on[i]));
                if xi.distance(qj) <= xj.distance(qi) {
                    on[j] = uj;
                    return (xi, on);
                }
                on[i] = ui;
                return (xj, on);
            }
            match intersect(fi, fj, on[i], on[j], p, d) {
                Some((x, ui, uj)) => {
                    (on[i], on[j]) = (ui, uj);
                    x
                }
                // Tangent faces: the nearest point of one new surface (for an offset, the
                // edge moved along the common normal), at its parameters on both.
                None => {
                    let (ui, x, _) = foot(fi, p, on[i]);
                    on[i] = ui;
                    on[j] = foot(fj, x, on[j]).0;
                    x
                }
            }
        } else {
            // A seam (both uses on one face) or an edge of one face: along the face.
            faces[distinct[0]].offset.point(on[0].x, on[0].y)
        };
        (x, on)
    };
    // As many samples as the curve through them takes to hold to the new edge midway between
    // them (to within the tolerance, or as near as 512 come), while twice as many at least
    // halve how far it strays (else as many as before: where the edge turns too sharply
    // between samples, more do not help).
    let take = |n: usize| {
        let ts: Vec<f64> = (0..=n).map(|i| t0 + (t1 - t0) * i as f64 / n as f64).collect();
        let mut xs = Vec::with_capacity(ts.len());
        let mut uvs = vec![Vec::with_capacity(ts.len()); edge.uses.len()];
        for &t in &ts {
            let (x, on) = sample(t);
            xs.push(x);
            for (k, uv) in on.into_iter().enumerate() {
                uvs[k].push(uv);
            }
        }
        // (How far the curve through them strays from the edge midway.)
        let off = if n == 1 {
            0.0
        } else {
            fit::interpolate_with_parameters(&xs, &ts).map_or(f64::INFINITY, |fitted| (0..n).map(|i| 0.5 * (ts[i] + ts[i + 1])).map(|t| fitted.point(t).distance(sample(t).0)).fold(0.0, f64::max))
        };
        (ts, xs, uvs, off)
    };
    let mut n = if straight { 1 } else { 32 };
    let (mut ts, mut xs, mut uvs, mut off) = take(n);
    while n > 1 && n < 512 && off > tolerance {
        let finer = take(2 * n);
        if !(finer.3 < 0.5 * off) {
            break;
        }
        (ts, xs, uvs, off) = finer;
        n *= 2;
    }
    // The ends exactly at the new vertices, also in each face's parameters (the traced
    // parameters are poor at a pole).
    xs[0] = a;
    xs[n] = b;
    for (k, u) in edge.uses.iter().enumerate() {
        let f = &faces[u.face];
        uvs[k][0] = foot_on(&f.offset, a, uvs[k][0], f.nappe).0;
        uvs[k][n] = foot_on(&f.offset, b, uvs[k][n], f.nappe).0;
    }
    // Between two elementary surfaces, the conic they meet in, where it runs through both new
    // vertices: exact, where the samples taken along the old edge may miss part of the new
    // one (a hyperbola turning back past the old edge's end).
    let mut conic = if n > 1 && distinct.len() == 2 && coaxial_circle(curve, &xs, &ts).is_none() {
        exact_section(&faces[distinct[0]].offset, &faces[distinct[1]].offset, a, b, xs[n / 2])
    } else {
        None
    };
    if let Some((c, first, last)) = &conic {
        // The samples again, along the conic, each one's parameters found from the last; their
        // ends where the traced ones are (whole periods away, the parameters moved by them;
        // else the traced edge kept).
        let points: Vec<Point> = (0..=n).map(|i| if i == 0 { a } else if i == n { b } else { c.point(first + (last - first) * i as f64 / n as f64) }).collect();
        let mut marched: Vec<Vec<Point2>> = Vec::with_capacity(edge.uses.len());
        let mut agree = true;
        for (k, u) in edge.uses.iter().enumerate() {
            let f = &faces[u.face];
            let mut uv = vec![uvs[k][0]];
            for i in 1..=n {
                uv.push(foot_on(&f.offset, points[i], uv[i - 1], f.nappe).0);
            }
            let whole = |d: f64, period: Option<f64>| match period {
                Some(t) => (d / t).round() * t,
                None => 0.0,
            };
            let (dx, dy) = (uvs[k][n].x - uv[n].x, uvs[k][n].y - uv[n].y);
            let shift = Point2::new(whole(dx, f.offset.u_period()), whole(dy, f.offset.v_period())) - Point2::new(0.0, 0.0);
            if (dx - shift.x).abs() + (dy - shift.y).abs() > 1e-6 * (1.0 + uv[n].x.abs() + uv[n].y.abs()) || shift.x != 0.0 || shift.y != 0.0 {
                // (A pcurve ending a period away runs round the face: not this edge.)
                agree = false;
                break;
            }
            marched.push(uv);
        }
        if agree {
            xs = points;
            uvs = marched;
        } else {
            conic = None;
        }
    }
    // A straight edge whose new vertices come in the other order along it than the old ones
    // (its faces' new planes meet past each other, as where a draft closes over a face): the
    // edge turned round. Draft_Modification fails it (Draft_EdgeRecomputation): its new line
    // runs the old edge's way, and the parameters of its vertices on it do not increase.
    if ordered && n == 1 && (b - a).dot(curve.d1(edge.first).1) <= 0.0 {
        return Err(Error::InvalidInput("an edge turned round (its faces' new surfaces meet past its ends)".into()));
    }
    let curve3 = if n == 1 {
        Curve::Line(Line { origin: a, direction: Direction::try_from_vector(b - a).ok_or_else(|| Error::InvalidInput("an offset edge of no length".into()))? })
    } else if let Some(circle) = coaxial_circle(curve, &xs, &ts) {
        // (A circle between surfaces about its axis moves to a circle about it, at the same
        // angles.)
        Curve::Circle(circle)
    } else if let Some((c, _, _)) = &conic {
        c.clone()
    } else {
        Curve::BSpline(fit::interpolate_with_parameters(&xs, &ts)?)
    };
    // Lines by length, conics over their own parameters; other curves over the old curve's
    // parameters, which keep increasing from the start vertex to the end one unless the
    // offset turned the edge round.
    let (first, last, params) = match &conic {
        _ if n == 1 => (0.0, a.distance(b), vec![0.0, a.distance(b)]),
        Some((_, first, last)) => (*first, *last, (0..=n).map(|i| first + (last - first) * i as f64 / n as f64).collect()),
        None => (t0, t1, ts.clone()),
    };
    if first >= last {
        return Err(Error::InvalidInput("an offset edge turned round (the offset is too large)".into()));
    }
    model.set_edge_curve(id.into(), curve3, tolerance)?;
    model.set_edge_range(id.into(), first, last)?;
    let pcurves: Vec<(Curve2, f64, f64)> = uvs
        .into_iter()
        .map(|uv| {
            let pcurve = if uv.len() == 2 {
                segment2(uv[0], uv[1], params[0], params[1])
            } else {
                Curve2::BSpline(fit::interpolate_with_parameters(&uv, &params).expect("increasing parameters"))
            };
            (pcurve, first, last)
        })
        .collect();
    // (The edge's tolerance covering how far its pcurves on their surfaces lie from it: at a
    // vertex where more than three faces' offsets would meet, they meet in no one point, and
    // the vertex lies only near each, each pcurve ending at its foot there.)
    let curve3 = model.edge_curve(Shape::from(id)).map(|(c, _, _)| c).expect("the curve just set");
    let curve3 = &curve3;
    let gap = edge
        .uses
        .iter()
        .zip(&pcurves)
        .flat_map(|(u, (pcurve, a, b))| {
            let surface = &faces[u.face].offset;
            (0..=8).map(move |k| {
                let t = a + (b - a) * k as f64 / 8.0;
                let uv = pcurve.point(t);
                surface.point(uv.x, uv.y).distance(curve3.point(t))
            })
        })
        .fold(0.0, f64::max);
    if gap > tolerance {
        model.set_edge_tolerance(id, gap * (1.0 + 1e-6))?;
    }
    Ok((id, pcurves))
}

/// Where elementary surfaces `s1` and `s2` meet in a conic through `a` and `b`: the conic,
/// run from `a` to `b` (over the arc nearest `middle` on a closed one), and its parameters
/// there.
fn exact_section(s1: &Surface, s2: &Surface, a: Point, b: Point, middle: Point) -> Option<(Curve, f64, f64)> {
    use crate::geometry::intersect::{quadrics, QuadricIntersection as Q};
    let elementary = |s: &Surface| matches!(s, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_));
    if !elementary(s1) || !elementary(s2) {
        return None;
    }
    let scale = 1.0 + (a - Point::ORIGIN).length().max((b - Point::ORIGIN).length());
    let tolerance = 1e-9 * scale;
    let curves: Vec<Curve> = match quadrics(s1, s2, tolerance) {
        Q::Circles(v) | Q::CirclesAndPoints(v, _) => v.into_iter().map(Curve::Circle).collect(),
        Q::Ellipses(v) => v.into_iter().map(Curve::Ellipse).collect(),
        Q::Parabolas(v) => v.into_iter().map(Curve::Parabola).collect(),
        Q::Hyperbolas(v) => v.into_iter().map(Curve::Hyperbola).collect(),
        _ => return None,
    };
    // A point's parameter on a conic, in closed form (in the conic's frame).
    let parameter = |c: &Curve, p: Point| -> Option<f64> {
        let local = |frame: &crate::math::Frame| {
            let d = p - frame.origin();
            (d.dot(Vector::from(frame.x())), d.dot(Vector::from(frame.y())))
        };
        Some(match c {
            Curve::Circle(c) => {
                let (x, y) = local(c.frame());
                y.atan2(x).rem_euclid(std::f64::consts::TAU)
            }
            Curve::Ellipse(e) => {
                let (x, y) = local(e.frame());
                (y / e.minor_radius()).atan2(x / e.major_radius()).rem_euclid(std::f64::consts::TAU)
            }
            Curve::Hyperbola(h) => (local(h.frame()).1 / h.minor_radius()).asinh(),
            Curve::Parabola(q) => local(q.frame()).1,
            _ => return None,
        })
    };
    for mut c in curves {
        let (Some(ta), Some(tb)) = (parameter(&c, a), parameter(&c, b)) else { continue };
        if c.point(ta).distance(a) > 1e3 * tolerance || c.point(tb).distance(b) > 1e3 * tolerance {
            continue;
        }
        let range = match c.period() {
            // (Of the two arcs, the one through the middle of the traced edge.)
            Some(period) => {
                let forward = (ta, if tb > ta { tb } else { tb + period });
                let mid = |(x, y): (f64, f64)| c.point(0.5 * (x + y)).distance(middle);
                let mut turned = c.clone();
                turned.reverse();
                let (ra, rb) = (turned.reversed_parameter(ta).rem_euclid(period), turned.reversed_parameter(tb).rem_euclid(period));
                let backward = (ra, if rb > ra { rb } else { rb + period });
                if mid(forward) <= turned.point(0.5 * (backward.0 + backward.1)).distance(middle) {
                    forward
                } else {
                    c = turned;
                    backward
                }
            }
            None if ta < tb => (ta, tb),
            None => {
                let (ra, rb) = (c.reversed_parameter(ta), c.reversed_parameter(tb));
                c.reverse();
                (ra, rb)
            }
        };
        // (Where it is the edge: through the traced middle, not another stretch of it.)
        let (lo, hi) = range;
        let near_middle = c.point(nearest_on_curve(middle, &c, lo, hi).parameter).distance(middle);
        if near_middle <= 1e-6 * scale {
            return Some((c, lo, hi));
        }
    }
    None
}

/// The circle about the axis of `curve` (a circle) through `points` (at the old circle's
/// parameters `params`), if they all lie at one height along it and one distance from it;
/// its X axis is the old circle's, so that points keep their angles, or turned half round
/// where every point has crossed the axis (a bend's offset turned inside out).
fn coaxial_circle(curve: &Curve, points: &[Point], params: &[f64]) -> Option<crate::geometry::curve::Circle> {
    let Curve::Circle(c) = curve else { return None };
    let frame = c.frame();
    let (o, z) = (frame.origin(), Vector::from(frame.z()));
    let (heights, radii): (Vec<f64>, Vec<f64>) = points
        .iter()
        .map(|&p| {
            let v = p - o;
            let h = v.dot(z);
            (h, (v - z * h).length())
        })
        .unzip();
    let size = c.radius().max(radii[0]).max(1e-300);
    let tol = 1e-9 * (size + heights[0].abs());
    let same = |xs: &[f64]| xs.iter().all(|x| (x - xs[0]).abs() <= tol);
    if !(radii[0] > tol) || !same(&heights) || !same(&radii) {
        return None;
    }
    let keeps_angles = |circle: &crate::geometry::curve::Circle| points.iter().zip(params).all(|(&p, &t)| circle.point(t).distance(p) <= 1e-6 * size);
    for x in [frame.x(), -frame.x()] {
        let circle = crate::geometry::curve::Circle::new(crate::math::Frame::new(o + z * heights[0], frame.z(), x), radii[0]);
        if keeps_angles(&circle) {
            return Some(circle);
        }
    }
    None
}

fn segment2(a: Point2, b: Point2, t0: f64, t1: f64) -> Curve2 {
    Curve2::BSpline(BSplineCurve2::new(vec![a, b], vec![t0, t1], vec![2, 2], 1))
}

/// The point where two surfaces meet in the plane through `p` across `d`, by Newton steps on
/// their parameters from `a` and `b`; `None` if they do not cross there (tangent surfaces).
fn intersect(s1: &Surface, s2: &Surface, a: Point2, b: Point2, p: Point, d: Vector) -> Option<(Point, Point2, Point2)> {
    let (mut z1, mut z2) = (a, b);
    // Tangent along the edge: no crossing to find.
    let (_, du1, dv1) = s1.d1(a.x, a.y);
    let (_, du2, dv2) = s2.d1(b.x, b.y);
    let (n1, n2) = (du1.cross(dv1), du2.cross(dv2));
    if n1.cross(n2).length() <= 1e-9 * n1.length() * n2.length() {
        return None;
    }
    for _ in 0..50 {
        let (x1, u1, v1) = s1.d1(z1.x, z1.y);
        let (x2, u2, v2) = s2.d1(z2.x, z2.y);
        let f = x1 - x2;
        let g = (x1 - p).dot(d);
        // Jacobian columns: ∂/∂u1, ∂/∂v1, ∂/∂u2, ∂/∂v2 of (f, g).
        let jac = [
            [u1.x, v1.x, -u2.x, -v2.x],
            [u1.y, v1.y, -u2.y, -v2.y],
            [u1.z, v1.z, -u2.z, -v2.z],
            [u1.dot(d), v1.dot(d), 0.0, 0.0],
        ];
        let step = solve4(jac, [-f.x, -f.y, -f.z, -g])?;
        z1 = Point2::new(z1.x + step[0], z1.y + step[1]);
        z2 = Point2::new(z2.x + step[2], z2.y + step[3]);
        if step.iter().map(|s| s.abs()).sum::<f64>() <= 1e-14 * (1.0 + z1.x.abs() + z1.y.abs() + z2.x.abs() + z2.y.abs()) {
            break;
        }
    }
    let x = s1.point(z1.x, z1.y);
    (x.distance(s2.point(z2.x, z2.y)) <= 1e-7 * (1.0 + x.distance(p))).then_some((x, z1, z2))
}

/// Gaussian elimination with partial pivoting.
fn solve4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for col in 0..4 {
        let pivot = (col..4).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[pivot][col].abs() <= 1e-300 {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        for row in col + 1..4 {
            let f = a[row][col] / a[col][col];
            for k in col..4 {
                a[row][k] -= f * a[col][k];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = [0.0; 4];
    for row in (0..4).rev() {
        let mut s = b[row];
        for k in row + 1..4 {
            s -= a[row][k] * x[k];
        }
        x[row] = s / a[row][row];
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives::{Cone, Cuboid, Cylinder};
    use crate::properties::volume;

    fn valid(model: &Model, s: Shape) {
        let problems: Vec<String> = crate::validity::check(model, s).errors().map(|p| p.description.clone()).collect();
        assert!(problems.is_empty(), "{problems:?}");
    }

    /// An L-shaped prism whose top is two faces side by side on one plane (OCCT's offset
    /// shape_type_i_c_multi A1): moved by different distances, they are joined by a step;
    /// with the rest moved too, the higher face's prism stands on its moved face, as wide.
    /// OCCT's values and face counts.
    #[test]
    fn faces_side_by_side_moved_apart_are_joined_by_a_step() {
        for (all, right, left, area, vol, faces) in [(0.0, 1.0, 2.0, 470.0, 650.0, 8), (1.0, 2.0, 3.0, 708.0, 1224.0, 8), (2.0, 0.0, 1.0, 826.0, 1470.0, 8)] {
            let mut model = Model::new();
            let pts = [(0.0, 0.0, 0.0), (10.0, 0.0, 0.0), (10.0, 0.0, 5.0), (5.0, 0.0, 5.0), (0.0, 0.0, 5.0)].map(|(x, y, z)| Point::new(x, y, z));
            let edges: Vec<Shape> = (0..5).map(|i| crate::make::edge_between(&mut model, pts[i], pts[(i + 1) % 5]).unwrap()).collect();
            let wire = crate::make::wire(&mut model, &edges).unwrap();
            let face = crate::make::planar_face(&mut model, wire).unwrap();
            let prism = crate::sweep::extrude(&mut model, face, Vector::new(0.0, 10.0, 0.0)).unwrap().shape;
            let tops: Vec<(Shape, f64)> = model
                .unique_subshapes(prism, NodeKind::Face)
                .into_iter()
                .filter_map(|f| {
                    let b = crate::properties::bounding_box(&model, f);
                    ((b.min.z - 5.0).abs() < 1e-3 && (b.max.z - 5.0).abs() < 1e-3).then_some((f, if b.min.x > 4.0 { right } else { left }))
                })
                .collect();
            assert_eq!(tops.len(), 2);
            let moved = shape_with_faces(&mut model, prism, all, &tops, Join::Intersection).unwrap();
            valid(&model, moved);
            let v = volume(&model, moved).mass;
            assert!((v - vol).abs() < 1e-6 * vol, "{v}");
            let a = crate::properties::area(&model, moved).mass;
            assert!((a - area).abs() < 1e-6 * area, "{a}");
            assert_eq!(model.unique_subshapes(moved, NodeKind::Face).len(), faces);
        }
    }

    /// A box in two layers (its sides split at mid-height), the upper halves of two
    /// neighbouring sides moved 3 out: each a step out of its side, and the corner between
    /// them filled along their shared edge only (as OCCT's offset shape_type_i_c_multi B8).
    #[test]
    fn neighbouring_faces_moved_further_fill_the_corner_between_them() {
        let mut model = Model::new();
        let lower = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(10.0, 10.0, 5.0)).build(&mut model).unwrap();
        let upper = Cuboid::from_corners(Point::new(0.0, 0.0, 5.0), Point::new(10.0, 10.0, 10.0)).build(&mut model).unwrap();
        let block = crate::boolean::union(&mut model, lower, upper).unwrap();
        let raised: Vec<(Shape, f64)> = model
            .unique_subshapes(block, NodeKind::Face)
            .into_iter()
            .filter(|&f| {
                let b = crate::properties::bounding_box(&model, f);
                b.min.z > 4.9 && b.max.z > 9.9 && ((b.max.y - b.min.y) < 1e-3 && b.min.y.abs() < 1e-3 || (b.max.x - b.min.x) < 1e-3 && (b.min.x - 10.0).abs() < 1e-3)
            })
            .map(|f| (f, 3.0))
            .collect();
        assert_eq!(raised.len(), 2);
        let moved = shape_with_faces(&mut model, block, 0.0, &raised, Join::Intersection).unwrap();
        valid(&model, moved);
        let v = volume(&model, moved).mass;
        assert!((v - 1345.0).abs() < 1e-6 * 1345.0, "{v}");
    }

    /// A prism of a profile with a notch, offset 3 outwards by intersection: the notch closes
    /// (its slanting face vanishes, its walls' offsets passing through each other). OCCT's
    /// volume (offset shape_type_i_c Y2): the profile's offset, 16 by 13 less a corner 6 by 2,
    /// times the prism's length grown to 16.
    #[test]
    fn an_offset_closing_a_notch() {
        let mut model = Model::new();
        let pts = [(0.0, 0.0), (10.0, 0.0), (10.0, 7.0), (6.0, 7.0), (6.0, 3.0), (5.0, 5.0), (0.0, 5.0)].map(|(x, z)| Point::new(x, 0.0, z));
        let edges: Vec<Shape> = (0..pts.len()).map(|i| crate::make::edge_between(&mut model, pts[i], pts[(i + 1) % pts.len()]).unwrap()).collect();
        let wire = crate::make::wire(&mut model, &edges).unwrap();
        let face = crate::make::planar_face(&mut model, wire).unwrap();
        let prism = crate::sweep::extrude(&mut model, face, Vector::new(0.0, 10.0, 0.0)).unwrap().shape;
        let moved = shape(&mut model, prism, 3.0, Join::Intersection).unwrap();
        valid(&model, moved);
        let v = volume(&model, moved).mass;
        assert!((v - 3136.0).abs() < 1e-6 * 3136.0, "{v}");
    }

    #[test]
    fn a_box_grows_with_rounded_edges() {
        // Joined by arcs, a box grown by r is its Minkowski sum with a ball: faces moved,
        // quarter cylinders along the edges, eighth spheres at the corners.
        let mut model = Model::new();
        let b = Cuboid::new(10.0, 10.0, 10.0).build(&mut model).unwrap();
        let r = 1.0;
        let grown = shape(&mut model, b, r, Join::Arc).unwrap();
        valid(&model, grown);
        let expected = 1000.0 + 600.0 * r + 120.0 * std::f64::consts::PI * r * r / 4.0 + 4.0 / 3.0 * std::f64::consts::PI * r * r * r;
        let v = volume(&model, grown).mass;
        assert!((v - expected).abs() < 1e-6 * expected, "{v} != {expected}");
        assert_eq!(model.unique_subshapes(grown, NodeKind::Face).len(), 6 + 12 + 8);
    }

    #[test]
    fn a_face_moves_by_its_own_distance() {
        // A 10 x 10 x 10 box grown by 1, its top by 2: 12 x 12 x 13.
        let mut model = Model::new();
        let b = Cuboid::new(10.0, 10.0, 10.0).build(&mut model).unwrap();
        let top = model
            .unique_subshapes(b, NodeKind::Face)
            .into_iter()
            .find(|&f| model.unique_subshapes(f, NodeKind::Vertex).iter().all(|&v| model.point(v).z == 10.0))
            .unwrap();
        let grown = shape_with_faces(&mut model, b, 1.0, &[(top, 2.0)], Join::Intersection).unwrap();
        valid(&model, grown);
        assert!((volume(&model, grown).mass - 12.0 * 12.0 * 13.0).abs() < 1e-9);
    }

    #[test]
    fn a_box_grows_and_shrinks_by_its_faces() {
        let mut model = Model::new();
        let b = Cuboid::new(10.0, 20.0, 30.0).build(&mut model).unwrap();
        let out = shape(&mut model, b, 1.0, Join::Intersection).unwrap();
        assert!((volume(&model, out).mass - 12.0 * 22.0 * 32.0).abs() < 1e-6);
        valid(&model, out);
        let inside = shape(&mut model, b, -1.0, Join::Intersection).unwrap();
        assert!((volume(&model, inside).mass - 8.0 * 18.0 * 28.0).abs() < 1e-6);
        // Arc joins agree with intersections where no faces part (a box shrinking).
        let arcs = shape(&mut model, b, -1.0, Join::Arc).unwrap();
        assert!((volume(&model, arcs).mass - 8.0 * 18.0 * 28.0).abs() < 1e-6);
    }

    #[test]
    fn a_cylinder_and_a_cone_offset_outwards() {
        let mut model = Model::new();
        let c = Cylinder::new(5.0, 15.0).build(&mut model).unwrap();
        let out = shape(&mut model, c, 1.0, Join::Intersection).unwrap();
        let expected = std::f64::consts::PI * 36.0 * 17.0;
        assert!((volume(&model, out).mass - expected).abs() < 1e-6 * expected);
        valid(&model, out);
        // A cone grows to a new apex: 2.6 higher (1 / sin of its half angle), its base 1 lower.
        let cone = Cone::new(5.0, 0.0, 12.0).build(&mut model).unwrap();
        let out = shape(&mut model, cone, 1.0, Join::Intersection).unwrap();
        let expected = std::f64::consts::PI / 3.0 * 6.5 * 6.5 * 15.6;
        assert!((volume(&model, out).mass - expected).abs() < 1e-4 * expected, "{}", volume(&model, out).mass);
    }

    #[test]
    fn a_cup_from_a_cylinder() {
        let mut model = Model::new();
        let c = Cylinder::new(5.0, 15.0).build(&mut model).unwrap();
        // The top face (at z = 15) removed, walls 1 thick outside.
        let top = model
            .unique_subshapes(c, NodeKind::Face)
            .into_iter()
            .find(|&f| matches!(model.surface(f), Some(Surface::Plane(p)) if p.origin().z > 10.0))
            .unwrap();
        let cup = thick_solid(&mut model, c, &[top], 1.0, Join::Intersection).unwrap();
        let expected = std::f64::consts::PI * (36.0 * 16.0 - 25.0 * 15.0);
        // Within the interpolation of the traced edges' pcurves.
        assert!((volume(&model, cup).mass - expected).abs() < 1e-5 * expected, "{}", volume(&model, cup).mass);
        valid(&model, cup);
        // Inside: walls 1 thick within the cylinder.
        let inner = thick_solid(&mut model, c, &[top], -1.0, Join::Intersection).unwrap();
        let expected = std::f64::consts::PI * (25.0 * 15.0 - 16.0 * 14.0);
        assert!((volume(&model, inner).mass - expected).abs() < 1e-5 * expected, "{}", volume(&model, inner).mass);
    }

    /// A 2 x 2 x 2 box hollowed with no face removed, its walls 0.5 thick inside: a solid
    /// of two shells, the box's and the cavity's (as OCCT thickens a closed shell).
    #[test]
    fn a_box_hollowed_shut_bounds_a_cavity() {
        let mut model = Model::new();
        let block = Cuboid::new(2.0, 2.0, 2.0).build(&mut model).unwrap();
        let hollow = thick_solid(&mut model, block, &[], -0.5, Join::Intersection).unwrap();
        valid(&model, hollow);
        assert_eq!(model.unique_subshapes(hollow, NodeKind::Shell).len(), 2);
        assert!((volume(&model, hollow).mass - 7.0).abs() < 1e-9, "{}", volume(&model, hollow).mass);
    }

    /// A wavy face (a cubic B-spline on a 13 x 13 grid of poles at sin x · sin y, two waves
    /// each way) offset by 0.3: its new edges lie on the offset surface, along their pcurves,
    /// within their tolerance (traced through samples enough to hold them to it, where 32
    /// leave them 0.03 off).
    #[test]
    fn a_wavy_face_offset_keeps_its_edges_on_it() {
        use crate::geometry::surface::{BSplineSurface, KnotVector};
        use crate::geometry::ParametricCurve;
        let mut model = Model::new();
        let n = 13;
        let poles: Vec<Vec<Point>> = (0..n)
            .map(|i| (0..n).map(|j| {
                let (x, y) = (i as f64 * 4.0 * std::f64::consts::PI / (n - 1) as f64, j as f64 * 4.0 * std::f64::consts::PI / (n - 1) as f64);
                Point::new(x, y, 3.0 * x.sin() * y.sin())
            }).collect())
            .collect();
        let knots = || {
            let inner = n - 3;
            let values: Vec<f64> = (0..=inner).map(|k| k as f64 / inner as f64).collect();
            let mut multiplicities = vec![1; values.len()];
            multiplicities[0] = 4;
            *multiplicities.last_mut().unwrap() = 4;
            KnotVector::new(values, multiplicities, 3)
        };
        let surface = BSplineSurface::try_new(poles, knots(), knots()).unwrap();
        let face = crate::make::face_on_surface(&mut model, Surface::BSpline(surface)).unwrap();
        let moved = shape(&mut model, face, 0.3, Join::Intersection).unwrap();
        let new_face = model.unique_subshapes(moved, NodeKind::Face)[0];
        let offset = model.surface(new_face).unwrap().clone();
        // (Each edge against its pcurve on the face, at the same parameters.)
        for c in model.unique_subshapes(new_face, NodeKind::CoEdge) {
            let id = crate::topology::CoEdgeId::try_from(c.node).unwrap();
            let edge = Shape::from(model[id].edge);
            let Some((curve, first, last)) = model.edge_curve(edge) else { continue };
            let (pcurve, _, _) = model.effective_pcurve(id).unwrap();
            let tolerance = model.tolerance(edge);
            let off = (0..=256)
                .map(|k| first + (last - first) * k as f64 / 256.0)
                .map(|t| {
                    let uv = pcurve.point(t);
                    offset.point(uv.x, uv.y).distance(curve.point(t))
                })
                .fold(0.0, f64::max);
            assert!(off <= tolerance.max(1e-6), "an edge {off} off its face (tolerance {tolerance})");
        }
    }

    /// A teapot's lid: a dome revolved from a spline meeting the axis at an angle, hollowed
    /// 0.3 inwards from its flat underside. The inside's meridian, offset, passes the axis
    /// before the spline's end: the inside closes at a pole where it meets the axis (OCCT's
    /// volume).
    #[test]
    fn a_dome_meeting_its_axis_at_an_angle_hollowed() {
        use crate::geometry::curve::Curve;
        use crate::math::{Axis, Direction, Vector};
        let mut model = Model::new();
        let at = |x: f64, z: f64| Point::new(x, 0.0, z);
        let spline = crate::geometry::fit::interpolate_with_tangents(
            &[at(13.0, 20.3), at(2.0, 24.0), at(4.0, 25.0), at(0.0, 26.0)],
            None,
            &[Some(Vector::new(-1.0, 0.0, 0.3)), None, None, Some(Vector::new(-1.0, 0.0, 0.1))],
            false,
            true,
            1e-6,
        )
        .unwrap();
        let edges = vec![
            crate::make::edge_between(&mut model, at(0.0, 20.0), at(13.0, 20.0)).unwrap(),
            crate::make::edge_between(&mut model, at(13.0, 20.0), at(13.0, 20.3)).unwrap(),
            crate::make::edge_from_curve(&mut model, Curve::BSpline(spline)).unwrap(),
            crate::make::edge_between(&mut model, at(0.0, 26.0), at(0.0, 20.0)).unwrap(),
        ];
        let wire = crate::make::wire(&mut model, &edges).unwrap();
        let profile = crate::make::planar_face(&mut model, wire).unwrap();
        let lid = crate::sweep::revolve(&mut model, profile, Axis::new(Point::ORIGIN, Direction::Z), 2.0 * std::f64::consts::PI).unwrap().shape;
        let underside = model
            .unique_subshapes(lid, NodeKind::Face)
            .into_iter()
            .find(|&f| matches!(model.surface(f), Some(Surface::Plane(p)) if (p.origin().z - 20.0).abs() < 1e-9))
            .unwrap();
        let hollow = thick_solid(&mut model, lid, &[underside], -0.3, Join::Arc).unwrap();
        valid(&model, hollow);
        let v = volume(&model, hollow).mass;
        assert!((v - 197.0377).abs() < 1e-2, "{v}");
    }

    /// An L-shaped block (10 x 10, its arms 4 wide, 3 high) hollowed inwards by 0.6, open at
    /// the top, joined by arcs: the arc about the L's inner corner stands on the floor (as
    /// thick as the arc's radius), not cut down through it (OCCT's volume, 92.3586).
    #[test]
    fn an_l_hollowed_inwards_rounds_its_inner_corner_above_the_floor() {
        use crate::math::Vector;
        let mut model = Model::new();
        let corners = [(0.0, 0.0), (10.0, 0.0), (10.0, 4.0), (4.0, 4.0), (4.0, 10.0), (0.0, 10.0)];
        let edges: Vec<Shape> = (0..6)
            .map(|i| {
                let ((x0, y0), (x1, y1)) = (corners[i], corners[(i + 1) % 6]);
                crate::make::edge_between(&mut model, Point::new(x0, y0, 0.0), Point::new(x1, y1, 0.0)).unwrap()
            })
            .collect();
        let wire = crate::make::wire(&mut model, &edges).unwrap();
        let face = crate::make::planar_face(&mut model, wire).unwrap();
        let block = crate::sweep::extrude(&mut model, face, Vector::new(0.0, 0.0, 3.0)).unwrap().shape;
        let top = model
            .unique_subshapes(block, NodeKind::Face)
            .into_iter()
            .find(|&f| matches!(model.surface(f), Some(Surface::Plane(p)) if (p.origin().z - 3.0).abs() < 1e-9))
            .unwrap();
        let hollow = thick_solid(&mut model, block, &[top], -0.6, Join::Arc).unwrap();
        valid(&model, hollow);
        let v = volume(&model, hollow).mass;
        assert!((v - 92.3586).abs() < 1e-3, "{v}");
    }

    /// An L-prism, arms w × t and t × d, height h, grown by s with rounded joins: the points
    /// within s of it, the union of its two arms grown by s, each a box rounded by s all round
    /// (`abc + 2s(ab + bc + ca) + πs²(a + b + c) + 4πs³/3`), less their common part, the corner
    /// column t × t grown by s with the square corners k = 1 − π/4 of s² it lacks outside
    /// the concave edge (and those of its ends' corners, 4ks³/3). Over the concave edge's
    /// ends the rounds of the top's two edges there meet in a mitre: there each point lies
    /// nearest one of the two edges, unlike a ball rolling in the grown solid, which swings
    /// round the edge (the fillets' horn torus).
    #[test]
    fn an_l_prism_grown_with_rounds_mitres_them_over_its_concave_edge() {
        let (w, t, d, h, s) = (6.5, 2.7, 7.25, 3.1, 1.3);
        let mut model = Model::new();
        let l = prism(&mut model, &[(0.0, 0.0), (w, 0.0), (w, t), (t, t), (t, d), (0.0, d)], h);
        let grown = shape(&mut model, l, s, Join::Arc).unwrap();
        valid(&model, grown);
        use std::f64::consts::PI;
        let block =|a: f64, b: f64, c: f64| a * b * c + 2.0 * s * (a * b + b * c + c * a) + PI * s * s * (a + b + c) + 4.0 / 3.0 * PI * s.powi(3);
        let k = 1.0 - PI / 4.0;
        let want = block(w, t, h) + block(t, d, h) - block(t, t, h) - k * (h * s * s + 4.0 / 3.0 * s.powi(3));
        let v = volume(&model, grown).mass;
        assert!((v - want).abs() < 1e-9 * want, "{v} against {want}");
    }

    /// A block's outline extruded (its corners in order), 3 high.
    fn prism(model: &mut Model, corners: &[(f64, f64)], h: f64) -> Shape {
        use crate::math::Vector;
        let n = corners.len();
        let edges: Vec<Shape> = (0..n)
            .map(|i| {
                let ((x0, y0), (x1, y1)) = (corners[i], corners[(i + 1) % n]);
                crate::make::edge_between(model, Point::new(x0, y0, 0.0), Point::new(x1, y1, 0.0)).unwrap()
            })
            .collect();
        let wire = crate::make::wire(model, &edges).unwrap();
        let face = crate::make::planar_face(model, wire).unwrap();
        crate::sweep::extrude(model, face, Vector::new(0.0, 0.0, h)).unwrap().shape
    }

    /// The face of `solid` on the plane `z = h`.
    fn face_at_height(model: &Model, solid: Shape, h: f64) -> Shape {
        model
            .unique_subshapes(solid, NodeKind::Face)
            .into_iter()
            .find(|&f| matches!(model.surface(f), Some(Surface::Plane(p)) if (p.origin().z - h).abs() < 1e-9 && p.normal().z().abs() > 0.999))
            .unwrap()
    }

    /// A block (11.68 x 14, 2.25 high) with tabs on two sides, 1.05 wide and sticking out
    /// 1.16, hollowed inwards by 0.6, open at the top: the tabs' walls, moved, pass through
    /// one another, so the tabs stay solid; the arcs about their inner corners still reach
    /// into their mouths (OCCT's volume, 151.7534, and faces).
    #[test]
    fn tabs_narrower_than_twice_the_wall_stay_solid_when_hollowed() {
        let mut model = Model::new();
        let (a, b, c, d, e) = (5.84, 7.0, 7.0, 4.125, 5.175);
        let corners = [(-a, -b), (a, -b), (a, d), (c, d), (c, e), (a, e), (a, b), (-a, b), (-a, e), (-c, e), (-c, d), (-a, d)];
        let block = prism(&mut model, &corners, 2.25);
        let top = face_at_height(&model, block, 2.25);
        let hollow = thick_solid(&mut model, block, &[top], -0.6, Join::Arc).unwrap();
        valid(&model, hollow);
        let v = volume(&model, hollow).mass;
        assert!((v - 151.7534).abs() < 1e-3, "{v}");
        assert_eq!(model.unique_subshapes(hollow, NodeKind::Face).len(), 25);
    }

    /// A 10 x 10 x 3 block, its upright edges rounded by 0.5, hollowed inwards by 0.6 (open
    /// at the bottom): the rounded corners' offsets pass through their axes, and the
    /// cavity's corners are sharp, where the flat walls' offsets meet (OCCT's volume,
    /// 113.5002, and faces).
    #[test]
    fn corners_rounded_less_than_the_wall_are_sharp_inside_when_hollowed() {
        let mut model = Model::new();
        let block = prism(&mut model, &[(-5.0, -5.0), (5.0, -5.0), (5.0, 5.0), (-5.0, 5.0)], 3.0);
        let upright: Vec<Shape> = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                (model.point(a).z - model.point(b).z).abs() > 1.0
            })
            .collect();
        let rounded = crate::blend::fillet(&mut model, block, &upright, 0.5).unwrap();
        let bottom = face_at_height(&model, rounded, 0.0);
        let hollow = thick_solid(&mut model, rounded, &[bottom], -0.6, Join::Arc).unwrap();
        valid(&model, hollow);
        let v = volume(&model, hollow).mass;
        assert!((v - 113.5002).abs() < 1e-3, "{v}");
        assert_eq!(model.unique_subshapes(hollow, NodeKind::Face).len(), 15);
    }

    /// A connector's body (a box with a stopper, a platform cut away, pin holes, handle
    /// pockets and cable holes, their roofs cut off) grown by 0.1, joined by arcs: walls of
    /// its slots and pockets lie in one plane facing opposite ways, and their offsets cross
    /// (OCCT's growth, 146.0900).
    #[test]
    fn a_body_with_walls_in_one_plane_facing_apart_grows_by_its_distance() {
        let mut model = Model::new();
        let body = crate::io::brep::read(&mut model, &mut include_str!("tests/connector_body.brep").as_bytes()).unwrap();
        let before = volume(&model, body).mass;
        let grown = shape(&mut model, body, 0.1, Join::Arc).unwrap();
        valid(&model, grown);
        let v = volume(&model, grown).mass - before;
        assert!((v - 146.0900).abs() < 1e-3, "{v}");
    }

    /// A plate 4.45 thick (a case's outline with bumps narrower than its walls), hollowed 3
    /// inside, open at both its flat faces and four side faces in a row near x = 0: the side
    /// faces between two removed ones are left as they are, their rims (the face with
    /// itself cut out) bound nothing, and the flat faces' rims run along themselves there.
    /// A wall open at one side (OCCT: 4279.7876, 32 faces).
    #[test]
    fn a_wall_open_along_side_faces_in_a_row_keeps_no_rims_there() {
        let mut model = Model::new();
        let plate = crate::io::brep::read(&mut model, &mut include_str!("tests/open_sided_plate.brep").as_bytes()).unwrap();
        let removed: Vec<Shape> = model
            .unique_subshapes(plate, NodeKind::Face)
            .into_iter()
            .filter(|&f| {
                let c = crate::properties::area(&model, f).center_of_mass;
                (c.z - 2.225).abs() > 1.0 || (c.x < 6.2 && c.y > -34.0 && c.y < 36.0)
            })
            .collect();
        assert_eq!(removed.len(), 6);
        let wall = thick_solid(&mut model, plate, &removed, -3.0, Join::Intersection).unwrap();
        valid(&model, wall);
        let v = volume(&model, wall).mass;
        assert!((v - 4279.7876).abs() < 1e-2, "{v}");
        assert_eq!(model.unique_subshapes(wall, NodeKind::Face).len(), 32);
    }

    /// A 60 x 40 x 20 block with a lip on its back wall, a cone narrowing from radius 6 at
    /// the top to 3 at 3 below it, its axis 3 inside the wall, hollowed inwards by 3, open at
    /// the top: the cone's offset passes its apex, and the sheet closes there. (Off OCCT's
    /// volume, 16807.0103, by 3.05: the pipe about the cone's edge on the wall, of a radius
    /// above that edge's at its vertex, folds on itself, and kentron's cavity keeps the
    /// sharp corner there that OCCT's rounds.)
    #[test]
    fn a_lip_narrowing_down_a_wall_hollowed_past_its_apex() {
        let mut model = Model::new();
        let block = prism(&mut model, &[(-30.0, -20.0), (30.0, -20.0), (30.0, 20.0), (-30.0, 20.0)], 20.0);
        let lip = Cone::new(3.0, 6.0, 3.0).with_frame(crate::math::Frame::from_z(Point::new(0.0, 17.0, 17.0), crate::math::Direction::Z)).build(&mut model).unwrap();
        let body = crate::boolean::union(&mut model, block, lip).unwrap();
        let body = crate::unify::unify_same_domain(&mut model, body).unwrap();
        let top = face_at_height(&model, body, 20.0);
        let hollow = thick_solid(&mut model, body, &[top], -3.0, Join::Arc).unwrap();
        valid(&model, hollow);
        let v = volume(&model, hollow).mass;
        assert!((v - 16810.0553).abs() < 1e-2, "{v}");
    }

    /// The plate from (-10, -10, 0) to (10, 10, 4) drilled through by a hole of radius 3 on the
    /// z axis, grown by 4, past the hole's radius: the hole fills, and over each end the grown
    /// face dips in the inner part of a spindle torus (a tube of 4 about the rim, crossing the
    /// axis), whose tube's circles past the axis have negative radii. The closed form: the box
    /// grown, less the two dimples.
    #[test]
    fn a_drilled_plate_grown_past_its_hole_dips_over_it() {
        let mut model = Model::new();
        let plate = crate::primitives::Cuboid::from_corners(Point::new(-10.0, -10.0, 0.0), Point::new(10.0, 10.0, 4.0)).build(&mut model).unwrap();
        let drill = Cylinder::new(3.0, 6.0).with_frame(crate::math::Frame::from_z(Point::new(0.0, 0.0, -1.0), crate::math::Direction::Z)).build(&mut model).unwrap();
        let drilled = crate::boolean::difference(&mut model, plate, drill).unwrap();
        let grown = shape(&mut model, drilled, 4.0, Join::Arc).unwrap();
        valid(&model, grown);
        let (a, b, c, rho, d) = (20.0f64, 20.0f64, 4.0f64, 3.0f64, 4.0f64);
        let q = (d * d - rho * rho).sqrt();
        let pi = std::f64::consts::PI;
        let v0 = a * b * c + 2.0 * (a * b + b * c + c * a) * d + pi * (a + b + c) * d * d + 4.0 * pi * d.powi(3) / 3.0;
        let dimple = 2.0 * pi * (d * rho * rho / 2.0 - rho / 2.0 * (rho * q + d * d * (rho / d).asin()) + (d.powi(3) - q.powi(3)) / 3.0);
        let v = volume(&model, grown).mass;
        assert!((v - (v0 - 2.0 * dimple)).abs() < 1e-6 * v, "{v}");
    }

    /// A quarter ellipse (15 along x, 10 along z) from (15, 0, 0) up to the axis at (0, 0, 10),
    /// closed by a polyline down the axis, out along z = −10 and back, turned 270° about z,
    /// shelled outwards by 1, open at its two side planes, joined by intersection (OCCT's
    /// offset faces_type_i F4): the ellipsoidal face's offset, the revolution of the ellipse's
    /// parallel curve, ends on the axis at z = 11, where the side planes meet it.
    #[test]
    fn a_revolved_quarter_ellipse_shelled_open_at_its_sides() {
        use crate::geometry::curve::Ellipse;
        let mut model = Model::new();
        let frame = crate::math::Frame::new(Point::ORIGIN, -crate::math::Direction::Y, crate::math::Direction::X);
        let quarter = crate::make::edge_from_curve_range(&mut model, Curve::Ellipse(Ellipse::new(frame, 15.0, 10.0)), 0.0, std::f64::consts::FRAC_PI_2).unwrap();
        let points = [(0.0, 10.0), (0.0, -10.0), (25.0, -10.0), (15.0, 0.0)].map(|(x, z)| Point::new(x, 0.0, z));
        let mut edges = vec![quarter];
        edges.extend((0..3).map(|i| crate::make::edge_between(&mut model, points[i], points[i + 1]).unwrap()));
        let wire = crate::make::wire(&mut model, &edges).unwrap();
        let section = crate::make::planar_face(&mut model, wire).unwrap();
        let solid = crate::sweep::revolve(&mut model, section, crate::math::Axis::Z, 1.5 * std::f64::consts::PI).unwrap().shape;
        let sides: Vec<Shape> = model
            .unique_subshapes(solid, NodeKind::Face)
            .into_iter()
            .filter(|&f| {
                let b = crate::properties::bounding_box(&model, f);
                matches!(model.surface(f), Some(Surface::Plane(_))) && (b.max.z - b.min.z) > 15.0
            })
            .collect();
        assert_eq!(sides.len(), 2);
        let walls = thick_solid(&mut model, solid, &sides, 1.0, Join::Intersection).unwrap();
        valid(&model, walls);
        let v = volume(&model, walls).mass;
        assert!((v - 3992.995).abs() < 1e-3, "{v}");
    }

    /// The solid oblate spheroid (x² + y²)/36 + z²/9 ≤ 1: the half ellipse x ≥ 0 (its
    /// parameters from −π/2 to π/2, across the ellipse's origin) closed by the axis and
    /// turned a whole turn about z.
    fn oblate_spheroid(model: &mut Model) -> Shape {
        use crate::geometry::curve::Ellipse;
        let frame = crate::math::Frame::new(Point::ORIGIN, -crate::math::Direction::Y, crate::math::Direction::X);
        let half = crate::make::edge_from_curve_range(model, Curve::Ellipse(Ellipse::new(frame, 6.0, 3.0)), -std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2).unwrap();
        let axis = crate::make::edge_between(model, Point::new(0.0, 0.0, 3.0), Point::new(0.0, 0.0, -3.0)).unwrap();
        let wire = crate::make::wire(model, &[half, axis]).unwrap();
        let section = crate::make::planar_face(model, wire).unwrap();
        crate::sweep::revolve(model, section, crate::math::Axis::Z, std::f64::consts::TAU).unwrap().shape
    }

    /// The volume of `shape` written to STEP and read back.
    fn volume_through_step(model: &Model, shape: Shape) -> f64 {
        let mut text = Vec::new();
        crate::io::step::write(model, shape, "offset", None, &mut text).unwrap();
        let mut read = Model::new();
        let back = crate::io::step::read(&mut read, &mut &text[..]).unwrap();
        valid(&read, back);
        volume(&read, back).mass
    }

    /// The spheroid's volume, area and integral of mean curvature (a = 6, c = 3).
    fn oblate_spheroid_measures() -> (f64, f64, f64) {
        let pi = std::f64::consts::PI;
        let r3 = 3.0f64.sqrt();
        (144.0 * pi, 72.0 * pi + 12.0 * r3 * pi * (2.0 + r3).ln(), 6.0 * pi + 8.0 * r3 * pi * pi / 3.0)
    }

    /// An oblate spheroid grown by 1: one smooth face, the spheroid's surface moved along its
    /// normals (the revolution of the ellipse's parallel curve, which ends on the axis at the
    /// poles), its volume Steiner's polynomial; and the same written to STEP and read back.
    #[test]
    fn an_oblate_spheroid_grown_is_its_parallel_body() {
        let mut model = Model::new();
        let spheroid = oblate_spheroid(&mut model);
        let grown = shape(&mut model, spheroid, 1.0, Join::Arc).unwrap();
        valid(&model, grown);
        let (v, s, m) = oblate_spheroid_measures();
        let expected = v + s + m + 4.0 * std::f64::consts::PI / 3.0;
        let got = volume(&model, grown).mass;
        assert!((got - expected).abs() < 1e-9 * expected, "{got}, not {expected}");
        let read = volume_through_step(&model, grown);
        assert!((read - expected).abs() < 1e-9 * expected, "{read} through STEP, not {expected}");
    }

    /// An oblate spheroid hollowed to a wall 1 thick: the cavity its inner parallel body.
    #[test]
    fn an_oblate_spheroid_hollowed_keeps_its_inner_parallel_body() {
        let mut model = Model::new();
        let spheroid = oblate_spheroid(&mut model);
        let hollow = thick_solid(&mut model, spheroid, &[], -1.0, Join::Arc).unwrap();
        valid(&model, hollow);
        let (_, s, m) = oblate_spheroid_measures();
        let expected = s - m + 4.0 * std::f64::consts::PI / 3.0;
        let got = volume(&model, hollow).mass;
        assert!((got - expected).abs() < 1e-9 * expected, "{got}, not {expected}");
        let read = volume_through_step(&model, hollow);
        assert!((read - expected).abs() < 1e-9 * expected, "{read} through STEP, not {expected}");
    }

    /// A drilled plate (20 × 20 × 4, a hole of radius 3) grown by the hole's radius, and the
    /// same ten times larger: the hole closes onto its axis, which the cell inside the grown
    /// plate has its centre on, exactly as far from the hole's wall as the distance grown, so
    /// that rounding alone decided whether it was kept (it was not, ten times larger, and only
    /// the balls at the corners were left).
    #[test]
    fn a_drilled_plate_grown_by_its_hole_closes_it_at_any_size() {
        for k in [1.0, 10.0] {
            let mut model = Model::new();
            let plate = crate::primitives::Cuboid::from_corners(Point::new(-10.0 * k, -10.0 * k, 0.0), Point::new(10.0 * k, 10.0 * k, 4.0 * k)).build(&mut model).unwrap();
            let drill = Cylinder::new(3.0 * k, 6.0 * k).with_frame(crate::math::Frame::from_z(Point::new(0.0, 0.0, -k), crate::math::Direction::Z)).build(&mut model).unwrap();
            let drilled = crate::boolean::difference(&mut model, plate, drill).unwrap();
            let grown = shape(&mut model, drilled, 3.0 * k, Join::Arc).unwrap();
            valid(&model, grown);
            let (a, b, c, d) = (20.0 * k, 20.0 * k, 4.0 * k, 3.0 * k);
            let pi = std::f64::consts::PI;
            let v0 = a * b * c + 2.0 * (a * b + b * c + c * a) * d + pi * (a + b + c) * d * d + 4.0 * pi * d.powi(3) / 3.0;
            // (The dip over each end of the hole, its radius ρ the distance d.)
            let dimple = 2.0 * pi * (d.powi(3) / 2.0 - d.powi(3) * pi / 4.0 + d.powi(3) / 3.0);
            let v = volume(&model, grown).mass;
            let expected = v0 - 2.0 * dimple;
            assert!((v - expected).abs() < 1e-9 * expected, "{k}: {v}, not {expected}");
        }
    }

    /// The elliptic cylinder x²/100 + y²/4 ≤ 1, 10 high, grown by 1 (more than the ellipse's
    /// least radius of curvature, 0.4): its volume Steiner's polynomial, V + Sd + Md² + 4πd³/3,
    /// to a part in 1e8. (The side's edges with the rims' tubes have fitted pcurves along its
    /// lines of constant height, over which the Gauss rules once ran across many knots: the
    /// volume was 8e-6 short.)
    #[test]
    fn a_flat_elliptic_cylinder_grown_is_its_parallel_body() {
        let mut model = Model::new();
        let rim = crate::make::edge_from_curve(&mut model, Curve::Ellipse(crate::geometry::curve::Ellipse::new(crate::math::Frame::WORLD, 10.0, 2.0))).unwrap();
        let rim = crate::make::wire(&mut model, &[rim]).unwrap();
        let end = crate::make::planar_face(&mut model, rim).unwrap();
        let cylinder = crate::sweep::extrude(&mut model, end, Vector::new(0.0, 0.0, 10.0)).unwrap().shape;
        let grown = shape(&mut model, cylinder, 1.0, Join::Arc).unwrap();
        valid(&model, grown);
        // The perimeter, by the trapezoidal rule (exponentially accurate for a periodic integrand).
        let n = 4096;
        let tau = std::f64::consts::TAU;
        let p = (0..n).map(|i| {
            let t = tau * i as f64 / n as f64;
            (100.0 * t.sin().powi(2) + 4.0 * t.cos().powi(2)).sqrt()
        }).sum::<f64>() * tau / n as f64;
        let (pi, h) = (std::f64::consts::PI, 10.0);
        let (v, s, m) = (20.0 * pi * h, 40.0 * pi + p * h, pi * h + pi * p / 2.0);
        let expected = v + s + m + 4.0 * pi / 3.0;
        let got = volume(&model, grown).mass;
        assert!((got - expected).abs() < 1e-8 * expected, "{got}, not {expected}");
    }

    /// A torus (tube 2 about a circle of radius 4) grown by 2: the grown tube, of radius 4,
    /// just reaches the axis, at the origin, without passing it: the horn torus, one face as
    /// the torus's (not refused as a tube carried across its axis).
    #[test]
    fn a_torus_grown_just_to_its_hole_is_a_horn_torus() {
        let mut model = Model::new();
        let torus = crate::primitives::Torus::new(4.0, 2.0).build(&mut model).unwrap();
        let grown = shape(&mut model, torus, 2.0, Join::Arc).unwrap();
        valid(&model, grown);
        assert_eq!(model.unique_subshapes(grown, NodeKind::Face).len(), 1);
        let pi = std::f64::consts::PI;
        let (v, a) = (volume(&model, grown).mass, crate::properties::area(&model, grown).mass);
        let (volume_expected, area_expected) = (2.0 * pi * pi * 64.0, 4.0 * pi * pi * 16.0);
        assert!((v - volume_expected).abs() < 1e-9 * volume_expected, "{v}, not {volume_expected}");
        assert!((a - area_expected).abs() < 1e-9 * area_expected, "{a}, not {area_expected}");
    }

    /// A torus (tube 2 about a circle of radius 4) grown by 3: the grown tube, of radius 5,
    /// crosses the axis, and the solid is the apple within 5 of the middle circle (not the
    /// self-crossing torus, which would be inside out where it crosses).
    #[test]
    fn a_torus_grown_past_its_hole_is_an_apple() {
        let mut model = Model::new();
        let torus = crate::primitives::Torus::new(4.0, 2.0).build(&mut model).unwrap();
        let grown = shape(&mut model, torus, 3.0, Join::Arc).unwrap();
        valid(&model, grown);
        let (r, s) = (4.0f64, 5.0f64);
        let c = (s * s - r * r).sqrt();
        let phi = (r / s).acos();
        let pi = std::f64::consts::PI;
        let expected = 2.0 * pi * (pi * r * s * s + 2.0 * c.powi(3) / 3.0 - r * (s * s * phi - r * c));
        let v = volume(&model, grown).mass;
        assert!((v - expected).abs() < 1e-6 * expected, "{v}, not {expected}");
    }

    /// A frustum (radius 6 at z = 0 to 3 at z = 4) shelled 2.7 inwards, open at its top: the
    /// moved side closes to its apex at z = 3.5, below the top, so the cavity is the cone from
    /// the moved base (z = 2.7, radius 0.6) to that apex, sealed, and the top stays.
    #[test]
    fn a_frustum_shelled_past_its_apex_is_sealed_below_its_opening() {
        let mut model = Model::new();
        let frustum = Cone::new(6.0, 3.0, 4.0).build(&mut model).unwrap();
        let top = face_at_height(&model, frustum, 4.0);
        let hollow = thick_solid(&mut model, frustum, &[top], -2.7, Join::Arc).unwrap();
        valid(&model, hollow);
        let pi = std::f64::consts::PI;
        let expected = pi * 4.0 * (36.0 + 18.0 + 9.0) / 3.0 - pi * 0.36 * 0.8 / 3.0;
        let v = volume(&model, hollow).mass;
        assert!((v - expected).abs() < 1e-6 * expected, "{v}, not {expected}");
    }

    /// The frustum bored through by a hole of radius 1, shelled 1 inwards, open at its top:
    /// the moved side and bore meet at z = 11/3, below the top, and the cavity is the ring of
    /// section (2, 1), (4, 1), (2, 11/3), sealed.
    #[test]
    fn a_bored_frustum_shelled_inwards_is_sealed_below_its_opening() {
        let mut model = Model::new();
        let frustum = Cone::new(6.0, 3.0, 4.0).build(&mut model).unwrap();
        let drill = Cylinder::new(1.0, 6.0).with_frame(crate::math::Frame::from_z(Point::new(0.0, 0.0, -1.0), crate::math::Direction::Z)).build(&mut model).unwrap();
        let bored = crate::boolean::difference(&mut model, frustum, drill).unwrap();
        let top = face_at_height(&model, bored, 4.0);
        let hollow = thick_solid(&mut model, bored, &[top], -1.0, Join::Arc).unwrap();
        valid(&model, hollow);
        let expected = 592.0 * std::f64::consts::PI / 9.0;
        let v = volume(&model, hollow).mass;
        assert!((v - expected).abs() < 1e-6 * expected, "{v}, not {expected}");
    }

    /// The planar face of `solid` on the plane `x = x0` (`axis` 0) or `y = x0` (`axis` 1).
    fn face_across(model: &Model, solid: Shape, axis: usize, x0: f64) -> Shape {
        model
            .unique_subshapes(solid, NodeKind::Face)
            .into_iter()
            .find(|&f| {
                let b = crate::properties::bounding_box(model, f);
                let (lo, hi) = if axis == 0 { (b.min.x, b.max.x) } else { (b.min.y, b.max.y) };
                (lo - x0).abs() < 1e-6 && (hi - x0).abs() < 1e-6
            })
            .unwrap()
    }

    /// A slot's wall pushed across to the other wall closes the slot, its floor shrinking to
    /// nothing and dropping out: the block it was cut from, `w·h·t`. (Walls at positions
    /// whose difference is not exact in floating point, so that the floor's ends shrink to
    /// rounding, not to zero.)
    #[test]
    fn a_slot_wall_pushed_across_closes_the_slot() {
        let (w, h, floor, a, b, t) = (7.375903186017899, 6.016471622972029, 3.1669941383830826, 1.9010966447304922, 5.481541705286095, 4.0);
        let mut model = Model::new();
        let slotted = prism(&mut model, &[(0.0, 0.0), (w, 0.0), (w, h), (b, h), (b, floor), (a, floor), (a, h), (0.0, h)], t);
        let wall = face_across(&model, slotted, 0, a);
        let closed = shape_with_faces(&mut model, slotted, 0.0, &[(wall, b - a)], Join::Intersection).unwrap();
        valid(&model, closed);
        let v = volume(&model, closed).mass;
        assert!((v - w * h * t).abs() < 1e-6 * w * h * t, "{v}");
    }

    /// A step's lower top pushed up level with the higher one: the riser between them
    /// shrinks to nothing and drops out, leaving the block `w·high·t`; and the higher top
    /// pulled down level with the lower, `w·low·t`.
    #[test]
    fn a_step_pushed_level_leaves_a_block() {
        let (w, s, low, high, t) = (9.37216, 4.118327, 1.7330172, 6.20943119, 3.5);
        for (at, d, want) in [(low, high - low, w * high * t), (high, low - high, w * low * t)] {
            let mut model = Model::new();
            let stepped = prism(&mut model, &[(0.0, 0.0), (w, 0.0), (w, low), (s, low), (s, high), (0.0, high)], t);
            let top = face_across(&model, stepped, 1, at);
            let level = shape_with_faces(&mut model, stepped, 0.0, &[(top, d)], Join::Intersection).unwrap();
            valid(&model, level);
            let v = volume(&model, level).mass;
            assert!((v - want).abs() < 1e-6 * want, "{v}, not {want}");
        }
    }

    /// A box 6 x 4 x 3 hollowed inwards, open at the top: walls `t` thick leave the cavity
    /// (6 − 2t)(4 − 2t)(3 − t); at t past 2 the side walls pass through each other, and past 3
    /// every wall passes the one across: refused. So it is just past 2, the side walls' faces
    /// all but meeting, and, of a box 10 x 8 x 3, just past 3, the floor just past the opening.
    #[test]
    fn a_shell_as_thick_as_the_part_is_refused() {
        for (t, fits) in [(1.0, true), (1.9, true), (2.5, false), (3.5, false)] {
            let mut model = Model::new();
            let b = Cuboid::new(6.0, 4.0, 3.0).build(&mut model).unwrap();
            let top = model.unique_subshapes(b, NodeKind::Face).into_iter().find(|&f| crate::properties::bounding_box(&model, f).min.z > 2.999).unwrap();
            let result = thick_solid(&mut model, b, &[top], -t, Join::Intersection);
            assert_eq!(result.is_ok(), fits, "{t}: {result:?}");
            if let Ok(r) = result {
                valid(&model, r);
                let expected = 72.0 - (6.0 - 2.0 * t) * (4.0 - 2.0 * t) * (3.0 - t);
                let v = volume(&model, r).mass;
                assert!((v - expected).abs() < 1e-6 * expected, "{t}: {v}, not {expected}");
            }
        }
        for (size, t) in [([6.0, 4.0, 3.0], 2.0001), ([10.0, 8.0, 3.0], 3.0001)] {
            let mut model = Model::new();
            let b = Cuboid::new(size[0], size[1], size[2]).build(&mut model).unwrap();
            let top = model.unique_subshapes(b, NodeKind::Face).into_iter().find(|&f| crate::properties::bounding_box(&model, f).min.z > 2.999).unwrap();
            let result = thick_solid(&mut model, b, &[top], -t, Join::Intersection);
            assert!(result.is_err(), "{t}: {result:?}");
        }
    }

    /// A step, its lower top 1 up and its upper 4 up (an L-shaped prism 3 deep, 10 x 3), the
    /// lower top (2 wide) raised: short of the upper top the step rises (by 2 x 3 a unit); past
    /// it, refused, as is the box's top pushed down through its bottom.
    #[test]
    fn a_face_moved_past_the_face_it_meets_is_refused() {
        for (d, fits) in [(1.0, true), (2.5, true), (3.5, false)] {
            let mut model = Model::new();
            let p: Vec<Point> = [(0.0, 0.0), (4.0, 0.0), (4.0, 1.0), (2.0, 1.0), (2.0, 4.0), (0.0, 4.0)].iter().map(|&(x, z)| Point::new(x, 0.0, z)).collect();
            let edges: Vec<Shape> = (0..p.len()).map(|i| crate::make::edge_between(&mut model, p[i], p[(i + 1) % p.len()]).unwrap()).collect();
            let wire = crate::make::wire(&mut model, &edges).unwrap();
            let face = crate::make::planar_face(&mut model, wire).unwrap();
            let step = crate::sweep::extrude(&mut model, face, Vector::new(0.0, -3.0, 0.0)).unwrap().shape;
            let lower = model.unique_subshapes(step, NodeKind::Face).into_iter().find(|&f| {
                let b = crate::properties::bounding_box(&model, f);
                (b.min.z - 1.0).abs() < 1e-6 && (b.max.z - 1.0).abs() < 1e-6 && b.min.x > 1.9
            }).unwrap();
            let result = shape_with_faces(&mut model, step, 0.0, &[(lower, d)], Join::Intersection);
            assert_eq!(result.is_ok(), fits, "{d}: {result:?}");
            if let Ok(r) = result {
                valid(&model, r);
                let expected = 3.0 * (4.0 * 1.0 + 2.0 * 3.0) + 2.0 * 3.0 * d;
                let v = volume(&model, r).mass;
                assert!((v - expected).abs() < 1e-6 * expected, "{d}: {v}, not {expected}");
            }
        }
        let mut model = Model::new();
        let b = Cuboid::new(2.0, 2.0, 2.0).build(&mut model).unwrap();
        let top = model.unique_subshapes(b, NodeKind::Face).into_iter().find(|&f| crate::properties::bounding_box(&model, f).min.z > 1.999).unwrap();
        assert!(shape_with_faces(&mut model, b, 0.0, &[(top, -2.5)], Join::Intersection).is_err());
    }
    /// A plate drilled through by two holes, both walls offset into the plate until the holes
    /// overlap: the plate less the union of the two wider holes, one opening, the parts of
    /// each wall inside the other hole gone.
    #[test]
    fn two_holes_widened_until_they_merge() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(40.0, 30.0, 8.0)).build(&mut model).unwrap();
        let mut plate = block;
        for x in [15.0, 25.0] {
            let frame = crate::math::Frame::new(Point::new(x, 15.0, -1.0), crate::math::Direction::Z, crate::math::Direction::X);
            let drill = Cylinder::new(3.0, 10.0).with_frame(frame).build(&mut model).unwrap();
            plate = crate::boolean::difference(&mut model, plate, drill).unwrap();
        }
        let walls: Vec<(Shape, f64)> = model.unique_subshapes(plate, NodeKind::Face).into_iter().filter(|&f| matches!(model.surface(f), Some(Surface::Cylinder(_)))).map(|f| (f, -3.0)).collect();
        assert_eq!(walls.len(), 2);
        let widened = shape_with_faces(&mut model, plate, 0.0, &walls, Join::Intersection).unwrap();
        valid(&model, widened);
        let alpha = (5.0f64 / 6.0).acos();
        let pi = std::f64::consts::PI;
        let union = 72.0 * (pi - alpha) + 10.0 * 11f64.sqrt();
        let v = volume(&model, widened).mass;
        assert!((v - 8.0 * (1200.0 - union)).abs() < 1e-6 * v, "{v}");
        let a = crate::properties::area(&model, widened).mass;
        let expected = 3520.0 + 48.0 * (pi - alpha) - 20.0 * 11f64.sqrt();
        assert!((a - expected).abs() < 1e-6 * a, "{a}");
    }

    /// A cone grown with rounded joins: a ball about its apex, meeting the moved cone along
    /// the circle where it is tangent.
    #[test]
    fn a_cone_grown_is_rounded_at_its_apex() {
        let (r, h, d) = (3.0f64, 4.0f64, 1.0f64);
        let mut model = Model::new();
        let cone = crate::primitives::Cone::new(r, 0.0, h).build(&mut model).unwrap();
        let grown = shape(&mut model, cone, d, Join::Arc).unwrap();
        valid(&model, grown);
        // (Revolved: the ball's cap past the tangent circle, the frustum between that circle
        // and the base rim's round, and the base moved down with the round below it.)
        let pi = std::f64::consts::PI;
        let (sin, cos) = (r / 5.0, h / 5.0);
        let k = d * (1.0 - sin);
        let cap = pi * k * k * (3.0 * d - k) / 3.0;
        let (wide, narrow) = (r + d * cos, d * cos);
        let frustum = pi * h / 3.0 * (wide * wide + wide * narrow + narrow * narrow);
        // (π(r + √(d² − z²))² from −d up to d·sin.)
        let integral = |z: f64| pi * ((r * r + d * d) * z - z * z * z / 3.0 + r * (z * (d * d - z * z).sqrt() + d * d * (z / d).asin()));
        let expected = cap + frustum + integral(d * sin) - integral(-d);
        let v = volume(&model, grown).mass;
        assert!((v - expected).abs() < 1e-6 * expected, "{v} {expected}");
    }
}
