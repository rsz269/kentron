//! Ref healing: repairs for shapes made elsewhere (read from files) that do not quite
//! hold together.

use crate::error::Result;
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::topo::{AnyId, EdgeId, EdgeUseId, FaceId, Kind, LoopId, LoopRole, Model, Ref, TypedId, VertexId};

/// Settings for [`fix_shape`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FixOptions {
    /// The precision of the fixes: tolerances are at least this.
    pub precision: f64,
    /// Tolerances do not grow beyond this.
    pub max_tolerance: f64,
}

impl Default for FixOptions {
    fn default() -> Self {
        Self { precision: crate::tolerance::LINEAR, max_tolerance: 1.0 }
    }
}

/// Gives the edges of `shape`'s planar faces the pcurves they lack (their curves projected
/// onto the planes), in place; returns how many were added.
pub fn add_plane_pcurves(model: &mut Model, shape: Ref) -> Result<usize> {
    let mut added = 0;
    for f in model.ids_below(shape.id, Kind::Face)? {
        let Some(id) = FaceId::from_any(f) else { continue };
        let surface @ crate::geometry::surface::Surface::Plane(_) = model.face(id)?.surface().clone() else { continue };
        for coedge in loop_uses(model, id) {
            let record = model.edge_use(coedge)?;
            if record.curve2().is_some() {
                continue;
            }
            let Some((curve, first, last)) = edge_curve(model, record.edge()) else { continue };
            let Some(pcurve) = crate::geometry::project::analytic_pcurve(&curve, &surface) else { continue };
            model.set_curve2(coedge, pcurve, (first, last))?;
            added += 1;
        }
    }
    Ok(added)
}

/// Repairs `shape` in place, returning it: the tolerances of its edges cover the distance between
/// their curves and their pcurves on their faces' surfaces, those of vertices their distances from the
/// curves and surfaces they bound, all within `[precision, max_tolerance]`; faces on their
/// own whose loops run the wrong way round are turned round; solids
/// enclosing negative volume are reversed.
pub fn fix_shape(model: &mut Model, shape: Ref, options: &FixOptions) -> Result<Ref> {
    let clamp = |t: f64| t.clamp(options.precision, options.max_tolerance.max(options.precision));
    // Edges: their curves against their pcurves (and their faces' tolerances). The
    // edge uses of each edge, kept for the vertices.
    let mut coedges_of_edge: std::collections::HashMap<EdgeId, Vec<EdgeUseId>> = Default::default();
    for f in model.ids_below(shape.id, Kind::Face)? {
        let Some(id) = FaceId::from_any(f) else { continue };
        let (surface, face_tolerance) = {
            let face = model.face(id)?;
            (face.surface().clone(), face.tolerance())
        };
        for coedge in loop_uses(model, id) {
            let edge = model.edge_use(coedge)?.edge();
            coedges_of_edge.entry(edge).or_default().push(coedge);
            let gap = pcurve_gap(model, coedge, &surface);
            let needed = clamp(gap * (1.0 + 1e-6) + 1e-12).max(face_tolerance);
            if model.edge(edge)?.tolerance() < needed && gap <= options.max_tolerance {
                model.set_edge_tolerance(edge, needed)?;
            }
        }
    }
    // Vertices: the ends of their edges' curves and pcurves.
    for e in model.ids_below(shape.id, Kind::Edge)? {
        let Some(edge_id) = EdgeId::from_any(e) else { continue };
        let (start, end, edge_tolerance) = {
            let edge = model.edge(edge_id)?;
            (edge.start(), edge.end(), edge.tolerance())
        };
        let ends = edge_curve(model, edge_id).map(|(c, first, last)| (c.point(first), c.point(last)));
        for (vertex, at) in [(start, ends.map(|e| e.0)), (end, ends.map(|e| e.1))] {
            let p = model.point(vertex)?;
            let mut needed = edge_tolerance;
            if let Some(q) = at {
                needed = needed.max(p.distance(q) * (1.0 + 1e-6));
            }
            // The pcurves' ends on their surfaces.
            for &coedge in coedges_of_edge.get(&edge_id).into_iter().flatten() {
                let Some(face) = model.edge_use_face(coedge)? else { continue };
                let surface = model.face(face)?.surface();
                let Some((pcurve, first, last)) = model.curve2_of(coedge) else { continue };
                let near = |t: f64| {
                    let uv = pcurve.point(t);
                    surface.point(uv.x, uv.y).distance(p)
                };
                needed = needed.max(near(first).min(near(last)) * (1.0 + 1e-6));
            }
            let needed = clamp(needed);
            if model.vertex(vertex)?.tolerance() < needed {
                model.set_vertex_tolerance(vertex, needed)?;
            }
        }
    }
    // Faces on their own whose loops run the wrong way round in their surfaces' parameters
    // (an outer one clockwise, a hole counter-clockwise): those turned round; and faces with
    // several outer loops (none inside another) split into a face for each, with the holes
    // inside it. (In a shell, a
    // face's edges are shared with its neighbours', running the other way: its loops are
    // left as they are.)
    let mut in_shells: std::collections::HashSet<AnyId> = Default::default();
    for s in model.ids_below(shape.id, Kind::Shell)? {
        in_shells.extend(model.ids_below(s, Kind::Face)?);
    }
    let mut shape = shape;
    for face in model.occurrences(&shape, Kind::Face)? {
        if in_shells.contains(&face.id) {
            continue;
        }
        let Some(pieces) = oriented_loops(model, Ref { reversed: false, ..face })? else { continue };
        // (Turned round in place.)
        if let [piece] = pieces[..] {
            if piece.id == face.id {
                continue;
            }
        }
        let members: Vec<Ref> = pieces.iter().map(|p| Ref { reversed: face.reversed, ..*p }).collect();
        let compound = Ref::to(model.add_compound(&members)?);
        if shape.id == face.id {
            shape = compound;
        } else {
            for parent in model.ids_below(shape.id, Kind::Compound)? {
                let kids = model.children(parent)?;
                for (i, child) in kids.iter().enumerate().rev() {
                    if child.id == face.id {
                        model.remove_child(parent, i)?;
                        model.insert_child(parent, i, Ref { reversed: child.reversed, placement: child.placement, ..compound })?;
                    }
                }
            }
        }
    }
    // Solids inside out: their shells turned round.
    for solid in model.ids_below(shape.id, Kind::Solid)? {
        if crate::properties::volume(model, Ref::to(solid)).mass < 0.0 {
            let kids = model.children(solid)?;
            for (i, shell) in kids.iter().enumerate().filter(|(_, c)| !c.embedded) {
                model.set_child_reversed(solid, i, !shell.reversed)?;
            }
        }
    }
    Ok(shape)
}

/// `face`'s loops turned to run as they should in its surface's parameters (outer loops
/// counter-clockwise, holes clockwise, by how deep each lies inside the others), the face
/// split in a face for each outer loop where it has several. `None` where they all run as
/// they should in one face already, or the loops' areas cannot be told (a loop without
/// pcurves, or running round a period).
fn oriented_loops(model: &mut Model, face: Ref) -> Result<Option<Vec<Ref>>> {
    let Some(id) = FaceId::from_any(face.id) else { return Ok(None) };
    let (surface, tolerance, flipped, loop_ids) = {
        let f = model.face(id)?;
        (f.surface().clone(), f.tolerance(), f.flipped(), f.loops().to_vec())
    };
    let mut loops = Vec::new();
    for &l in &loop_ids {
        let coedges = model.loop_(l)?.uses().to_vec();
        let Some(area) = crate::validity::loop_area_in_parameters(model, &coedges, &surface) else { return Ok(None) };
        // (A face turned against its surface runs its loops the other way round.)
        let area = if flipped { -area } else { area };
        let mut points = Vec::new();
        for &c in &coedges {
            let Some((pcurve, first, last)) = model.curve2_of(c) else { return Ok(None) };
            for i in 0..8 {
                points.push(pcurve.point(first + (last - first) * i as f64 / 8.0));
            }
        }
        loops.push((l, coedges, area, points));
    }
    // How many other loops each lies inside (by a point of its, in their polygons).
    let inside = |p: crate::math::Point2, polygon: &[crate::math::Point2]| crate::math::polygon_contains(polygon, p);
    let depth: Vec<usize> = (0..loops.len()).map(|i| (0..loops.len()).filter(|&j| j != i && inside(loops[i].3[0], &loops[j].3)).count()).collect();
    let outer: Vec<usize> = (0..loops.len()).filter(|&i| depth[i] % 2 == 0).collect();
    let wrong: Vec<bool> = (0..loops.len()).map(|i| (depth[i] % 2 == 0) != (loops[i].2 > 0.0)).collect();
    if outer.len() <= 1 && !wrong.iter().any(|&w| w) {
        return Ok(None);
    }
    if outer.len() <= 1 {
        for (i, (l, ..)) in loops.iter().enumerate() {
            if wrong[i] {
                model.reverse_loop(*l)?;
            }
        }
        return Ok(Some(vec![face]));
    }
    // A face for each outer loop, with the holes just inside it, on the same surface.
    let mut faces = Vec::new();
    for &o in &outer {
        let holes = (0..loops.len()).filter(|&h| depth[h] == depth[o] + 1 && inside(loops[h].3[0], &loops[o].3));
        let mut piece_loops = Vec::new();
        for (k, i) in std::iter::once(o).chain(holes).enumerate() {
            let (_, coedges, ..) = &loops[i];
            let flip = wrong[i];
            let mut fresh = Vec::new();
            for &c in coedges {
                let (edge, reversed) = {
                    let record = model.edge_use(c)?;
                    (record.edge(), record.reversed() != flip)
                };
                let coedge = match model.curve2_of(c) {
                    Some((pcurve, first, last)) => model.add_edge_use_over(edge, reversed, pcurve, (first, last))?,
                    None => model.add_edge_use(edge, reversed, None)?,
                };
                fresh.push(coedge);
            }
            if flip {
                fresh.reverse();
            }
            piece_loops.push(model.add_loop(&fresh, if k == 0 { LoopRole::Outer } else { LoopRole::Inner })?);
        }
        faces.push(Ref::to(model.add_face(surface.clone(), tolerance, flipped, &piece_loops)?));
    }
    Ok(Some(faces))
}

/// The largest distance between an edge use's edge curve and its pcurve on `surface` (at
/// equal parameters, sampled).
fn pcurve_gap(model: &Model, coedge: EdgeUseId, surface: &crate::geometry::surface::Surface) -> f64 {
    let Some((pcurve, first, last)) = model.curve2_of(coedge) else { return 0.0 };
    let Ok(edge) = model.edge_use(coedge).map(|u| u.edge()) else { return 0.0 };
    let Some((curve, _, _)) = edge_curve(model, edge) else { return 0.0 };
    const SAMPLES: usize = 32;
    (0..=SAMPLES)
        .map(|i| {
            let t = first + (last - first) * i as f64 / SAMPLES as f64;
            let uv = pcurve.point(t);
            surface.point(uv.x, uv.y).distance(curve.point(t))
        })
        .fold(0.0, f64::max)
}

/// `pcurve` with its u (or v, if `!along_u`) coordinate set to `at` everywhere (a seam's
/// side).
fn pin(pcurve: &crate::geometry::curve2::Curve2, along_u: bool, at: f64) -> crate::geometry::curve2::Curve2 {
    use crate::geometry::curve2::Curve2;
    match pcurve {
        Curve2::BSpline(b) => {
            let poles = b.poles().iter().map(|p| if along_u { crate::math::Point2::new(at, p.y) } else { crate::math::Point2::new(p.x, at) }).collect();
            let mut c = b.clone();
            for (i, p) in Vec::<crate::math::Point2>::into_iter(poles).enumerate() {
                c.set_pole(i, p);
            }
            Curve2::BSpline(c)
        }
        other => other.clone(),
    }
}

/// Splits the faces of `shape` closed by a seam in two, midway between the seam's two sides
/// (in place; returns `shape`).
pub fn split_closed_faces(model: &mut Model, shape: Ref) -> Result<Ref> {
    Ok(crate::pieces::set4b::split_closed_faces(model, shape)?)
}

/// Splits the faces of `shape` on surfaces of revolution (and cylinders, cones, spheres and
/// tori) into pieces spanning at most `max_angle` (radians) around the axis, in equal parts
/// (in place; returns `shape`).
pub fn split_by_angle(model: &mut Model, shape: Ref, max_angle: f64) -> Result<Ref> {
    use crate::geometry::surface::Surface;
    if !(max_angle > 0.0) {
        return Err(crate::error::Error::InvalidInput("split_by_angle: the angle must be positive".into()));
    }
    for face in model.occurrences(&shape, Kind::Face)? {
        let surface = model.placed_surface(&face)?;
        // (On these surfaces u is the angle around the axis.)
        if !matches!(surface, Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) | Surface::Revolution(_)) {
            continue;
        }
        let Some(id) = FaceId::from_any(face.id) else { continue };
        let (u0, u1, v0, v1) = model.face_uv_bounds(id);
        let span = u1 - u0;
        let parts = (span / max_angle * (1.0 - 1e-12)).ceil();
        if !(parts > 1.0) {
            continue;
        }
        let n = parts as usize;
        let cuts: Vec<crate::divide::Cut> = (1..n).map(|i| crate::divide::Cut::iso(&surface, true, u0 + span * i as f64 / n as f64, v0, v1)).collect();
        crate::divide::divide_face(model, face, &cuts)?;
    }
    Ok(shape)
}

/// The parameters strictly inside `[first, last]` where `curve` is not C1 by its
/// representation: a B-spline's knots of multiplicity at least its degree (a trimmed or
/// offset one's basis'); none for other curves.
pub fn curve_breaks(curve: &crate::geometry::curve::Curve, first: f64, last: f64) -> Vec<f64> {
    use crate::geometry::curve::Curve;
    match curve {
        Curve::Trimmed(t) => curve_breaks(t.basis(), first, last),
        Curve::Offset(o) => curve_breaks(o.basis(), first, last),
        Curve::BSpline(b) => knot_breaks(b.knots(), b.multiplicities(), b.degree(), first, last),
        _ => Vec::new(),
    }
}

/// [`curve_breaks`] of a curve in a surface's parameters.
pub fn curve2_breaks(curve: &crate::geometry::curve2::Curve2, first: f64, last: f64) -> Vec<f64> {
    use crate::geometry::curve2::Curve2;
    match curve {
        Curve2::Trimmed(t) => curve2_breaks(t.basis(), first, last),
        Curve2::Offset(o) => curve2_breaks(o.basis(), first, last),
        Curve2::BSpline(b) => knot_breaks(b.knots(), b.multiplicities(), b.degree(), first, last),
        _ => Vec::new(),
    }
}

/// The u and v parameters strictly inside `[u0, u1] x [v0, v1]` where `surface` is not C1
/// across its iso-lines by its representation: a B-spline's knots of multiplicity at least
/// its degree in that direction (a trimmed or offset one's basis'); none for others.
pub fn surface_breaks(surface: &crate::geometry::surface::Surface, u0: f64, u1: f64, v0: f64, v1: f64) -> (Vec<f64>, Vec<f64>) {
    use crate::geometry::surface::Surface;
    match surface {
        Surface::Trimmed(t) => surface_breaks(t.basis(), u0, u1, v0, v1),
        Surface::Offset(o) => surface_breaks(o.basis(), u0, u1, v0, v1),
        Surface::BSpline(b) => (
            knot_breaks(b.u_knots(), b.u_multiplicities(), b.u_degree(), u0, u1),
            knot_breaks(b.v_knots(), b.v_multiplicities(), b.v_degree(), v0, v1),
        ),
        _ => (Vec::new(), Vec::new()),
    }
}

/// The knots strictly inside `[first, last]` (by more than a relative 1e-9) of multiplicity
/// at least `degree`.
fn knot_breaks(knots: &[f64], multiplicities: &[usize], degree: usize, first: f64, last: f64) -> Vec<f64> {
    let (lo, hi) = (first.min(last), first.max(last));
    let margin = 1e-9 * (hi - lo).abs().max(1e-300);
    knots.iter().zip(multiplicities).filter(|&(&k, &m)| m >= degree.max(1) && k > lo + margin && k < hi - margin).map(|(&k, _)| k).collect()
}

/// Divides the faces and edges of `shape` where their surfaces and curves are not C1 (see
/// [`surface_breaks`], [`curve_breaks`]): faces along those iso-lines, edges at those
/// parameters (in place; returns `shape`, or for a face divided a shell of its pieces).
pub fn split_at_breaks(model: &mut Model, shape: Ref) -> Result<Ref> {
    for face in model.occurrences(&shape, Kind::Face)? {
        let Some(id) = FaceId::from_any(face.id) else { continue };
        let surface = model.face(id)?.surface().clone();
        let (u0, u1, v0, v1) = model.face_uv_bounds(id);
        let (us, vs) = surface_breaks(&surface, u0, u1, v0, v1);
        if us.is_empty() && vs.is_empty() {
            continue;
        }
        let cuts: Vec<crate::divide::Cut> = us
            .iter()
            .map(|&u| crate::divide::Cut::iso(&surface, true, u, v0, v1))
            .chain(vs.iter().map(|&v| crate::divide::Cut::iso(&surface, false, v, u0, u1)))
            .collect();
        let pieces = crate::divide::divide_face(model, face, &cuts)?;
        // (A face on its own, divided: a shell of its pieces.)
        if shape.kind() == Kind::Face && pieces.len() > 1 {
            let shell = shell_of(model, &pieces)?;
            return split_at_breaks(model, shell);
        }
    }
    for e in model.ids_below(shape.id, Kind::Edge)? {
        let Some(edge) = EdgeId::from_any(e) else { continue };
        let Some((curve, first, last)) = edge_curve(model, edge) else { continue };
        let mut breaks = curve_breaks(&curve, first, last);
        // (From the last: the edge split keeps its first part as the edge to split next.)
        breaks.sort_by(|a, b| b.total_cmp(a));
        let tolerance = model.edge(edge)?.tolerance();
        let mut rest = edge;
        for t in breaks {
            let v = model.add_vertex(curve.point(t), tolerance)?;
            let (before, _) = model.split_edge(rest, v, t)?;
            rest = before;
        }
    }
    Ok(shape)
}

/// The surface of revolution an elementary surface is (a cylinder, cone, sphere or torus
/// turned about its axis), parametrized as it is, so that pcurves on it stay as they are;
/// `None` for others (planes).
fn as_revolution(surface: &crate::geometry::surface::Surface) -> Option<crate::geometry::surface::Surface> {
    use crate::geometry::curve::{Circle, Curve, Line};
    use crate::geometry::surface::{RevolutionSurface, Surface};
    use crate::math::{Axis, Direction, Frame, Vector};
    let frame = match surface {
        Surface::Cylinder(c) => *c.frame(),
        Surface::Cone(c) => *c.frame(),
        Surface::Sphere(c) => *c.frame(),
        Surface::Torus(c) => *c.frame(),
        _ => return None,
    };
    let (o, x, y, z) = (frame.origin(), Vector::from(frame.x()), Vector::from(frame.y()), Vector::from(frame.z()));
    // (Turned about the axis from x towards y: about -z where the frame is indirect.)
    let about = if x.cross(y).dot(z) > 0.0 { frame.z() } else { Direction::from_vector(-z) };
    // The meridian at u = 0: in the plane of the axis and x.
    let meridian = match surface {
        Surface::Cylinder(c) => Curve::Line(Line::new(o + x * c.radius(), frame.z())),
        Surface::Cone(c) => {
            let (sin, cos) = c.semi_angle_sin_cos();
            Curve::Line(Line::new(o + x * c.radius(), Direction::from_vector(x * sin + z * cos)))
        }
        // (A circle in the plane of x and the axis, from x towards the axis: its frame's
        // normal x × z.)
        Surface::Sphere(c) => Curve::Circle(Circle::new(Frame::new(o, Direction::from_vector(x.cross(z)), frame.x()), c.radius())),
        Surface::Torus(c) => Curve::Circle(Circle::new(Frame::new(o + x * c.major_radius(), Direction::from_vector(x.cross(z)), frame.x()), c.minor_radius())),
        _ => return None,
    };
    let revolution = Surface::Revolution(RevolutionSurface::new(meridian, Axis::new(o, about)));
    // (Checked: the same points at the same parameters.)
    let size = match surface {
        Surface::Torus(c) => c.major_radius() + c.minor_radius(),
        Surface::Cylinder(c) => c.radius(),
        Surface::Cone(c) => c.radius(),
        Surface::Sphere(c) => c.radius(),
        _ => 1.0,
    }
    .max(1.0);
    let same = [(0.3, 0.2), (1.7, -0.6), (4.0, 0.9), (5.5, 1.3)].iter().all(|&(u, v)| surface.point(u, v).distance(revolution.point(u, v)) <= 1e-9 * size);
    same.then_some(revolution)
}

/// A use of an edge in a face's loop, in the loop's direction of travel.
#[derive(Clone)]
pub(crate) struct LoopUse {
    pub coedge: EdgeUseId,
    pub edge: EdgeId,
    /// The pcurve and its range; the loop runs from `first` to `last` (decreasing if the
    /// use is reversed).
    pub pcurve: crate::geometry::curve2::Curve2,
    pub first: f64,
    pub last: f64,
    pub reversed: bool,
}

impl LoopUse {
    pub(crate) fn at(&self, s: f64) -> crate::math::Point2 {
        self.pcurve.point(self.first + (self.last - self.first) * s)
    }
}

/// The loops of a face as it is used forward (outer first), each a list of edge uses along
/// the loop; `None` if a use has no pcurve or the face is placed.
pub(crate) fn face_loops(model: &Model, face: Ref) -> Option<Vec<Vec<LoopUse>>> {
    if face.placement.is_some() {
        return None;
    }
    let mut loops = Vec::new();
    for &l in model.face(FaceId::from_any(face.id)?).ok()?.loops() {
        let order = model.loop_(l).ok()?.uses();
        let mut uses = Vec::with_capacity(order.len());
        for &coedge in order {
            let record = model.edge_use(coedge).ok()?;
            let reversed = record.reversed();
            let (pcurve, a, b) = model.curve2_of(coedge)?;
            let (first, last) = if reversed { (b, a) } else { (a, b) };
            uses.push(LoopUse { coedge, edge: record.edge(), pcurve, first, last, reversed });
        }
        loops.push(uses);
    }
    Some(loops)
}

/// The parameter box of a use's pcurve (u0, u1, v0, v1), from samples.
fn pcurve_box(u: &LoopUse) -> (f64, f64, f64, f64) {
    let mut b = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..=20 {
        let p = u.at(i as f64 / 20.0);
        b = (b.0.min(p.x), b.1.max(p.x), b.2.min(p.y), b.3.max(p.y));
    }
    b
}

/// Splits `face` of `shape` along its iso-line `u = at` (or `v = at`): when the line crosses
/// the outer loop twice and no hole, two faces replace it in its shells. Returns the faces
/// (the one below `at` first), or the face alone if it is not split.
#[allow(dead_code)]
fn split_face(model: &mut Model, shape: Ref, face: Ref, along_u: bool, at: f64) -> Result<Vec<Ref>> {
    use crate::geometry::curve2::{BSplineCurve2, Curve2};
    use crate::math::Point2;
    let unsplit = Ok(vec![face]);
    let Some(id) = FaceId::from_any(face.id) else { return unsplit };
    let Some(loops) = face_loops(model, face) else { return unsplit };
    let (surface, face_tolerance, flipped) = {
        let f = model.face(id)?;
        (f.surface().clone(), f.tolerance(), f.flipped())
    };
    let coord = |p: Point2| if along_u { p.x } else { p.y };
    let scale = {
        let (u0, u1, v0, v1) = model.face_uv_bounds(id);
        if along_u { u1 - u0 } else { v1 - v0 }.abs().max(1e-300)
    };
    let close = 1e-9 * scale.max(1.0);
    // Crossings of a loop: (use index, fraction along it), where the line passes into the
    // use's interior, or at its end vertex.
    let crossings = |lp: &[LoopUse]| -> Vec<(usize, f64)> {
        let mut out = Vec::new();
        for (i, u) in lp.iter().enumerate() {
            let f = |s: f64| coord(u.at(s)) - at;
            // At its end (the vertex shared with the next use).
            if f(1.0).abs() <= close {
                out.push((i, 1.0));
                continue;
            }
            const N: usize = 32;
            let mut prev = f(0.0);
            for k in 1..=N {
                let s = k as f64 / N as f64;
                let cur = f(s);
                // A sample on the line (not the use's end, taken above).
                if cur.abs() <= close && k < N && prev.abs() > close {
                    out.push((i, s));
                }
                if prev.abs() > close && cur.abs() > close && (prev < 0.0) != (cur < 0.0) {
                    let (mut lo, mut hi, flo) = (s - 1.0 / N as f64, s, prev);
                    for _ in 0..80 {
                        let m = 0.5 * (lo + hi);
                        if (f(m) < 0.0) == (flo < 0.0) { lo = m } else { hi = m }
                    }
                    out.push((i, 0.5 * (lo + hi)));
                }
                prev = cur;
            }
        }
        out
    };
    let outer = crossings(&loops[0]);
    if outer.len() != 2 || loops[1..].iter().any(|lp| !crossings(lp).is_empty()) {
        return unsplit;
    }
    let tolerance = face_tolerance.max(crate::tolerance::LINEAR);
    // The crossings made vertices one at a time (two may be on one edge): an edge crossed
    // inside is split there, the loop read again. A degenerate edge (a pole) is not split in
    // the model: its use is cut in two below.
    let mut pieces: Vec<Piece> = Vec::new();
    let mut cross_at: Vec<(usize, VertexId, Point2)> = Vec::new(); // (piece the crossing ends)
    for _ in 0..4 {
        let Some(loops) = face_loops(model, face) else { return unsplit };
        let outer = crossings(&loops[0]);
        if outer.len() != 2 {
            return unsplit;
        }
        let inside_real_edge = outer.iter().find(|&&(i, s)| s < 1.0 && edge_curve(model, loops[0][i].edge).is_some());
        if let Some(&(i, s)) = inside_real_edge {
            let u = &loops[0][i];
            let t = u.first + (u.last - u.first) * s;
            let (curve, _, _) = edge_curve(model, u.edge).expect("checked");
            let v = model.add_vertex(curve.point(t), model.edge(u.edge)?.tolerance())?;
            model.split_edge(u.edge, v, t)?;
            continue;
        }
        // Every crossing at a vertex or inside a degenerate use: the pieces of the loop.
        for (k, u) in loops[0].iter().enumerate() {
            let (start, end, edge_tolerance) = {
                let e = model.edge(u.edge)?;
                (e.start(), e.end(), e.tolerance())
            };
            let end_vertex = if u.reversed { start } else { end };
            let piece = |first: f64, last: f64, edge: EdgeId| Piece { edge, reversed: u.reversed, pcurve: u.pcurve.clone(), first, last };
            match outer.iter().find(|&&(i, _)| i == k) {
                Some(&(_, s)) if s < 1.0 => {
                    // Inside a degenerate use: two new degenerate edges at its vertex.
                    let t = u.first + (u.last - u.first) * s;
                    let e1 = model.add_edge(end_vertex, end_vertex, None, (u.first.min(t), u.first.max(t)), edge_tolerance)?;
                    let e2 = model.add_edge(end_vertex, end_vertex, None, (t.min(u.last), t.max(u.last)), edge_tolerance)?;
                    pieces.push(piece(u.first, t, e1));
                    cross_at.push((pieces.len() - 1, end_vertex, u.pcurve.point(t)));
                    pieces.push(piece(t, u.last, e2));
                }
                Some(_) => {
                    pieces.push(piece(u.first, u.last, u.edge));
                    cross_at.push((pieces.len() - 1, end_vertex, u.pcurve.point(u.last)));
                }
                None => pieces.push(piece(u.first, u.last, u.edge)),
            }
        }
        break;
    }
    let Some(loops) = face_loops(model, face) else { return unsplit };
    if cross_at.len() != 2 {
        return unsplit;
    }
    // The new edge along the iso-line, from the crossing lower along it to the higher.
    let other = |p: Point2| if along_u { p.y } else { p.x };
    let (low, high) = if other(cross_at[0].2) <= other(cross_at[1].2) { (0, 1) } else { (1, 0) };
    let (a, b) = (other(cross_at[low].2), other(cross_at[high].2));
    if !(b - a > close) {
        return unsplit;
    }
    use crate::geometry::ParametricSurface;
    let iso = if along_u { surface.u_iso(at) } else { surface.v_iso(at) };
    let edge = model.add_edge(cross_at[low].1, cross_at[high].1, Some(iso), (a, b), tolerance)?;
    let point = |s: f64| if along_u { Point2::new(at, s) } else { Point2::new(s, at) };
    let segment = Curve2::BSpline(BSplineCurve2::new(vec![point(a), point(b)], vec![a, b], vec![2, 2], 1));
    // The two loops: from after one crossing round to the other, closed along the new edge
    // (from the crossing the run ends at back to the one it started after).
    let n = pieces.len();
    let (i, j) = (cross_at[0].0, cross_at[1].0);
    let run = |from: usize, to: usize| -> Vec<Piece> {
        let mut out = Vec::new();
        let mut k = (from + 1) % n;
        loop {
            out.push(pieces[k].clone());
            if k == to {
                break;
            }
            k = (k + 1) % n;
        }
        out
    };
    let shells: Vec<AnyId> = model
        .ids_below(shape.id, Kind::Shell)?
        .into_iter()
        .filter(|&s| model.children(s).is_ok_and(|c| c.iter().any(|f| f.id == face.id)))
        .collect();
    let add_loop = |model: &mut Model, pieces: &[Piece], closing: Option<EdgeUseId>, role: LoopRole| -> Result<LoopId> {
        let mut coedges = Vec::with_capacity(pieces.len() + 1);
        for p in pieces {
            coedges.push(model.add_edge_use_over(p.edge, p.reversed, p.pcurve.clone(), (p.first.min(p.last), p.first.max(p.last)))?);
        }
        coedges.extend(closing);
        Ok(model.add_loop(&coedges, role)?)
    };
    let mut new_faces: Vec<FaceId> = Vec::new();
    for (from, to) in [(i, j), (j, i)] {
        let to_is_high = to == cross_at[high].0;
        let closing = model.add_edge_use_over(edge, to_is_high, segment.clone(), (a, b))?;
        let outer = add_loop(model, &run(from, to), Some(closing), LoopRole::Outer)?;
        new_faces.push(model.add_face(surface.clone(), face_tolerance, flipped, &[outer])?);
    }
    // Holes: with the face on their side.
    let first_low = coord(pieces[(i + 1) % n].pcurve.point(0.5 * (pieces[(i + 1) % n].first + pieces[(i + 1) % n].last))) < at;
    for hole in &loops[1..] {
        let low_side = coord(hole[0].at(0.5)) < at;
        let target = if low_side == first_low { new_faces[0] } else { new_faces[1] };
        let hole_pieces: Vec<Piece> = hole.iter().map(|u| Piece { edge: u.edge, reversed: u.reversed, pcurve: u.pcurve.clone(), first: u.first, last: u.last }).collect();
        let l = add_loop(model, &hole_pieces, None, LoopRole::Inner)?;
        let at = model.face(target)?.loops().len();
        model.insert_child(target.into(), at, Ref::to(l))?;
    }
    for shell in shells {
        let kids = model.children(shell)?;
        let Some(k) = kids.iter().position(|f| f.id == face.id) else { continue };
        let used = model.remove_child(shell, k)?;
        for (m, &f) in new_faces.iter().enumerate() {
            model.insert_child(shell, k + m, Ref { id: f.into(), ..used })?;
        }
    }
    if !first_low {
        new_faces.reverse();
    }
    Ok(new_faces.into_iter().map(Ref::to).collect())
}

/// A piece of a loop for a new face: an edge used along (or against) it over part of its
/// pcurve, from `first` to `last` in the direction of travel.
#[derive(Clone)]
struct Piece {
    edge: EdgeId,
    reversed: bool,
    pcurve: crate::geometry::curve2::Curve2,
    first: f64,
    last: f64,
}


/// The curve of edge `e` with its range (unplaced); `None` for a degenerate edge.
fn edge_curve(model: &Model, e: EdgeId) -> Option<(crate::geometry::curve::Curve, f64, f64)> {
    let edge = model.edge(e).ok()?;
    let (a, b) = edge.range();
    Some((edge.curve()?.clone(), a, b))
}

/// A new shell of `faces` (as they are used).
fn shell_of(model: &mut Model, faces: &[Ref]) -> Result<Ref> {
    let children = faces.iter().map(crate::topo::kernel::child_of::<FaceId>).collect::<std::result::Result<Vec<_>, _>>()?;
    Ok(Ref::to(model.add_shell(&children)?))
}

/// Whether face `f` uses edge `e` twice, once each way (a seam).
fn seam_on_face(model: &Model, e: EdgeId, f: FaceId) -> bool {
    let directions: Vec<bool> = loop_uses(model, f).into_iter().filter_map(|u| model.edge_use(u).ok()).filter(|u| u.edge() == e).map(|u| u.reversed()).collect();
    directions.len() == 2 && directions[0] != directions[1]
}

/// The edge uses of face `f`'s loops, loop after loop (its embedded edges left out).
fn loop_uses(model: &Model, f: FaceId) -> Vec<EdgeUseId> {
    let Ok(face) = model.face(f) else { return Vec::new() };
    face.loops().iter().filter_map(|&l| model.loop_(l).ok()).flat_map(|l| l.uses().iter().copied()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn subs(model: &Model, r: Ref, kind: Kind) -> Vec<Ref> {
        model.occurrences(&r, kind).unwrap()
    }

    fn surf(model: &Model, f: Ref) -> Option<&crate::geometry::surface::Surface> {
        model.face(FaceId::from_any(f.id)?).ok().map(|f| f.surface())
    }

    #[test]
    fn a_spline_crossing_itself_loses_its_loop() {
        // CadQuery's rational_spline.dxf: a closed rational cubic whose heavy first pole
        // makes a small loop: it crosses itself at 0.97262604 and 1.33927273. Left is one closed
        // edge, the curve's length less the loop's 117.24662, by quadrature.
        use crate::geometry::curve::{BSplineCurve, Curve};
        use crate::math::Point;
        let mut model = Model::new();
        let poles = vec![Point::new(0.0, 0.0, 0.0), Point::new(1250.0, 1560.0, 0.0), Point::new(3130.0, 610.0, 0.0), Point::new(2250.0, 1250.0, 0.0)];
        let spline = BSplineCurve::try_new_periodic(poles, vec![0.0, 1.0, 2.0, 3.0, 4.0], vec![1; 5], 3).unwrap().with_weights(vec![3.0, 1.0, 1.0, 1.0]);
        let edge = crate::make::edge_from_curve(&mut model, Curve::BSpline(spline)).unwrap();
        let fixed = remove_edge_loop(&mut model, edge).unwrap().expect("a loop removed");
        let length = crate::properties::length(&model, fixed).mass;
        assert!((length - 5256.4499329).abs() < 1e-3, "{length}");
        let wire = crate::make::wire(&mut model, &[fixed]).unwrap();
        let face = crate::make::planar_face(&mut model, wire).unwrap();
        assert!(crate::validity::check(&model, face).errors().next().is_none());
        assert!(remove_edge_loop(&mut model, fixed).unwrap().is_none());
    }
    use crate::geometry::surface::Surface;
    use crate::primitives::{Cuboid, Cylinder, Sphere};

    #[test]
    fn a_face_is_divided_where_its_surface_bends() {
        // A sheet of degree 2 across u, bent at u = 1 (a double knot): two faces, meeting
        // there, and no edge running round the bend.
        use crate::geometry::surface::{BSplineSurface, KnotVector};
        use crate::math::Point;
        let row = |x: f64, z: f64| vec![Point::new(x, 0.0, z), Point::new(x, 1.0, z)];
        let poles = vec![row(0.0, 0.0), row(0.5, 0.2), row(1.0, 1.0), row(1.5, 0.2), row(2.0, 0.0)];
        let surface = Surface::BSpline(BSplineSurface::new(poles, KnotVector::new(vec![0.0, 1.0, 2.0], vec![3, 2, 3], 2), KnotVector::new(vec![0.0, 1.0], vec![2, 2], 1)));
        assert_eq!(surface_breaks(&surface, 0.0, 2.0, 0.0, 1.0), (vec![1.0], vec![]));
        let mut model = Model::new();
        let face = crate::make::face_on_domain(&mut model, surface, 0.0, 2.0, 0.0, 1.0).unwrap();
        let area = crate::properties::area(&model, face).mass;
        let divided = split_at_breaks(&mut model, face).unwrap();
        assert_eq!(divided.kind(), Kind::Shell);
        assert_eq!(subs(&model, divided, Kind::Face).len(), 2);
        assert!((crate::properties::area(&model, divided).mass - area).abs() < 1e-6 * area);
        for edge in subs(&model, divided, Kind::Edge) {
            let (curve, (first, last)) = model.placed_curve(&edge).unwrap().unwrap();
            assert!(curve_breaks(&curve, first, last).is_empty());
        }
        assert!(problems(&model, divided).is_empty(), "{:?}", problems(&model, divided));
    }


    use crate::properties::volume;

    fn problems(model: &Model, s: Ref) -> Vec<String> {
        crate::validity::check(model, s).errors().map(|p| p.description.clone()).collect()
    }

    #[test]
    fn closed_faces_are_split_in_two() {
        let mut model = Model::new();
        let c = Cylinder::new(5.0, 10.0).build(&mut model).unwrap();
        let before = volume(&model, c).mass;
        let split = split_closed_faces(&mut model, c).unwrap();
        let faces = subs(&model, split, Kind::Face);
        let sides = faces.iter().filter(|&&f| matches!(surf(&model, f), Some(Surface::Cylinder(_)))).count();
        assert_eq!(sides, 2);
        assert!((volume(&model, split).mass - before).abs() < 1e-9 * before);
        assert!(problems(&model, split).is_empty(), "{:?}", problems(&model, split));
    }

    #[test]
    fn a_sphere_is_split_into_quarters() {
        let mut model = Model::new();
        let s = Sphere::new(4.0).build(&mut model).unwrap();
        let before = volume(&model, s).mass;
        let split = split_by_angle(&mut model, s, 95f64.to_radians()).unwrap();
        assert_eq!(subs(&model, split, Kind::Face).len(), 4);
        assert!((volume(&model, split).mass - before).abs() < 1e-9 * before);
        assert!(problems(&model, split).is_empty(), "{:?}", problems(&model, split));
    }

    #[test]
    fn an_inside_out_solid_is_turned_back() {
        let mut model = Model::new();
        let b = Cuboid::new(1.0, 2.0, 3.0).build(&mut model).unwrap();
        let shell = model.children(b.id).unwrap()[0];
        model.set_child_reversed(b.id, 0, !shell.reversed).unwrap();
        assert!(volume(&model, b).mass < 0.0);
        let fixed = fix_shape(&mut model, b, &FixOptions::default()).unwrap();
        assert!((volume(&model, fixed).mass - 6.0).abs() < 1e-9);
        assert!(problems(&model, fixed).is_empty());
    }
}

/// Moves the seams of `shape`'s faces that their boundaries cross (an inner loop running
/// over the seam of a cylinder, a cone or a torus, as a face moved by a draft or an offset
/// comes to): each such seam to an iso-line of its surface that no inner loop reaches,
/// where the closed edges across the face are split for it. Returns how many were moved.
pub fn move_crossed_seams(model: &mut Model, shape: Ref) -> Result<usize> {
    let mut moved = 0;
    // (Again while any moves: a loop over both of a torus's seams crosses the second once
    // the first is moved.)
    for _ in 0..4 {
        let before = moved;
        for (face, pair) in crate::validity::boundary_crossings(model, shape) {
            let Some(id) = FaceId::from_any(face.id) else { continue };
            let seam = pair.iter().filter_map(|e| EdgeId::from_any(e.id)).find(|&e| seam_on_face(model, e, id));
            let Some(seam) = seam else { continue };
            if moved_seam(model, face, seam)? {
                moved += 1;
            }
        }
        if moved == before {
            break;
        }
    }
    Ok(moved)
}

/// [`move_crossed_seams`] for one face and its seam `seam`: whether it was moved (a face
/// whose outer loop is not the seam and two runs of edges across the period, or whose inner
/// loops leave no room, is left).
fn moved_seam(model: &mut Model, face: Ref, seam: EdgeId) -> Result<bool> {
    use crate::geometry::curve2::Curve2;
    use crate::math::{Point2, Transform2, Transformable2, Vector2};
    if face.placement.is_some() {
        return Ok(false);
    }
    let Some(face_id) = FaceId::from_any(face.id) else { return Ok(false) };
    let (surface, flipped) = {
        let f = model.face(face_id)?;
        (f.surface().clone(), f.flipped())
    };
    // The edge uses of the face's loops, in the directions the loops run, the outer loop
    // being the one holding the seam.
    let uses = |model: &Model, face: FaceId| -> Vec<Vec<(EdgeUseId, EdgeId, bool)>> {
        let Ok(f) = model.face(face) else { return Vec::new() };
        f.loops()
            .iter()
            .filter_map(|&l| model.loop_(l).ok())
            .map(|l| l.uses().iter().filter_map(|&u| model.edge_use(u).ok().map(|r| (u, r.edge(), r.reversed()))).collect())
            .collect()
    };
    let wires = uses(model, face_id);
    let Some(outer) = wires.iter().position(|w| w.iter().any(|u| u.1 == seam)) else { return Ok(false) };
    // Which parameter the seam is an iso-line of: the one its two pcurves differ in by a
    // period.
    let seam_uses: Vec<EdgeUseId> = wires[outer].iter().filter(|u| u.1 == seam).map(|u| u.0).collect();
    let [s1, s2] = seam_uses[..] else { return Ok(false) };
    let (Some((p1, a1, b1)), Some((p2, _, _))) = (model.curve2_of(s1), model.curve2_of(s2)) else { return Ok(false) };
    let (m1, m2) = (p1.point(0.5 * (a1 + b1)), p2.point(0.5 * (a1 + b1)));
    let periods = [surface.u_period(), surface.v_period()];
    let k = match periods {
        [Some(p), _] if ((m1.x - m2.x).abs() - p).abs() <= 1e-6 * p => 0,
        [_, Some(p)] if ((m1.y - m2.y).abs() - p).abs() <= 1e-6 * p => 1,
        _ => return Ok(false),
    };
    let period = periods[k].expect("periodic");
    let coord = |p: Point2| if k == 0 { p.x } else { p.y };
    let old = coord(m1).min(coord(m2));
    // The outer loop: besides the seam, two runs of edges, each the period across (where
    // the loop runs, the parameter at each use's start and end).
    let along = |model: &Model, c: EdgeUseId, o: bool| -> Option<(f64, f64)> {
        let (p, a, b) = model.curve2_of(c)?;
        let (x, y) = (coord(p.point(a)), coord(p.point(b)));
        Some(if o { (y, x) } else { (x, y) })
    };
    let n = wires[outer].len();
    let Some(first_seam) = wires[outer].iter().position(|u| u.1 == seam) else { return Ok(false) };
    let mut runs: Vec<Vec<(EdgeUseId, EdgeId, bool)>> = Vec::new();
    for i in 1..=n {
        let u = wires[outer][(first_seam + i) % n];
        if u.1 == seam {
            runs.push(Vec::new());
        } else if let Some(run) = runs.last_mut() {
            run.push(u);
        } else {
            runs.push(vec![u]);
        }
    }
    runs.retain(|r| !r.is_empty());
    if runs.len() != 2 {
        return Ok(false);
    }
    for run in &runs {
        let mut total = 0.0;
        for &(c, _, o) in run {
            let Some((x, y)) = along(model, c, o) else { return Ok(false) };
            total += y - x;
        }
        if (total.abs() - period).abs() > 1e-6 * period {
            return Ok(false);
        }
    }
    // Where to put the seam: the middle of the widest stretch the inner loops leave.
    let sample = |model: &Model, c: EdgeUseId| -> Vec<f64> { model.curve2_of(c).map_or(Vec::new(), |(p, a, b)| (0..=16).map(|i| coord(p.point(a + (b - a) * i as f64 / 16.0))).collect()) };
    let mut covered: Vec<(f64, f64)> = Vec::new();
    for (i, wire) in wires.iter().enumerate() {
        if i == outer {
            continue;
        }
        // (A loop runs on without jumps: its extent, unwrapped from its first point.)
        let values: Vec<f64> = wire.iter().flat_map(|u| sample(model, u.0)).collect();
        let Some(&first) = values.first() else { continue };
        let (lo, hi) = values.iter().fold((first, first), |(a, b), &v| (a.min(v), b.max(v)));
        if hi - lo >= period {
            return Ok(false);
        }
        covered.push(((lo - old).rem_euclid(period), (lo - old).rem_euclid(period) + (hi - lo)));
    }
    let mut ends: Vec<(f64, f64)> = covered.iter().flat_map(|&(a, b)| if b > period { vec![(a, period), (0.0, b - period)] } else { vec![(a, b)] }).collect();
    ends.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut gaps = Vec::new();
    let mut reach = 0.0;
    for &(a, b) in &ends {
        if a > reach {
            gaps.push((reach, a));
        }
        reach = f64::max(reach, b);
    }
    if reach < period {
        gaps.push((reach, period));
    }
    // (The stretches at both ends of the period are one.)
    if gaps.len() > 1 && gaps[0].0 == 0.0 && gaps[gaps.len() - 1].1 == period {
        let last = gaps.pop().expect("a gap");
        gaps[0] = (last.0 - period, gaps[0].1);
    }
    let Some(&(a, b)) = gaps.iter().max_by(|x, y| (x.1 - x.0).total_cmp(&(y.1 - y.0))) else { return Ok(false) };
    if b - a <= 1e-3 * period {
        return Ok(false);
    }
    let at = old + 0.5 * (a + b);
    // Each run split where the new seam crosses it (at a vertex already there, or on a
    // degenerate edge at its vertex).
    let tolerance = model.face(face_id)?.tolerance();
    let mut new_vertices = Vec::new();
    let mut split: Vec<EdgeId> = Vec::new();
    for run in &runs {
        // (An edge in both runs, as a torus's other seam, split once: the new seam closes
        // on itself at the vertex there.)
        if let Some(&vertex) = run.iter().find(|u| split.contains(&u.1)).and(new_vertices.last()) {
            new_vertices.push(vertex);
            continue;
        }
        let Some(start) = along(model, run[0].0, run[0].2).map(|(x, _)| x) else { return Ok(false) };
        let mut found = None;
        for &(c, e, o) in run {
            let Some((x, y)) = along(model, c, o) else { return Ok(false) };
            let target = if y > x { start + (at - start).rem_euclid(period) } else { start - (start - at).rem_euclid(period) };
            if (target - x) * (target - y) > 0.0 {
                continue;
            }
            let (v0, v1, edge_tolerance) = {
                let edge = model.edge(e)?;
                (edge.start(), edge.end(), edge.tolerance())
            };
            let ends = if o { (v1, v0) } else { (v0, v1) };
            let close = 1e-9 * period;
            let Some((curve, _, _)) = edge_curve(model, e) else {
                found = Some(v0);
                break;
            };
            if (target - x).abs() <= close {
                found = Some(ends.0);
                break;
            }
            if (target - y).abs() <= close {
                found = Some(ends.1);
                break;
            }
            let Some((pcurve, first, last)) = model.curve2_of(c) else { return Ok(false) };
            let (from, to) = (coord(pcurve.point(first)), coord(pcurve.point(last)));
            let (mut lo, mut hi) = (first, last);
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                if (coord(pcurve.point(mid)) - target) * (to - from) < 0.0 { lo = mid } else { hi = mid }
            }
            let t = 0.5 * (lo + hi);
            let vertex = model.add_vertex(curve.point(t), edge_tolerance)?;
            let halves = model.split_edge(e, vertex, t)?;
            split.push(e);
            // (On planes, the halves' pcurves made exact: one taken over from another
            // operation may only approximate its edge, which the split's new ends show.)
            for half in [halves.0, halves.1] {
                let Some((curve, _, _)) = edge_curve(model, half) else { continue };
                let coedges: Vec<EdgeUseId> = model.holders(half.into()).into_iter().filter_map(EdgeUseId::from_any).collect();
                for c in coedges {
                    let Some(f) = model.edge_use_face(c)? else { continue };
                    let plane @ crate::geometry::surface::Surface::Plane(_) = model.face(f)?.surface().clone() else { continue };
                    if let (Some(exact), Some((_, first, last))) = (crate::geometry::project::analytic_pcurve(&curve, &plane), model.curve2_of(c)) {
                        model.set_curve2(c, exact, (first, last))?;
                    }
                }
            }
            found = Some(vertex);
            break;
        }
        let Some(vertex) = found else { return Ok(false) };
        new_vertices.push(vertex);
    }
    // The new seam: the iso-line between the new vertices (the other parameter's range as
    // the old seam's).
    let (seam_first, seam_last) = (a1, b1);
    let cut = crate::divide::Cut::iso(&surface, k == 0, at, seam_first, seam_last);
    let distance = |model: &Model, v: VertexId, p: crate::math::Point| model.point(v).map_or(f64::INFINITY, |q| q.distance(p));
    let vertex_at = |model: &Model, p: crate::math::Point| new_vertices.iter().copied().min_by(|&x, &y| distance(model, x, p).total_cmp(&distance(model, y, p)));
    let (Some(va), Some(vb)) = (vertex_at(model, cut.curve.point(seam_first)), vertex_at(model, cut.curve.point(seam_last))) else { return Ok(false) };
    let seam_tolerance = model.edge(seam)?.tolerance();
    let new_seam = model.add_edge(va, vb, Some(cut.curve.clone()), (seam_first, seam_last), seam_tolerance)?;
    // Every pcurve brought into the period from the new seam on: an outer one by its middle,
    // an inner loop as a whole.
    let shift = |value: f64| -> f64 { (value - at).rem_euclid(period) - (value - at) };
    let moved = |p: &Curve2, by: f64| -> Curve2 {
        let v = if k == 0 { Vector2::new(by, 0.0) } else { Vector2::new(0.0, by) };
        p.transformed(&Transform2::translation(v))
    };
    let wires = uses(model, face_id);
    let mut loops: Vec<Vec<(EdgeId, bool, Curve2, f64, f64)>> = Vec::new();
    for (i, wire) in wires.iter().enumerate() {
        let mut out = Vec::new();
        let whole = if i == outer { None } else { wire.first().and_then(|u| sample(model, u.0).first().copied()).map(shift) };
        for &(c, e, o) in wire {
            if e == seam {
                continue;
            }
            let Some((pcurve, first, last)) = model.curve2_of(c) else { return Ok(false) };
            let (x, y) = (coord(pcurve.point(first)), coord(pcurve.point(last)));
            // (A degenerate edge the period across, as at a sphere's pole, runs from the new
            // seam to the next.)
            let degenerate = edge_curve(model, e).is_none();
            let by = match whole {
                Some(by) => by,
                None if degenerate && ((y - x).abs() - period).abs() <= 1e-6 * period => at - x.min(y),
                None => shift(coord(pcurve.point(0.5 * (first + last)))),
            };
            out.push((e, o, moved(&pcurve, by), first, last));
        }
        if i == outer {
            // The seam's two uses: at the new seam's place and a period on (along the
            // other parameter where the old seam ran, which may be a period off the iso-line's
            // own).
            let other = |p: Point2| if k == 0 { p.y } else { p.x };
            let at_seam: Vec<f64> = out
                .iter()
                .flat_map(|u| [u.2.point(u.3), u.2.point(u.4)])
                .filter(|&p| (coord(p) - at).abs() <= 1e-6 * period)
                .map(other)
                .collect();
            let lowest = at_seam.iter().copied().fold(f64::INFINITY, f64::min);
            let own = other(cut.pcurve.point(seam_first)).min(other(cut.pcurve.point(seam_last)));
            let off = if lowest.is_finite() { lowest - own } else { other(p1.point(a1)) - other(cut.pcurve.point(a1)) };
            let up = |by: f64| {
                let v = if k == 0 { Vector2::new(by, off) } else { Vector2::new(off, by) };
                cut.pcurve.transformed(&Transform2::translation(v))
            };
            out.push((new_seam, false, up(0.0), seam_first, seam_last));
            out.push((new_seam, true, up(period), seam_first, seam_last));
        }
        loops.push(out);
    }
    // The outer loop in order, by where each use starts and ends in the parameters (the
    // seam's uses tried both ways round).
    let ends_of = |u: &(EdgeId, bool, Curve2, f64, f64)| {
        let (p, q) = (u.2.point(u.3), u.2.point(u.4));
        if u.1 { (q, p) } else { (p, q) }
    };
    let near = 1e-6 * period;
    let chain = |uses: &[(EdgeId, bool, Curve2, f64, f64)]| -> Option<Vec<usize>> {
        let mut order = vec![uses.len() - 2];
        let mut left: Vec<usize> = (0..uses.len()).filter(|&i| i != uses.len() - 2).collect();
        while !left.is_empty() {
            let end = ends_of(&uses[*order.last()?]).1;
            let j = left.iter().position(|&i| ends_of(&uses[i]).0.distance(end) <= near)?;
            order.push(left.remove(j));
        }
        (ends_of(&uses[*order.last()?]).1.distance(ends_of(&uses[order[0]]).0) <= near).then_some(order)
    };
    let mut outer_uses = std::mem::take(&mut loops[outer]);
    let order = match chain(&outer_uses) {
        Some(order) => order,
        None => {
            let n = outer_uses.len();
            for u in &mut outer_uses[n - 2..] {
                u.1 = !u.1;
            }
            match chain(&outer_uses) {
                Some(order) => order,
                None => return Ok(false),
            }
        }
    };
    loops[outer] = order.into_iter().map(|i| outer_uses[i].clone()).collect();
    // The face rebuilt with them, in the old one's place.
    let mut loop_ids = Vec::with_capacity(loops.len());
    for (k, uses) in loops.iter().enumerate() {
        let mut coedges = Vec::new();
        for (e, o, pcurve, first, last) in uses {
            coedges.push(model.add_edge_use_over(*e, *o, pcurve.clone(), (*first, *last))?);
        }
        loop_ids.push(model.add_loop(&coedges, if k == outer { LoopRole::Outer } else { LoopRole::Inner })?);
    }
    // (The outer loop first.)
    loop_ids.swap(0, outer);
    let new_face = model.add_face(surface, tolerance, flipped, &loop_ids)?;
    for holder in model.holders(face.id) {
        let kids = model.children(holder)?;
        for (i, c) in kids.iter().enumerate().rev() {
            if c.id == face.id {
                let used = model.remove_child(holder, i)?;
                model.insert_child(holder, i, Ref { id: new_face.into(), ..used })?;
            }
        }
    }
    Ok(true)
}

/// A closed B-spline edge whose curve crosses itself, as one closed edge without the loop
/// the crossing makes: the shorter of the curve's two parts between the crossing's
/// parameters left out, the other's ends joined at the crossing. `None` where the edge is
/// not such an edge.
pub fn remove_edge_loop(model: &mut Model, edge: Ref) -> Result<Option<Ref>> {
    use crate::geometry::curve::Curve;
    use crate::math::Point;
    let Some((Curve::BSpline(curve), (first, last))) = model.placed_curve(&edge)? else { return Ok(None) };
    let (a, b) = model.ends(&edge)?;
    if a != b {
        return Ok(None);
    }
    // Where the curve's polygon crosses itself (segments not neighbours, at no distance).
    const SAMPLES: usize = 512;
    let at = |i: usize| first + (last - first) * i as f64 / SAMPLES as f64;
    let points: Vec<Point> = (0..=SAMPLES).map(|i| curve.point(at(i))).collect();
    let size = points.iter().map(|p| p.distance(points[0])).fold(0.0, f64::max);
    let mut crossing = None;
    'search: for i in 0..SAMPLES {
        for j in i + 2..SAMPLES {
            if i == 0 && j == SAMPLES - 1 {
                continue;
            }
            let (s, t, gap) = segments_closest(points[i], points[i + 1], points[j], points[j + 1]);
            if gap <= 1e-9 * size.max(1.0) {
                crossing = Some((at(i) + s * (at(i + 1) - at(i)), at(j) + t * (at(j + 1) - at(j))));
                break 'search;
            }
        }
    }
    let Some((mut s, mut t)) = crossing else { return Ok(None) };
    // Refined: C(s) = C(t), by Gauss-Newton.
    for _ in 0..30 {
        let ((p, dp), (q, dq)) = (curve.d1(s), curve.d1(t));
        let r = p - q;
        let (a11, a12, a22) = (dp.dot(dp), -dp.dot(dq), dq.dot(dq));
        let (b1, b2) = (-dp.dot(r), dq.dot(r));
        let det = a11 * a22 - a12 * a12;
        if det.abs() <= f64::MIN_POSITIVE {
            break;
        }
        let (ds, dt) = ((b1 * a22 - a12 * b2) / det, (a11 * b2 - a12 * b1) / det);
        s = (s + ds).clamp(first, last);
        t = (t + dt).clamp(first, last);
        if ds.abs() + dt.abs() <= 1e-15 * (last - first) {
            break;
        }
    }
    let (p, q) = (curve.point(s), curve.point(t));
    if p.distance(q) > crate::tolerance::LINEAR || !(first < s && s < t && t < last) {
        return Ok(None);
    }
    let length = |u1: f64, u2: f64| -> f64 {
        (0..64).map(|k| curve.point(u1 + (u2 - u1) * k as f64 / 64.0).distance(curve.point(u1 + (u2 - u1) * (k + 1) as f64 / 64.0))).sum()
    };
    let piece = |u1: f64, u2: f64| {
        let mut c = curve.clone();
        c.segment(u1, u2);
        c
    };
    let middle = p + (q - p) * 0.5;
    let joined = if length(s, t) < length(first, s) + length(t, last) {
        // (The loop between the parameters: what runs to it and on from it, joined.)
        match join_at(piece(first, s), piece(t, last), middle) {
            Some(c) => c,
            None => return Ok(None),
        }
    } else {
        piece(s, t)
    };
    Ok(Some(crate::make::edge_from_curve(model, Curve::BSpline(joined))?))
}

/// Parameters (on `[0, 1]`) of the closest points of segments `ab` and `cd`, and their
/// distance.
fn segments_closest(a: crate::math::Point, b: crate::math::Point, c: crate::math::Point, d: crate::math::Point) -> (f64, f64, f64) {
    let xyz = |p: crate::math::Point| [p.x, p.y, p.z];
    let (s, t) = crate::pieces::set14::closest_on_segments(xyz(a), xyz(b), xyz(c), xyz(d));
    (s, t, (a + (b - a) * s).distance(c + (d - c) * t))
}

/// Clamped B-splines `a` then `b` as one, their meeting pole moved to `at` (`b`'s
/// parameters shifted to follow `a`'s, its weights scaled to meet `a`'s).
fn join_at(
    a: crate::geometry::curve::BSplineCurve,
    b: crate::geometry::curve::BSplineCurve,
    at: crate::math::Point,
) -> Option<crate::geometry::curve::BSplineCurve> {
    let p = a.degree();
    let clamped = |c: &crate::geometry::curve::BSplineCurve| {
        let m = c.multiplicities();
        !c.is_periodic() && m[0] == p + 1 && m[m.len() - 1] == p + 1
    };
    if b.degree() != p || !clamped(&a) || !clamped(&b) {
        return None;
    }
    let shift = a.knots()[a.knots().len() - 1] - b.knots()[0];
    let mut knots = a.knots().to_vec();
    let mut multiplicities = a.multiplicities().to_vec();
    *multiplicities.last_mut()? = p;
    knots.extend(b.knots()[1..].iter().map(|k| k + shift));
    multiplicities.extend_from_slice(&b.multiplicities()[1..]);
    let mut poles = a.poles().to_vec();
    *poles.last_mut()? = at;
    poles.extend_from_slice(&b.poles()[1..]);
    let joined = crate::geometry::curve::BSplineCurve::try_new(poles, knots, multiplicities, p).ok()?;
    if !a.is_rational() && !b.is_rational() {
        return Some(joined);
    }
    let (na, nb) = (a.poles().len(), b.poles().len());
    let scale = a.weight(na - 1) / b.weight(0);
    let mut weights: Vec<f64> = (0..na).map(|i| a.weight(i)).collect();
    weights.extend((1..nb).map(|i| b.weight(i) * scale));
    Some(joined.with_weights(weights))
}
