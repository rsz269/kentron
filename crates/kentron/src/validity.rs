//! Checking that a shape is a valid boundary representation.

use std::collections::{HashMap, HashSet};

use crate::geometry::curve2::Curve2;
use crate::geometry::surface::Surface;
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Point, Point2, Vector};
use crate::tolerance::{LINEAR, PARAMETRIC};
use crate::properties;
use crate::topology::{
    CoEdgeId, EdgeId, FaceId, Model, NodeId, NodeKind, Orientation, Shape, ShellId, SolidId, VertexId,
    VertexUseId, WireId,
};

/// One defect found by a check.
#[doc(alias = "BRepGraph_Validate::Issue")]
#[derive(Debug, Clone, PartialEq)]
pub struct Problem {
    /// The node the problem was found on (the owner, for a use or slot record).
    pub node: NodeId,
    pub kind: ProblemKind,
    pub severity: Severity,
    pub description: String,
}

/// Whether a problem makes the shape or model invalid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Severity {
    Error,
    /// Suspicious but allowed (e.g. a face with a surface but no boundary).
    Warning,
}

/// What kind of defect a [`Problem`] is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ProblemKind {
    /// An id refers to a removed or nonexistent record, or to a record of the wrong kind.
    DanglingReference,
    /// A use entry or slot disagrees with the record it belongs to.
    InconsistentLink,
    /// A live geometry or mesh slot that no record references. (A slot referenced by
    /// several records is fine: that is shared geometry, see `Model::deduplicate`.)
    OrphanSlot,
    /// Consecutive coedges of a wire do not share a vertex.
    DisconnectedWire,
    /// A face has a surface but no wires.
    FaceWithoutBoundary,
    /// A shell bounding a solid is open: an edge is not shared by exactly two of its faces,
    /// in opposite directions (OCCT's `BRepCheck_NotClosed`, `BadOrientationOfSubshape`).
    NotClosed,
    /// A product graph cycle, or a root product that is also instantiated.
    ProductStructure,
    /// A face's boundary crosses itself: two of its edges (or one) cross away from a vertex
    /// they share (OCCT's `BRepCheck_SelfIntersectingWire`).
    SelfIntersection,
    /// A face's boundary runs clockwise in its surface's parameters: the face is inside
    /// out against its own surface (OCCT's `BRepCheck_BadOrientationOfSubshape` on a face,
    /// whose area OCCT then gives as negative).
    InvertedFace,
    /// Any geometric defect found by [`check`].
    Geometry,
}

/// The problems found; [`Report::is_valid`] when there is no error.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Report {
    pub problems: Vec<Problem>,
}

impl Report {
    /// True if no problem is an error (warnings are allowed).
    pub fn is_valid(&self) -> bool {
        self.errors().next().is_none()
    }

    pub fn errors(&self) -> impl Iterator<Item = &Problem> {
        self.problems.iter().filter(|p| p.severity == Severity::Error)
    }

    pub fn warnings(&self) -> impl Iterator<Item = &Problem> {
        self.problems.iter().filter(|p| p.severity == Severity::Warning)
    }

    /// True if some problem of `kind` has `severity`.
    pub fn has(&self, kind: ProblemKind, severity: Severity) -> bool {
        self.problems.iter().any(|p| p.kind == kind && p.severity == severity)
    }
}

/// Two sub-shapes of a shape that meet although they share no vertex (see
/// [`self_interferences`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interference {
    pub first: Shape,
    pub second: Shape,
}

/// The pairs of `shape`'s vertices, edges and faces that touch or cross although they
/// share no vertex: within the sum of their tolerances of each other. Vertices first, then
/// edges, then faces; each pair in that order. (Sub-shapes sharing a vertex are not
/// checked, where OCCT's checker also finds them crossing away from it.)
#[doc(alias = "BOPAlgo_CheckerSI")]
#[doc(alias = "bopcheck")]
pub fn self_interferences(model: &mut Model, shape: Shape) -> crate::error::Result<Vec<Interference>> {
    struct Item {
        shape: Shape,
        vertices: Vec<NodeId>,
        bbox: crate::math::BoundingBox,
        tolerance: f64,
    }
    let mut items = Vec::new();
    for kind in [NodeKind::Vertex, NodeKind::Edge, NodeKind::Face] {
        for s in model.unique_subshapes(shape, kind) {
            if kind == NodeKind::Edge && (model.is_degenerate(s) || model.edge_curve(s).is_none()) {
                continue;
            }
            let tolerance = model.tolerance(s);
            let vertices = model.unique_subshapes(s, NodeKind::Vertex).into_iter().map(|v| v.node).collect();
            let bbox = properties::bounding_box(model, s).enlarged(tolerance);
            items.push(Item { shape: s, vertices, bbox, tolerance });
        }
    }
    let mut found = Vec::new();
    for i in 0..items.len() {
        for j in i + 1..items.len() {
            let (a, b) = (&items[i], &items[j]);
            if !a.bbox.overlaps(&b.bbox) || a.vertices.iter().any(|v| b.vertices.contains(v)) {
                continue;
            }
            let (first, second, reach) = (a.shape, b.shape, a.tolerance + b.tolerance);
            if crate::distance::distance_within(model, first, second, reach)?.value <= reach {
                found.push(Interference { first, second });
            }
        }
    }
    Ok(found)
}

/// Whether every shell of a solid of `shape` is closed, as [`check`] judges it (its
/// [`ProblemKind::NotClosed`]), without the rest of what it looks into.
pub fn shells_closed(model: &Model, shape: Shape) -> bool {
    model.unique_subshapes(shape, NodeKind::Solid).into_iter().all(|solid| {
        model.children(solid).into_iter().all(|shell| edge_uses(model, shell).into_iter().all(|(_, (forward, reversed))| forward == reversed))
    })
}

/// Whether `shell` is closed: each of its (not degenerate) edges used by its faces once each
/// way.
pub(crate) fn shell_closed(model: &Model, shell: Shape) -> bool {
    edge_uses(model, shell).into_iter().all(|(_, (forward, reversed))| forward == reversed)
}

/// Checks the topology and geometry of `shape` and everything below it: closed wires and
/// shells, consistent orientations, vertices and pcurves within tolerance of the curves and
/// surfaces they lie on, ...
#[doc(alias = "BRepCheck_Analyzer")]
pub fn check(model: &Model, shape: Shape) -> Report {
    check_with(model, shape, true)
}

/// [`check`], but for whether solids enclose a volume: for those asking after other problems,
/// that being the one thing here that integrates over every face.
pub(crate) fn check_unmeasured(model: &Model, shape: Shape) -> Report {
    check_with(model, shape, false)
}

fn check_with(model: &Model, shape: Shape, measure: bool) -> Report {
    let mut checker = Checker { model, report: Report::default(), measure };
    let mut seen = HashSet::new();
    for occurrence in std::iter::once(shape).chain(model.explore_all(shape)) {
        if !seen.insert(occurrence.node) {
            continue;
        }
        let node = occurrence.node;
        match node.kind {
            NodeKind::Vertex => checker.vertex(VertexId::from_index(node.index)),
            NodeKind::Edge => checker.edge(EdgeId::from_index(node.index)),
            NodeKind::CoEdge => checker.coedge(CoEdgeId::from_index(node.index)),
            NodeKind::Wire => checker.wire(WireId::from_index(node.index)),
            NodeKind::Face => checker.face(FaceId::from_index(node.index)),
            NodeKind::Shell => checker.shell(ShellId::from_index(node.index)),
            NodeKind::Solid => checker.solid(occurrence),
            // A compound only groups shapes, and a compsolid solids sharing faces, which are
            // checked in turn.
            NodeKind::Compound | NodeKind::CompSolid => {}
            kind => todo!("checking a {kind:?}"),
        }
    }
    checker.report
}

/// The distance from `p` to a surface, where there is a closed form. (Elsewhere a
/// vertex is still checked through its edges: each lies on its edge's curve, which the
/// same-parameter check ties to the surface.)
fn surface_distance(surface: &Surface, p: Point) -> Option<f64> {
    Some(match surface {
        Surface::Plane(plane) => plane.distance(p),
        Surface::Cylinder(cylinder) => {
            let (_, v) = cylinder.parameters(p);
            let axis_point = cylinder.frame().origin() + Vector::from(cylinder.frame().z()) * v;
            ((p - axis_point).length() - cylinder.radius()).abs()
        }
        Surface::Sphere(sphere) => (p.distance(sphere.frame().origin()) - sphere.radius()).abs(),
        Surface::Cone(cone) => {
            // In the half-plane through the axis and `p`, the distance to the generating
            // line {(R + v·sin α, v·cos α)}, or past the apex (where R + v·sin α < 0) to its
            // mirror image {(-(R + v·sin α), v·cos α)}.
            let d = p - cone.frame().origin();
            let height = d.dot(Vector::from(cone.frame().z()));
            let radial = (d - Vector::from(cone.frame().z()) * height).length();
            let (sin, cos) = cone.semi_angle_sin_cos();
            ((radial - cone.radius()) * cos - height * sin).abs().min(((radial + cone.radius()) * cos + height * sin).abs())
        }
        Surface::Torus(torus) => {
            let d = p - torus.frame().origin();
            let height = d.dot(Vector::from(torus.frame().z()));
            let radial = (d - Vector::from(torus.frame().z()) * height).length();
            let (major, minor) = (torus.major_radius(), torus.minor_radius());
            let near = ((radial - major).hypot(height) - minor).abs();
            // (A spindle torus' tubes reach across the axis: the far side's tube too.)
            if major < minor { near.min(((radial + major).hypot(height) - minor).abs()) } else { near }
        }
        _ => return None,
    })
}

struct Checker<'a> {
    model: &'a Model,
    report: Report,
    /// Whether solids are checked to enclose a volume.
    measure: bool,
}

impl Checker<'_> {
    fn problem(&mut self, node: impl Into<NodeId>, kind: ProblemKind, severity: Severity, description: String) {
        self.report.problems.push(Problem { node: node.into(), kind, severity, description });
    }

    fn error(&mut self, node: impl Into<NodeId>, kind: ProblemKind, description: String) {
        self.problem(node, kind, Severity::Error, description);
    }

    fn vertex(&mut self, id: VertexId) {
        let Some(v) = self.model.get(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        let p = v.point;
        if ![p.x, p.y, p.z, v.tolerance].iter().all(|c| c.is_finite()) || v.tolerance < 0.0 {
            self.error(id, ProblemKind::Geometry, format!("{id:?} has a non-finite point or bad tolerance"));
        }
    }

    /// The vertex at the start or end of an edge, if its use is consistent.
    fn edge_vertex(&mut self, edge: EdgeId, use_id: VertexUseId) -> Option<VertexId> {
        let Some(vertex_use) = self.model.get(use_id) else {
            self.error(edge, ProblemKind::DanglingReference, format!("{edge:?} has a missing vertex use"));
            return None;
        };
        if vertex_use.edge != edge {
            self.error(edge, ProblemKind::InconsistentLink, format!("{use_id:?} names another edge"));
        }
        if self.model.get(vertex_use.vertex).is_none() {
            self.error(edge, ProblemKind::DanglingReference, format!("{edge:?} uses a missing vertex"));
            return None;
        }
        Some(vertex_use.vertex)
    }

    fn edge(&mut self, id: EdgeId) {
        let Some(edge) = self.model.get(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        let (start, end, tolerance) = (edge.start, edge.end, edge.tolerance);
        let vertices = [self.edge_vertex(id, start), self.edge_vertex(id, end)];
        let Some(slot) = self.model.get(edge.curve) else { return };
        if slot.edge != id {
            self.error(id, ProblemKind::InconsistentLink, format!("the curve of {id:?} names another edge"));
        }
        if !(slot.first <= slot.last) {
            self.error(id, ProblemKind::Geometry, format!("{id:?} has a reversed range"));
            return;
        }
        // Each end vertex lies on the curve at its end of the range.
        for (vertex, t) in vertices.into_iter().zip([slot.first, slot.last]) {
            let Some(vertex) = vertex else { continue };
            let v = self.model.get(vertex).expect("checked vertex");
            let gap = slot.curve.point(t).distance(v.point);
            if gap > tolerance.max(v.tolerance) {
                self.error(id, ProblemKind::Geometry, format!("{vertex:?} is {gap} away from the curve of {id:?} at {t}"));
            }
        }
    }

    /// The vertices a coedge runs from and to, following its orientation.
    fn coedge_ends(&mut self, id: CoEdgeId) -> Option<(VertexId, VertexId)> {
        let coedge = self.model.get(id)?;
        let edge_id = coedge.edge;
        let reversed = coedge.orientation == Orientation::Reversed;
        let edge = self.model.get(edge_id)?;
        let (start, end) = (edge.start, edge.end);
        let start = self.edge_vertex(edge_id, start)?;
        let end = self.edge_vertex(edge_id, end)?;
        Some(if reversed { (end, start) } else { (start, end) })
    }

    fn coedge(&mut self, id: CoEdgeId) {
        let Some(coedge) = self.model.get(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        let (edge, wire, face) = (coedge.edge, coedge.wire, coedge.face);
        if self.model.get(edge).is_none() {
            self.error(id, ProblemKind::DanglingReference, format!("{id:?} uses a missing edge"));
        }
        match self.model.get(wire) {
            Some(w) if w.coedges.contains(&id) => {}
            _ => self.error(id, ProblemKind::InconsistentLink, format!("{id:?} is not in its wire {wire:?}")),
        }
        if face.is_valid() && self.model.get(face).is_none() {
            self.error(id, ProblemKind::DanglingReference, format!("{id:?} names a missing face"));
        }
    }

    fn wire(&mut self, id: WireId) {
        let Some(wire) = self.model.get(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        let coedges = wire.coedges.clone();
        let mut ends = Vec::with_capacity(coedges.len());
        for &c in &coedges {
            match self.model.get(c) {
                Some(coedge) if coedge.wire == id => ends.push(self.coedge_ends(c)),
                Some(_) => self.error(id, ProblemKind::InconsistentLink, format!("{c:?} names another wire")),
                None => self.error(id, ProblemKind::DanglingReference, format!("{id:?} has a missing coedge")),
            }
        }
        // On a face the boundary must be closed: each coedge ends where the next starts.
        let on_face = coedges.first().and_then(|&c| self.model.get(c)).is_some_and(|c| c.face.is_valid());
        let n = ends.len();
        let links = if on_face { n } else { n.saturating_sub(1) };
        for i in 0..links {
            if let (Some((_, end)), Some((start, _))) = (ends[i], ends[(i + 1) % n]) {
                if end != start {
                    self.error(
                        id,
                        ProblemKind::DisconnectedWire,
                        format!("coedges {i} and {} of {id:?} do not share a vertex", (i + 1) % n),
                    );
                }
            }
        }
    }

    fn face(&mut self, id: FaceId) {
        let Some(face) = self.model.get(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        let wire_uses = face.wires.clone();
        let tolerance = face.tolerance;
        let surface = self.model.get(face.surface).map(|slot| slot.surface.clone());
        if surface.is_none() && self.model.get(face.mesh).is_none() {
            self.error(id, ProblemKind::Geometry, format!("{id:?} has neither a surface nor a mesh"));
        }
        if wire_uses.is_empty() && surface.is_some() {
            self.problem(id, ProblemKind::FaceWithoutBoundary, Severity::Warning, format!("{id:?} has no wires"));
        }
        let mut all = Vec::new();
        let mut loops = Vec::new();
        for use_id in wire_uses {
            let Some(wire_use) = self.model.get(use_id) else {
                self.error(id, ProblemKind::DanglingReference, format!("{id:?} has a missing wire use"));
                continue;
            };
            if wire_use.face != id {
                self.error(id, ProblemKind::InconsistentLink, format!("{use_id:?} names another face"));
            }
            let wire_use_orientation = wire_use.orientation;
            let Some(wire) = self.model.get(wire_use.wire) else {
                self.error(id, ProblemKind::DanglingReference, format!("{id:?} uses a missing wire"));
                continue;
            };
            let coedges = wire.coedges.clone();
            for &c in &coedges {
                let Some(coedge) = self.model.get(c) else { continue };
                if coedge.face != id {
                    self.error(id, ProblemKind::InconsistentLink, format!("{c:?} does not name its face"));
                }
                let Some(surface) = &surface else { continue };
                let Some((start, _)) = self.coedge_ends(c) else { continue };
                let vertex = self.model.get(start).expect("checked vertex");
                let distance = surface_distance(surface, vertex.point).unwrap_or(0.0);
                if distance > tolerance + vertex.tolerance {
                    self.error(id, ProblemKind::Geometry, format!("{start:?} is {distance} away from the surface of {id:?}"));
                }
                self.same_parameter(id, c, surface, tolerance);
            }
            if let Some(surface) = &surface {
                self.closed_in_parameters(id, &coedges, surface, tolerance);
            }
            all.extend(coedges.iter().copied());
            loops.push((coedges, wire_use_orientation));
        }
        if let Some(surface) = &surface {
            self.boundary_crossings(id, &all, surface);
            if signed_area_in_parameters(self.model, &loops, surface).is_some_and(|(area, size)| area < -1e-6 * size) {
                self.error(id, ProblemKind::InvertedFace, format!("the boundary of {id:?} runs clockwise in its surface's parameters (the face is inside out)"));
            }
        }
    }

    /// The surface at a coedge's pcurve point follows the edge's curve (or, for a
    /// degenerate edge, stays at its vertex) at equal parameters.
    fn same_parameter(&mut self, face: FaceId, coedge: CoEdgeId, surface: &Surface, face_tolerance: f64) {
        let Some((pcurve, first, last)) = self.model.effective_pcurve(coedge) else {
            if !matches!(surface, Surface::Plane(_)) {
                self.error(face, ProblemKind::Geometry, format!("{coedge:?} has no pcurve on {face:?}"));
            }
            return;
        };
        let edge_id = self.model.get(coedge).expect("checked coedge").edge;
        let Some(edge) = self.model.get(edge_id) else { return };
        let tolerance = edge.tolerance + face_tolerance;
        let curve = self.model.get(edge.curve);
        let pole = match self.model.get(edge.start) {
            Some(u) => self.model.get(u.vertex).map(|v| v.point),
            None => None,
        };
        if let Some(slot) = curve {
            if (slot.first - first).abs() > PARAMETRIC || (slot.last - last).abs() > PARAMETRIC {
                self.error(face, ProblemKind::Geometry, format!("{coedge:?} and {edge_id:?} have different ranges"));
                return;
            }
        }
        const SAMPLES: usize = 8;
        for i in 0..=SAMPLES {
            let t = first + (last - first) * i as f64 / SAMPLES as f64;
            let uv = pcurve.point(t);
            let on_surface = surface.point(uv.x, uv.y);
            let expected = match (curve, pole) {
                (Some(slot), _) => slot.curve.point(t),
                (None, Some(pole)) => pole,
                (None, None) => return,
            };
            let gap = on_surface.distance(expected);
            if gap > tolerance {
                self.error(
                    face,
                    ProblemKind::Geometry,
                    format!("the pcurve of {coedge:?} is {gap} away from {edge_id:?} at {t}"),
                );
                return;
            }
        }
    }

    /// Consecutive pcurves of a loop meet in the surface's parameter space (so that seams
    /// are used on the correct sides).
    fn closed_in_parameters(&mut self, face: FaceId, coedges: &[CoEdgeId], surface: &Surface, tolerance: f64) {
        let ends: Vec<_> = coedges
            .iter()
            .map(|&c| {
                let (pcurve, first, last) = self.model.effective_pcurve(c)?;
                let reversed = self.model.get(c)?.orientation == Orientation::Reversed;
                let (a, b) = (pcurve.point(first), pcurve.point(last));
                Some(if reversed { (b, a) } else { (a, b) })
            })
            .collect();
        let periods = [surface.u_period(), surface.v_period()];
        for i in 0..ends.len() {
            let (Some((_, end)), Some((start, _))) = (ends[i], ends[(i + 1) % ends.len()]) else { continue };
            // They meet on the surface within the face's tolerance or the tolerance of the
            // vertex where they meet (as OCCT's BRepCheck_Wire), and on the same side of any
            // seam (not a period apart).
            let at = self.coedge_ends(coedges[i]).and_then(|(_, v)| self.model.get(v)).map_or(0.0, |v| v.tolerance);
            let gap = surface.point(end.x, end.y).distance(surface.point(start.x, start.y));
            let across_seam = [(end.x - start.x).abs(), (end.y - start.y).abs()]
                .iter()
                .zip(periods)
                .any(|(d, period)| period.is_some_and(|p| *d > 0.5 * p));
            if gap > 2.0 * tolerance.max(at).max(LINEAR) || across_seam {
                self.error(
                    face,
                    ProblemKind::DisconnectedWire,
                    format!(
                        "the pcurves of {:?} and {:?} do not meet on {face:?} ({})",
                        coedges[i],
                        coedges[(i + 1) % ends.len()],
                        if across_seam { "a period apart".to_string() } else { format!("{gap} apart") }
                    ),
                );
            }
        }
    }

    /// The face's boundary does not cross itself: no two of its coedges' pcurves (in one
    /// loop or two) cross, nor one itself, other than at a vertex they share (OCCT's
    /// `BRepCheck_SelfIntersectingWire`, `BRepCheck_IntersectingWires`).
    fn boundary_crossings(&mut self, face: FaceId, coedges: &[CoEdgeId], surface: &Surface) {
        // (Kept in the model with the face: an operation changes a few faces of a solid, and
        // checking it again looks into all of them.)
        struct Crossing(Option<(EdgeId, EdgeId, Point)>);
        let found = self.model.derived(face.into(), self.model.face_fingerprint(face), || Crossing(boundary_crossing(self.model, coedges, surface)));
        if let Some((e1, e2, p)) = found.0 {
            self.error(face, ProblemKind::SelfIntersection, format!("the boundary of {face:?} crosses itself ({e1:?} and {e2:?}) at {p:?}"));
        }
    }

    fn shell(&mut self, id: ShellId) {
        let Some(shell) = self.model.get(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        for &use_id in &shell.faces.clone() {
            match self.model.get(use_id) {
                Some(face_use) if face_use.shell != id => {
                    self.error(id, ProblemKind::InconsistentLink, format!("{use_id:?} names another shell"))
                }
                Some(face_use) if self.model.get(face_use.face).is_none() => {
                    self.error(id, ProblemKind::DanglingReference, format!("{id:?} uses a missing face"))
                }
                Some(_) => {}
                None => self.error(id, ProblemKind::DanglingReference, format!("{id:?} has a missing face use")),
            }
        }
    }

    fn solid(&mut self, solid: Shape) {
        let id = SolidId::from_index(solid.node.index);
        let Some(record) = self.model.get(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        for &use_id in &record.shells.clone() {
            let Some(shell_use) = self.model.get(use_id) else {
                self.error(id, ProblemKind::DanglingReference, format!("{id:?} has a missing shell use"));
                continue;
            };
            if shell_use.solid != id {
                self.error(id, ProblemKind::InconsistentLink, format!("{use_id:?} names another solid"));
            }
            self.closed_shell(id, Shape::from(shell_use.shell));
        }
        if self.measure && self.report.is_valid() {
            // (Its shells are closed: from its faces' terms, which the model keeps.)
            let forward = Shape { orientation: Orientation::Forward, ..solid };
            let volume = properties::solid_volume(self.model, forward).map_or_else(|| properties::volume(self.model, forward).mass, |(v, _)| v);
            if volume <= 0.0 {
                self.error(id, ProblemKind::Geometry, format!("{id:?} encloses no volume (inside out?): {volume}"));
            }
        }
    }

    /// Every edge of a shell bounding a solid must be used as many times in one direction as
    /// in the other: usually twice, by two faces (or by one face along a seam); four times
    /// where the solid touches itself along the edge (as OCCT's `BRepCheck_Shell` allows).
    fn closed_shell(&mut self, solid: SolidId, shell: Shape) {
        for (edge, (forward, reversed)) in edge_uses(self.model, shell) {
            if forward != reversed {
                self.error(
                    solid,
                    ProblemKind::NotClosed,
                    format!("{edge:?} is used {forward} times forward and {reversed} times reversed in a shell of {solid:?}"),
                );
            }
        }
    }
}

/// The faces of `shape` whose boundaries cross themselves (see [`check`]), each with two
/// edges crossing there (or one edge twice).
/// A face's area in its surface's parameters, signed (positive where its outer loop runs
/// counter-clockwise, its holes clockwise), with the sum of its loops' unsigned areas: its
/// loops (coedges, each with its wire's orientation in the face). `None` where a loop has no
/// pcurves or does not close in the parameters (it runs round a period, as a band round a
/// cylinder: it encloses no area there).
fn signed_area_in_parameters(model: &Model, loops: &[(Vec<CoEdgeId>, Orientation)], surface: &Surface) -> Option<(f64, f64)> {
    let (mut signed, mut size) = (0.0, 0.0);
    for (coedges, wire_orientation) in loops {
        let area = loop_area_in_parameters(model, coedges, *wire_orientation, surface)?;
        signed += area;
        size += area.abs();
    }
    Some((signed, size))
}

/// The knots of a B-spline pcurve (trimmed or not) strictly between `lo` and `hi`, a
/// periodic one's repeated a period apart.
fn knots_within(pcurve: &Curve2, lo: f64, hi: f64) -> Vec<f64> {
    let spline = match pcurve {
        Curve2::BSpline(s) => s,
        Curve2::Trimmed(t) => match t.basis() {
            Curve2::BSpline(s) => s,
            _ => return Vec::new(),
        },
        _ => return Vec::new(),
    };
    let knots = spline.knots();
    let (first, last) = (knots[0], knots[knots.len() - 1]);
    let period = last - first;
    let shifts = if spline.is_periodic() && period > 0.0 { ((lo - first) / period).floor() as i64..=((hi - first) / period).floor() as i64 } else { 0..=0 };
    shifts.flat_map(|k| knots.iter().map(move |&t| t + k as f64 * period)).filter(|&t| t > lo && t < hi).collect()
}

/// The area one loop of a face encloses in its surface's parameters, signed (positive
/// counter-clockwise), its coedges run as its wire's `orientation` in the face has them;
/// `None` as for [`signed_area_in_parameters`].
pub(crate) fn loop_area_in_parameters(model: &Model, coedges: &[CoEdgeId], orientation: Orientation, surface: &Surface) -> Option<f64> {
    // Half the integral of x dy - y dx along each coedge's pcurve (Gauss-Legendre over
    // stretches of it: exact for lines, and for arcs however long, where a polygon through a
    // few samples falls short of a circle by more than a narrow ring's whole area; a
    // B-spline's broken at its knots too, exact on its polynomial spans, where a sharp turn
    // within one stretch (a great circle's pcurve passing near a sphere's pole, its u
    // swinging round in a few spans) is integrated as wrongly as the turn is sharp), and
    // along the chords closing gaps between one coedge's end and the next one's start.
    const NODES: [(f64, f64); 5] = [
        (0.0, 0.568_888_888_888_888_9),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    const STRETCHES: usize = 16;
    let mut twice = 0.0;
    let mut ends: Vec<(Point2, Point2)> = Vec::with_capacity(coedges.len());
    for &c in coedges {
        let (pcurve, first, last) = model.effective_pcurve(c)?;
        let reversed = model.get(c)?.orientation == Orientation::Reversed;
        let (a, b) = if reversed { (last, first) } else { (first, last) };
        let mut breaks: Vec<f64> = (0..=STRETCHES).map(|k| a + (b - a) * k as f64 / STRETCHES as f64).collect();
        breaks.extend(knots_within(&pcurve, a.min(b), a.max(b)));
        breaks.sort_by(|x, y| if a <= b { x.total_cmp(y) } else { y.total_cmp(x) });
        for span in breaks.windows(2) {
            let (middle, half) = (0.5 * (span[0] + span[1]), 0.5 * (span[1] - span[0]));
            for (x, w) in NODES {
                let (p, d) = pcurve.d1(middle + half * x);
                twice += w * half * (p.x * d.y - p.y * d.x);
            }
        }
        ends.push((pcurve.point(a), pcurve.point(b)));
    }
    // (Closing in the parameters: back where it began, not a period away (or the range of
    // a parameter closed but not periodic, a closed B-spline surface's).)
    let (start, end) = (ends.first()?.0, ends.last()?.1);
    let (u0, u1, v0, v1) = surface.bounds();
    let range = |closed: bool, lo: f64, hi: f64| (closed && lo.is_finite() && hi.is_finite() && hi > lo).then_some(hi - lo);
    let periods = [surface.u_period().or(range(surface.is_u_closed(), u0, u1)), surface.v_period().or(range(surface.is_v_closed(), v0, v1))];
    for (d, period) in [(end.x - start.x).abs(), (end.y - start.y).abs()].into_iter().zip(periods) {
        if period.is_some_and(|p| d > 0.5 * p) {
            return None;
        }
    }
    let n = ends.len();
    for i in 0..n {
        let (p, q) = (ends[i].1, ends[(i + 1) % n].0);
        twice += p.x * q.y - q.x * p.y;
    }
    let area = 0.5 * twice;
    // (A wire used reversed runs its coedges backwards.)
    Some(if orientation == Orientation::Reversed { -area } else { area })
}

/// The faces of `shape` on planes with a hole lying wholly outside their outer loop (the
/// loop of the largest area): no hole of the face's region, as OCCT's
/// `BRepCheck_Face::ClassifyWires` finds a wire outside the outer one
/// (`BRepCheck_InvalidImbricationOfWires`). Each hole is placed by its points off the outer
/// loop: all of them outside it. (Holes crossing the outer loop or one another, or one
/// within another, are other faults, not told here: OCCT's sweeps take such faces as they
/// are, and a boolean after them resolves the holes.)
pub fn holes_outside(model: &Model, shape: Shape) -> Vec<Shape> {
    let mut out = Vec::new();
    for face in model.unique_subshapes(shape, NodeKind::Face) {
        if !matches!(model.surface(face), Some(Surface::Plane(_))) {
            continue;
        }
        let Some(loops) = crate::heal::face_loops(model, face) else { continue };
        if loops.len() < 2 {
            continue;
        }
        const SAMPLES: usize = 32;
        let polygons: Vec<Vec<Point2>> = loops.iter().map(|l| l.iter().flat_map(|u| (0..SAMPLES).map(move |k| u.at(k as f64 / SAMPLES as f64))).collect()).collect();
        let area = |p: &[Point2]| 0.5 * (0..p.len()).map(|i| p[i].x * p[(i + 1) % p.len()].y - p[(i + 1) % p.len()].x * p[i].y).sum::<f64>();
        let Some(outer) = (0..polygons.len()).max_by(|&i, &j| area(&polygons[i]).abs().total_cmp(&area(&polygons[j]).abs())) else { continue };
        let size = polygons.iter().flatten().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p.x.min(p.y)), hi.max(p.x.max(p.y))));
        let near = 1e-9 * (size.1 - size.0).max(1.0);
        // Whether `q` lies inside polygon `p` (`None` on its boundary).
        let inside = |p: &[Point2], q: Point2| -> Option<bool> {
            let mut crossings = 0;
            for i in 0..p.len() {
                let (a, b) = (p[i], p[(i + 1) % p.len()]);
                let ab = b - a;
                let s = ((q - a).dot(ab) / ab.dot(ab).max(1e-300)).clamp(0.0, 1.0);
                if (q - (a + ab * s)).length() <= near {
                    return None;
                }
                if (a.y > q.y) != (b.y > q.y) && a.x + (q.y - a.y) / (b.y - a.y) * (b.x - a.x) > q.x {
                    crossings += 1;
                }
            }
            Some(crossings % 2 == 1)
        };
        let outside = (0..polygons.len()).filter(|&j| j != outer).any(|j| {
            let placed: Vec<bool> = polygons[j].iter().filter_map(|&q| inside(&polygons[outer], q)).collect();
            !placed.is_empty() && placed.iter().all(|&within| !within)
        });
        if outside {
            out.push(face);
        }
    }
    out
}

/// The faces of `shape` one of whose loops crosses itself, away from its vertices (OCCT's
/// `BRepCheck_SelfIntersectingWire`), as a bow tie does: two of its pieces passing through
/// one another, the loop winding round the four corners between them three different numbers
/// of times. A loop only running back along itself or touching itself (a spike of no width,
/// down and up again, its sides split at other points; a vertex on another piece of it),
/// which still winds round each point no more than once and one way, bounds a region and is
/// no crossing, however its pieces along one line happen to meet within rounding. (Loops
/// crossing one another, OCCT's `BRepCheck_IntersectingWires`, are [`boundary_crossings`]'
/// too.)
pub fn self_crossing_loops(model: &Model, shape: Shape) -> Vec<Shape> {
    let mut out = Vec::new();
    for face in model.unique_subshapes(shape, NodeKind::Face) {
        let Some(surface) = model.surface(face) else { continue };
        let Ok(id) = FaceId::try_from(face.node) else { continue };
        let Some(record) = model.get(id) else { continue };
        let crossing = record.wires.iter().filter_map(|&u| model.get(u)).filter_map(|u| model.get(u.wire)).any(|w| boundary_crossing_near(model, &w.coedges, surface, true).is_some());
        if crossing {
            out.push(face);
        }
    }
    out
}

pub fn boundary_crossings(model: &Model, shape: Shape) -> Vec<(Shape, [Shape; 2])> {
    let mut out = Vec::new();
    for face in model.unique_subshapes(shape, NodeKind::Face) {
        let Some(surface) = model.surface(face) else { continue };
        let Ok(id) = FaceId::try_from(face.node) else { continue };
        let Some(record) = model.get(id) else { continue };
        let coedges: Vec<CoEdgeId> = record.wires.iter().filter_map(|&u| model.get(u)).filter_map(|u| model.get(u.wire)).flat_map(|w| w.coedges.iter().copied()).collect();
        if let Some((e1, e2, _)) = boundary_crossing(model, &coedges, surface) {
            out.push((face, [Shape::from(NodeId::from(e1)), Shape::from(NodeId::from(e2))]));
        }
    }
    out
}

/// Two edges whose pcurves cross on `surface` (or one crossing itself), and where, among the
/// coedges `coedges` of a face: away from a vertex they share, and not only touching.
fn boundary_crossing(model: &Model, coedges: &[CoEdgeId], surface: &Surface) -> Option<(EdgeId, EdgeId, Point)> {
    boundary_crossing_near(model, coedges, surface, false).map(|(e1, e2, p, _)| (e1, e2, p))
}

/// Where the boundaries of the faces `faces` cross themselves just beside a vertex the two
/// edges share (within `reach` of it, past the tolerances): the vertex's tolerance raised to
/// cover the crossing, as where two edges meet it at a shallow angle, their curves found only
/// to their tolerances, they cross a little way from it. Crossings farther away are left.
pub(crate) fn cover_crossings_at_vertices(model: &mut Model, faces: &[Shape], reach: f64) {
    for &face in faces {
        let Some(surface) = model.surface(face).cloned() else { continue };
        let Ok(id) = FaceId::try_from(face.node) else { continue };
        let Some(record) = model.get(id) else { continue };
        let coedges: Vec<CoEdgeId> = record.wires.iter().filter_map(|&u| model.get(u)).filter_map(|u| model.get(u.wire)).flat_map(|w| w.coedges.iter().copied()).collect();
        // (A few rounds: each covers one crossing.)
        for _ in 0..4 {
            match boundary_crossing_near(model, &coedges, &surface, false) {
                Some((_, _, _, Some((vertex, distance)))) if distance <= reach => {
                    let _ = model.set_vertex_tolerance(vertex, 1.01 * distance);
                }
                _ => break,
            }
        }
    }
}

/// [`boundary_crossing`], with the vertex the two edges share nearest the crossing and how
/// far it lies from it (past which the crossing is one). With `wound` (`coedges` one loop,
/// in its order), only where the loop passes through itself there: winding round the four
/// corners between its two pieces three different numbers of times (see
/// [`self_crossing_loops`]).
fn boundary_crossing_near(model: &Model, coedges: &[CoEdgeId], surface: &Surface, wound: bool) -> Option<(EdgeId, EdgeId, Point, Option<(VertexId, f64)>)> {
    // Each pcurve as a polyline; the crossings of their sides refined on the pcurves.
    struct Run {
        edge: EdgeId,
        curve: Curve2,
        params: Vec<f64>,
        points: Vec<Point2>,
        reversed: bool,
    }
    let mut runs = Vec::new();
    for &c in coedges {
        let Some(coedge) = model.get(c) else { continue };
        let edge = coedge.edge;
        let reversed = coedge.orientation == Orientation::Reversed;
        let Some((curve, first, last)) = model.effective_pcurve(c) else { continue };
        let n = match &curve {
            Curve2::Line(_) => 1,
            // (An odd number: a circle's corners then fall off its quarters, where crossing lines
            // through its centre or touching its box meet it, and a corner on a line shows none.)
            other => (8 * (other.breaks().iter().filter(|&&t| t > first && t < last).count() + 1)).clamp(16, 512) | 1,
        };
        let params: Vec<f64> = (0..=n).map(|i| first + (last - first) * i as f64 / n as f64).collect();
        let points = params.iter().map(|&t| curve.point(t)).collect();
        runs.push(Run { edge, curve, params, points, reversed });
    }
    // Each side with its box; sides met in a grid of cells over the boundary's box (each pair
    // of sides whose boxes overlap tried once, in the cell where the overlap starts), so that
    // a boundary of many edges side by side is not tried pair by pair.
    let mut sides: Vec<(usize, usize, Point2, Point2)> = Vec::new();
    let (mut lo, mut hi) = (Point2::new(f64::INFINITY, f64::INFINITY), Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
    for (r, run) in runs.iter().enumerate() {
        for (i, w) in run.points.windows(2).enumerate() {
            sides.push((r, i, Point2::new(w[0].x.min(w[1].x), w[0].y.min(w[1].y)), Point2::new(w[0].x.max(w[1].x), w[0].y.max(w[1].y))));
        }
        for p in &run.points {
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
    }
    if !(lo.x <= hi.x) {
        return None;
    }
    let size = (hi - lo).length().max(1e-12);
    let cross = |a: Point2, b: Point2, c: Point2| (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    // (With `wound`: the loop as one ring of the polylines, each run its coedge's way, and
    // where each side of a run lies in it; none where the loop does not close in the
    // parameters, running round a periodic surface, as for `loop_area_in_parameters`.)
    let mut ring: Vec<Point2> = Vec::new();
    let mut starts: Vec<usize> = Vec::new();
    if wound {
        for run in &runs {
            starts.push(ring.len());
            if run.reversed {
                ring.extend(run.points.iter().rev());
            } else {
                ring.extend(run.points.iter());
            }
        }
        let (u0, u1, v0, v1) = surface.bounds();
        let range = |closed: bool, lo: f64, hi: f64| (closed && lo.is_finite() && hi.is_finite() && hi > lo).then_some(hi - lo);
        let periods = [surface.u_period().or(range(surface.is_u_closed(), u0, u1)), surface.v_period().or(range(surface.is_v_closed(), v0, v1))];
        if let (Some(&first), Some(&last)) = (ring.first(), ring.last()) {
            if [(last.x - first.x).abs(), (last.y - first.y).abs()].into_iter().zip(periods).any(|(d, period)| period.is_some_and(|p| d > 0.5 * p)) {
                ring.clear();
            }
        }
    }
    // (The ring's side holding side `i` of run `r`.)
    let in_ring = |r: usize, i: usize| if runs[r].reversed { starts[r] + runs[r].points.len() - 2 - i } else { starts[r] + i };
    // How many times the ring winds round `p` (counter-clockwise counted up).
    let winding = |p: Point2| -> i64 {
        let n = ring.len();
        let mut w = 0;
        for k in 0..n {
            let (a, b) = (ring[k], ring[(k + 1) % n]);
            if a.y <= p.y {
                if b.y > p.y && cross(a, b, p) > 0.0 {
                    w += 1;
                }
            } else if b.y <= p.y && cross(a, b, p) < 0.0 {
                w -= 1;
            }
        }
        w
    };
    // Whether the ring passes through itself where its sides `k1` and `k2` (ring sides) meet
    // at `q`: winding round points beside `q` in the four corners between the two sides (off
    // each by its distance to every other side, halved, at most) three different numbers of
    // times, as a loop does on each side of each of two pieces crossing. (A loop that winds
    // round no point other than once and one way, only running along itself or touching
    // itself there, never does, wherever the points fall.)
    let passes_through = |k1: usize, k2: usize, q: Point2| -> bool {
        let n = ring.len();
        let unit = |k: usize| {
            let (a, b) = (ring[k], ring[(k + 1) % n]);
            let l = (b.x - a.x).hypot(b.y - a.y);
            (-(b.y - a.y) / l, (b.x - a.x) / l)
        };
        let gap = |k: usize| {
            let (a, b) = (ring[k], ring[(k + 1) % n]);
            let (ex, ey) = (b.x - a.x, b.y - a.y);
            let l2 = ex * ex + ey * ey;
            let t = if l2 > 0.0 { (((q.x - a.x) * ex + (q.y - a.y) * ey) / l2).clamp(0.0, 1.0) } else { 0.0 };
            (a.x + t * ex - q.x).hypot(a.y + t * ey - q.y)
        };
        let reach = 0.5 * (0..n).filter(|&k| k != k1 && k != k2).map(gap).fold(f64::INFINITY, f64::min);
        let ((x1, y1), (x2, y2)) = (unit(k1), unit(k2));
        if !(reach > 0.0 && reach.is_finite() && x1.is_finite() && x2.is_finite()) {
            return false;
        }
        let mut seen: Vec<i64> = Vec::new();
        for (s1, s2) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
            let (dx, dy) = (s1 * x1 + s2 * x2, s1 * y1 + s2 * y2);
            let l = dx.hypot(dy);
            if !(l > 0.0) {
                continue;
            }
            let w = winding(Point2::new(q.x + reach * dx / l, q.y + reach * dy / l));
            if !seen.contains(&w) {
                seen.push(w);
            }
        }
        seen.len() >= 3
    };
    // Whether sides `k1` and `k2` show the pcurves crossing (away from a vertex they share).
    let try_pair = |k1: usize, k2: usize| -> Option<(EdgeId, EdgeId, Point, Option<(VertexId, f64)>)> {
        let ((r1, i1, _, _), (r2, i2, _, _)) = (sides[k1], sides[k2]);
        let (run1, run2) = (&runs[r1], &runs[r2]);
        if r1 == r2 && i1.abs_diff(i2) <= 1 || r1 != r2 && run1.edge == run2.edge {
            return None;
        }
        let (a, b) = (run1.points[i1], run1.points[i1 + 1]);
        let (c, d) = (run2.points[i2], run2.points[i2 + 1]);
        let (d1, d2, d3, d4) = (cross(c, d, a), cross(c, d, b), cross(a, b, c), cross(a, b, d));
        if !(d1 * d2 < 0.0 && d3 * d4 < 0.0) {
            return None;
        }
        // Where the pcurves themselves cross, from where the sides do (none where
        // they only come close).
        let (alpha, beta) = (d1 / (d1 - d2), d3 / (d3 - d4));
        let span = |run: &Run, i: usize, f: f64| run.params[i] + f * (run.params[i + 1] - run.params[i]);
        let range = |r: &Run| (r.params[0], *r.params.last().unwrap());
        let Some((s, t)) = pcurves_crossing((&run1.curve, range(run1)), (&run2.curve, range(run2)), span(run1, i1, alpha), span(run2, i2, beta), size) else {
            return None;
        };
        if r1 == r2 && (s - t).abs() <= 1e-6 * (run1.params.last().unwrap() - run1.params[0]).abs() {
            return None;
        }
        // (Not at a vertex the two edges share.)
        let uv = run1.curve.point(s);
        let p = surface.point(uv.x, uv.y);
        let reach = model.get(run1.edge).map_or(0.0, |e| e.tolerance) + model.get(run2.edge).map_or(0.0, |e| e.tolerance);
        let ends = |e: EdgeId| -> Vec<VertexId> {
            model.get(e).map_or(Vec::new(), |e| [e.start, e.end].iter().filter_map(|&u| model.get(u).map(|u| u.vertex)).collect())
        };
        let (ends1, ends2) = (ends(run1.edge), ends(run2.edge));
        let shared: Vec<(VertexId, f64, f64)> = ends1.iter().filter(|v| ends2.contains(v)).filter_map(|&v| model.get(v).map(|x| (v, x.point.distance(p), x.tolerance))).collect();
        if shared.iter().any(|&(_, d, tolerance)| d <= tolerance + reach + LINEAR) {
            return None;
        }
        if wound && !ring.is_empty() && !passes_through(in_ring(r1, i1), in_ring(r2, i2), Point2::new(a.x + alpha * (b.x - a.x), a.y + alpha * (b.y - a.y))) {
            return None;
        }
        let nearest = shared.iter().min_by(|a, b| a.1.total_cmp(&b.1)).map(|&(v, d, _)| (v, d));
        Some((run1.edge, run2.edge, p, nearest))
    };
    let all: Vec<usize> = (0..sides.len()).collect();
    pairs_in_cells(&sides, &all, lo, hi, 0, &mut |k1, k2| try_pair(k1, k2))
}

/// Pairs of the sides `members` (indices into `sides`, each a box `(lo, hi)` in its last two
/// fields) whose boxes overlap, within the box `lo`..`hi`, each tried once by `try_pair`
/// until it finds something: the sides met in a grid of cells (each pair in the cell where
/// their overlap starts), a cell holding many sides gridded again in turn (a boundary with
/// many small edges crowded in a corner of a large face).
fn pairs_in_cells<R>(
    sides: &[(usize, usize, Point2, Point2)],
    members: &[usize],
    lo: Point2,
    hi: Point2,
    depth: usize,
    try_pair: &mut dyn FnMut(usize, usize) -> Option<R>,
) -> Option<R> {
    // (Cells holding more sides than this are gridded again, a few levels deep at most:
    // sides lying on one another cannot be told apart by any grid.)
    const CROWDED: usize = 64;
    const DEEPEST: usize = 4;
    let n = ((members.len() as f64).sqrt().ceil() as usize).clamp(2, 256);
    let (wx, wy) = ((hi.x - lo.x).max(1e-300), (hi.y - lo.y).max(1e-300));
    let cell = |p: Point2| {
        let at = |t: f64| ((t * n as f64).floor().max(0.0) as usize).min(n - 1);
        (at((p.x - lo.x) / wx), at((p.y - lo.y) / wy))
    };
    // (A grid within a cell that does not spread its sides out, most of them spanning it,
    // gains nothing: its pairs tried directly. Told by how many cells the sides span before
    // they are put in them.)
    let spans = |k: usize| {
        let ((x0, y0), (x1, y1)) = (cell(sides[k].2), cell(sides[k].3));
        (x1 - x0 + 1) * (y1 - y0 + 1)
    };
    if depth > 0 && members.iter().map(|&k| spans(k)).sum::<usize>() > 8 * members.len() {
        return all_pairs(sides, members, try_pair);
    }
    let mut cells: Vec<Vec<usize>> = vec![Vec::new(); n * n];
    for &k in members {
        let ((x0, y0), (x1, y1)) = (cell(sides[k].2), cell(sides[k].3));
        for y in y0..=y1 {
            for x in x0..=x1 {
                cells[y * n + x].push(k);
            }
        }
    }
    if depth > 0 && cells.iter().any(|c| 2 * c.len() > members.len()) {
        return all_pairs(sides, members, try_pair);
    }
    for (here, inside) in cells.iter().enumerate() {
        if inside.len() > CROWDED && depth < DEEPEST && inside.len() < members.len() {
            // (The cell's own box: a pair whose overlap starts in it is tried within it,
            // in the sub-cell where the overlap starts.)
            let (x, y) = (here % n, here / n);
            let corner = |i: usize, j: usize| Point2::new(lo.x + wx * i as f64 / n as f64, lo.y + wy * j as f64 / n as f64);
            let (clo, chi) = (corner(x, y), corner(x + 1, y + 1));
            let mut within = |k1: usize, k2: usize| -> Option<R> {
                let ((_, _, lo1, hi1), (_, _, lo2, hi2)) = (sides[k1], sides[k2]);
                let start = Point2::new(lo1.x.max(lo2.x), lo1.y.max(lo2.y));
                if start.x > hi1.x.min(hi2.x) || start.y > hi1.y.min(hi2.y) || { let (cx, cy) = cell(start); cy * n + cx != here } {
                    return None;
                }
                try_pair(k1, k2)
            };
            if let Some(found) = pairs_in_cells(sides, inside, clo, chi, depth + 1, &mut within) {
                return Some(found);
            }
            continue;
        }
        for (j, &k1) in inside.iter().enumerate() {
            for &k2 in &inside[j + 1..] {
                let ((_, _, lo1, hi1), (_, _, lo2, hi2)) = (sides[k1], sides[k2]);
                let start = Point2::new(lo1.x.max(lo2.x), lo1.y.max(lo2.y));
                if start.x > hi1.x.min(hi2.x) || start.y > hi1.y.min(hi2.y) || { let (cx, cy) = cell(start); cy * n + cx != here } {
                    continue;
                }
                if let Some(found) = try_pair(k1, k2) {
                    return Some(found);
                }
            }
        }
    }
    None
}


/// Each pair of the sides `members` whose boxes overlap tried by `try_pair`, until it finds
/// something.
fn all_pairs<R>(sides: &[(usize, usize, Point2, Point2)], members: &[usize], try_pair: &mut dyn FnMut(usize, usize) -> Option<R>) -> Option<R> {
    for (j, &k1) in members.iter().enumerate() {
        for &k2 in &members[j + 1..] {
            let ((_, _, lo1, hi1), (_, _, lo2, hi2)) = (sides[k1], sides[k2]);
            if lo1.x.max(lo2.x) > hi1.x.min(hi2.x) || lo1.y.max(lo2.y) > hi1.y.min(hi2.y) {
                continue;
            }
            if let Some(found) = try_pair(k1, k2) {
                return Some(found);
            }
        }
    }
    None
}

/// Where two pcurves cross near the parameters `s` and `t` (Newton's method, within their
/// ranges): none if it does not settle on a crossing (to `size`'s precision), or the
/// pcurves only touch there.
fn pcurves_crossing((c1, (a1, b1)): (&Curve2, (f64, f64)), (c2, (a2, b2)): (&Curve2, (f64, f64)), mut s: f64, mut t: f64, size: f64) -> Option<(f64, f64)> {
    for _ in 0..30 {
        let (p, dp) = c1.d1(s);
        let (q, dq) = c2.d1(t);
        let (fx, fy) = (p.x - q.x, p.y - q.y);
        if fx.hypot(fy) <= 1e-10 * size {
            // (Crossing, not touching: the pcurves running apart there.)
            let sine = (dp.x * dq.y - dp.y * dq.x) / (dp.x.hypot(dp.y) * dq.x.hypot(dq.y));
            return (sine.abs() > 1e-3).then_some((s, t));
        }
        // [dp, -dq] (ds, dt) = -(p - q)
        let det = -dp.x * dq.y + dp.y * dq.x;
        if det.abs() <= 1e-300 {
            return None;
        }
        let ds = (-fx * -dq.y + dq.x * -fy) / det;
        let dt = (dp.x * -fy - dp.y * -fx) / det;
        s = (s + ds).clamp(a1.min(b1), a1.max(b1));
        t = (t + dt).clamp(a2.min(b2), a2.max(b2));
    }
    None
}

/// How many times each (not degenerate) edge of a shell is used forward and reversed.
fn edge_uses(model: &Model, shell: Shape) -> HashMap<NodeId, (usize, usize)> {
    let mut uses: HashMap<NodeId, (usize, usize)> = HashMap::new();
    for edge in model.explore(shell, NodeKind::Edge) {
        if model.is_degenerate(edge) {
            continue;
        }
        let entry = uses.entry(edge.node).or_default();
        match edge.orientation {
            Orientation::Forward => entry.0 += 1,
            Orientation::Reversed => entry.1 += 1,
            _ => {}
        }
    }
    uses
}

/// Checks the consistency of the model's records: everything [`check_model_structure`]
/// checks, plus topological sanity such as coedges whose edges connect along their wire
/// and seam coedge pairs with opposite orientations. Geometry is not checked (see
/// [`check`]).
#[doc(alias = "BRepGraph_Validate")]
pub fn check_model(model: &Model) -> Report {
    let mut report = check_model_structure(model);
    let mut problem = |node: NodeId, kind: ProblemKind, severity: Severity, description: String| {
        report.problems.push(Problem { node, kind, severity, description });
    };
    // Coedges of a wire connect where they follow each other.
    let ends = |c: CoEdgeId| -> Option<(VertexId, VertexId)> {
        let coedge = model.get(c)?;
        let edge = model.get(coedge.edge)?;
        let (a, b) = (model.get(edge.start)?.vertex, model.get(edge.end)?.vertex);
        Some(if coedge.orientation == Orientation::Reversed { (b, a) } else { (a, b) })
    };
    let meets = |u: VertexId, v: VertexId| match (model.get(u), model.get(v)) {
        _ if u == v => true,
        (Some(p), Some(q)) => p.point.distance(q.point) <= p.tolerance + q.tolerance,
        _ => false,
    };
    for (wire, w) in model.table::<crate::topology::Wire>().iter() {
        for pair in w.coedges.windows(2) {
            if let (Some(a), Some(b)) = (ends(pair[0]), ends(pair[1])) {
                if !meets(a.1, b.0) {
                    problem(wire.into(), ProblemKind::DisconnectedWire, Severity::Warning, format!("{:?} does not start where {:?} ends", pair[1], pair[0]));
                }
            }
        }
    }
    // Seam coedges on one face run opposite ways.
    for (face, _) in model.table::<crate::topology::Face>().iter() {
        let mut by_edge: HashMap<EdgeId, Vec<Orientation>> = HashMap::new();
        for c in model.descendants_of::<crate::topology::CoEdge>(face) {
            if let Some(coedge) = model.get(c) {
                by_edge.entry(coedge.edge).or_default().push(coedge.orientation);
            }
        }
        for (edge, uses) in by_edge {
            if uses.len() == 2 && uses[0] == uses[1] {
                problem(face.into(), ProblemKind::InconsistentLink, Severity::Error, format!("the seam {edge:?} is used twice the same way"));
            }
        }
    }
    for (face, f) in model.table::<crate::topology::Face>().iter() {
        if f.wires.is_empty() && model.get(f.surface).is_some() {
            problem(face.into(), ProblemKind::FaceWithoutBoundary, Severity::Warning, format!("{face:?} has a surface but no boundary"));
        }
    }
    // An instance places a product or a topology root, not an instance.
    for (instance, i) in model.table::<crate::topology::Instance>().iter() {
        if i.target.kind == NodeKind::Instance {
            problem(instance.into(), ProblemKind::ProductStructure, Severity::Error, format!("{instance:?} places an instance"));
        }
    }
    // The product graph has no cycle.
    for (product, _) in model.table::<crate::topology::Product>().iter() {
        let mut stack: Vec<crate::topology::ProductId> = vec![product];
        let mut seen = HashSet::new();
        let mut steps = 0;
        while let Some(p) = stack.pop() {
            steps += 1;
            let Some(record) = model.get(p) else { continue };
            for u in record.children.iter().filter_map(|&u| model.get(u)) {
                let Some(instance) = model.get(u.instance) else { continue };
                let Ok(target) = crate::topology::ProductId::try_from(instance.target) else { continue };
                if target == product {
                    problem(product.into(), ProblemKind::ProductStructure, Severity::Error, format!("{product:?} instances itself"));
                    stack.clear();
                    break;
                }
                if seen.insert(target) && steps < 100_000 {
                    stack.push(target);
                }
            }
        }
    }
    report
}

/// The structural part of [`check_model`]: ids referring to removed or missing records,
/// use entries disagreeing with their parent or child, slots disagreeing with their owner.
pub fn check_model_structure(model: &Model) -> Report {
    use crate::topology::{
        CoEdge, CompSolid, Compound, CompoundChild, Edge, Face, FaceUse, Instance, Product, ProductChild, Shell,
        ShellUse, Solid, SolidUse, VertexUse, Wire, WireUse,
    };
    let mut report = Report::default();
    let mut problem = |node: NodeId, kind: ProblemKind, description: String| {
        report.problems.push(Problem { node, kind, severity: Severity::Error, description });
    };
    // A valid id must name a live record.
    macro_rules! live {
        ($owner:expr, $id:expr) => {{
            let id = $id;
            if id.is_valid() && model.get(id).is_none() {
                problem($owner, ProblemKind::DanglingReference, format!("{:?} refers to the missing {:?}", $owner, id));
            }
        }};
    }
    let live_node = |n: NodeId| match n.kind {
        NodeKind::Vertex => model.get(VertexId::from_index(n.index)).is_some(),
        NodeKind::Edge => model.get(EdgeId::from_index(n.index)).is_some(),
        NodeKind::CoEdge => model.get(CoEdgeId::from_index(n.index)).is_some(),
        NodeKind::Wire => model.get(WireId::from_index(n.index)).is_some(),
        NodeKind::Face => model.get(FaceId::from_index(n.index)).is_some(),
        NodeKind::Shell => model.get(ShellId::from_index(n.index)).is_some(),
        NodeKind::Solid => model.get(SolidId::from_index(n.index)).is_some(),
        NodeKind::Compound => model.get(crate::topology::CompoundId::from_index(n.index)).is_some(),
        NodeKind::CompSolid => model.get(crate::topology::CompSolidId::from_index(n.index)).is_some(),
        NodeKind::Product => model.get(crate::topology::ProductId::from_index(n.index)).is_some(),
        NodeKind::Instance => model.get(crate::topology::InstanceId::from_index(n.index)).is_some(),
    };
    for (id, e) in model.table::<Edge>().iter() {
        let owner: NodeId = id.into();
        for u in [e.start, e.end] {
            live!(owner, u);
            if let Some(used) = model.get(u) {
                live!(owner, used.vertex);
                if used.edge != id {
                    problem(owner, ProblemKind::InconsistentLink, format!("{u:?} of {id:?} belongs to {:?}", used.edge));
                }
            }
        }
        if let Some(slot) = model.get(e.curve) {
            if model.get(slot.edge).is_none_or(|o| o.curve != e.curve) {
                problem(owner, ProblemKind::InconsistentLink, format!("the curve of {id:?} names {:?} as its owner", slot.edge));
            }
        }
    }
    for (id, c) in model.table::<CoEdge>().iter() {
        let owner: NodeId = id.into();
        live!(owner, c.edge);
        if !c.edge.is_valid() {
            problem(owner, ProblemKind::DanglingReference, format!("{id:?} has no edge"));
        }
        live!(owner, c.wire);
        live!(owner, c.face);
        if let Some(w) = model.get(c.wire) {
            if !w.coedges.contains(&id) {
                problem(owner, ProblemKind::InconsistentLink, format!("{id:?} is not in its {:?}", c.wire));
            }
        }
        if let Some(slot) = model.get(c.pcurve) {
            if slot.coedge != id {
                problem(owner, ProblemKind::InconsistentLink, format!("the pcurve of {id:?} names {:?}", slot.coedge));
            }
        }
    }
    for (id, w) in model.table::<Wire>().iter() {
        for &c in &w.coedges {
            live!(NodeId::from(id), c);
            if model.get(c).is_some_and(|c| c.wire != id) {
                problem(id.into(), ProblemKind::InconsistentLink, format!("{c:?} of {id:?} names another wire"));
            }
        }
    }
    for (id, f) in model.table::<Face>().iter() {
        for &u in &f.wires {
            live!(NodeId::from(id), u);
            if let Some(used) = model.get(u) {
                live!(NodeId::from(id), used.wire);
                if used.face != id {
                    problem(id.into(), ProblemKind::InconsistentLink, format!("{u:?} of {id:?} names {:?}", used.face));
                }
            }
        }
        if let Some(slot) = model.get(f.surface) {
            if model.get(slot.face).is_none_or(|o| o.surface != f.surface) {
                problem(id.into(), ProblemKind::InconsistentLink, format!("the surface of {id:?} names {:?} as its owner", slot.face));
            }
        }
    }
    macro_rules! container {
        ($ty:ty, $list:ident, $parent:ident, $child:ident) => {
            for (id, record) in model.table::<$ty>().iter() {
                for &u in &record.$list {
                    live!(NodeId::from(id), u);
                    if let Some(used) = model.get(u) {
                        live!(NodeId::from(id), used.$child);
                        if used.$parent != id {
                            problem(id.into(), ProblemKind::InconsistentLink, format!("{u:?} of {id:?} names another parent"));
                        }
                    }
                }
            }
        };
    }
    container!(Shell, faces, shell, face);
    container!(Solid, shells, solid, shell);
    container!(CompSolid, solids, comp_solid, solid);
    container!(Product, children, product, instance);
    for (id, c) in model.table::<Compound>().iter() {
        for &u in &c.children {
            live!(NodeId::from(id), u);
            if let Some(used) = model.get(u) {
                if used.compound != id {
                    problem(id.into(), ProblemKind::InconsistentLink, format!("{u:?} of {id:?} names another compound"));
                }
                if !live_node(used.child) {
                    problem(id.into(), ProblemKind::DanglingReference, format!("{id:?} holds the missing {:?}", used.child));
                }
            }
        }
    }
    for (id, p) in model.table::<Product>().iter() {
        if let Some(shape) = p.shape {
            if !live_node(shape.node) {
                problem(id.into(), ProblemKind::DanglingReference, format!("the shape of {id:?} is missing"));
            }
        }
    }
    for (id, i) in model.table::<Instance>().iter() {
        if !live_node(i.target) {
            problem(id.into(), ProblemKind::DanglingReference, format!("{id:?} places the missing {:?}", i.target));
        }
    }
    // Use records their parents do not list.
    macro_rules! listed {
        ($ty:ty, $parent_ty:ty, $parent:ident, $list:ident) => {
            for (u, used) in model.table::<$ty>().iter() {
                if model.get(used.$parent).is_some_and(|p| !p.$list.contains(&u)) {
                    problem(used.$parent.into(), ProblemKind::InconsistentLink, format!("{u:?} is not listed by its parent"));
                }
            }
        };
    }
    listed!(WireUse, Face, face, wires);
    listed!(FaceUse, Shell, shell, faces);
    listed!(ShellUse, Solid, solid, shells);
    listed!(SolidUse, CompSolid, comp_solid, solids);
    listed!(CompoundChild, Compound, compound, children);
    listed!(ProductChild, Product, product, children);
    for (u, used) in model.table::<VertexUse>().iter() {
        if model.get(used.edge).is_some_and(|e| e.start != u && e.end != u) {
            problem(used.edge.into(), ProblemKind::InconsistentLink, format!("{u:?} is not an end of {:?}", used.edge));
        }
    }
    // Slots no record uses.
    let curves: HashSet<_> = model.table::<Edge>().iter().map(|(_, e)| e.curve).collect();
    for (slot, s) in model.table::<crate::topology::EdgeCurve>().iter() {
        if !curves.contains(&slot) {
            problem(s.edge.into(), ProblemKind::OrphanSlot, format!("{slot:?} is used by no edge"));
        }
    }
    let surfaces: HashSet<_> = model.table::<Face>().iter().map(|(_, f)| f.surface).collect();
    for (slot, s) in model.table::<crate::topology::FaceSurface>().iter() {
        if !surfaces.contains(&slot) {
            problem(s.face.into(), ProblemKind::OrphanSlot, format!("{slot:?} is used by no face"));
        }
    }
    let pcurves: HashSet<_> = model.table::<CoEdge>().iter().map(|(_, c)| c.pcurve).collect();
    for (slot, s) in model.table::<crate::topology::PCurve>().iter() {
        if !pcurves.contains(&slot) {
            problem(s.coedge.into(), ProblemKind::OrphanSlot, format!("{slot:?} is used by no coedge"));
        }
    }
    report
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::surface::Plane;
    use crate::math::Point;
    use crate::primitives::Cuboid;
    use crate::tolerance::LINEAR;

    /// A face on the XY plane bounded by the polygon through `points` (straight edges).
    fn polygon_face(model: &mut Model, points: &[Point]) -> Shape {
        let vertices: Vec<_> = points.iter().map(|&p| model.add_vertex(p, LINEAR)).collect();
        let coedges: Vec<_> = (0..vertices.len())
            .map(|i| {
                let edge = model.add_edge(vertices[i], vertices[(i + 1) % vertices.len()], LINEAR).unwrap();
                model.add_coedge(edge, Orientation::Forward).unwrap()
            })
            .collect();
        let wire = model.add_wire(&coedges).unwrap();
        let face = model.new_empty(NodeKind::Face);
        model.set_face_surface(face, Surface::Plane(Plane::XY), LINEAR).unwrap();
        model.add(face, wire.into()).unwrap();
        face
    }

    #[test]
    fn box_is_valid() {
        let mut model = Model::new();
        let solid = Cuboid::new(1.0, 2.0, 3.0).build(&mut model).unwrap();
        let report = check(&model, solid);
        assert!(report.is_valid(), "{report:?}");
        assert!(report.problems.is_empty(), "{report:?}");
    }

    #[test]
    fn curved_primitives_are_valid() {
        use crate::primitives::{Cone, Cylinder, Sphere};
        use std::f64::consts::PI;
        let mut model = Model::new();
        for shape in [
            Cylinder::new(2.0, 5.0).build(&mut model).unwrap(),
            Cylinder::new(2.0, 5.0).with_angle(1.0).build(&mut model).unwrap(),
            Cylinder::new(2.0, 5.0).with_angle(1.5 * PI).build(&mut model).unwrap(),
            Sphere::new(3.0).build(&mut model).unwrap(),
            Sphere::new(3.0).with_angle(2.0).build(&mut model).unwrap(),
            Sphere::new(3.0).with_latitudes(-0.3, 1.1).build(&mut model).unwrap(),
            Sphere::new(3.0).with_latitudes(0.0, PI / 2.0).with_angle(PI / 2.0).build(&mut model).unwrap(),
            Sphere::new(3.0).with_latitudes(-1.0, 0.5).with_angle(4.0).build(&mut model).unwrap(),
            Cone::new(3.0, 1.0, 4.0).build(&mut model).unwrap(),
            Cone::new(1.0, 3.0, 4.0).build(&mut model).unwrap(),
            Cone::new(3.0, 0.0, 4.0).build(&mut model).unwrap(),
            Cone::new(0.0, 3.0, 4.0).build(&mut model).unwrap(),
            Cone::new(3.0, 1.0, 4.0).with_angle(2.5).build(&mut model).unwrap(),
            Cone::new(3.0, 0.0, 4.0).with_angle(PI).build(&mut model).unwrap(),
            Cone::new(0.0, 3.0, 4.0).with_angle(5.0).build(&mut model).unwrap(),
        ] {
            let report = check(&model, shape);
            assert!(report.problems.is_empty(), "{report:?}");
        }
    }

    /// Swapping the pcurves of a cylinder's seam puts each half on the wrong side.
    #[test]
    fn swapped_seam_pcurves_are_reported() {
        use crate::primitives::Cylinder;
        let mut model = Model::new();
        let solid = Cylinder::new(2.0, 5.0).build(&mut model).unwrap();
        let seam = model.table::<crate::topology::CoEdge>().iter().map(|(id, _)| id).find(|&c| model.is_seam(c)).unwrap();
        let mate = model.seam_pair(seam).unwrap();
        let (a, b) = (model.pcurve(seam).unwrap().clone(), model.pcurve(mate).unwrap().clone());
        model.set_pcurve(seam, b).unwrap();
        model.set_pcurve(mate, a).unwrap();
        let report = check(&model, solid);
        assert!(report.has(ProblemKind::DisconnectedWire, Severity::Error), "{report:?}");
    }

    /// An edge curve that misses the edge's vertices and the face's pcurve.
    #[test]
    fn edge_curve_off_its_vertices_is_reported() {
        use crate::geometry::curve::{Circle, Curve};
        use crate::math::{Direction, Frame};
        use crate::primitives::Cylinder;
        let mut model = Model::new();
        let solid = Cylinder::new(2.0, 5.0).build(&mut model).unwrap();
        let circle = model
            .explore(solid, NodeKind::Edge)
            .find(|&e| matches!(model.get(model.get(crate::topology::EdgeId::from_index(e.node.index)).unwrap().curve).map(|s| &s.curve), Some(Curve::Circle(_))))
            .unwrap();
        let bigger = Curve::Circle(Circle::new(Frame::new(Point::ORIGIN, Direction::Z, Direction::X), 2.5));
        model.set_edge_curve(circle, bigger, LINEAR).unwrap();
        model.set_edge_range(circle, 0.0, std::f64::consts::TAU).unwrap();
        let report = check(&model, solid);
        assert!(report.has(ProblemKind::Geometry, Severity::Error), "{report:?}");
    }

    /// A face whose boundary runs clockwise in its surface's parameters (its plane turned
    /// over under it) is inside out: reported, as OCCT's check reports it.
    #[test]
    fn faces_inside_out_against_their_surfaces_are_reported() {
        use crate::geometry::surface::Plane;
        use crate::math::Direction;
        let mut model = Model::new();
        let corners = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)];
        let edges: Vec<Shape> = (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                crate::make::edge_between(&mut model, Point::new(a.0, a.1, 0.0), Point::new(b.0, b.1, 0.0)).unwrap()
            })
            .collect();
        let wire = crate::make::wire(&mut model, &edges).unwrap();
        let face = crate::make::planar_face(&mut model, wire).unwrap();
        assert!(!check(&model, face).has(ProblemKind::InvertedFace, Severity::Error));
        let normal = match model.surface(face).unwrap() {
            Surface::Plane(p) => p.normal(),
            other => panic!("{other:?}"),
        };
        let flipped = Surface::Plane(Plane::new(Point::ORIGIN, Direction::from_vector(-Vector::from(normal))));
        model.set_face_surface(face, flipped, LINEAR).unwrap();
        let report = check(&model, face);
        assert!(report.has(ProblemKind::InvertedFace, Severity::Error), "{report:?}");
    }

    #[test]
    fn invalid_cones_and_zones_are_rejected() {
        use crate::primitives::{Cone, Sphere};
        let mut model = Model::new();
        assert!(Cone::new(2.0, 2.0, 3.0).build(&mut model).is_err(), "equal radii");
        assert!(Cone::new(0.0, 0.0, 3.0).build(&mut model).is_err(), "no radius");
        assert!(Cone::new(2.0, 1.0, 0.0).build(&mut model).is_err(), "no height");
        assert!(Sphere::new(1.0).with_latitudes(0.5, 0.2).build(&mut model).is_err(), "reversed latitudes");
    }

    #[test]
    fn open_shell_is_reported() {
        let mut model = Model::new();
        let solid = Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
        let faces: Vec<Shape> = model.explore(solid, NodeKind::Face).collect();
        let shell = model.new_empty(NodeKind::Shell);
        for &face in &faces[..5] {
            model.add(shell, face).unwrap();
        }
        let open = model.new_empty(NodeKind::Solid);
        model.add(open, shell).unwrap();
        let report = check(&model, open);
        assert!(report.has(ProblemKind::NotClosed, Severity::Error), "{report:?}");
    }

    #[test]
    fn inside_out_solid_is_reported() {
        let mut model = Model::new();
        let solid = Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
        let faces: Vec<Shape> = model.explore(solid, NodeKind::Face).collect();
        let shell = model.new_empty(NodeKind::Shell);
        for face in faces {
            model.add(shell, face.reversed()).unwrap();
        }
        let inverted = model.new_empty(NodeKind::Solid);
        model.add(inverted, shell).unwrap();
        let report = check(&model, inverted);
        assert!(report.has(ProblemKind::Geometry, Severity::Error), "{report:?}");
    }

    #[test]
    fn disconnected_wire_is_reported() {
        let mut model = Model::new();
        let p = |x, y| Point::new(x, y, 0.0);
        let v: Vec<_> = [p(0., 0.), p(1., 0.), p(5., 5.), p(6., 5.)].iter().map(|&q| model.add_vertex(q, LINEAR)).collect();
        let e1 = model.add_edge(v[0], v[1], LINEAR).unwrap();
        let e2 = model.add_edge(v[2], v[3], LINEAR).unwrap();
        let c1 = model.add_coedge(e1, Orientation::Forward).unwrap();
        let c2 = model.add_coedge(e2, Orientation::Forward).unwrap();
        let wire = model.add_wire(&[c1, c2]).unwrap();
        let face = model.new_empty(NodeKind::Face);
        model.set_face_surface(face, Surface::Plane(Plane::XY), LINEAR).unwrap();
        model.add(face, wire.into()).unwrap();
        let report = check(&model, face);
        assert!(report.has(ProblemKind::DisconnectedWire, Severity::Error), "{report:?}");
    }

    /// A bow tie: its boundary crosses itself in the middle.
    #[test]
    fn self_crossing_boundary_is_reported() {
        let mut model = Model::new();
        let p = |x, y| Point::new(x, y, 0.0);
        let mut polygon = |points: &[Point]| {
            let vertices: Vec<Shape> = points.iter().map(|&q| crate::make::vertex(&mut model, q)).collect();
            let edges: Vec<Shape> = (0..vertices.len()).map(|i| crate::make::edge(&mut model, vertices[i], vertices[(i + 1) % vertices.len()]).unwrap()).collect();
            let wire = crate::make::wire(&mut model, &edges).unwrap();
            crate::make::face_on(&mut model, Surface::Plane(Plane::XY), wire).unwrap()
        };
        let square = polygon(&[p(0., 0.), p(1., 0.), p(1., 1.), p(0., 1.)]);
        let bow_tie = polygon(&[p(0., 0.), p(1., 1.), p(1., 0.), p(0., 1.)]);
        assert!(check(&model, square).problems.is_empty());
        let report = check(&model, bow_tie);
        assert!(report.has(ProblemKind::SelfIntersection, Severity::Error), "{report:?}");
    }

    #[test]
    fn vertex_off_its_plane_is_reported() {
        let mut model = Model::new();
        let p = Point::new;
        let flat = polygon_face(&mut model, &[p(0., 0., 0.), p(1., 0., 0.), p(1., 1., 0.)]);
        assert!(check(&model, flat).is_valid());
        let lifted = polygon_face(&mut model, &[p(0., 0., 0.), p(1., 0., 0.), p(1., 1., 0.5)]);
        let report = check(&model, lifted);
        assert!(report.has(ProblemKind::Geometry, Severity::Error), "{report:?}");
    }

    /// A ring 0.005 wide (radius 62.5 in one edge, 62.495 in 32 arcs) on a plane: valid,
    /// running anticlockwise. (Its outer circle sampled as a polygon of 16 sides falls short
    /// of it by far more than the ring's area, its inner one in 32 pieces by little: the ring
    /// came out inside out.)
    #[test]
    fn a_narrow_ring_with_its_circles_in_unlike_pieces_is_not_inside_out() {
        use crate::geometry::curve::{Circle, Curve};
        use crate::math::{Direction, Frame};
        let mut model = Model::new();
        let circle = |r: f64| Curve::Circle(Circle::new(Frame::new(Point::ORIGIN, Direction::Z, Direction::X), r));
        let outer = crate::make::edge_from_curve(&mut model, circle(62.5)).unwrap();
        let outer = crate::make::wire(&mut model, &[outer]).unwrap();
        let face = crate::make::planar_face(&mut model, outer).unwrap();
        let step = std::f64::consts::TAU / 32.0;
        let arcs: Vec<Shape> = (0..32).map(|k| crate::make::edge_from_curve_range(&mut model, circle(62.495), k as f64 * step, (k + 1) as f64 * step).unwrap()).collect();
        let inner = crate::make::wire(&mut model, &arcs).unwrap();
        let ring = crate::make::face_with_holes(&mut model, face, &[inner]).unwrap();
        let report = check(&model, ring);
        assert!(report.problems.is_empty(), "{report:?}");
        let area = crate::properties::area(&model, ring).mass;
        assert!((area - std::f64::consts::PI * (62.5f64.powi(2) - 62.495f64.powi(2))).abs() < 1e-6, "{area}");
    }
}
