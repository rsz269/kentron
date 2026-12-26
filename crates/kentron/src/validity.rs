//! Checking that a shape is a valid boundary representation.

use std::collections::HashMap;

use crate::geometry::curve2::Curve2;
use crate::geometry::surface::Surface;
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Point, Point2, Vector};
use crate::tolerance::{LINEAR, PARAMETRIC};
use crate::properties;
use crate::topo::{AnyId, Defect, EdgeId, EdgeUseId, FaceId, Kind, Model, Ref, SolidId, TypedId, VertexId};

/// One defect found by a check.
#[derive(Debug, Clone, PartialEq)]
pub struct Problem {
    /// The node the problem was found on.
    pub node: AnyId,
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
    /// Consecutive coedges of a wire do not share a vertex.
    DisconnectedWire,
    /// A face has a surface but no wires.
    FaceWithoutBoundary,
    /// A shell bounding a solid is open: an edge is not shared by exactly two of its faces,
    /// in opposite directions.
    NotClosed,
    /// A compound that holds itself, directly or through others.
    Cycle,
    /// A face's boundary crosses itself: two of its edges (or one) cross away from a vertex
    /// they share.
    SelfIntersection,
    /// A face's boundary runs clockwise in its surface's parameters: the face is inside
    /// out against its own surface.
    InvertedFace,
    /// Any geometric defect found by [`check`].
    Geometry,
}

/// The problems found; [`Report::is_valid`] when there is no error.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Report {
    pub problems: Vec<Problem>,
}

fn severity_of(s: Severity) -> crate::pieces::set3::Severity {
    match s {
        Severity::Error => crate::pieces::set3::Severity::Error,
        Severity::Warning => crate::pieces::set3::Severity::Warning,
    }
}

impl Report {
    /// True if no problem is an error (warnings are allowed).
    pub fn is_valid(&self) -> bool {
        let severities: Vec<crate::pieces::Severity> = self.problems.iter().map(|p| match p.severity {
            Severity::Error => crate::pieces::Severity::Error,
            Severity::Warning => crate::pieces::Severity::Warning,
        }).collect();
        crate::pieces::is_valid(&severities)
    }

    pub fn errors(&self) -> impl Iterator<Item = &Problem> {
        crate::pieces::set3::of_severity(&self.problems, |p: &Problem| severity_of(p.severity), crate::pieces::set3::Severity::Error)
    }

    pub fn warnings(&self) -> impl Iterator<Item = &Problem> {
        crate::pieces::set3::of_severity(&self.problems, |p: &Problem| severity_of(p.severity), crate::pieces::set3::Severity::Warning)
    }

    /// True if some problem of `kind` has `severity`.
    pub fn has(&self, kind: ProblemKind, severity: Severity) -> bool {
        crate::pieces::set3::has(&self.problems, |p: &Problem| (p.kind, severity_of(p.severity)), kind, severity_of(severity))
    }
}

/// Two sub-shapes of a shape that meet although they share no vertex (see
/// [`self_interferences`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interference {
    pub first: Ref,
    pub second: Ref,
}

/// The pairs of `shape`'s vertices, edges and faces that touch or cross although they
/// share no vertex: within the sum of their tolerances of each other. Vertices first, then
/// edges, then faces; each pair in that order. (Sub-shapes sharing a vertex are not
/// checked.)
pub fn self_interferences(model: &mut Model, shape: Ref) -> crate::error::Result<Vec<Interference>> {
    struct Item {
        shape: Ref,
        vertices: Vec<AnyId>,
        bbox: crate::math::BoundingBox,
        tolerance: f64,
    }
    let mut items = Vec::new();
    for kind in [Kind::Vertex, Kind::Edge, Kind::Face] {
        for s in model.occurrences(&shape, kind)? {
            if kind == Kind::Edge && EdgeId::from_any(s.id).and_then(|e| model.edge(e).ok()).is_none_or(|e| e.is_degenerate()) {
                continue;
            }
            let tolerance = model.tolerance_of(s.id)?.unwrap_or(0.0);
            let vertices = model.ids_below(s.id, Kind::Vertex)?;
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
pub fn shells_closed(model: &Model, shape: Ref) -> bool {
    model.ids_below(shape.id, Kind::Solid).unwrap_or_default().into_iter().all(|solid| {
        model.children(solid).unwrap_or_default().into_iter().filter(|c| !c.embedded).all(|shell| edge_uses(model, shell).into_iter().all(|(_, (forward, reversed))| forward == reversed))
    })
}

/// Whether `shape` is closed in its topology: an edge starting and ending at one vertex, a
/// wire whose last edge returns to its first vertex, a shell whose every edge (but
/// degenerate ones) its faces use at least twice, a seam counting twice. Anything else is
/// not.
pub fn is_closed(model: &Model, shape: Ref) -> bool {
    match shape.kind() {
        Kind::Edge => EdgeId::from_any(shape.id).and_then(|e| model.edge(e).ok()).is_some_and(|e| e.is_closed()),
        Kind::Wire => crate::topo::WireId::from_any(shape.id).is_some_and(|w| model.wire_is_closed(w).unwrap_or(false)),
        Kind::Shell => {
            let uses: Vec<(u64, bool)> = crate::boolean::refs::every_use(model, &shape, Kind::Face)
                .iter()
                .flat_map(|f| crate::boolean::refs::every_use(model, f, Kind::Edge))
                .filter_map(|e| {
                    let id = EdgeId::from_any(e.id)?;
                    Some((id.index() as u64, model.edge(id).ok()?.is_degenerate()))
                })
                .collect();
            crate::pieces::set28::shell_closes(&uses)
        }
        _ => false,
    }
}

/// Whether `shell` is closed: each of its (not degenerate) edges used by its faces once each
/// way.
pub(crate) fn shell_closed(model: &Model, shell: Ref) -> bool {
    edge_uses(model, shell).into_iter().all(|(_, (forward, reversed))| forward == reversed)
}

/// Checks the topology and geometry of `shape` and everything below it: closed wires and
/// shells, consistent orientations, vertices and pcurves within tolerance of the curves and
/// surfaces they lie on, ...
pub fn check(model: &Model, shape: Ref) -> Report {
    check_with(model, shape, true)
}

/// [`check`], but for whether solids enclose a volume: for those asking after other problems,
/// that being the one thing here that integrates over every face.
pub(crate) fn check_unmeasured(model: &Model, shape: Ref) -> Report {
    check_with(model, shape, false)
}

fn check_with(model: &Model, shape: Ref, measure: bool) -> Report {
    let mut checker = Checker { model, report: Report::default(), measure };
    // The structure first: what the model itself finds amiss below the shape.
    match model.check_below(shape.id) {
        Ok(defects) => checker.structure(defects),
        Err(e) => checker.error(shape.id, ProblemKind::DanglingReference, format!("{e}")),
    }
    for node in model.all_below(shape.id).unwrap_or_default() {
        match node {
            AnyId::Vertex(v) => checker.vertex(v),
            AnyId::Edge(e) => checker.edge(e),
            AnyId::Face(f) => checker.face(f),
            AnyId::Solid(s) => checker.solid(s),
            // Edge uses, loops, wires and shells hold together as the structure says; a
            // compound only groups shapes, and a solid group solids sharing faces, which are
            // checked in turn.
            _ => {}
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
    fn problem(&mut self, node: impl Into<AnyId>, kind: ProblemKind, severity: Severity, description: String) {
        self.report.problems.push(Problem { node: node.into(), kind, severity, description });
    }

    fn error(&mut self, node: impl Into<AnyId>, kind: ProblemKind, description: String) {
        self.problem(node, kind, Severity::Error, description);
    }

    /// The model's structural defects as problems: references to nothing, owners and lists
    /// disagreeing, loops and wires with gaps, bad numbers. (Defects of the model's own
    /// rules this check never looked into are left to `Model::check`.)
    fn structure(&mut self, defects: Vec<Defect>) {
        for d in defects {
            let (node, kind): (AnyId, ProblemKind) = match &d {
                Defect::Missing { from, .. } => (*from, ProblemKind::DanglingReference),
                Defect::ListedTwice { parent, .. } => (*parent, ProblemKind::InconsistentLink),
                Defect::OwnerMismatch { listed_in, .. } => (*listed_in, ProblemKind::InconsistentLink),
                Defect::NotListedByOwner { owner, .. } => (*owner, ProblemKind::InconsistentLink),
                Defect::OpenLoop { lp, .. } => (self.model.loop_(*lp).ok().and_then(|l| l.owner()).map_or(AnyId::from(*lp), AnyId::from), ProblemKind::DisconnectedWire),
                Defect::WireGap { wire, .. } => (AnyId::from(*wire), ProblemKind::DisconnectedWire),
                Defect::BadTolerance(id) => (*id, ProblemKind::Geometry),
                Defect::BadPoint(v) => (AnyId::from(*v), ProblemKind::Geometry),
                Defect::BadRange(e) | Defect::DegenerateNotClosed(e) => (AnyId::from(*e), ProblemKind::Geometry),
                Defect::BadRange2(u) => (AnyId::from(*u), ProblemKind::Geometry),
                _ => continue,
            };
            self.error(node, kind, format!("{d:?}"));
        }
    }

    fn vertex(&mut self, id: VertexId) {
        let Ok(v) = self.model.vertex(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        let p = v.point();
        if ![p.x, p.y, p.z, v.tolerance()].iter().all(|c| c.is_finite()) || v.tolerance() < 0.0 {
            self.error(id, ProblemKind::Geometry, format!("{id:?} has a non-finite point or bad tolerance"));
        }
    }

    fn edge(&mut self, id: EdgeId) {
        let Ok(edge) = self.model.edge(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        let tolerance = edge.tolerance();
        let Some(curve) = edge.curve() else { return };
        let (first, last) = edge.range();
        // Each end vertex lies on the curve at its end of the range.
        for (vertex, t) in [(edge.start(), first), (edge.end(), last)] {
            let Ok(v) = self.model.vertex(vertex) else { continue };
            let gap = curve.point(t).distance(v.point());
            if gap > tolerance.max(v.tolerance()) {
                self.error(id, ProblemKind::Geometry, format!("{vertex:?} is {gap} away from the curve of {id:?} at {t}"));
            }
        }
    }

    fn face(&mut self, id: FaceId) {
        let Ok(face) = self.model.face(id) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        let loop_ids = face.loops().to_vec();
        let tolerance = face.tolerance();
        let flipped = face.flipped();
        let surface = face.surface().clone();
        if loop_ids.is_empty() {
            self.problem(id, ProblemKind::FaceWithoutBoundary, Severity::Warning, format!("{id:?} has no loops"));
        }
        let mut all = Vec::new();
        let mut loops = Vec::new();
        for l in loop_ids {
            let Ok(lp) = self.model.loop_(l) else { continue };
            let uses = lp.uses().to_vec();
            for &c in &uses {
                let Ok((start, _)) = self.model.edge_use_ends(c) else { continue };
                let Ok(vertex) = self.model.vertex(start) else { continue };
                let distance = surface_distance(&surface, vertex.point()).unwrap_or(0.0);
                if distance > tolerance + vertex.tolerance() {
                    self.error(id, ProblemKind::Geometry, format!("{start:?} is {distance} away from the surface of {id:?}"));
                }
                self.same_parameter(id, c, &surface, tolerance);
            }
            self.closed_in_parameters(id, &uses, &surface, tolerance);
            all.extend(uses.iter().copied());
            loops.push(uses);
        }
        self.boundary_crossings(id, &all, &surface);
        // (A face turned against its surface runs its loops the other way round.)
        if signed_area_in_parameters(self.model, &loops, &surface).is_some_and(|(area, size)| (if flipped { -area } else { area }) < -1e-6 * size) {
            self.error(id, ProblemKind::InvertedFace, format!("the boundary of {id:?} runs clockwise in its surface's parameters (the face is inside out)"));
        }
    }

    /// The surface at an edge use's pcurve point follows the edge's curve (or, for a
    /// degenerate edge, stays at its vertex) at equal parameters.
    fn same_parameter(&mut self, face: FaceId, coedge: EdgeUseId, surface: &Surface, face_tolerance: f64) {
        let Some((pcurve, first, last)) = self.model.curve2_of(coedge) else {
            if !matches!(surface, Surface::Plane(_)) {
                self.error(face, ProblemKind::Geometry, format!("{coedge:?} has no pcurve on {face:?}"));
            }
            return;
        };
        let Ok(edge_id) = self.model.edge_use(coedge).map(|u| u.edge()) else { return };
        let Ok(edge) = self.model.edge(edge_id) else { return };
        let tolerance = edge.tolerance() + face_tolerance;
        let (edge_first, edge_last) = edge.range();
        let curve = edge.curve();
        let pole = self.model.vertex(edge.start()).ok().map(|v| v.point());
        if curve.is_some() && ((edge_first - first).abs() > PARAMETRIC || (edge_last - last).abs() > PARAMETRIC) {
            self.error(face, ProblemKind::Geometry, format!("{coedge:?} and {edge_id:?} have different ranges"));
            return;
        }
        const SAMPLES: usize = 8;
        for i in 0..=SAMPLES {
            let t = first + (last - first) * i as f64 / SAMPLES as f64;
            let uv = pcurve.point(t);
            let on_surface = surface.point(uv.x, uv.y);
            let expected = match (curve, pole) {
                (Some(curve), _) => curve.point(t),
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
    fn closed_in_parameters(&mut self, face: FaceId, coedges: &[EdgeUseId], surface: &Surface, tolerance: f64) {
        let ends: Vec<_> = coedges
            .iter()
            .map(|&c| {
                let (pcurve, first, last) = self.model.curve2_of(c)?;
                let reversed = self.model.edge_use(c).ok()?.reversed();
                let (a, b) = (pcurve.point(first), pcurve.point(last));
                Some(if reversed { (b, a) } else { (a, b) })
            })
            .collect();
        let periods = [surface.u_period(), surface.v_period()];
        for i in 0..ends.len() {
            let (Some((_, end)), Some((start, _))) = (ends[i], ends[(i + 1) % ends.len()]) else { continue };
            // They meet on the surface within the face's tolerance or the tolerance of the
            // vertex where they meet, and on the same side of any seam (not a period
            // apart).
            let at = self.model.edge_use_ends(coedges[i]).ok().and_then(|(_, v)| self.model.vertex(v).ok()).map_or(0.0, |v| v.tolerance());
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

    /// The face's boundary does not cross itself: no two of its edge uses' pcurves (in one
    /// loop or two) cross, nor one itself, other than at a vertex they share.
    fn boundary_crossings(&mut self, face: FaceId, coedges: &[EdgeUseId], surface: &Surface) {
        // (Kept with the face: an operation changes a few faces of a solid, and checking it
        // again looks into all of them.)
        struct Crossing(Option<(EdgeId, EdgeId, Point)>);
        let found = match crate::topo::fingerprint(self.model, &Ref::to(face)) {
            Ok(print) => crate::topo::memo(self.model, face.into(), print, || Crossing(boundary_crossing(self.model, coedges, surface))),
            Err(_) => std::sync::Arc::new(Crossing(boundary_crossing(self.model, coedges, surface))),
        };
        if let Some((e1, e2, p)) = found.0 {
            self.error(face, ProblemKind::SelfIntersection, format!("the boundary of {face:?} crosses itself ({e1:?} and {e2:?}) at {p:?}"));
        }
    }

    fn solid(&mut self, id: SolidId) {
        let Ok(children) = self.model.children(id.into()) else {
            return self.error(id, ProblemKind::DanglingReference, format!("{id:?} is missing"));
        };
        for shell in children.into_iter().filter(|c| !c.embedded) {
            self.closed_shell(id, Ref::to(shell.id));
        }
        if self.measure && self.report.is_valid() {
            // (Its shells are closed: from its faces' terms, which the model keeps.)
            let forward = Ref::to(id);
            let volume = properties::solid_volume(self.model, forward).map_or_else(|| properties::volume(self.model, forward).mass, |(v, _)| v);
            if volume <= 0.0 {
                self.error(id, ProblemKind::Geometry, format!("{id:?} encloses no volume (inside out?): {volume}"));
            }
        }
    }

    /// Every edge of a shell bounding a solid must be used as many times in one direction as
    /// in the other: usually twice, by two faces (or by one face along a seam); four times
    /// where the solid touches itself along the edge.
    fn closed_shell(&mut self, solid: SolidId, shell: Ref) {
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

/// A face's area in its surface's parameters, signed (positive where its outer loop runs
/// counter-clockwise, its holes clockwise), with the sum of its loops' unsigned areas: its
/// loops (edge uses, in order). `None` where a loop has no pcurves or does not close in the
/// parameters (it runs round a period, as a band round a cylinder: it encloses no area
/// there).
fn signed_area_in_parameters(model: &Model, loops: &[Vec<EdgeUseId>], surface: &Surface) -> Option<(f64, f64)> {
    let (mut signed, mut size) = (0.0, 0.0);
    for uses in loops {
        let area = loop_area_in_parameters(model, uses, surface)?;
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
/// counter-clockwise), its edge uses `coedges` run in order, each its way; `None` as for
/// [`signed_area_in_parameters`].
pub(crate) fn loop_area_in_parameters(model: &Model, coedges: &[EdgeUseId], surface: &Surface) -> Option<f64> {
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
        let (pcurve, first, last) = model.curve2_of(c)?;
        let reversed = model.edge_use(c).ok()?.reversed();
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
    Some(0.5 * twice)
}

pub fn holes_outside(model: &Model, shape: Ref) -> Vec<Ref> {
    crate::pieces::holes_outside(model, shape)
}

/// The faces of `shape` one of whose loops crosses itself, away from its vertices, as
/// a bow tie does: two of its pieces passing through
/// one another, the loop winding round the four corners between them three different numbers
/// of times. A loop only running back along itself or touching itself (a spike of no width,
/// down and up again, its sides split at other points; a vertex on another piece of it),
/// which still winds round each point no more than once and one way, bounds a region and is
/// no crossing, however its pieces along one line happen to meet within rounding. (Loops
/// crossing one another are [`boundary_crossings`]'
/// too.)
pub fn self_crossing_loops(model: &Model, shape: Ref) -> Vec<Ref> {
    let mut out = Vec::new();
    for face in model.occurrences(&shape, Kind::Face).unwrap_or_default() {
        let Some(id) = FaceId::from_any(face.id) else { continue };
        let Ok(record) = model.face(id) else { continue };
        let surface = record.surface();
        let crossing = record.loops().iter().filter_map(|&l| model.loop_(l).ok()).any(|l| boundary_crossing_near(model, l.uses(), surface, true).is_some());
        if crossing {
            out.push(face);
        }
    }
    out
}

pub fn boundary_crossings(model: &Model, shape: Ref) -> Vec<(Ref, [Ref; 2])> {
    let mut out = Vec::new();
    for face in model.occurrences(&shape, Kind::Face).unwrap_or_default() {
        let Some(id) = FaceId::from_any(face.id) else { continue };
        let Ok(record) = model.face(id) else { continue };
        let coedges = loop_uses(model, id);
        if let Some((e1, e2, _)) = boundary_crossing(model, &coedges, record.surface()) {
            out.push((face, [Ref::to(e1), Ref::to(e2)]));
        }
    }
    out
}

/// Two edges whose pcurves cross on `surface` (or one crossing itself), and where, among the
/// coedges `coedges` of a face: away from a vertex they share, and not only touching.
fn boundary_crossing(model: &Model, coedges: &[EdgeUseId], surface: &Surface) -> Option<(EdgeId, EdgeId, Point)> {
    boundary_crossing_near(model, coedges, surface, false).map(|(e1, e2, p, _)| (e1, e2, p))
}

/// Where the boundaries of the faces `faces` cross themselves just beside a vertex the two
/// edges share (within `reach` of it, past the tolerances): the vertex's tolerance raised to
/// cover the crossing, as where two edges meet it at a shallow angle, their curves found only
/// to their tolerances, they cross a little way from it. Crossings farther away are left.
pub(crate) fn cover_crossings_at_vertices(model: &mut Model, faces: &[Ref], reach: f64) {
    for &face in faces {
        let Some(id) = FaceId::from_any(face.id) else { continue };
        let Ok(record) = model.face(id) else { continue };
        let surface = record.surface().clone();
        let coedges = loop_uses(model, id);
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
fn boundary_crossing_near(model: &Model, coedges: &[EdgeUseId], surface: &Surface, wound: bool) -> Option<(EdgeId, EdgeId, Point, Option<(VertexId, f64)>)> {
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
        let Ok(coedge) = model.edge_use(c) else { continue };
        let edge = coedge.edge();
        let reversed = coedge.reversed();
        let Some((curve, first, last)) = model.curve2_of(c) else { continue };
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
    let ring_uv: Vec<[f64; 2]> = ring.iter().map(|q| [q.x, q.y]).collect();
    let winding = |p: Point2| -> i64 { crate::pieces::set3::winding(&ring_uv, [p.x, p.y]) };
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
        let reach = model.edge(run1.edge).map_or(0.0, |e| e.tolerance()) + model.edge(run2.edge).map_or(0.0, |e| e.tolerance());
        let ends = |e: EdgeId| -> Vec<VertexId> { model.edge(e).map_or(Vec::new(), |e| vec![e.start(), e.end()]) };
        let (ends1, ends2) = (ends(run1.edge), ends(run2.edge));
        let shared: Vec<(VertexId, f64, f64)> = ends1.iter().filter(|v| ends2.contains(v)).filter_map(|&v| model.vertex(v).ok().map(|x| (v, x.point().distance(p), x.tolerance()))).collect();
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

/// How many times each (not degenerate) edge of a shell is used forward and reversed: by
/// every boundary use of every face the shell holds (each time it holds it), the use's
/// direction composed with the face's and the shell's.
fn edge_uses(model: &Model, shell: Ref) -> HashMap<AnyId, (usize, usize)> {
    let mut uses: HashMap<AnyId, (usize, usize)> = HashMap::new();
    for face in model.children(shell.id).unwrap_or_default() {
        let Some(f) = FaceId::from_any(face.id) else { continue };
        for u in loop_uses(model, f) {
            let Ok(record) = model.edge_use(u) else { continue };
            if model.edge(record.edge()).is_ok_and(|e| e.is_degenerate()) {
                continue;
            }
            let entry = uses.entry(AnyId::from(record.edge())).or_default();
            if record.reversed() ^ face.reversed ^ shell.reversed {
                entry.1 += 1;
            } else {
                entry.0 += 1;
            }
        }
    }
    uses
}

/// Checks the consistency of the model's records: everything [`check_model_structure`]
/// checks, plus topological sanity such as coedges whose edges connect along their wire
/// and seam coedge pairs with opposite orientations, and numbers that are not numbers (bad
/// tolerances, points and ranges). Geometry is not otherwise checked (see [`check`]).
pub fn check_model(model: &Model) -> Report {
    let defects = model.check();
    let mut checker = Checker { model, report: Report::default(), measure: false };
    // (The defects of the model's own rules the shape checks leave to it.)
    for d in &defects {
        let (node, kind): (AnyId, ProblemKind) = match d {
            Defect::EdgeOverused { face, .. } => (AnyId::from(*face), ProblemKind::InconsistentLink),
            Defect::SeveralOuterLoops(face) => (AnyId::from(*face), ProblemKind::InconsistentLink),
            Defect::EmptyLoop(lp) => (AnyId::from(*lp), ProblemKind::DisconnectedWire),
            Defect::EmptyWire(wire) => (AnyId::from(*wire), ProblemKind::DisconnectedWire),
            Defect::MissingCurve2(edge_use) => (AnyId::from(*edge_use), ProblemKind::Geometry),
            Defect::ForbiddenMember { compound, .. } => (AnyId::from(*compound), ProblemKind::InconsistentLink),
            Defect::ForbiddenEmbedded { solid, .. } => (AnyId::from(*solid), ProblemKind::InconsistentLink),
            Defect::CompoundCycle(compound) => (AnyId::from(*compound), ProblemKind::Cycle),
            Defect::NotRigid { parent, .. } => (*parent, ProblemKind::Geometry),
            Defect::UnsharedSolid { group, .. } => (AnyId::from(*group), ProblemKind::InconsistentLink),
            Defect::MeshPathWithoutMesh(edge_use) | Defect::BadMeshPath(edge_use) => (AnyId::from(*edge_use), ProblemKind::InconsistentLink),
            _ => continue,
        };
        checker.error(node, kind, format!("{d:?}"));
    }
    checker.structure(defects);
    checker.report
}

/// The structural part of [`check_model`]: ids referring to removed or missing records,
/// use entries disagreeing with their parent or child, slots disagreeing with their owner.
pub fn check_model_structure(model: &Model) -> Report {
    let mut checker = Checker { model, report: Report::default(), measure: false };
    checker.structure(model.check());
    checker.report.problems.retain(|p| matches!(p.kind, ProblemKind::DanglingReference | ProblemKind::InconsistentLink));
    checker.report
}

/// The edge uses of face `f`'s loops, loop after loop (its embedded edges left out).
fn loop_uses(model: &Model, f: FaceId) -> Vec<EdgeUseId> {
    let Ok(face) = model.face(f) else { return Vec::new() };
    face.loops().iter().filter_map(|&l| model.loop_(l).ok()).flat_map(|l| l.uses().iter().copied()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::surface::Plane;
    use crate::math::Point;
    use crate::primitives::Cuboid;
    use crate::tolerance::LINEAR;

    /// A straight edge from `a` to `b` (vertices `va`, `vb`).
    fn segment(model: &mut Model, va: VertexId, vb: VertexId, a: Point, b: Point) -> EdgeId {
        use crate::geometry::curve::{Curve, Line};
        let line = Curve::Line(Line::new(a, crate::math::Direction::try_from_vector(b - a).unwrap()));
        model.add_edge(va, vb, Some(line), (0.0, a.distance(b)), LINEAR).unwrap()
    }

    /// A face on the XY plane bounded by the polygon through `points` (straight edges).
    fn polygon_face(model: &mut Model, points: &[Point]) -> Ref {
        let vertices: Vec<_> = points.iter().map(|&p| model.add_vertex(p, LINEAR).unwrap()).collect();
        let n = vertices.len();
        let uses: Vec<_> = (0..n)
            .map(|i| {
                let edge = segment(model, vertices[i], vertices[(i + 1) % n], points[i], points[(i + 1) % n]);
                model.add_edge_use(edge, false, None).unwrap()
            })
            .collect();
        let lp = model.add_loop(&uses, crate::topo::LoopRole::Outer).unwrap();
        Ref::to(model.add_face(Surface::Plane(Plane::XY), LINEAR, false, &[lp]).unwrap())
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
        let (seam, mate) = model
            .below::<FaceId>(solid.id)
            .unwrap()
            .into_iter()
            .find_map(|f| {
                let uses = loop_uses(&model, f);
                uses.iter().enumerate().find_map(|(i, &u)| {
                    let e = model.edge_use(u).unwrap().edge();
                    uses[i + 1..].iter().copied().find(|&w| model.edge_use(w).unwrap().edge() == e).map(|w| (u, w))
                })
            })
            .unwrap();
        let (a, b) = (model.edge_use(seam).unwrap().curve2().unwrap().clone(), model.edge_use(mate).unwrap().curve2().unwrap().clone());
        model.set_edge_use_curve2(seam, Some(b)).unwrap();
        model.set_edge_use_curve2(mate, Some(a)).unwrap();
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
            .below::<EdgeId>(solid.id)
            .unwrap()
            .into_iter()
            .find(|&e| matches!(model.edge(e).unwrap().curve(), Some(Curve::Circle(_))))
            .unwrap();
        let bigger = Curve::Circle(Circle::new(Frame::new(Point::ORIGIN, Direction::Z, Direction::X), 2.5));
        model.set_edge_curve(circle, Some(bigger), (0.0, std::f64::consts::TAU)).unwrap();
        let report = check(&model, solid);
        assert!(report.has(ProblemKind::Geometry, Severity::Error), "{report:?}");
    }

    /// A face whose boundary runs clockwise in its surface's parameters (its plane turned
    /// over under it) is inside out: reported.
    #[test]
    fn faces_inside_out_against_their_surfaces_are_reported() {
        let mut model = Model::new();
        let corners = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)];
        let edges: Vec<Ref> = (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                crate::make::edge_between(&mut model, Point::new(a.0, a.1, 0.0), Point::new(b.0, b.1, 0.0)).unwrap()
            })
            .collect();
        let wire = crate::make::wire(&mut model, &edges).unwrap();
        let face = crate::make::planar_face(&mut model, wire).unwrap();
        assert!(!check(&model, face).has(ProblemKind::InvertedFace, Severity::Error));
        // The face turned against its surface: its loops now run clockwise for its side.
        let id = FaceId::from_any(face.id).unwrap();
        let flipped = model.face(id).unwrap().flipped();
        model.set_face_flipped(id, !flipped).unwrap();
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
        let faces: Vec<_> = model.occurrences(&solid, Kind::Face).unwrap().iter().map(|f| crate::topo::kernel::child_of::<FaceId>(f).unwrap()).collect();
        let shell = model.add_shell(&faces[..5]).unwrap();
        let open = Ref::to(model.add_solid(&[crate::topo::Child::forward(shell)]).unwrap());
        let report = check(&model, open);
        assert!(report.has(ProblemKind::NotClosed, Severity::Error), "{report:?}");
    }

    #[test]
    fn inside_out_solid_is_reported() {
        let mut model = Model::new();
        let solid = Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
        let faces: Vec<_> = model.occurrences(&solid, Kind::Face).unwrap().iter().map(|f| crate::topo::kernel::child_of::<FaceId>(&f.flipped()).unwrap()).collect();
        let shell = model.add_shell(&faces).unwrap();
        let inverted = Ref::to(model.add_solid(&[crate::topo::Child::forward(shell)]).unwrap());
        let report = check(&model, inverted);
        assert!(report.has(ProblemKind::Geometry, Severity::Error), "{report:?}");
    }

    #[test]
    fn disconnected_wire_is_reported() {
        let mut model = Model::new();
        let p = |x, y| Point::new(x, y, 0.0);
        let points = [p(0., 0.), p(1., 0.), p(5., 5.), p(6., 5.)];
        let v: Vec<_> = points.iter().map(|&q| model.add_vertex(q, LINEAR).unwrap()).collect();
        let e1 = segment(&mut model, v[0], v[1], points[0], points[1]);
        let e2 = segment(&mut model, v[2], v[3], points[2], points[3]);
        let c1 = model.add_edge_use(e1, false, None).unwrap();
        let c2 = model.add_edge_use(e2, false, None).unwrap();
        let lp = model.add_loop(&[c1, c2], crate::topo::LoopRole::Outer).unwrap();
        let face = Ref::to(model.add_face(Surface::Plane(Plane::XY), LINEAR, false, &[lp]).unwrap());
        let report = check(&model, face);
        assert!(report.has(ProblemKind::DisconnectedWire, Severity::Error), "{report:?}");
    }

    /// A bow tie: its boundary crosses itself in the middle.
    #[test]
    fn self_crossing_boundary_is_reported() {
        let mut model = Model::new();
        let p = |x, y| Point::new(x, y, 0.0);
        let mut polygon = |points: &[Point]| {
            let vertices: Vec<Ref> = points.iter().map(|&q| crate::make::vertex(&mut model, q)).collect();
            let edges: Vec<Ref> = (0..vertices.len()).map(|i| crate::make::edge(&mut model, vertices[i], vertices[(i + 1) % vertices.len()]).unwrap()).collect();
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
        let arcs: Vec<Ref> = (0..32).map(|k| crate::make::edge_from_curve_range(&mut model, circle(62.495), k as f64 * step, (k + 1) as f64 * step).unwrap()).collect();
        let inner = crate::make::wire(&mut model, &arcs).unwrap();
        let ring = crate::make::face_with_holes(&mut model, face, &[inner]).unwrap();
        let report = check(&model, ring);
        assert!(report.problems.is_empty(), "{report:?}");
        let area = crate::properties::area(&model, ring).mass;
        assert!((area - std::f64::consts::PI * (62.5f64.powi(2) - 62.495f64.powi(2))).abs() < 1e-6, "{area}");
    }
}
