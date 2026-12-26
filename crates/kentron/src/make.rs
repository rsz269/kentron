//! Elementary topology construction: vertices, edges, wires.

use crate::error::{Error, Result};
use crate::geometry::curve::{Curve, Line};
use crate::geometry::curve2::Curve2;
use crate::geometry::surface::{Plane, Surface};
use crate::geometry::ParametricCurve;
use crate::math::{Direction, Point, Vector};
use crate::tolerance;
use crate::topo::{Directed, EdgeId, EdgeUseId, FaceId, LoopId, LoopRole, Model, Ref, TypedId, VertexId, WireId};

fn invalid(msg: impl Into<String>) -> Error {
    Error::InvalidInput(msg.into())
}

/// The vertex named by `shape`.
fn vertex_id(model: &Model, shape: Ref) -> Result<VertexId> {
    let id = VertexId::from_any(shape.id).ok_or_else(|| invalid(format!("{} is not a vertex", shape.id)))?;
    model.vertex(id)?;
    Ok(id)
}

/// The edge named by `shape`.
pub(crate) fn edge_id(model: &Model, shape: Ref) -> Result<EdgeId> {
    let id = EdgeId::from_any(shape.id).ok_or_else(|| invalid(format!("{} is not an edge", shape.id)))?;
    model.edge(id)?;
    Ok(id)
}

/// The wire named by `shape`.
fn wire_id(model: &Model, shape: Ref) -> Result<WireId> {
    let id = WireId::from_any(shape.id).ok_or_else(|| invalid(format!("{} is not a wire", shape.id)))?;
    model.wire(id)?;
    Ok(id)
}

/// The face named by `shape`.
pub(crate) fn face_id(model: &Model, shape: Ref) -> Result<FaceId> {
    let id = FaceId::from_any(shape.id).ok_or_else(|| invalid(format!("{} is not a face", shape.id)))?;
    model.face(id)?;
    Ok(id)
}

/// The curve of the edge `edge` refers to with its range, moved by its placement (its
/// orientation not applied); `None` for a degenerate edge or anything but a live edge.
pub(crate) fn edge_curve(model: &Model, edge: &Ref) -> Option<(Curve, f64, f64)> {
    use crate::math::Transformable;
    let record = model.edge(EdgeId::from_any(edge.id)?).ok()?;
    let (a, b) = record.range();
    let curve = record.curve()?;
    Some((edge.placement.map_or_else(|| curve.clone(), |t| curve.transformed(&t)), a, b))
}

/// The tolerance of the vertex, edge or face `shape` refers to (the linear tolerance for
/// other kinds).
pub(crate) fn tolerance_of(model: &Model, shape: &Ref) -> f64 {
    model.tolerance_of(shape.id).ok().flatten().unwrap_or(tolerance::LINEAR)
}

/// The edges of the wire `wire` refers to in its order of travel (backwards for a reversed
/// reference), each in the direction the wire runs it and with the wire's placement.
pub(crate) fn wire_edges(model: &Model, wire: &Ref) -> Result<Vec<Ref>> {
    let id = wire_id(model, *wire)?;
    let mut edges: Vec<Ref> = model
        .wire(id)?
        .edges()
        .iter()
        .map(|d| Ref { reversed: d.reversed ^ wire.reversed, placement: wire.placement, ..Ref::to(d.id) })
        .collect();
    if wire.reversed {
        edges.reverse();
    }
    Ok(edges)
}

/// A new vertex at `p`. Two calls with the same point make two distinct vertices. Panics
/// for a point that is not finite.
pub fn vertex(model: &mut Model, p: Point) -> Ref {
    Ref::to(model.add_vertex(p, tolerance::LINEAR).expect("a finite point"))
}

/// A straight edge between two existing vertices. Fails if they coincide.
pub fn edge(model: &mut Model, start: Ref, end: Ref) -> Result<Ref> {
    let (start, end) = (vertex_id(model, start)?, vertex_id(model, end)?);
    let (a, b) = (model.vertex(start)?.point(), model.vertex(end)?.point());
    let direction = Direction::try_from_vector(b - a)
        .filter(|_| a.distance(b) > tolerance::LINEAR)
        .ok_or_else(|| invalid("edge between coincident points"))?;
    let edge = model.add_edge(start, end, Some(Curve::Line(Line::new(a, direction))), (0.0, a.distance(b)), tolerance::LINEAR)?;
    Ok(Ref::to(edge))
}

/// A straight edge between two points, with new vertices. Fails if they coincide.
pub fn edge_between(model: &mut Model, start: Point, end: Point) -> Result<Ref> {
    if start.distance(end) <= tolerance::LINEAR {
        return Err(invalid("edge between coincident points"));
    }
    let (a, b) = (vertex(model, start), vertex(model, end));
    edge(model, a, b)
}

/// An edge along the whole of `curve` (closed if the curve is closed, e.g. a circle).
/// Fails for unbounded curves such as lines.
pub fn edge_from_curve(model: &mut Model, curve: Curve) -> Result<Ref> {
    let (first, last) = (curve.first_parameter(), curve.last_parameter());
    if first <= -tolerance::INFINITE || last >= tolerance::INFINITE {
        return Err(invalid("an edge needs a bounded curve"));
    }
    edge_from_curve_range(model, curve, first, last)
}

/// An edge along `curve` restricted to `[first, last]`. For a periodic curve, equal
/// parameters mean one full period starting there.
pub fn edge_from_curve_range(model: &mut Model, curve: Curve, first: f64, last: f64) -> Result<Ref> {
    let (first, last) = match curve.period() {
        Some(period) if (last - first).abs() <= tolerance::PARAMETRIC => (first, first + period),
        _ => (first, last),
    };
    let slack = tolerance::PARAMETRIC;
    let in_domain = curve.period().is_some()
        || (first >= curve.first_parameter() - slack && last <= curve.last_parameter() + slack);
    if !(first < last) || !in_domain || first <= -tolerance::INFINITE || last >= tolerance::INFINITE {
        return Err(invalid(format!("invalid edge range [{first}, {last}]")));
    }
    let (a, b) = (curve.point(first), curve.point(last));
    let start = model.add_vertex(a, tolerance::LINEAR)?;
    // A closed curve (a full circle) starts and ends at the same vertex.
    let end = if a.distance(b) <= tolerance::LINEAR { start } else { model.add_vertex(b, tolerance::LINEAR)? };
    Ok(Ref::to(model.add_edge(start, end, Some(curve), (first, last), tolerance::LINEAR)?))
}

/// The edge on `face` whose curve in the face's parameters is `profile`'s (a planar edge
/// in the plane z = 0, its x and y taken as u and v): its curve on the face's surface, at
/// the same parameters (exact on a plane, otherwise fitted within 1e-9 relative). Lines,
/// circles, ellipses and B-splines.
pub fn edge_on_face(model: &mut Model, face: Ref, profile: Ref) -> Result<Ref> {
    let (mut curve, first, last) = edge_curve(model, &profile).ok_or_else(|| invalid("a profile edge without a curve"))?;
    while let Curve::Trimmed(t) = curve {
        curve = t.basis().clone();
    }
    let xy = Plane::from_frame(crate::math::Frame::new(Point::ORIGIN, Direction::Z, Direction::X));
    let pcurve = crate::geometry::project::analytic_pcurve(&curve, &Surface::Plane(xy))
        .ok_or_else(|| invalid("a profile edge that is not a curve in the plane z = 0"))?;
    face_id(model, face)?;
    let surface = model.placed_surface(&face)?;
    let on = crate::io::brep::curve_on_surface(&pcurve, &surface, first, last)?;
    edge_from_curve_range(model, on, first, last)
}

/// The face on `surface` bounded by closed `wires` lying on it (the first its outer
/// boundary, the rest holes): each edge's curve in the surface's parameters projected,
/// placed across seams and poles, the outer boundary run counter-clockwise.
pub fn face_bounded_on(model: &mut Model, surface: Surface, wires: &[Ref]) -> Result<Ref> {
    use crate::io::faces::{align_periods, finish_face, project_fitted, CurveSpan, Gaps};
    let mut loops = Vec::with_capacity(wires.len());
    for (k, w) in wires.iter().enumerate() {
        let mut coedges = Vec::new();
        for e in wire_edges(model, w)? {
            let edge = EdgeId::from_any(e.id).expect("a wire holds edges");
            let (curve, first, last) = edge_curve(model, &e).ok_or_else(|| invalid("an edge without a curve"))?;
            let pcurve = project_fitted(&CurveSpan { curve: &curve, first, last }, &surface, false)?;
            coedges.push((edge, !e.reversed, pcurve, first, last));
        }
        align_periods(&mut coedges, &surface);
        loops.push((k == 0, coedges));
    }
    let mut gaps = Gaps::default();
    let face = finish_face(model, &mut gaps, &surface, tolerance::LINEAR, loops, true)?;
    gaps.apply(model)?;
    Ok(face)
}

/// A wire through `edges`, in order. Consecutive edges must meet: share a vertex, or have
/// end vertices within their tolerances, which are then merged (the later edge is made to
/// use the earlier one's vertex), as are the wire's two ends if they meet.
pub fn wire(model: &mut Model, edges: &[Ref]) -> Result<Ref> {
    wire_within(model, edges, 0.0)
}

/// Makes `edge` start (`at_start`) or end at `vertex` instead.
fn set_edge_end(model: &mut Model, edge: EdgeId, at_start: bool, vertex: VertexId) -> Result<()> {
    let record = model.edge(edge)?;
    let (start, end) = (record.start(), record.end());
    let (start, end) = if at_start { (vertex, end) } else { (start, vertex) };
    model.set_edge_vertices(edge, start, end)?;
    Ok(())
}

/// [`wire`], ends also counting as meeting where they lie within `tolerance` of each other:
/// the vertex kept where two are merged across a gap has its tolerance raised to cover it.
pub fn wire_within(model: &mut Model, edges: &[Ref], tolerance: f64) -> Result<Ref> {
    let gap_tolerance = tolerance;
    let ends = |model: &Model, e: EdgeId| -> Result<(VertexId, VertexId)> {
        let edge = model.edge(e)?;
        Ok((edge.start(), edge.end()))
    };
    let vertex = |model: &Model, v: VertexId| -> (Point, f64) {
        let record = model.vertex(v).expect("a live vertex");
        (record.point(), record.tolerance())
    };
    // Vertices that coincide within their tolerances count as the same (and get merged).
    let meet = |model: &Model, a: VertexId, b: VertexId| {
        let ((pa, ta), (pb, tb)) = (vertex(model, a), vertex(model, b));
        a == b || pa.distance(pb) <= ta.max(tb).max(tolerance::LINEAR).max(gap_tolerance)
    };
    // Merging `gone` into `kept` across a gap, for edge `edge`: `kept`'s tolerance and the
    // edge's cover the gap.
    let cover = |model: &mut Model, kept: VertexId, gone: VertexId, edge: EdgeId| -> Result<()> {
        let ((pk, tk), (pg, tg)) = (vertex(model, kept), vertex(model, gone));
        let gap = pk.distance(pg) + tg;
        if gap > tk {
            model.set_vertex_tolerance(kept, gap)?;
        }
        if gap > model.edge(edge)?.tolerance() {
            model.set_edge_tolerance(edge, gap)?;
        }
        Ok(())
    };
    // A wire holds its edges where they are: a placed edge is copied with its placement
    // applied.
    let mut placed = Vec::with_capacity(edges.len());
    for &e in edges {
        placed.push(if e.placement.is_none() { e } else { crate::modify::copy(model, e, false)? });
    }
    let ids: Vec<EdgeId> = placed.iter().map(|&e| edge_id(model, e)).collect::<Result<_>>()?;
    if ids.is_empty() {
        return Err(invalid("a wire needs at least one edge"));
    }
    // Orient each edge to continue from the previous one; the first edge runs as given,
    // unless only the other way leads to the second.
    let mut reversals = Vec::with_capacity(ids.len());
    let (mut start, mut end) = ends(model, ids[0])?;
    if placed[0].reversed {
        (start, end) = (end, start);
    }
    if let Some(&next) = ids.get(1) {
        let (a, b) = ends(model, next)?;
        if !meet(model, end, a) && !meet(model, end, b) && (meet(model, start, a) || meet(model, start, b)) {
            (start, end) = (end, start);
        }
    }
    let first_start = start;
    let natural = ends(model, ids[0])?;
    // (A closed edge keeps its given direction.)
    let forward = if natural.0 == natural.1 { !placed[0].reversed } else { (start, end) == natural };
    reversals.push(!forward);
    for &id in &ids[1..] {
        let (a, b) = ends(model, id)?;
        let (reversed, next_end) = if meet(model, end, a) {
            (false, b)
        } else if meet(model, end, b) {
            (true, a)
        } else {
            return Err(invalid(format!("{} does not continue the wire", AnyIdOf(id))));
        };
        // Make the edge use the wire's vertex where it only coincides with it.
        cover(model, end, if reversed { b } else { a }, id)?;
        set_edge_end(model, id, !reversed, end)?;
        reversals.push(reversed);
        end = next_end;
    }
    // Close the wire on its first vertex if its ends meet; a lone edge too, unless it is no
    // longer than the gap allowed (its middle then within that of its ends).
    let lone_edge_closes = |model: &Model| {
        edge_curve(model, &placed[0]).is_some_and(|(curve, first, last)| {
            let middle = curve.point(0.5 * (first + last));
            let gap = gap_tolerance.max(tolerance::LINEAR);
            [first_start, end].iter().all(|&v| vertex(model, v).0.distance(middle) > 2.0 * gap)
        })
    };
    if end != first_start && meet(model, end, first_start) && (ids.len() > 1 || lone_edge_closes(model)) {
        let last = *ids.last().expect("edges");
        let closing_at_start = *reversals.last().expect("edges");
        cover(model, first_start, end, last)?;
        set_edge_end(model, last, closing_at_start, first_start)?;
    }
    let directed: Vec<Directed<EdgeId>> = ids.iter().zip(reversals).map(|(&e, reversed)| Directed { id: e, reversed }).collect();
    Ok(Ref::to(model.add_wire(&directed)?))
}

/// Displays a typed id as its `AnyId`.
struct AnyIdOf<I>(I);

impl<I: Copy + Into<crate::topo::AnyId>> std::fmt::Display for AnyIdOf<I> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0.into())
    }
}

/// A face bounded by `wire`, on the plane containing it. Fails unless the wire is closed
/// and planar.
pub fn planar_face(model: &mut Model, wire: Ref) -> Result<Ref> {
    // A placed wire: the face of the wire where it is defined, placed like it.
    if wire.placement.is_some() {
        let face = planar_face(model, Ref { placement: None, ..wire })?;
        return Ok(Ref { placement: wire.placement, ..face });
    }
    let id = wire_id(model, wire)?;
    if !model.wire_is_closed(id)? {
        return Err(invalid("a planar face needs a closed wire"));
    }
    let (points, normal, tolerance) = wire_polygon(model, wire)?;
    // (`normal` is an area: a wire is degenerate when it is narrower than the tolerance, which
    // on a wire much smaller than a unit is far less area than the tolerance's value.)
    let extent = points.iter().map(|p| p.distance(points[0])).fold(0.0, f64::max);
    let normal = Direction::try_from_vector(normal)
        .filter(|_| normal.length() > tolerance * extent.min(1.0))
        .ok_or_else(|| invalid("the wire encloses no area"))?;
    let plane = Plane::new(points[0], normal);
    if points.iter().any(|&p| plane.distance(p) > tolerance) {
        return Err(invalid("the wire is not planar"));
    }
    face_with_boundary(model, Surface::Plane(plane), wire)
}

/// A face on the plane of the open `wire`, bounded by it as it is: an invalid face (its
/// boundary does not close). For callers that report a face's validity rather than fail on
/// it (CadQuery's `Face.makeFromWires`); [`planar_face`] fails instead.
pub fn open_face(model: &mut Model, wire: Ref) -> Result<Ref> {
    let plane = plane_of_wire(model, wire)?;
    face_with_boundary(model, Surface::Plane(plane), wire)
}

/// The plane containing `wire`, open or closed (an open one as if closed by a segment from
/// its end to its start), its normal such that the wire runs counter-clockwise about it.
/// Fails unless the wire is planar and not straight.
pub fn plane_of_wire(model: &Model, wire: Ref) -> Result<Plane> {
    let (points, normal, tolerance) = wire_polygon(model, wire)?;
    let normal = Direction::try_from_vector(normal)
        .filter(|_| normal.length() > tolerance * tolerance)
        .ok_or_else(|| invalid("the wire lies on no one plane"))?;
    let plane = Plane::new(points[0], normal);
    if points.iter().any(|&p| plane.distance(p) > tolerance) {
        return Err(invalid("the wire is not planar"));
    }
    Ok(plane)
}

/// Points along a closed wire in its direction of travel (a few per curved edge), its
/// Newell normal (pointing so that the wire runs counter-clockwise about it, with the
/// enclosed area as length) and the largest edge tolerance.
fn wire_polygon(model: &Model, wire: Ref) -> Result<(Vec<Point>, Vector, f64)> {
    let mut points = Vec::new();
    let mut tolerance = tolerance::LINEAR;
    for edge in wire_edges(model, &wire)? {
        let (curve, first, last) = edge_curve(model, &edge).ok_or_else(|| invalid("a planar face needs edges with curves"))?;
        tolerance = tolerance.max(tolerance_of(model, &edge));
        let samples = if matches!(curve, Curve::Line(_)) { 1 } else { 8 };
        for i in 0..samples {
            let s = i as f64 / samples as f64;
            let t = if edge.reversed { last - (last - first) * s } else { first + (last - first) * s };
            points.push(curve.point(t));
        }
    }
    if points.is_empty() {
        return Err(invalid("an empty wire"));
    }
    let n = points.len();
    // (About the wire's first point, not the origin: a small wire far from the origin has
    // an area far below the products of its points' positions, which cancel to rounding.)
    let normal = (0..n).fold(Vector::ZERO, |acc, i| {
        let (a, b) = (points[i] - points[0], points[(i + 1) % n] - points[0]);
        acc + a.cross(b) * 0.5
    });
    Ok((points, normal, tolerance))
}

/// The loop running round `wire` (as it is used: backwards for a reversed reference) on a
/// face on `surface`, each edge's 2D curve its curve in a plane's parameters (none on other
/// surfaces). The wire must be unplaced.
fn loop_of_wire(model: &mut Model, surface: &Surface, wire: Ref, role: LoopRole) -> Result<LoopId> {
    let edges = wire_edges(model, &Ref { placement: None, ..wire })?;
    let mut uses: Vec<EdgeUseId> = Vec::with_capacity(edges.len());
    for e in edges {
        let id = EdgeId::from_any(e.id).expect("a wire holds edges");
        let curve2 = match surface {
            Surface::Plane(_) => edge_curve(model, &e).and_then(|(c, _, _)| crate::geometry::project::analytic_pcurve(&c, surface)),
            _ => None,
        };
        uses.push(model.add_edge_use(id, e.reversed, curve2)?);
    }
    Ok(model.add_loop(&uses, role)?)
}

/// A face on `surface` bounded by `wire`, with 2D curves derived where the surface allows.
fn face_with_boundary(model: &mut Model, surface: Surface, wire: Ref) -> Result<Ref> {
    // (A placed wire: its copy where it is placed.)
    let wire = if wire.placement.is_none() { wire } else { crate::modify::copy(model, wire, false)? };
    let outer = loop_of_wire(model, &surface, wire, LoopRole::Outer)?;
    Ok(Ref::to(model.add_face(surface, tolerance::LINEAR, false, &[outer])?))
}

/// A face on `surface` bounded by the closed `wire`. On a plane the wire is used as the
/// outer boundary: reversed if it runs clockwise about the plane's normal; on other
/// surfaces it is used as given.
pub fn face_on(model: &mut Model, surface: Surface, wire: Ref) -> Result<Ref> {
    let id = wire_id(model, wire)?;
    if !model.wire_is_closed(id)? {
        return Err(invalid("a face needs a closed wire"));
    }
    let wire = match &surface {
        Surface::Plane(plane) => {
            let (points, normal, tolerance) = wire_polygon(model, wire)?;
            if let Some(&p) = points.iter().find(|&&p| plane.distance(p) > tolerance) {
                return Err(invalid(format!("the wire leaves the plane at {p:?}")));
            }
            if normal.dot(Vector::from(plane.normal())) < 0.0 { wire.flipped() } else { wire }
        }
        _ => wire,
    };
    face_with_boundary(model, surface, wire)
}

/// `face` with `holes` (closed wires lying on its surface, within it) cut out: a new face on
/// the same surface, bounded by the face's wires and the holes, each hole run clockwise in
/// the surface's parameters.
pub fn face_with_holes(model: &mut Model, face: Ref, holes: &[Ref]) -> Result<Ref> {
    use crate::geometry::curve2::BSplineCurve2;
    use crate::geometry::ParametricSurface;
    use crate::math::Point2;
    // (A placed face or hole: a copy with its placement applied.)
    let face = if face.placement.is_none() { face } else { crate::modify::copy(model, face, false)? };
    let face_id = face_id(model, face)?;
    let record = model.face(face_id)?;
    let (surface, flipped) = (record.surface().clone(), record.flipped());
    let tolerance = record.tolerance().max(tolerance::LINEAR);
    let mut loops: Vec<LoopId> = Vec::new();
    // The face's own loops, their uses again with the same curves on the surface.
    for l in record.loops().to_vec() {
        let role = model.loop_(l)?.role();
        let mut uses = Vec::new();
        for u in model.loop_(l)?.uses().to_vec() {
            let eu = model.edge_use(u)?;
            let (edge, reversed) = (eu.edge(), eu.reversed());
            let (pcurve, first, last) = model.curve2_of(u).ok_or_else(|| invalid("a face's edge without a curve on it"))?;
            uses.push(model.add_edge_use_over(edge, reversed, pcurve, (first, last))?);
        }
        loops.push(model.add_loop(&uses, role)?);
    }
    // The holes: each edge's curve on the surface, carried on across the surface's periods
    // from the one before; turned to run clockwise where they run the other way.
    let flip = flipped != face.reversed;
    let (u_period, v_period) = (surface.u_period(), surface.v_period());
    for &hole in holes {
        let hole = if hole.placement.is_none() { hole } else { crate::modify::copy(model, hole, false)? };
        let id = wire_id(model, hole)?;
        if !model.wire_is_closed(id)? {
            return Err(invalid("a hole needs a closed wire"));
        }
        let mut uses: Vec<(EdgeId, bool, BSplineCurve2, f64, f64)> = Vec::new();
        let mut previous: Option<Point2> = None;
        let mut uv: Vec<Point2> = Vec::new();
        // (In the order the wire holds its edges: which way round it runs is decided below.)
        for d in model.wire(id)?.edges().to_vec() {
            let (edge, reversed) = (d.id, d.reversed);
            let (curve, first, last) = edge_curve(model, &Ref::to(edge)).ok_or_else(|| invalid("a degenerate edge in a hole"))?;
            // (Within the edge's tolerance; else, a wire only near the surface (made on another
            // it approximates), the nearest points of the surface, each found from the last,
            // interpolated: adjacent edges' ends at the same points. The edge's tolerance then
            // raised to how far it strays.)
            let tol = model.edge(edge)?.tolerance().max(tolerance::LINEAR);
            let mut pcurve = crate::geometry::project::pcurve_on_range(&curve, &surface, first, last, tol)
                .or_else(|| {
                    let n = 64;
                    let ts: Vec<f64> = (0..=n).map(|k| first + (last - first) * k as f64 / n as f64).collect();
                    let mut from: Option<(f64, f64)> = None;
                    let uv: Vec<Point2> = ts
                        .iter()
                        .map(|&t| {
                            let (u, v, _) = crate::geometry::extrema::nearest_on_surface(curve.point(t), &surface, from);
                            from = Some((u, v));
                            Point2::new(u, v)
                        })
                        .collect();
                    crate::geometry::fit::interpolate_with_parameters(&uv, &ts).ok()
                })
                .ok_or_else(|| invalid("a hole's edge does not lie on the face's surface"))?;
            let strays = (0..=32)
                .map(|k| {
                    let t = first + (last - first) * k as f64 / 32.0;
                    let q = pcurve.point(t);
                    surface.point(q.x, q.y).distance(curve.point(t))
                })
                .fold(0.0, f64::max);
            if strays > model.edge(edge)?.tolerance() {
                model.set_edge_tolerance(edge, 1.5 * strays)?;
            }
            let (a, b) = (model.edge(edge)?.start(), model.edge(edge)?.end());
            for v in [a, b] {
                if 1.5 * strays > model.vertex(v)?.tolerance() {
                    model.set_vertex_tolerance(v, 1.5 * strays)?;
                }
            }
            let (start, end) = if reversed { (last, first) } else { (first, last) };
            if let Some(target) = previous {
                let at = pcurve.point(start);
                let shift = Point2::new(
                    u_period.map_or(0.0, |p| ((target.x - at.x) / p).round() * p),
                    v_period.map_or(0.0, |p| ((target.y - at.y) / p).round() * p),
                );
                if shift.x != 0.0 || shift.y != 0.0 {
                    let poles = pcurve.poles().iter().map(|q| Point2::new(q.x + shift.x, q.y + shift.y)).collect();
                    pcurve = BSplineCurve2::new(poles, pcurve.knots().to_vec(), pcurve.multiplicities().to_vec(), pcurve.degree());
                }
            }
            previous = Some(pcurve.point(end));
            uv.extend((0..16).map(|k| pcurve.point(start + (end - start) * k as f64 / 16.0)));
            uses.push((edge, reversed, pcurve, first, last));
        }
        let n = uv.len();
        let area: f64 = (0..n).map(|k| uv[k].x * uv[(k + 1) % n].y - uv[(k + 1) % n].x * uv[k].y).sum();
        if (area > 0.0) != flip {
            uses.reverse();
            for u in &mut uses {
                u.1 = !u.1;
            }
        }
        let mut ids = Vec::with_capacity(uses.len());
        for (edge, reversed, pcurve, first, last) in uses {
            ids.push(model.add_edge_use_over(edge, reversed, Curve2::BSpline(pcurve), (first, last))?);
        }
        loops.push(model.add_loop(&ids, LoopRole::Inner)?);
    }
    let new = model.add_face(surface, tolerance, flipped, &loops)?;
    Ok(Ref::oriented(new, face.reversed))
}

/// A face covering the whole natural domain of a bounded surface (a sphere, torus, trimmed
/// surface, ...), with its boundary built from the domain's edges (seams and degenerate
/// edges at poles included). Fails for unbounded surfaces such as planes and cylinders.
pub fn face_on_surface(model: &mut Model, surface: Surface) -> Result<Ref> {
    use crate::geometry::ParametricSurface;
    let (u1, u2, v1, v2) = surface.bounds();
    face_on_domain(model, surface, u1, u2, v1, v2)
}

/// A face on the whole of `surface`, without edges: on a plane, the whole plane (its
/// bounds infinite). As a tool of [`crate::boolean::cells`] it splits a solid along where
/// the surface crosses it.
pub fn whole_face(model: &mut Model, surface: Surface) -> Result<Ref> {
    Ok(Ref::to(model.add_face(surface, tolerance::LINEAR, false, &[])?))
}

/// A face on the rectangle `[u1, u2] × [v1, v2]` of `surface`'s parameters, bounded by the
/// iso-curves along its sides. A side spanning a whole period of a periodic direction meets
/// the opposite side in a seam, and a side collapsed to a point (a pole) is a degenerate
/// edge.
pub fn face_on_domain(model: &mut Model, surface: Surface, u1: f64, u2: f64, v1: f64, v2: f64) -> Result<Ref> {
    use crate::geometry::curve2::Line2;
    use crate::geometry::ParametricSurface;
    use crate::math::{Direction2, Point2};
    if ![u1, u2, v1, v2].iter().all(|x| x.is_finite()) || !(u1 < u2 && v1 < v2) {
        return Err(invalid(format!("a face needs a finite parameter domain, got [{u1}, {u2}] × [{v1}, {v2}]")));
    }
    let closes = |period: Option<f64>, a: f64, b: f64| period.is_some_and(|p| ((b - a) - p).abs() <= tolerance::PARAMETRIC);
    let (u_closed, v_closed) = (closes(surface.u_period(), u1, u2), closes(surface.v_period(), v1, v2));
    let corners = [(u1, v1), (u2, v1), (u2, v2), (u1, v2)];
    let mut vertices: Vec<VertexId> = Vec::new();
    for &(u, v) in &corners {
        let p = surface.point(u, v);
        let mut existing = None;
        for &id in &vertices {
            if model.vertex(id)?.point().distance(p) <= tolerance::LINEAR {
                existing = Some(id);
                break;
            }
        }
        vertices.push(match existing {
            Some(id) => id,
            None => model.add_vertex(p, tolerance::LINEAR)?,
        });
    }
    // The four sides, counter-clockwise in (u, v): (iso curve, its range, 2D line, whether
    // it runs backwards, the side whose edge it shares in a seam).
    let sides = [
        (surface.v_iso(v1), (u1, u2), Line2::new(Point2::new(0.0, v1), Direction2::new(1.0, 0.0)), false, None),
        (surface.u_iso(u2), (v1, v2), Line2::new(Point2::new(u2, 0.0), Direction2::new(0.0, 1.0)), false, None),
        (surface.v_iso(v2), (u1, u2), Line2::new(Point2::new(0.0, v2), Direction2::new(1.0, 0.0)), true, v_closed.then_some(0)),
        (surface.u_iso(u1), (v1, v2), Line2::new(Point2::new(u1, 0.0), Direction2::new(0.0, 1.0)), true, u_closed.then_some(1)),
    ];
    let mut uses = Vec::new();
    let mut edges: Vec<EdgeId> = Vec::new();
    for (i, (curve, (first, last), line, backwards, seam_of)) in sides.into_iter().enumerate() {
        let edge = match seam_of {
            Some(j) => edges[j],
            None => {
                let (a, b) = (vertices[i], vertices[(i + 1) % 4]);
                let (start, end) = if backwards { (b, a) } else { (a, b) };
                // A side collapsed to a point (a pole) is a degenerate edge.
                let collapsed = curve.point(first).distance(curve.point(last)) <= tolerance::LINEAR
                    && curve.point(0.5 * (first + last)).distance(curve.point(first)) <= tolerance::LINEAR;
                model.add_edge(start, end, (!collapsed).then_some(curve), (first, last), tolerance::LINEAR)?
            }
        };
        edges.push(edge);
        uses.push(model.add_edge_use_over(edge, backwards, Curve2::Line(line), (first, last))?);
    }
    let outer = model.add_loop(&uses, LoopRole::Outer)?;
    Ok(Ref::to(model.add_face(surface, tolerance::LINEAR, false, &[outer])?))
}

/// The triangles of `mesh` as planar faces, in a compound: one face per triangle, the faces
/// sharing a vertex per node and an edge per pair of nodes, each face's boundary running
/// round its triangle as the triangle's nodes are given (so that it faces along
/// `(n1 − n0) × (n2 − n0)`). Triangles naming a node twice, or with two nodes at the same
/// point, are left out, as are those whose sides are parallel. Fails where two nodes of a
/// triangle lie apart by no more than the linear tolerance (an edge cannot join them).
pub fn shape_on_mesh(model: &mut Model, mesh: &crate::mesh::TriangleMesh) -> Result<Ref> {
    let triangles: Vec<[usize; 3]> = mesh.triangles().iter().map(|t| t.map(|n| n as usize)).collect();
    Ok(crate::pieces::set22::shape_on_mesh(model, mesh.nodes(), &triangles)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topo::Kind;

    /// A lone edge whose ends are within the tolerance apart closes its wire (an ellipse
    /// stopping 1e-5 short of its start, as DXF files store them), unless it is itself no
    /// longer than that.
    #[test]
    fn a_lone_edge_closes_within_the_tolerance() {
        use crate::geometry::curve::Ellipse;
        use crate::math::Frame;
        let mut model = Model::new();
        let frame = Frame::new(Point::new(0.0, 0.0, 0.0), Direction::Z, Direction::X);
        let ellipse = Curve::Ellipse(Ellipse::new(frame, 2.0, 1.0));
        let edge = edge_from_curve_range(&mut model, ellipse, 0.0, std::f64::consts::TAU - 1e-5).unwrap();
        let wire = wire_within(&mut model, &[edge], 1e-3).unwrap();
        assert!(model.wire_is_closed(WireId::from_any(wire.id).unwrap()).unwrap());
        let short = edge_between(&mut model, Point::new(0.0, 0.0, 0.0), Point::new(1e-4, 0.0, 0.0)).unwrap();
        let wire = wire_within(&mut model, &[short], 1e-3).unwrap();
        assert!(!model.wire_is_closed(WireId::from_any(wire.id).unwrap()).unwrap());
    }

    /// Separately built edges whose ends coincide become one closed loop.
    #[test]
    fn wire_merges_coincident_vertices() {
        let mut model = Model::new();
        let p = [Point::new(0.0, 0.0, 0.0), Point::new(1.0, 0.0, 0.0), Point::new(0.0, 1.0, 0.0)];
        let edges: Vec<Ref> = (0..3).map(|i| edge_between(&mut model, p[i], p[(i + 1) % 3]).unwrap()).collect();
        let wire = wire(&mut model, &edges).unwrap();
        assert_eq!(model.ids_below(wire.id, Kind::Vertex).unwrap().len(), 3);
        assert!(model.wire_is_closed(WireId::from_any(wire.id).unwrap()).unwrap());
    }

    #[test]
    fn wire_rejects_a_gap() {
        let mut model = Model::new();
        let a = edge_between(&mut model, Point::new(0.0, 0.0, 0.0), Point::new(1.0, 0.0, 0.0)).unwrap();
        let b = edge_between(&mut model, Point::new(2.0, 0.0, 0.0), Point::new(3.0, 0.0, 0.0)).unwrap();
        assert!(wire(&mut model, &[a, b]).is_err());
    }

    /// A hole (a patch between two rulings and two circles, run either way) cut in a
    /// cylinder's side: the face loses the patch's area.
    #[test]
    fn holes_are_cut_in_curved_faces() {
        use crate::geometry::curve::Circle;
        use crate::math::Frame;
        let mut model = Model::new();
        let solid = crate::primitives::Cylinder::new(5.0, 10.0).build(&mut model).unwrap();
        let side = model.refs_below(&solid, Kind::Face).unwrap().into_iter().find(|f| matches!(model.placed_surface(f), Ok(Surface::Cylinder(_)))).unwrap();
        let (a, b) = (0.5f64, 1.5f64);
        let at = |t: f64, z: f64| Point::new(5.0 * t.cos(), 5.0 * t.sin(), z);
        let arc = |model: &mut Model, z: f64| edge_from_curve_range(model, Curve::Circle(Circle::new(Frame::from_z(Point::new(0.0, 0.0, z), Direction::Z), 5.0)), a, b).unwrap();
        let low = arc(&mut model, 3.0);
        let right = edge_between(&mut model, at(b, 3.0), at(b, 6.0)).unwrap();
        let high = arc(&mut model, 6.0);
        let left = edge_between(&mut model, at(a, 6.0), at(a, 3.0)).unwrap();
        let hole = wire(&mut model, &[low, right, high, left]).unwrap();
        for hole in [hole, hole.flipped()] {
            let face = face_with_holes(&mut model, side, &[hole]).unwrap();
            assert!(crate::validity::check(&model, face).is_valid());
            let area = crate::properties::area(&model, face).mass;
            let expected = 2.0 * std::f64::consts::PI * 5.0 * 10.0 - 5.0 * (b - a) * 3.0;
            assert!((area - expected).abs() < 1e-6, "{area} != {expected}");
        }
    }

    /// A circle of radius 0.3 about (0, 0) in the parameters of a torus (radii 5 and 2), made
    /// an edge on it and the face it bounds there (across both seams): its area the integral
    /// of r (R + r cos v) over the disc, r (R pi 0.09 + r 2 pi 0.3 J1(0.3)).
    #[test]
    fn a_circle_in_a_toruss_parameters_bounds_a_face_on_it() {
        use crate::geometry::curve::Circle;
        use crate::math::Frame;
        let mut model = Model::new();
        let torus = crate::primitives::Torus::new(5.0, 2.0).build(&mut model).unwrap();
        let face = model.refs_below(&torus, Kind::Face).unwrap()[0];
        let circle = edge_from_curve(&mut model, Curve::Circle(Circle::new(Frame::new(Point::ORIGIN, Direction::Z, Direction::X), 0.3))).unwrap();
        let edge = edge_on_face(&mut model, face, circle).unwrap();
        let wire = wire(&mut model, &[edge]).unwrap();
        let surface = model.placed_surface(&face).unwrap();
        let made = face_bounded_on(&mut model, surface, &[wire]).unwrap();
        let report = crate::validity::check(&model, made);
        assert!(report.problems.is_empty(), "{report:?}");
        let j1 = 0.15 - 0.3f64.powi(3) / 16.0 + 0.3f64.powi(5) / 384.0 - 0.3f64.powi(7) / 18432.0;
        let expected = 2.0 * (5.0 * std::f64::consts::PI * 0.09 + 2.0 * 2.0 * std::f64::consts::PI * 0.3 * j1);
        let area = crate::properties::area(&model, made).mass;
        assert!((area - expected).abs() < 1e-4 * expected, "{area} vs {expected}");
    }
}
