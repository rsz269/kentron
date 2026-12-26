//! Dividing faces: along curves in their parameters (the iso-lines of a grid, edges lying on
//! them), each piece a face of its own.
//!
//! The loops' edges are split where the cuts cross them, the cuts' pieces within the face
//! become edges, and the regions they all part the face's (u, v) into
//! ([`crate::pieces::set45::cells`]) are the new faces.

use crate::error::{Error, Result};
use crate::geometry::curve::Curve;
use crate::geometry::curve2::{Curve2, Line2};
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::heal::{face_loops, LoopUse};
use crate::pieces::set45 as cells;
use crate::math::{Direction2, Point2, Transformable2, Vector2};
use crate::topo::{AnyId, EdgeId, FaceId, Kind, LoopRole, Model, Ref, TypedId, VertexId};

/// A curve to divide a face along: in the face's parameters over `[first, last]`, and in
/// space over the same parameters.
#[derive(Clone, Debug)]
pub struct Cut {
    pub pcurve: Curve2,
    pub curve: Curve,
    pub first: f64,
    pub last: f64,
}

impl Cut {
    /// The iso-line `u = at` (with `along_u`) or `v = at` of `surface`, over `[from, to]` of
    /// the other parameter.
    pub fn iso(surface: &crate::geometry::surface::Surface, along_u: bool, at: f64, from: f64, to: f64) -> Cut {
        let (pcurve, curve) = if along_u {
            (Curve2::Line(Line2::new(Point2::new(at, 0.0), Direction2::new(0.0, 1.0))), surface.u_iso(at))
        } else {
            (Curve2::Line(Line2::new(Point2::new(0.0, at), Direction2::new(1.0, 0.0))), surface.v_iso(at))
        };
        Cut { pcurve, curve, first: from, last: to }
    }
}

/// `shape` with its faces divided along `edges` lying on them: on `face` only, if given, else on whichever faces of `shape` each
/// edge lies on. The faces are replaced in place; returns `shape`.
pub fn divide_by_edges(model: &mut Model, shape: Ref, face: Option<Ref>, edges: &[Ref]) -> Result<Ref> {
    let faces = match face {
        Some(f) => vec![f],
        None => model.occurrences(&shape, Kind::Face)?,
    };
    let mut cuts_of: Vec<(Ref, Vec<Cut>)> = Vec::new();
    for &e in edges {
        let Some((curve, (first, last))) = model.placed_curve(&e)? else { continue };
        let tolerance = model.tolerance_of(e.id)?.unwrap_or(0.0).max(crate::tolerance::LINEAR);
        for &f in &faces {
            let Some(cut) = edge_on_face(model, f, &curve, first, last, tolerance) else { continue };
            match cuts_of.iter_mut().find(|(g, _)| g.id == f.id) {
                Some((_, cuts)) => cuts.extend(cut),
                None => cuts_of.push((f, cut)),
            }
        }
    }
    for (f, cuts) in cuts_of {
        let pieces = divide_face(model, f, &cuts)?;
        // (The shape a face itself: its pieces together.)
        if f.id == shape.id && pieces.len() > 1 {
            return Ok(Ref::to(model.add_compound(&pieces)?));
        }
    }
    Ok(shape)
}

/// The cuts on `face` along `curve` over `[first, last]` where it lies on the face's surface
/// (within `tolerance`): its pcurve, and on a periodic surface the same shifted by a
/// period each way (the parts off the face's domain are left out); `None` off the face.
fn edge_on_face(model: &Model, face: Ref, curve: &Curve, first: f64, last: f64, tolerance: f64) -> Option<Vec<Cut>> {
    use crate::geometry::extrema::nearest_on_surface;
    let id = FaceId::from_any(face.id)?;
    let surface = model.face(id).ok()?.surface();
    let (u0, u1, v0, v1) = model.face_uv_bounds(id);
    let (du, dv) = (surface.u_period(), surface.v_period());
    const N: usize = 64;
    let ts: Vec<f64> = (0..=N).map(|i| first + (last - first) * i as f64 / N as f64).collect();
    let mut uv: Vec<Point2> = Vec::with_capacity(ts.len());
    for &t in &ts {
        let (u, v, d) = nearest_on_surface(curve.point(t), surface, uv.last().map(|q: &Point2| (q.x, q.y)));
        if d > 10.0 * tolerance {
            return None;
        }
        let mut q = Point2::new(u, v);
        if let Some(&last) = uv.last() {
            let unwrap = |x: f64, previous: f64, period: Option<f64>| period.map_or(x, |p| x + ((previous - x) / p).round() * p);
            q = Point2::new(unwrap(q.x, last.x, du), unwrap(q.y, last.y, dv));
        }
        uv.push(q);
    }
    // (Some of it within the face's parameter box, in some copy.) In closed form where it
    // has one, in the period of the points found.
    let pcurve = match crate::geometry::project::analytic_pcurve(curve, surface) {
        Some(exact) if exact.point(first).distance(uv[0]) <= 1e-6 * (1.0 + uv[0].x.abs() + uv[0].y.abs()) || du.is_some() || dv.is_some() => {
            let at = exact.point(first);
            let shift = |d: f64, period: Option<f64>| period.map_or(0.0, |p| (d / p).round() * p);
            let (su, sv) = (shift(uv[0].x - at.x, du), shift(uv[0].y - at.y, dv));
            let moved = exact.transformed(&crate::math::Transform2::translation(Vector2::new(su, sv)));
            if moved.point(first).distance(uv[0]) <= 1e-6 * (1.0 + uv[0].x.abs() + uv[0].y.abs()) {
                moved
            } else {
                Curve2::BSpline(crate::geometry::fit::interpolate_with_parameters(&uv, &ts).ok()?)
            }
        }
        _ => Curve2::BSpline(crate::geometry::fit::interpolate_with_parameters(&uv, &ts).ok()?),
    };
    let shifts = |period: Option<f64>| period.map_or(vec![0.0], |p| vec![-p, 0.0, p]);
    let mut cuts = Vec::new();
    for su in shifts(du) {
        for sv in shifts(dv) {
            let moved = pcurve.transformed(&crate::math::Transform2::translation(Vector2::new(su, sv)));
            let near = uv.iter().any(|q| (u0..=u1).contains(&(q.x + su)) && (v0..=v1).contains(&(q.y + sv)));
            if near {
                cuts.push(Cut { pcurve: moved, curve: curve.clone(), first, last });
            }
        }
    }
    (!cuts.is_empty()).then_some(cuts)
}

/// A crossing of a cut with a loop use or another cut: where along the cut, and the point.
#[derive(Clone, Copy, Debug)]
struct Crossing {
    at: f64,
    uv: Point2,
}

/// Where two curves in the plane cross over their ranges: the parameters on each.
fn crossings(a: &Curve2, a0: f64, a1: f64, b: &Curve2, b0: f64, b1: f64, eps: f64) -> Vec<(f64, f64)> {
    let samples = |c: &Curve2, t0: f64, t1: f64| -> Vec<(f64, Point2)> {
        let n = if matches!(c, Curve2::Line(_)) { 1 } else { 64 };
        (0..=n).map(|i| {
            let t = t0 + (t1 - t0) * i as f64 / n as f64;
            (t, c.point(t))
        }).collect()
    };
    let (pa, pb) = (samples(a, a0, a1), samples(b, b0, b1));
    let mut out: Vec<(f64, f64)> = Vec::new();
    for wa in pa.windows(2) {
        for wb in pb.windows(2) {
            // Segment against segment, then Newton on the curves from there.
            let (p, r) = (wa[0].1, wa[1].1 - wa[0].1);
            let (q, s) = (wb[0].1, wb[1].1 - wb[0].1);
            let den = r.x * s.y - r.y * s.x;
            if den.abs() <= 1e-300 {
                continue;
            }
            let w = q - p;
            let (x, y) = ((w.x * s.y - w.y * s.x) / den, (w.x * r.y - w.y * r.x) / den);
            let slack = 1e-6;
            if !(-slack..=1.0 + slack).contains(&x) || !(-slack..=1.0 + slack).contains(&y) {
                continue;
            }
            let (mut t, mut u) = (wa[0].0 + (wa[1].0 - wa[0].0) * x, wb[0].0 + (wb[1].0 - wb[0].0) * y);
            // (Newton on a(t) - b(u) = 0: [a', -b'] [dt, du]ᵀ = -(a - b).)
            for _ in 0..30 {
                let ((pa, da), (pb, db)) = (a.d1(t), b.d1(u));
                let f = pa - pb;
                let det = -da.x * db.y + db.x * da.y;
                if det.abs() <= 1e-300 {
                    break;
                }
                let dt = (f.x * db.y - db.x * f.y) / det;
                let du = (da.y * f.x - da.x * f.y) / det;
                t += dt;
                u += du;
                if dt.abs() + du.abs() <= 1e-15 * (1.0 + t.abs() + u.abs()) {
                    break;
                }
            }
            // (Within the ranges: where both end at the crossing, Newton may step a little past.)
            let (lo_a, hi_a, lo_b, hi_b) = (a0.min(a1), a0.max(a1), b0.min(b1), b0.max(b1));
            let span_a = (hi_a - lo_a).max(1e-300);
            let (t, u) = (t.clamp(lo_a, hi_a), u.clamp(lo_b, hi_b));
            if a.point(t).distance(b.point(u)) > eps {
                continue;
            }
            if !out.iter().any(|&(x, _)| (x - t).abs() <= 1e-9 * span_a) {
                out.push((t, u));
            }
        }
    }
    out
}

/// A piece of an edge in the face's (u, v): the edge, whether taken along its own direction,
/// its pcurve from `from` to `to` (in the direction taken), and its end nodes. One of the
/// face's boundary is taken with the face on its left.
#[derive(Clone)]
struct Arc {
    edge: EdgeId,
    along: bool,
    pcurve: Curve2,
    from: f64,
    to: f64,
    start: usize,
    end: usize,
}

impl Arc {
    fn at(&self, s: f64) -> Point2 {
        self.pcurve.point(self.from + (self.to - self.from) * s)
    }
}

/// Whether `edge` is one of the loops' edges.
fn boundary_of(loops: &[Vec<LoopUse>], edge: EdgeId) -> bool {
    loops.iter().flatten().any(|u| u.edge == edge)
}

/// Even-odd: whether `q` lies within the closed polylines.
fn within(polygons: &[Vec<Point2>], q: Point2) -> bool {
    // (Even-odd: the parity of the summed winding numbers is that of the crossings.)
    let ring = |polygon: &Vec<Point2>| polygon.iter().map(|p| [p.x, p.y]).collect::<Vec<_>>();
    polygons.iter().map(|polygon| crate::pieces::set3::winding(&ring(polygon), [q.x, q.y])).sum::<i64>() % 2 != 0
}

/// `face` divided along `cuts` (in its parameters; parts of them off the face are left
/// out): the pieces, which replace it in the shells holding it (its edges the cuts cross
/// split there, in its neighbours too). The face alone if no cut divides it.
pub fn divide_face(model: &mut Model, face: Ref, cuts: &[Cut]) -> Result<Vec<Ref>> {
    let failed = |what: &str| Error::Failed(format!("dividing a face: {what}"));
    let id = FaceId::from_any(face.id).ok_or_else(|| failed("not a face"))?;
    let (surface, face_tolerance, flipped) = {
        let f = model.face(id)?;
        (f.surface().clone(), f.tolerance(), f.flipped())
    };
    let loops = face_loops(model, face).ok_or_else(|| failed("a face without pcurves"))?;
    let (u0, u1, v0, v1) = model.face_uv_bounds(id);
    let scale = (u1 - u0).hypot(v1 - v0).max(1e-300);
    let eps = 1e-9 * scale.max(1.0);
    let tolerance = face_tolerance.max(crate::tolerance::LINEAR);
    let loop_polygons: Vec<Vec<Point2>> = loops.iter().map(|l| l.iter().flat_map(|u| (0..32).map(move |i| u.at(i as f64 / 32.0))).collect()).collect();

    // Where the cuts cross the loops: on each use, at its fraction along it; on each cut.
    let mut on_uses: Vec<Vec<Vec<(f64, Point2)>>> = loops.iter().map(|l| vec![Vec::new(); l.len()]).collect();
    let mut on_cuts: Vec<Vec<Crossing>> = vec![Vec::new(); cuts.len()];
    // (Near a use's ends: at its vertex. Only where the loop passes from one side of the cut
    // to the other: a cut touching a loop does not divide the face there.)
    let snap = (1e-6 * scale).max(eps);
    // (Crossings found only by the use leaving the vertex they are at: taken at the end of the
    // use arriving there, after all the others, where none of those is there already.)
    let mut from_starts: Vec<(usize, usize, usize, f64, Point2)> = Vec::new();
    for (li, l) in loops.iter().enumerate() {
        for (ui, u) in l.iter().enumerate() {
            for (ci, c) in cuts.iter().enumerate() {
                for (t, tau) in crossings(&u.pcurve, u.first, u.last, &c.pcurve, c.first, c.last, eps.max(1e-7 * scale)) {
                    let s = (t - u.first) / (u.last - u.first);
                    let uv = u.pcurve.point(t);
                    // (At the use's start: that is the previous use's end, taken there; a closed
                    // use's start and end are one, taken at its end.)
                    let at_start = s <= 1e-9 || uv.distance(u.at(0.0)) <= snap;
                    let at_end = s >= 1.0 - 1e-9 || uv.distance(u.at(1.0)) <= snap;
                    let moved = at_start && (!at_end || s < 0.5);
                    let (ui, at_end) = if moved { ((ui + l.len() - 1) % l.len(), true) } else { (ui, at_end) };
                    let (u, next) = (&l[ui], &l[(ui + 1) % l.len()]);
                    let (pc, tangent) = c.pcurve.d1(tau);
                    let side = |q: Point2| {
                        let w = q - pc;
                        tangent.x * w.y - tangent.y * w.x
                    };
                    let step = 1e-3;
                    let (before, after) = if at_end { (u.at(1.0 - step), next.at(step)) } else { (u.at((s - step).max(0.0)), u.at((s + step).min(1.0))) };
                    if (side(before) > 0.0) == (side(after) > 0.0) {
                        continue;
                    }
                    // (Taken from the use leaving the vertex, only where the loop either side of it
                    // stands clear of the cut: where the use arriving there runs along the cut, the
                    // cut meets the loop along it, not across it.)
                    let clear = |q: Point2| side(q).abs() > snap * tangent.length();
                    if moved && !(clear(before) && clear(after)) {
                        continue;
                    }
                    let (s, uv) = if at_end { (1.0, u.at(1.0)) } else { (s, uv) };
                    if moved {
                        from_starts.push((li, ui, ci, tau, uv));
                        continue;
                    }
                    // (Found from both uses meeting there: once.)
                    if at_end && on_cuts[ci].iter().any(|x| x.uv.distance(uv) <= snap) && on_uses[li][ui].iter().any(|&(x, _)| x == 1.0) {
                        continue;
                    }
                    on_uses[li][ui].push((s, uv));
                    on_cuts[ci].push(Crossing { at: tau, uv });
                }
            }
        }
    }
    for (li, ui, ci, tau, uv) in from_starts {
        if on_cuts[ci].iter().any(|x| x.uv.distance(uv) <= snap) {
            continue;
        }
        on_uses[li][ui].push((1.0, uv));
        on_cuts[ci].push(Crossing { at: tau, uv });
    }
    // Where cuts cross each other (in the face or not: the pieces off it are dropped).
    let mut cut_crossings: Vec<(usize, f64, usize, f64, Point2)> = Vec::new();
    for i in 0..cuts.len() {
        for j in i + 1..cuts.len() {
            for (t, u) in crossings(&cuts[i].pcurve, cuts[i].first, cuts[i].last, &cuts[j].pcurve, cuts[j].first, cuts[j].last, eps.max(1e-7 * scale)) {
                cut_crossings.push((i, t, j, u, cuts[i].pcurve.point(t)));
            }
        }
    }
    // (Cuts dividing nothing: none crossing the loops or another within the face, none closed
    // within it.)
    let closed_inside = |c: &Cut| c.pcurve.point(c.first).distance(c.pcurve.point(c.last)) <= (1e-6 * scale).max(eps) && within(&loop_polygons, c.pcurve.point(0.5 * (c.first + c.last)));
    let crossing_inside = cut_crossings.iter().any(|x| within(&loop_polygons, x.4));
    if on_cuts.iter().all(|c| c.is_empty()) && !cuts.iter().any(closed_inside) && !crossing_inside {
        return Ok(vec![face]);
    }

    // The loops' edges split where crossed inside (at one vertex where two uses of a seam
    // are crossed at one point of it); degenerate ones are cut below.
    // (Each with the face's point there, which the cuts' edges end at.)
    let mut splits: Vec<(EdgeId, f64, Point2)> = Vec::new();
    for (li, l) in loops.iter().enumerate() {
        for (ui, u) in l.iter().enumerate() {
            if !has_curve(model, u.edge) {
                continue;
            }
            for &(s, uv) in &on_uses[li][ui] {
                if s < 1.0 {
                    let t = u.first + (u.last - u.first) * s;
                    if !splits.iter().any(|&(e, x, _)| e == u.edge && (x - t).abs() <= 1e-9 * (u.last - u.first).abs()) {
                        splits.push((u.edge, t, uv));
                    }
                }
            }
        }
    }
    splits.sort_by(|a, b| (AnyId::from(a.0).index(), a.1).partial_cmp(&(AnyId::from(b.0).index(), b.1)).expect("parameters"));
    let mut current: Vec<(EdgeId, EdgeId)> = Vec::new(); // (original, piece holding the rest)
    for (edge, t, uv) in splits {
        let piece = current.iter().find(|c| c.0 == edge).map_or(edge, |c| c.1);
        let (p, piece_tolerance) = {
            let e = model.edge(piece)?;
            (e.curve().ok_or_else(|| failed("an edge without a curve"))?.point(t), e.tolerance())
        };
        // (Its tolerance covering the face's point there, where the cuts end.)
        let v = model.add_vertex(p, piece_tolerance.max(2.0 * p.distance(surface.point(uv.x, uv.y))))?;
        let (_, rest) = model.split_edge(piece, v, t)?;
        match current.iter_mut().find(|c| c.0 == edge) {
            Some(c) => c.1 = rest,
            None => current.push((edge, rest)),
        }
    }
    let loops = face_loops(model, face).ok_or_else(|| failed("a face without pcurves"))?;

    // The nodes: a vertex at a point of the face's (u, v).
    let mut nodes: Vec<(VertexId, Point2)> = Vec::new();
    let node_eps = (1e-6 * scale).max(eps);
    let node = |nodes: &mut Vec<(VertexId, Point2)>, v: VertexId, uv: Point2| -> usize {
        match nodes.iter().position(|&(w, q)| w == v && q.distance(uv) <= node_eps) {
            Some(i) => i,
            None => {
                nodes.push((v, uv));
                nodes.len() - 1
            }
        }
    };
    let ends = |model: &Model, u: &LoopUse| -> Result<(VertexId, VertexId)> {
        let e = model.edge(u.edge)?;
        let (a, b) = (e.start(), e.end());
        Ok(if u.reversed { (b, a) } else { (a, b) })
    };
    let mut arcs: Vec<Arc> = Vec::new();
    for l in &loops {
        for u in l {
            let (a, b) = ends(model, u)?;
            let (sa, sb) = (node(&mut nodes, a, u.at(0.0)), node(&mut nodes, b, u.at(1.0)));
            if has_curve(model, u.edge) {
                arcs.push(Arc { edge: u.edge, along: !u.reversed, pcurve: u.pcurve.clone(), from: u.first, to: u.last, start: sa, end: sb });
                continue;
            }
            // A degenerate edge (a pole) crossed inside: cut in pieces, a new degenerate edge
            // at its vertex each.
            let mut stops: Vec<f64> = loops_crossings_on(&on_uses, &loops, u).into_iter().filter(|&s| s > 0.0 && s < 1.0).collect();
            stops.sort_by(f64::total_cmp);
            if stops.is_empty() {
                arcs.push(Arc { edge: u.edge, along: !u.reversed, pcurve: u.pcurve.clone(), from: u.first, to: u.last, start: sa, end: sb });
                continue;
            }
            let mut previous = (0.0, sa);
            for s in stops.into_iter().chain([1.0]) {
                let to_node = if s >= 1.0 { sb } else { node(&mut nodes, a, u.at(s)) };
                let (t0, t1) = (u.first + (u.last - u.first) * previous.0, u.first + (u.last - u.first) * s);
                let edge_tolerance = model.edge(u.edge)?.tolerance();
                let e = model.add_edge(a, a, None, (t0.min(t1), t0.max(t1)), edge_tolerance)?;
                // (Its pcurve runs along the travel: the edge forward.)
                arcs.push(Arc { edge: e, along: true, pcurve: u.pcurve.clone(), from: t0, to: t1, start: previous.1, end: to_node });
                previous = (s, to_node);
            }
        }
    }

    // (The face's own arcs, each run with the face on its left; the cuts' follow.)
    let own = arcs.len();

    // The cuts' pieces within the face, between their crossings with the loops and each
    // other.
    let mut cut_vertices: Vec<Option<VertexId>> = vec![None; cut_crossings.len()];
    for (ci, c) in cuts.iter().enumerate() {
        let mut stops: Vec<(f64, usize)> = Vec::new();
        for x in &on_cuts[ci] {
            // (The node already made where the loop is crossed.)
            let n = nodes.iter().position(|&(_, q)| q.distance(x.uv) <= node_eps.max(1e-6 * scale)).ok_or_else(|| failed("a crossing off the loops' nodes"))?;
            stops.push((x.at, n));
        }
        for (k, &(i, ti, j, tj, uv)) in cut_crossings.iter().enumerate() {
            let at = if i == ci { ti } else if j == ci { tj } else { continue };
            // (Where the cuts meet on the loops, at the node there.)
            if let Some(n) = nodes.iter().position(|&(_, q)| q.distance(uv) <= node_eps.max(1e-6 * scale)) {
                stops.push((at, n));
                continue;
            }
            if !within(&loop_polygons, uv) {
                continue;
            }
            let v = match cut_vertices[k] {
                Some(v) => v,
                None => {
                    let v = model.add_vertex(surface.point(uv.x, uv.y), tolerance)?;
                    cut_vertices[k] = Some(v);
                    v
                }
            };
            stops.push((at, node(&mut nodes, v, uv)));
        }
        stops.sort_by(|a, b| a.0.total_cmp(&b.0));
        stops.dedup_by(|a, b| (a.0 - b.0).abs() <= 1e-12 * (c.last - c.first).abs() && a.1 == b.1);
        // A closed cut crossing nothing, within the face: one closed edge.
        let (start, end) = (c.pcurve.point(c.first), c.pcurve.point(c.last));
        if stops.is_empty() && start.distance(end) <= node_eps && within(&loop_polygons, c.pcurve.point(0.5 * (c.first + c.last))) {
            let v = model.add_vertex(c.curve.point(c.first), tolerance)?;
            let n = node(&mut nodes, v, start);
            stops = vec![(c.first, n), (c.last, n)];
        }
        // (A closed cut crossed somewhere: also its piece from the last crossing round
        // through its start and end to the first. On a periodic curve, one piece past its
        // last parameter by a period; else two, meeting at a vertex where it closes.)
        let mut pieces: Vec<((f64, usize), (f64, usize))> = stops.windows(2).map(|w| (w[0], w[1])).collect();
        let closed = start.distance(end) <= node_eps;
        if let (true, Some(&first), Some(&last)) = (closed, stops.first(), stops.last()) {
            let span = c.last - c.first;
            let periodic = [c.curve.period(), c.pcurve.period()].iter().all(|p| p.is_some_and(|p| (p - span).abs() <= 1e-9 * span.abs().max(1.0)));
            if periodic {
                pieces.push((last, (first.0 + span, first.1)));
            } else {
                let seam = match nodes.iter().position(|&(_, q)| q.distance(start) <= node_eps.max(1e-6 * scale)) {
                    Some(n) => n,
                    None => {
                        let v = model.add_vertex(c.curve.point(c.first), tolerance)?;
                        node(&mut nodes, v, start)
                    }
                };
                pieces.push((last, (c.last, seam)));
                pieces.push(((c.first, seam), first));
            }
        }
        for (a, b) in pieces {
            let ((ta, na), (tb, nb)) = (a, b);
            if tb - ta <= 1e-12 * (c.last - c.first).abs() || (na == nb && stops.len() > 2) {
                continue;
            }
            if !within(&loop_polygons, c.pcurve.point(0.5 * (ta + tb))) {
                continue;
            }
            let e = model.add_edge(nodes[na].0, nodes[nb].0, Some(c.curve.clone()), (ta, tb), tolerance)?;
            arcs.push(Arc { edge: e, along: true, pcurve: c.pcurve.clone(), from: ta, to: tb, start: na, end: nb });
        }
    }

    // Pieces of cuts lying along another piece (cuts on one curve twice) are taken once.
    let mut kept: Vec<usize> = Vec::new();
    let mut dropped: Vec<EdgeId> = Vec::new();
    for (i, a) in arcs.iter().enumerate() {
        let doubled = !boundary_of(&loops, a.edge)
            && kept.iter().any(|&k| {
                let b = &arcs[k];
                ((b.start, b.end) == (a.start, a.end) || (b.start, b.end) == (a.end, a.start)) && b.at(0.5).distance(a.at(0.5)) <= node_eps.max(1e-6 * scale)
            });
        if doubled {
            dropped.push(a.edge);
        } else {
            kept.push(i);
        }
    }
    arcs.retain(|a| !dropped.contains(&a.edge));

    // The regions the arcs part the plane into, but those on the other side of the face's
    // boundary. (Pieces of cuts that end nowhere part nothing.)
    const SAMPLES: usize = 64;
    let lines: Vec<Vec<[f64; 2]>> = arcs
        .iter()
        .map(|a| {
            let mut line: Vec<[f64; 2]> = (0..=SAMPLES).map(|i| a.at(i as f64 / SAMPLES as f64)).map(|p| [p.x, p.y]).collect();
            let (start, end) = (nodes[a.start].1, nodes[a.end].1);
            (line[0], line[SAMPLES]) = ([start.x, start.y], [end.x, end.y]);
            line
        })
        .collect();
    let given: Vec<cells::Arc> = arcs
        .iter()
        .zip(&lines)
        .map(|(a, line)| {
            let (out, back) = (a.at(1e-4) - a.at(0.0), a.at(1.0 - 1e-4) - a.at(1.0));
            cells::Arc { line, ends: [a.start, a.end], leave: [[out.x, out.y], [back.x, back.y]], edge: AnyId::from(a.edge).index() as usize, sag: crate::geometry::curve2::measured_sag(line, |s| Some(a.at(s)).map(|p| [p.x, p.y])) }
        })
        .collect();
    let exact = |i: usize, s: f64| {
        let p = arcs[i].at(s);
        Some([p.x, p.y])
    };
    let size = scale.max(1.0);
    let mut found = cells::cells(&given, cells::Setting { size, slits: true }, Some(&exact));
    // (An edge the face's boundary runs out and back at one place: its two arcs, each the way
    // back of the other; the face lies on both sides, and it may part nothing, a slit.)
    let back_of: Vec<Option<usize>> = (0..own)
        .map(|i| (0..own).find(|&j| j != i && arcs[i].edge == arcs[j].edge && (arcs[i].start, arcs[i].end) == (arcs[j].end, arcs[j].start) && arcs[i].at(0.5).distance(arcs[j].at(0.5)) <= 1e-3 * scale))
        .collect();
    for cell in &mut found {
        // (Slits of cuts divide nothing.)
        let mut k = 0;
        cell.loops.retain(|l| {
            k += 1;
            k == 1 || !(l.len() == 2 && l[0].0 == l[1].0 && l[0].0 >= own)
        });
        for (i, forward) in cell.loops.iter_mut().flatten().filter(|(i, forward)| *i < own && !forward) {
            if let Some(back) = back_of[*i] {
                (*i, *forward) = (back, true);
            }
        }
    }
    found.retain(|cell| !cell.loops.iter().flatten().any(|&(i, forward)| i < own && !forward));
    let mut bounding = vec![0usize; own];
    for &(i, _) in found.iter().flat_map(|cell| cell.loops.iter().flatten()) {
        if i < own {
            bounding[i] += 1;
        }
    }
    if found.is_empty() || bounding.iter().any(|&n| n != 1) {
        return Err(failed("an edge of the face not on one of its pieces"));
    }
    let mut pieces: Vec<FaceId> = Vec::with_capacity(found.len());
    for cell in &found {
        let mut loop_ids = Vec::with_capacity(cell.loops.len());
        for (k, l) in cell.loops.iter().enumerate() {
            let mut uses = Vec::with_capacity(l.len());
            for &(i, forward) in l {
                let a = &arcs[i];
                uses.push(model.add_edge_use_over(a.edge, a.along != forward, a.pcurve.clone(), (a.from.min(a.to), a.from.max(a.to)))?);
            }
            loop_ids.push(model.add_loop(&uses, if k == 0 { LoopRole::Outer } else { LoopRole::Inner })?);
        }
        pieces.push(model.add_face(surface.clone(), face_tolerance, flipped, &loop_ids)?);
    }
    // In the shells (and compounds) holding the face, the pieces instead.
    let holders: Vec<AnyId> = model.holders(face.id).into_iter().filter(|n| matches!(n.kind(), Kind::Shell | Kind::Compound)).collect();
    for holder in holders {
        let at: Vec<usize> = model.children(holder)?.iter().enumerate().filter(|(_, r)| r.id == face.id).map(|(i, _)| i).collect();
        for &i in at.iter().rev() {
            let used = model.remove_child(holder, i)?;
            for (k, &f) in pieces.iter().enumerate() {
                model.insert_child(holder, i + k, Ref { id: f.into(), ..used })?;
            }
        }
    }
    Ok(pieces.into_iter().map(|f| Ref::oriented(f, face.reversed)).collect())
}

/// The fractions along `u` (a use of the loops read before the edges were split, matched by
/// its edge and pcurve range) where cuts cross it.
fn loops_crossings_on(on_uses: &[Vec<Vec<(f64, Point2)>>], _loops: &[Vec<LoopUse>], u: &LoopUse) -> Vec<f64> {
    // (A degenerate use is not split in the model: its crossings are where its points lie.)
    let mut out = Vec::new();
    for l in on_uses {
        for crossings in l {
            for &(_, uv) in crossings {
                // On this use: the point at some fraction of it.
                let n = 64;
                if let Some(s) = (0..=n).map(|i| i as f64 / n as f64).min_by(|&a, &b| u.at(a).distance(uv).total_cmp(&u.at(b).distance(uv))) {
                    let span = u.at(0.0).distance(u.at(1.0)).max(1e-300);
                    if u.at(s).distance(uv) <= 0.5 * span / n as f64 {
                        // Refined on the straight-enough piece.
                        let (a, b) = (u.at(0.0), u.at(1.0));
                        let ab = b - a;
                        let f = ((uv - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
                        if !out.iter().any(|&x: &f64| (x - f).abs() <= 1e-9) {
                            out.push(f);
                        }
                    }
                }
            }
        }
    }
    out
}

/// Whether edge `e` has a curve (is not degenerate).
fn has_curve(model: &Model, e: EdgeId) -> bool {
    model.edge(e).is_ok_and(|e| !e.is_degenerate())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::curve::Line;
    use crate::math::{Direction, Frame, Point, Vector as Vector3};

    /// A cut straight along the x axis, from -`half` to `half`, on a face on the plane z = 0.
    fn along_x(model: &Model, face: Ref, half: f64) -> Cut {
        let surface = model.face(FaceId::from_any(face.id).unwrap()).unwrap().surface().clone();
        let (o, u, v) = (surface.point(0.0, 0.0), surface.point(1.0, 0.0), surface.point(0.0, 1.0));
        let at = |p: Point| Point2::new((p - o).dot(u - o), (p - o).dot(v - o));
        let (start, way) = (at(Point::new(0.0, 0.0, 0.0)), at(Point::new(1.0, 0.0, 0.0)) - at(Point::new(0.0, 0.0, 0.0)));
        Cut {
            pcurve: Curve2::Line(Line2::new(start, Direction2::new(way.x, way.y))),
            curve: Curve::Line(Line::new(Point::new(0.0, 0.0, 0.0), Direction::new(1.0, 0.0, 0.0))),
            first: -half,
            last: half,
        }
    }

    fn square(model: &mut Model, half: f64) -> Vec<Ref> {
        let at = [(-half, -half), (half, -half), (half, half), (-half, half)].map(|(x, y)| Point::new(x, y, 0.0));
        (0..4).map(|i| crate::make::edge_between(model, at[i], at[(i + 1) % 4]).unwrap()).collect()
    }

    fn areas(model: &Model, pieces: &[Ref]) -> Vec<f64> {
        pieces.iter().map(|&f| crate::properties::area(model, f).mass).collect()
    }

    /// A plate with a round hole at its middle, divided along a line through it: two halves,
    /// however small the hole.
    #[test]
    fn a_plate_divided_through_a_small_hole() {
        for radius in [300.0, 1.5, 0.3, 0.05] {
            let mut model = Model::new();
            let sides = square(&mut model, 500.0);
            let outline = crate::make::wire(&mut model, &sides).unwrap();
            let plate = crate::make::planar_face(&mut model, outline).unwrap();
            let frame = Frame::new(Point::new(0.0, 0.0, 0.0), Direction::new(0.0, 0.0, 1.0), Direction::new(0.0, 1.0, 0.0));
            let circle = crate::make::edge_from_curve(&mut model, Curve::Circle(crate::geometry::curve::Circle::new(frame, radius))).unwrap();
            let hole = crate::make::wire(&mut model, &[circle]).unwrap();
            let face = crate::make::face_with_holes(&mut model, plate, &[hole]).unwrap();
            let cut = along_x(&model, face, 600.0);
            let pieces = divide_face(&mut model, face, &[cut]).unwrap();
            let want = 0.5 * (1e6 - std::f64::consts::PI * radius * radius);
            let areas = areas(&model, &pieces);
            assert_eq!(areas.len(), 2, "radius {radius}");
            assert!(areas.iter().all(|a| (a - want).abs() < 1e-6 * want), "radius {radius}: {areas:?}, not {want}");
        }
    }

    /// A square ring bounded by one loop, which runs along a bridge from the outer side to
    /// the inner one and back: divided in halves, one of them is parted again by the
    /// bridge, which now joins two places of one loop.
    #[test]
    fn a_ring_whose_boundary_runs_a_bridge_out_and_back() {
        let mut model = Model::new();
        let face = bridged_ring(&mut model);
        let cut = along_x(&model, face, 3.0);
        let pieces = divide_face(&mut model, face, &[cut]).unwrap();
        let mut areas = areas(&model, &pieces);
        areas.sort_by(f64::total_cmp);
        assert!(areas.len() == 3 && areas.iter().zip([1.5, 4.5, 6.0]).all(|(a, want)| (a - want).abs() < 1e-9), "{areas:?}");
    }

    /// The same divided along a line past the hole: the bridge parts nothing, and stays in
    /// the piece with the hole, which is as it was but for the strip cut off.
    #[test]
    fn a_ring_divided_past_its_bridge() {
        let mut model = Model::new();
        let face = bridged_ring(&mut model);
        let mut cut = along_x(&model, face, 3.0);
        let down = Vector3::new(0.0, -1.5, 0.0);
        let start = cut.curve.point(0.0) + down;
        let surface = model.face(FaceId::from_any(face.id).unwrap()).unwrap().surface().clone();
        let (o, u, v) = (surface.point(0.0, 0.0), surface.point(1.0, 0.0), surface.point(0.0, 1.0));
        let Curve2::Line(line) = &cut.pcurve else { unreachable!() };
        cut.pcurve = Curve2::Line(Line2::new(Point2::new((start - o).dot(u - o), (start - o).dot(v - o)), line.direction));
        cut.curve = Curve::Line(Line::new(start, Direction::new(1.0, 0.0, 0.0)));
        let pieces = divide_face(&mut model, face, &[cut]).unwrap();
        let mut areas = areas(&model, &pieces);
        areas.sort_by(f64::total_cmp);
        assert!(areas.len() == 2 && (areas[0] - 2.0).abs() < 1e-9 && (areas[1] - 10.0).abs() < 1e-9, "{areas:?}");
        for piece in pieces {
            let mesh = crate::meshing::triangulate(&mut model, piece, crate::meshing::MeshOptions { deflection: 0.01, angle: 0.5, relative: false });
            assert!(mesh.is_ok());
        }
    }

    /// A square ring of sides 4 and 2, bounded by one loop by way of a bridge between corners.
    fn bridged_ring(model: &mut Model) -> Ref {
        let outer = square(model, 2.0);
        let whole = crate::make::wire(model, &outer).unwrap();
        let plane = crate::make::planar_face(model, whole).unwrap();
        let surface = model.face(FaceId::from_any(plane.id).unwrap()).unwrap().surface().clone();
        let inner = [(-1.0, 1.0), (1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)].map(|(x, y)| model.add_vertex(Point::new(x, y, 0.0), 1e-7).unwrap());
        let corner = model.edge(EdgeId::from_any(outer[3].id).unwrap()).unwrap().start();
        let mut join = |a: VertexId, b: VertexId| {
            let (p, q) = (model.vertex(a).unwrap().point(), model.vertex(b).unwrap().point());
            let line = Curve::Line(Line::new(p, Direction::try_from_vector(q - p).unwrap()));
            model.add_edge(a, b, Some(line), (0.0, p.distance(q)), 1e-7).unwrap()
        };
        let sides: Vec<EdgeId> = (0..4).map(|i| join(inner[i], inner[(i + 1) % 4])).collect();
        let bridge = join(corner, inner[0]);
        let mut round: Vec<(EdgeId, bool)> = outer[..3].iter().map(|e| (EdgeId::from_any(e.id).unwrap(), false)).collect();
        round.push((bridge, false));
        round.extend(sides.iter().map(|&e| (e, false)));
        round.push((bridge, true));
        round.push((EdgeId::from_any(outer[3].id).unwrap(), false));
        let wire: Vec<Ref> = round.iter().map(|&(e, reversed)| Ref::oriented(e, reversed)).collect();
        let wire = crate::make::wire(model, &wire).unwrap();
        let face = crate::make::face_on(model, surface, wire).unwrap();
        assert!((crate::properties::area(model, face).mass - 12.0).abs() < 1e-9);
        face
    }
}
