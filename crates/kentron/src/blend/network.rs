//! Rolling-ball fillets of several edges built together: each ends on the face at its end
//! (as a single fillet does) or, where three filleted edges meet at a vertex, at a corner
//! patch spanning the three fillets' ends.


use crate::error::{Error, Result};
use crate::geometry::curve::{BSplineCurve, Curve};
use crate::geometry::curve2::{BSplineCurve2, Curve2, Line2};
use crate::geometry::surface::{BSplineSurface, KnotVector, Surface};
use crate::geometry::{fit, project, ParametricCurve, ParametricSurface};
use crate::math::{Direction2, Point, Point2};
use crate::topo::{child, EdgeId, FaceId, Kind, LoopId, Mode, Model, Ref, TypedId, ShellId, SolidId, VertexId};

use crate::blend::topo_query as tq;

/// The edges of `face`'s boundary that start or end at `vertex`, one entry per use (a seam
/// through the vertex twice), in the order the boundary runs them.
fn edges_at(model: &Model, face: &Ref, vertex: VertexId) -> Result<Vec<EdgeId>> {
    let mut out = Vec::new();
    for side in tq::sides_of(model, face)? {
        let edge = model.edge(side.edge_id())?;
        if edge.start() == vertex || edge.end() == vertex {
            out.push(side.edge_id());
        }
    }
    Ok(out)
}

/// Whether `face` runs `edge` against the edge's direction where its boundary first uses
/// it (counting the face reference's orientation); `None` if it does not use it.
fn direction_of(model: &Model, face: &Ref, edge: EdgeId) -> Result<Option<bool>> {
    Ok(tq::sides_of(model, face)?.into_iter().find(|s| s.edge_id() == edge).map(|s| s.edge.reversed))
}

use super::{end_cut, fillet_surface, rolling_with, contact_vertex, cover_pcurve, joined_extensions, off_patch, reach_curve, reach_snapped, extension, new_face, rebuild_face, unwrapped, EndCut, Profile, Rolling, Use, NOT_REACHED};

/// Samples along a fillet's stop curve at a corner, and across a corner patch.
const ACROSS: usize = 32;
const PATCH: usize = 16;
/// Points across each fillet near a patch of more than three (less one).
const INSIDE: usize = 8;
/// How far past its stop, by the stop's length, a fillet's points through which such a
/// patch passes lie. (So near, they hold the patch nearly tangent to the fillets: on three
/// box arms' saddle, within 0.9 degrees; at 0.03, within 2 degrees, and further off, the
/// patch wavers.)
const ONWARD: f64 = 0.005;

/// One fillet: its rolling data, surface and spine parameters.
struct Stripe {
    rolling: Rolling,
    surface: Surface,
    ts: Vec<f64>,
}

/// How a fillet ends at one of its edge's vertices.
enum End {
    /// On the face there (the faces' other edges at the vertex shortened).
    Face(EndCut),
    /// At an open shell's free boundary: each contact curve stops where it crosses its
    /// face's free edge at the vertex (those edges shortened there).
    Free { vertex: VertexId, v: [f64; 2], edges: [(EdgeId, f64); 2] },
    /// At a mitre: two fillets meeting along their surfaces' intersection, from the point
    /// their contacts share on their common face to where one reaches its far face; the
    /// other then crosses that face, to the edge between their far faces.
    /// `pieces`: the mitre's curves (0 the intersection, 1 the cut beyond it) in order from
    /// the first side to the second, with whether the edge use runs reversed that way, and the pcurve
    /// on this fillet; `at` the mitre's points at the two sides.
    Mitre { mitre: usize, v: [f64; 2], at: [usize; 2], pieces: Vec<(usize, bool, BSplineCurve2)> },
    /// At the corner patch `corner`: stopping on each side at the point the two fillets
    /// on that face share (by face: the point's index in the corner).
    Corner { corner: usize, at: [usize; 2], v: [f64; 2] },
    /// Narrowed to nothing at its edge's vertex, where the faces are tangent: both contacts
    /// end there (at `v`), the fillet's face closing on a degenerate edge.
    Point { vertex: VertexId, v: [f64; 2] },
    /// At the gap `gap` between two fillets whose edges go on into one another but whose
    /// sections there are apart: stopping across its section at the vertex (`v`), at the
    /// gap's points `at` (0 the common face's, 1 or 2 the far one's).
    Gap { gap: usize, v: [f64; 2], at: [usize; 2] },
}

/// Two fillets along edges going on into one another at a vertex, sharing one face, whose
/// far contacts there do not meet (their far faces going on into one another other than
/// across the fillets' sections, as a plane into a cylinder tangent to it): each stops across
/// its section at the vertex, and a patch closes the gap between them, from the point the
/// two share on the common face to their far contacts' ends and, between those, across both
/// far faces through `seam`, the point of the edge between them where it is cut.
struct Gap {
    /// The first's common contact's end, its far contact's end, the second's far contact's
    /// end, the seam point (one of the far ends where that fillet's far contact crosses the
    /// edge between the far faces before its end, and stops there), and the second's common
    /// contact's end (where it is apart from the first's: the gap's side on the common face).
    points: [Point; 5],
    /// From the first's common end to the second's on the common face (none where they
    /// meet): (face, curve, pcurve).
    common: Option<(Ref, BSplineCurve, BSplineCurve2)>,
    /// From the first's far end to the second's across the far faces, through the seam (a
    /// piece of no length left out): (face, curve over [0, 1], pcurve over [0, 1], from and to
    /// points by index).
    pieces: Vec<(Ref, BSplineCurve, BSplineCurve2, usize, usize)>,
    /// The seam point's index.
    seam: usize,
    /// The edge between the far faces: its vertex at the gap and the seam point's parameter.
    third: (EdgeId, VertexId, f64),
    /// The fillets (by index) with their ends there.
    stripes: [(usize, usize); 2],
    deviation: f64,
}

/// Three fillets meeting at a vertex: the points where they stop on each face (with the
/// face) and the fillets (by index) with which end of each.
struct Corner {
    points: Vec<(Ref, Point)>,
    stripes: Vec<(usize, usize)>,
}

/// Two fillets meeting at a vertex where three faces meet: their intersection curve (over
/// [0, 1]) from the point their contacts share on their common face to the point where the
/// first to get there reaches its far face, and the other's crossing of that face from
/// there to the edge between the two far faces (none where both get there together).
struct Mitre {
    /// The common face's point, the intersection's end and (with a cut) the cut's end.
    points: Vec<Point>,
    curve: BSplineCurve,
    cut: Option<MitreCut>,
    /// The edges the mitre shortens: each with its vertex at the corner, the parameter of
    /// the mitre's point it now ends at, and that point's index. The edge between the far
    /// faces, to the last point; none where the fillets share both faces, joined across a
    /// section; where their faces are tangent pairwise instead, the edges between each pair
    /// to the points at their sides.
    edges: Vec<(EdgeId, VertexId, f64, usize)>,
    deviation: f64,
}

/// The longer fillet's crossing of the shorter one's far face.
struct MitreCut {
    curve: BSplineCurve,
    face: Ref,
    on_face: Curve2,
}

/// `shape` with `edges` (meeting each other only three at a time, at corners where three
/// faces meet) rounded by rolling-ball fillets of the given radii (as laws over the fraction
/// of each edge's length), built together.
pub(in crate::blend) fn fillet_network(model: &mut Model, shape: Ref, edges: &[(Ref, &dyn Fn(f64) -> f64)]) -> Result<Ref> {
    let profiles: Vec<(Ref, Profile)> = edges.iter().map(|&(edge, radius)| (edge, Profile::Ball(radius))).collect();
    blend_network(model, shape, &profiles)
}

/// [`fillet_network`] for fillets or chamfers (each edge's profile).
pub(in crate::blend) fn blend_network(model: &mut Model, shape: Ref, edges: &[(Ref, Profile)]) -> Result<Ref> {
    // (Further past the ends where the end faces are not reached.)
    match blend_network_past(model, shape, edges, 1) {
        Err(Error::InvalidInput(m)) if m == NOT_REACHED => blend_network_past(model, shape, edges, 3),
        other => other,
    }
}

/// [`blend_network`] with the sections carried `far` times as far past the edges' ends.
fn blend_network_past(model: &mut Model, shape: Ref, edges: &[(Ref, Profile)], far: usize) -> Result<Ref> {
    use crate::pieces::set44::{self, End as At};
    /// The kernel's side of closing the fillets' ends: the fillets made and how each ends,
    /// recorded.
    struct Ops<'m> {
        model: &'m mut Model,
        shape: Ref,
        stripes: Vec<Stripe>,
        /// The fillets' ends, two each, with the vertices they come to.
        at: Vec<(At, VertexId)>,
        ends: Vec<[Option<End>; 2]>,
        corners: Vec<Corner>,
        mitres: Vec<Mitre>,
        gaps: Vec<Gap>,
    }
    fn vertex_of(r: Ref) -> Result<VertexId> {
        VertexId::from_any(r.id).ok_or_else(|| Error::InvalidInput("a fillet's end without a vertex".into()))
    }
    impl Ops<'_> {
        fn vertex(&self, end: At) -> Result<VertexId> {
            self.at.iter().find(|(e, _)| *e == end).map(|&(_, v)| v).ok_or_else(|| Error::InvalidInput("an unknown fillet's end".into()))
        }
        /// How many fillets' ends come to the vertex of `end`.
        fn meeting(&self, end: At) -> usize {
            self.at.iter().filter(|(e, _)| e.vertex == end.vertex).count()
        }
        /// Two fillets going on into one another at their vertex, joined: `None` where their
        /// edges have a corner there.
        #[allow(clippy::type_complexity)]
        fn joined(&mut self, a: At, b: At) -> Result<Option<Result<(Mitre, PendingMitre, PendingMitre)>>> {
            if self.meeting(a) != 2 {
                return Err(Error::InvalidInput("two fillets joined where others come too".into()));
            }
            let v = self.vertex(a)?;
            Ok(joint(self.model, self.shape, v, &self.stripes, (a.round, a.side), (b.round, b.side)))
        }
        fn mitred(&mut self, (m, ea, eb): (Mitre, PendingMitre, PendingMitre), a: At, b: At) {
            self.ends[a.round][a.side] = Some(ea.into_end(self.mitres.len()));
            self.ends[b.round][b.side] = Some(eb.into_end(self.mitres.len()));
            self.mitres.push(m);
        }
    }
    impl set44::Corners for Ops<'_> {
        type Error = Error;
        fn corner(&mut self, ends: &[At]) -> Result<()> {
            if self.meeting(ends[0]) != ends.len() {
                return Err(Error::InvalidInput("a corner patch between some of the fillets at a vertex".into()));
            }
            let v = self.vertex(ends[0])?;
            let meeting: Vec<(usize, usize)> = ends.iter().map(|e| (e.round, e.side)).collect();
            let (c, pending) = corner(self.model, self.shape, v, &self.stripes, &meeting)?;
            for (n, &(i, k)) in meeting.iter().enumerate() {
                self.ends[i][k] = Some(pending[n].take_end(self.corners.len()));
            }
            self.corners.push(c);
            Ok(())
        }
        fn mitre(&mut self, a: At, b: At) -> Result<()> {
            if self.joined(a, b)?.is_some() {
                return Err(Error::InvalidInput("a mitre between fillets going on into one another".into()));
            }
            let v = self.vertex(a)?;
            let made = mitre(self.model, self.shape, v, &self.stripes, (a.round, a.side), (b.round, b.side))?;
            self.mitred(made, a, b);
            Ok(())
        }
        fn patch(&mut self, a: At, b: At) -> Result<()> {
            // (Made only between fillets going on into one another.)
            if self.joined(a, b)?.is_none() {
                return Err(Error::InvalidInput("a gap between fillets at a corner".into()));
            }
            let v = self.vertex(a)?;
            let (g, stops) = gap(self.model, v, &self.stripes, (a.round, a.side), (b.round, b.side))?;
            for (n, &(i, k)) in g.stripes.iter().enumerate() {
                self.ends[i][k] = Some(End::Gap { gap: self.gaps.len(), v: stops[n].0, at: stops[n].1 });
            }
            self.gaps.push(g);
            Ok(())
        }
        fn join_smoothly(&mut self, a: At, b: At) -> Result<bool> {
            let Some(made) = self.joined(a, b)? else { return Ok(false) };
            self.mitred(made?, a, b);
            Ok(true)
        }
        fn close_on_face(&mut self, end: At) -> Result<()> {
            let s = &self.stripes[end.round];
            let r = &s.rolling;
            let cut = end_cut(self.model, self.shape, r.id, if end.side == 0 { r.va } else { r.vb }, &r.sides, &s.surface, &r.scan, end.side == 1, r.target)?;
            self.ends[end.round][end.side] = Some(End::Face(cut));
            Ok(())
        }
        fn close_at_rim(&mut self, end: At) -> Result<bool> {
            if self.meeting(end) != 1 {
                return Ok(false);
            }
            let made = free_end(self.model, self.shape, &self.stripes[end.round], end.side)?;
            let found = made.is_some();
            if found {
                self.ends[end.round][end.side] = made;
            }
            Ok(found)
        }
        fn close_point(&mut self, end: At) -> Result<()> {
            if self.meeting(end) != 1 {
                return Err(Error::InvalidInput("a fillet narrowed to nothing where others come too".into()));
            }
            let vertex = self.vertex(end)?;
            let s = &self.stripes[end.round].rolling;
            let t = if end.side == 0 { s.t0 } else { s.t1 };
            self.ends[end.round][end.side] = Some(End::Point { vertex, v: [t, t] });
            Ok(())
        }
    }
    let (mut stripes, mut at) = (Vec::new(), Vec::new());
    for (round, (edge, profile)) in edges.iter().enumerate() {
        let rolling = rolling_with(model, shape, *edge, profile, far)?;
        if rolling.closed {
            return Err(Error::InvalidInput("closed edges in a network of fillets are not supported yet".into()));
        }
        for (side, v) in [rolling.va, rolling.vb].into_iter().enumerate() {
            let v = vertex_of(v)?;
            at.push((At { round, side, vertex: v.index() as usize, vanishes: rolling.vanishing[side] }, v));
        }
        let surface = fillet_surface(&rolling.sections)?;
        let ts = rolling.sections.iter().map(|s| s.t).collect();
        stripes.push(Stripe { rolling, surface, ts });
    }
    // (A fillet narrowed to nothing ends in a point only where no other comes.)
    let numbers: Vec<usize> = at.iter().map(|(e, _): &(At, VertexId)| e.vertex).collect();
    for (e, _) in &mut at {
        e.vanishes &= numbers.iter().filter(|&&n| n == e.vertex).count() == 1;
    }
    let ends = stripes.iter().map(|_| [None, None]).collect();
    let given: Vec<At> = at.iter().map(|&(e, _)| e).collect();
    let mut ops = Ops { model, shape, stripes, at, ends, corners: Vec::new(), mitres: Vec::new(), gaps: Vec::new() };
    set44::close_corners(&mut ops, &given).map_err(|failure| {
        failure.attempts.into_iter().find_map(|a| a.error).unwrap_or_else(|| Error::InvalidInput("fillets meeting in a way not supported here".into()))
    })?;
    let ends = std::mem::take(&mut ops.ends)
        .into_iter()
        .map(|[a, b]| Some([a?, b?]))
        .collect::<Option<Vec<[End; 2]>>>()
        .ok_or_else(|| Error::Failed("a fillet's end left unsettled".into()))?;
    build(ops.model, shape, &ops.stripes, &ends, &ops.corners, &ops.mitres, &ops.gaps)
}

/// The gap between fillets `a` and `b` (fillet, end) at `vertex` (see [`Gap`]), with each
/// one's stop there: its contacts' parameters and the gap's points at its two sides.
#[allow(clippy::type_complexity)]
fn gap(model: &Model, vertex: VertexId, stripes: &[Stripe], a: (usize, usize), b: (usize, usize)) -> Result<(Gap, [([f64; 2], [usize; 2]); 2])> {
    let (sa, sb) = (&stripes[a.0], &stripes[b.0]);
    let common: Vec<(usize, usize)> = (0..2).flat_map(|i| (0..2).map(move |j| (i, j))).filter(|&(i, j)| sa.rolling.sides[i].face.id == sb.rolling.sides[j].face.id).collect();
    let [(ia, ib)] = common[..] else {
        return Err(Error::InvalidInput("a gap between fillets without one common face".into()));
    };
    let (fa, fb) = (1 - ia, 1 - ib);
    let (on_a, on_b) = (edges_at(model, &sa.rolling.sides[fa].face, vertex)?, edges_at(model, &sb.rolling.sides[fb].face, vertex)?);
    let shared: Vec<EdgeId> = on_a.iter().copied().filter(|e| on_b.contains(e) && *e != sa.rolling.id && *e != sb.rolling.id).collect();
    let [third] = shared[..] else {
        return Err(Error::InvalidInput("a gap between fillets whose far faces do not meet along an edge there".into()));
    };
    let at_end = |s: &Stripe, k: usize| if k == 0 { s.rolling.t0 } else { s.rolling.t1 };
    let (va, vb) = (at_end(sa, a.1), at_end(sb, b.1));
    let (pa, pb) = (sa.rolling.contacts[ia].point(va), sb.rolling.contacts[ib].point(vb));
    let (curve3, first3, last3) = tq::curve_of(model, &Ref::to(third))?.ok_or_else(|| Error::InvalidInput("a degenerate edge at a gap".into()))?;
    let size = sa.rolling.contacts[0].point(va).distance(sa.rolling.contacts[1].point(va)).max(1e-9);
    // Where a fillet's far contact crosses the edge between the far faces over its run (the
    // crossing nearest the vertex): it stops there, its contact beyond on the far face's
    // surface carried on past that edge, where the other's far face is.
    let crossing = |s: &Stripe, far: usize, k: usize| -> Option<f64> {
        let contact = &s.rolling.contacts[far];
        let (start, end) = (at_end(s, 1 - k), at_end(s, k));
        let gap = |w: f64| crate::geometry::extrema::nearest_on_curve(contact.point(w), &curve3, first3, last3).distance;
        let n = 512;
        let ws: Vec<f64> = (0..=n).map(|j| start + (end - start) * j as f64 / n as f64).collect();
        let gs: Vec<f64> = ws.iter().map(|&w| gap(w)).collect();
        let step = (end - start).abs() / n as f64;
        let (lo, hi) = (start.min(end), start.max(end));
        // (Local least gaps, from the vertex end back.)
        for j in (1..n).rev() {
            if !(gs[j] <= gs[j - 1] && gs[j] <= gs[j + 1]) {
                continue;
            }
            let (mut x, mut y) = ((ws[j] - step).max(lo), (ws[j] + step).min(hi));
            for _ in 0..100 {
                let (p, q) = (x + (y - x) / 3.0, y - (y - x) / 3.0);
                if gap(p) < gap(q) { y = q } else { x = p }
            }
            let w = 0.5 * (x + y);
            if gap(w) <= 1e-6 * size {
                // (Crossing short of the end: at the end itself the far contacts would meet.)
                return ((w - end).abs() > 1e-6 * (s.rolling.t1 - s.rolling.t0).abs()).then_some(w);
            }
        }
        None
    };
    let (wa, wb) = (crossing(sa, fa, a.1), crossing(sb, fb, b.1));
    if wa.is_some() && wb.is_some() {
        return Err(Error::InvalidInput("a gap between fillets both crossing the edge between their far faces".into()));
    }
    let (ua, ub) = (wa.unwrap_or(va), wb.unwrap_or(vb));
    let (qa, qb) = (sa.rolling.contacts[fa].point(ua), sb.rolling.contacts[fb].point(ub));
    // (The seam point: where a far contact crosses the edge; else the edge's point nearest
    // the middle of the far ends.)
    let (seam, seam_index) = match (wa, wb) {
        (Some(_), _) => (qa, 1),
        (_, Some(_)) => (qb, 2),
        _ => (crate::geometry::extrema::nearest_on_curve(qa + (qb - qa) * 0.5, &curve3, first3, last3).point, 3),
    };
    let seam_t = crate::geometry::extrema::nearest_on_curve(seam, &curve3, first3, last3).parameter;
    let seam = curve3.point(seam_t);
    if !(qa.distance(qb) > 1e-6 * size) {
        return Err(Error::InvalidInput("a gap between fillets whose far contacts meet".into()));
    }
    // Each piece straight in its far face's parameters, from one point to the other.
    let piece = |face: Ref, surface: &crate::geometry::surface::Surface, from: Point, to: Point| -> Result<(BSplineCurve, BSplineCurve2, f64)> {
        let uv = |p: Point| {
            surface.parameters(p).unwrap_or_else(|| {
                let (u, v, _) = crate::geometry::extrema::nearest_on_surface(p, surface, None);
                (u, v)
            })
        };
        let (mut u0, mut v0) = uv(from);
        // (In the face's own periods: its other pcurves' there.)
        let (fu0, fu1, fv0, fv1) = tq::uv_bounds(model, tq::id_of::<FaceId>(&face)?)?;
        if let Some(period) = surface.u_period() {
            u0 -= ((u0 - 0.5 * (fu0 + fu1)) / period).round() * period;
        }
        if let Some(period) = surface.v_period() {
            v0 -= ((v0 - 0.5 * (fv0 + fv1)) / period).round() * period;
        }
        let (mut u1, mut v1) = uv(to);
        if let Some(period) = surface.u_period() {
            u1 -= ((u1 - u0) / period).round() * period;
        }
        if let Some(period) = surface.v_period() {
            v1 -= ((v1 - v0) / period).round() * period;
        }
        let n = 16;
        let ws: Vec<f64> = (0..=n).map(|k| k as f64 / n as f64).collect();
        let points: Vec<Point> = ws.iter().map(|&w| surface.point(u0 + (u1 - u0) * w, v0 + (v1 - v0) * w)).collect();
        let curve = fit::interpolate_with_parameters(&points, &ws)?;
        let pcurve = BSplineCurve2::new(vec![Point2::new(u0, v0), Point2::new(u1, v1)], vec![0.0, 1.0], vec![2, 2], 1);
        let deviation = points[0].distance(from).max(points[n].distance(to));
        Ok((curve, pcurve, deviation))
    };
    let mut pieces = Vec::new();
    let mut deviation: f64 = 0.0;
    // (On the common face, from one fillet's contact to the other's, where they are apart.)
    let common = if pa.distance(pb) > 1e-7 * size.max(1.0) {
        let (c, p, d) = piece(sa.rolling.sides[ia].face, &sa.rolling.sides[ia].surface, pa, pb)?;
        deviation = deviation.max(d);
        Some((sa.rolling.sides[ia].face, c, p))
    } else {
        None
    };
    if seam_index != 1 {
        let (c, p, d) = piece(sa.rolling.sides[fa].face, &sa.rolling.sides[fa].surface, qa, seam)?;
        pieces.push((sa.rolling.sides[fa].face, c, p, 1, seam_index));
        deviation = deviation.max(d);
    }
    if seam_index != 2 {
        let (c, p, d) = piece(sb.rolling.sides[fb].face, &sb.rolling.sides[fb].surface, seam, qb)?;
        pieces.push((sb.rolling.sides[fb].face, c, p, seam_index, 2));
        deviation = deviation.max(d);
    }
    deviation = deviation.max(if seam_index == 1 { qa.distance(seam) } else if seam_index == 2 { qb.distance(seam) } else { 0.0 });
    let side_v = |common: usize, far: usize, vc: f64, vf: f64| { let mut v = [0.0; 2]; v[common] = vc; v[far] = vf; v };
    let ends_a = (side_v(ia, fa, va, ua), { let mut at = [0; 2]; at[ia] = 0; at[fa] = 1; at });
    let ends_b = (side_v(ib, fb, vb, ub), { let mut at = [0; 2]; at[ib] = 4; at[fb] = 2; at });
    let g = Gap {
        points: [pa, qa, qb, seam, pb],
        common,
        pieces,
        seam: seam_index,
        third: (third, vertex, seam_t),
        stripes: [a, b],
        deviation,
    };
    Ok((g, [ends_a, ends_b]))
}

/// A fillet's end at a mitre, before the mitre is numbered.
struct PendingMitre {
    v: [f64; 2],
    at: [usize; 2],
    pieces: Vec<(usize, bool, BSplineCurve2)>,
}

impl PendingMitre {
    fn into_end(self, mitre: usize) -> End {
        End::Mitre { mitre, v: self.v, at: self.at, pieces: self.pieces }
    }
}

/// u on a fillet `w` of the way across from side `c` (0 at u = 0).
fn across(c: usize, w: f64) -> f64 {
    if c == 0 { w } else { 1.0 - w }
}

/// Solves `s(u, x) = l(y, z)` for `(x, y, z)` from `guess` (Newton, steps halved while they
/// do not bring the points closer).
fn meet(s: &Stripe, u: f64, l: &Stripe, guess: [f64; 3]) -> Option<[f64; 3]> {
    let gap = |p: [f64; 3]| -> [f64; 3] {
        let d = s.surface.point(u, p[0]) - l.surface.point(p[1], p[2]);
        [d.x, d.y, d.z]
    };
    let norm = |f: [f64; 3]| (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt();
    let scale = 1.0 + (s.surface.point(u, guess[0]) - Point::ORIGIN).length();
    let mut p = guess;
    let mut f = gap(p);
    for _ in 0..100 {
        if norm(f) <= 1e-11 * scale {
            return Some(p);
        }
        let h = 1e-7;
        let col = |i: usize| {
            let mut q = p;
            q[i] += h;
            let g = gap(q);
            [(g[0] - f[0]) / h, (g[1] - f[1]) / h, (g[2] - f[2]) / h]
        };
        let step = super::super::solve3([col(0), col(1), col(2)], f)?;
        let mut t = 1.0;
        loop {
            let q = [p[0] - t * step[0], p[1] - t * step[1], p[2] - t * step[2]];
            let g = gap(q);
            if norm(g) < norm(f) || t < 1e-6 {
                (p, f) = (q, g);
                break;
            }
            t *= 0.5;
        }
    }
    (norm(f) <= 1e-8 * scale).then_some(p)
}

/// The intersection of fillets `s` and `l` (common sides `cs` and `cl`) from `far`, where
/// it meets `s`'s far side (`s`'s v, `l`'s u and v), back across `s` to `near`, where their
/// contacts meet on the common face: per step `s`'s fraction across, its v, and `l`'s u and
/// v, from the common face.
fn march(s: &Stripe, cs: usize, l: &Stripe, far: [f64; 3], near: [f64; 3]) -> Option<Vec<[f64; 4]>> {
    let n = 2 * ACROSS;
    let mut out = vec![[1.0, far[0], far[1], far[2]]];
    let mut p = far;
    let mut delta = [0.0; 3];
    for k in (1..n).rev() {
        let w = k as f64 / n as f64;
        let guess = [p[0] + delta[0], p[1] + delta[1], p[2] + delta[2]];
        let q = meet(s, across(cs, w), l, guess)?;
        delta = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        p = q;
        out.push([w, p[0], p[1], p[2]]);
    }
    out.push([0.0, near[0], near[1], near[2]]);
    out.reverse();
    Some(out)
}

/// Where fillet `s` (common side `cs`, ending at its edge's end `end`) reaches its far side
/// on fillet `l` (common side `cl`): `s`'s v, `l`'s u and v, if within `l`'s width.
fn far_meeting(s: &Stripe, cs: usize, end: usize, l: &Stripe, cl: usize, v_near: f64) -> Option<[f64; 3]> {
    let vs = if end == 0 { s.rolling.t0 } else { s.rolling.t1 };
    let p = s.surface.point(across(cs, 1.0), vs);
    let (u, v, _) = crate::geometry::extrema::newton_on_surface(p, &l.surface, (across(cl, 0.5), v_near));
    let found = meet(s, across(cs, 1.0), l, [vs, u, v])?;
    let fraction = if cl == 0 { found[1] } else { 1.0 - found[1] };
    (-1e-9..=1.0 + 1e-9).contains(&fraction).then_some(found)
}

/// The mitre where fillets `a` and `b` (fillet, end) meet at `vertex`: they share one face
/// (where their contacts cross), and their other two faces meet along an edge there.
fn mitre(model: &Model, shape: Ref, vertex: VertexId, stripes: &[Stripe], a: (usize, usize), b: (usize, usize)) -> Result<(Mitre, PendingMitre, PendingMitre)> {
    let (sa, sb) = (&stripes[a.0], &stripes[b.0]);
    if sa.rolling.convex != sb.rolling.convex {
        return Err(Error::InvalidInput("two fillets of opposite kinds meeting at a vertex are not supported yet".into()));
    }
    // The common face: side `ia` of `a`, `ib` of `b`.
    let common = (0..2).flat_map(|i| (0..2).map(move |j| (i, j))).filter(|&(i, j)| sa.rolling.sides[i].face.id == sb.rolling.sides[j].face.id).collect::<Vec<_>>();
    let [(ia, ib)] = common[..] else {
        return Err(Error::InvalidInput("two fillets meeting at a vertex without one common face".into()));
    };
    // The edge between their far faces at the vertex.
    let (on_a, on_b) = (edges_at(model, &sa.rolling.sides[1 - ia].face, vertex)?, edges_at(model, &sb.rolling.sides[1 - ib].face, vertex)?);
    let shared: Vec<EdgeId> = on_a.iter().copied().filter(|e| on_b.contains(e) && *e != sa.rolling.id && *e != sb.rolling.id).collect();
    let [third] = shared[..] else {
        return Err(Error::InvalidInput("two fillets meeting at a vertex whose other faces do not meet along an edge there".into()));
    };
    let mut faces_at = crate::hashing::FastSet::default();
    for f in model.occurrences(&shape, Kind::Face)? {
        if model.distinct::<VertexId>(&f)?.contains(&vertex) {
            faces_at.insert(f.id);
        }
    }
    if faces_at.len() != 3 {
        return Err(Error::InvalidInput("two fillets meeting at a vertex of other than three faces are not supported yet".into()));
    }
    let (va1, vb1, p1) = crossing(&sa.rolling.contacts[ia], &sa.ts, a.1, &sb.rolling.contacts[ib], &sb.ts, b.1, model.point(vertex)?)?;
    // Across the one that gets to its far face first (`s`), `l` crossing that face after.
    let by_a = far_meeting(sa, ia, a.1, sb, ib, vb1).and_then(|far| march(sa, ia, sb, far, [va1, across(ib, 0.0), vb1]));
    let (s_is_a, path) = match by_a {
        Some(path) => (true, path),
        None => (
            false,
            far_meeting(sb, ib, b.1, sa, ia, va1)
                .and_then(|far| march(sb, ib, sa, far, [vb1, across(ia, 0.0), va1]))
                .ok_or_else(|| Error::InvalidInput("no intersection of two fillets meeting at a vertex".into()))?,
        ),
    };
    let ((s, cs), (l, cl)) = if s_is_a { ((sa, ia), (sb, ib)) } else { ((sb, ib), (sa, ia)) };
    let params: Vec<f64> = path.iter().map(|p| p[0]).collect();
    let points: Vec<Point> = path.iter().map(|p| {
        let (ps, pl) = (s.surface.point(across(cs, p[0]), p[1]), l.surface.point(p[2], p[3]));
        ps + (pl - ps) * 0.5
    }).collect();
    let curve = fit::interpolate_with_parameters(&points, &params)?;
    let on_s = fit::interpolate_with_parameters(&path.iter().map(|p| Point2::new(across(cs, p[0]), p[1])).collect::<Vec<_>>(), &params)?;
    let on_l = fit::interpolate_with_parameters(&path.iter().map(|p| Point2::new(p[2], p[3])).collect::<Vec<_>>(), &params)?;
    let mut deviation: f64 = 0.0;
    for w in params.windows(2) {
        let m = 0.5 * (w[0] + w[1]);
        let p = curve.point(m);
        let (qs, ql) = (on_s.point(m), on_l.point(m));
        deviation = deviation.max(s.surface.point(qs.x, qs.y).distance(p)).max(l.surface.point(ql.x, ql.y).distance(p));
    }
    let end = *path.last().expect("a path");
    let q = *points.last().expect("points");
    let (vs_far, l_end_fraction) = (end[1], if cl == 0 { end[2] } else { 1.0 - end[2] });
    // `l` on across `s`'s far face, to its own far side.
    let far_face = &s.rolling.sides[1 - cs];
    let size = 1.0 + (q - Point::ORIGIN).length();
    let mut cut = None;
    let mut cut_on_l = None;
    let mut last = (q, end[3]);
    if l_end_fraction < 1.0 - 1e-7 {
        let n = ACROSS;
        let mut v = end[3];
        let mut ws = Vec::with_capacity(n + 1);
        let mut pts = Vec::with_capacity(n + 1);
        let mut uv_l = Vec::with_capacity(n + 1);
        for k in 0..=n {
            let frac = l_end_fraction + (1.0 - l_end_fraction) * k as f64 / n as f64;
            let u = across(cl, frac);
            if k > 0 {
                for _ in 0..60 {
                    let g = far_face.distance(l.surface.point(u, v))?.0;
                    let h = 1e-7;
                    let dg = (far_face.distance(l.surface.point(u, v + h))?.0 - g) / h;
                    if dg.abs() <= 1e-300 {
                        break;
                    }
                    v -= g / dg;
                    if g.abs() <= 1e-12 * size {
                        break;
                    }
                }
                if far_face.distance(l.surface.point(u, v))?.0.abs() > 1e-7 * size {
                    return Err(Error::InvalidInput("a fillet at a mitre does not cross the other's far face".into()));
                }
            }
            ws.push(k as f64 / n as f64);
            pts.push(if k == 0 { q } else { l.surface.point(u, v) });
            uv_l.push(Point2::new(u, v));
        }
        let curve = fit::interpolate_with_parameters(&pts, &ws)?;
        let on_l = fit::interpolate_with_parameters(&uv_l, &ws)?;
        let face_uv: Vec<Point2> = pts.iter().map(|&p| far_face.uv(p)).collect::<Result<_>>()?;
        let on_face = match project::analytic_pcurve(&Curve::BSpline(curve.clone()), &far_face.surface) {
            Some(p) => p,
            None => Curve2::BSpline(fit::interpolate_with_parameters(&unwrapped(face_uv, &far_face.surface), &ws)?),
        };
        for w in ws.windows(2) {
            let m = 0.5 * (w[0] + w[1]);
            let p = curve.point(m);
            let ql = on_l.point(m);
            deviation = deviation.max(l.surface.point(ql.x, ql.y).distance(p)).max(far_face.distance(p)?.0.abs());
        }
        last = (*pts.last().expect("points"), v);
        cut = Some(MitreCut { curve, face: far_face.face, on_face });
        cut_on_l = Some(on_l);
    }
    // The last point on the edge between the far faces.
    let (curve3, first, last_t) = tq::curve_of(model, &Ref::to(third))?.ok_or_else(|| Error::InvalidInput("a degenerate edge at a mitre".into()))?;
    let on_edge = crate::geometry::extrema::nearest_on_curve(last.0, &curve3, first, last_t);
    if on_edge.distance > (1e-6 * size).max(1e3 * s.rolling.target) {
        return Err(Error::InvalidInput("two fillets at a vertex whose mitre misses the edge between their far faces".into()));
    }
    let mut mitre_points = vec![p1, q];
    if cut.is_some() {
        mitre_points.push(last.0);
    }
    let (vs1, vl1) = if s_is_a { (va1, vb1) } else { (vb1, va1) };
    // Each fillet's stop, from its first side to its second.
    let stop = |c: usize, v_common: f64, v_far: f64, far_at: usize, mut pieces: Vec<(usize, bool, BSplineCurve2)>| {
        let mut v = [0.0; 2];
        let mut at = [0; 2];
        (v[c], at[c]) = (v_common, 0);
        (v[1 - c], at[1 - c]) = (v_far, far_at);
        // (The pieces run from the common side; the other way round where that is the second.)
        if c == 1 {
            pieces.reverse();
            for piece in &mut pieces {
                piece.1 = !piece.1;
            }
        }
        PendingMitre { v, at, pieces }
    };
    let ps = stop(cs, vs1, vs_far, 1, vec![(0, false, on_s)]);
    let mut l_pieces = vec![(0, false, on_l)];
    if let Some(on) = cut_on_l {
        l_pieces.push((1, false, on));
    }
    let pl = stop(cl, vl1, last.1, mitre_points.len() - 1, l_pieces);
    let last = mitre_points.len() - 1;
    let m = Mitre { points: mitre_points, curve, cut, edges: vec![(third, vertex, on_edge.parameter, last)], deviation };
    Ok(if s_is_a { (m, ps, pl) } else { (m, pl, ps) })
}

/// Where fillets `a` and `b` (fillet, end) meet at `vertex` along edges going on into one
/// another (tangent there), sharing one face whose contact curves join there, and their
/// other two faces meeting along an edge at the vertex: the fillets joined across, from the
/// common face's contact at the vertex to where the far contacts cross that edge, straight
/// in each fillet's parameters (a mitre whose curve is that). `None` where the edges are not
/// tangent there.
fn joint(model: &Model, shape: Ref, vertex: VertexId, stripes: &[Stripe], a: (usize, usize), b: (usize, usize)) -> Option<Result<(Mitre, PendingMitre, PendingMitre)>> {
    let (sa, sb) = (&stripes[a.0], &stripes[b.0]);
    // The edges' directions away from the vertex: opposite where one goes on into the other.
    let away = |s: &Stripe, k: usize| -> Option<crate::math::Vector> {
        let (curve, first, last) = tq::curve_of(model, &Ref::to(s.rolling.id)).ok()??;
        let (_, d) = curve.d1(if k == 0 { first } else { last });
        Some(if k == 0 { d } else { -d }.normalized())
    };
    let (da, db) = (away(sa, a.1)?, away(sb, b.1)?);
    if da.dot(db) > -1.0 + 1e-4 {
        return None;
    }
    Some((|| {
        if sa.rolling.convex != sb.rolling.convex {
            return Err(Error::InvalidInput("two fillets of opposite kinds meeting at a vertex are not supported yet".into()));
        }
        let common = (0..2).flat_map(|i| (0..2).map(move |j| (i, j))).filter(|&(i, j)| sa.rolling.sides[i].face.id == sb.rolling.sides[j].face.id).collect::<Vec<_>>();
        let at_end = |s: &Stripe, k: usize| if k == 0 { s.rolling.t0 } else { s.rolling.t1 };
        // (Both faces in common, or each tangent there to one of the other's: one edge going
        // on between the same faces, or faces going on smoothly, as a box's edge into the
        // mitre where fillets of its two sides meet; the fillets joined across their
        // sections at the vertex.)
        let (va1, vb1) = (at_end(sa, a.1), at_end(sb, b.1));
        let tangent_sides = || {
            let p = model.point(vertex).ok()?;
            // (From a search of the whole surface, not from the last foot found, wherever the
            // sections' solving left it: a free-form face's foot found from afar may be another.)
            let normal = |s: &Stripe, i: usize| {
                let side = &s.rolling.sides[i];
                let saved = side.last.replace(None);
                let found = side.distance(p).ok().map(|d| d.2);
                side.last.set(saved);
                found
            };
            let tangent = |i: usize, j: usize| matches!((normal(sa, i), normal(sb, j)), (Some(x), Some(y)) if x.dot(y) >= 1.0 - crate::tolerance::ANGULAR.sqrt());
            if tangent(0, 0) && tangent(1, 1) {
                Some(0)
            } else if tangent(0, 1) && tangent(1, 0) {
                Some(1)
            } else {
                None
            }
        };
        let paired = match common.len() {
            2 => Some(common.iter().find(|&&(i, _)| i == 0).expect("side 0 in common").1),
            0 => tangent_sides(),
            _ => None,
        };
        if let Some(jb) = paired {
            // (Both faces in common, with another edge of one of them through the vertex, a
            // sphere's seam: the fillets joined where their contacts on that face cross it,
            // for the contacts' ends to lie on it, not across their sections through the
            // vertex, whose contacts there miss it a little.)
            // (Faces tangent pairwise: joined where the contacts cross the seams between them.)
            let (va1, vb1) = if common.len() == 2 {
                seam_joint(model, vertex, sa, sb, jb, va1, vb1).unwrap_or((va1, vb1))
            } else {
                tangent_seam_joint(model, vertex, sa, sb, jb, va1, vb1).unwrap_or((va1, vb1))
            };
            let ends: Vec<Point> = (0..2).map(|i| {
                let (pa, pb) = (sa.rolling.contacts[i].point(va1), sb.rolling.contacts[if i == 0 { jb } else { 1 - jb }].point(vb1));
                pa + (pb - pa) * 0.5
            }).collect();
            let n = ACROSS;
            let ws: Vec<f64> = (0..=n).map(|k| k as f64 / n as f64).collect();
            let (uv_a, uv_b): (Vec<Point2>, Vec<Point2>) = ws.iter().map(|&w| (Point2::new(w, va1), Point2::new(across(jb, w), vb1))).unzip();
            let points: Vec<Point> = uv_a.iter().zip(&uv_b).map(|(p, q)| {
                let (x, y) = (sa.surface.point(p.x, p.y), sb.surface.point(q.x, q.y));
                x + (y - x) * 0.5
            }).collect();
            let curve = fit::interpolate_with_parameters(&points, &ws)?;
            let mut deviation: f64 = 0.0;
            for (k, &w) in ws.iter().enumerate() {
                let p = curve.point(w);
                deviation = deviation.max(sa.surface.point(uv_a[k].x, uv_a[k].y).distance(p)).max(sb.surface.point(uv_b[k].x, uv_b[k].y).distance(p));
            }
            for (i, e) in ends.iter().enumerate() {
                deviation = deviation.max(sa.rolling.contacts[i].point(va1).distance(*e));
            }
            let on_a = BSplineCurve2::new(vec![uv_a[0], uv_a[n]], vec![0.0, 1.0], vec![2, 2], 1);
            let on_b = BSplineCurve2::new(vec![uv_b[0], uv_b[n]], vec![0.0, 1.0], vec![2, 2], 1);
            let stop = |c: usize, v_at: f64, on: BSplineCurve2| {
                let mut at = [0; 2];
                (at[c], at[1 - c]) = (0, 1);
                let mut pieces = vec![(0, false, on)];
                if c == 1 {
                    pieces[0].1 = !pieces[0].1;
                }
                PendingMitre { v: [v_at, v_at], at, pieces }
            };
            // (Faces tangent pairwise: the edge between each pair, through the vertex, ends
            // where the fillets' contacts meet it.)
            let mut edges = Vec::new();
            if common.is_empty() {
                for (i, end) in ends.iter().enumerate() {
                    let (fa, fb) = (sa.rolling.sides[i].face, sb.rolling.sides[if i == 0 { jb } else { 1 - jb }].face);
                    let on_b = edges_at(model, &fb, vertex)?;
                    let between: Vec<EdgeId> = edges_at(model, &fa, vertex)?.into_iter().filter(|e| on_b.contains(e)).collect();
                    let [edge] = between[..] else {
                        return Err(Error::InvalidInput("two fillets joining at a vertex whose tangent faces do not meet along an edge there".into()));
                    };
                    let (curve, first, last) = tq::curve_of(model, &Ref::to(edge))?.ok_or_else(|| Error::InvalidInput("a degenerate edge at a joint".into()))?;
                    let on = crate::geometry::extrema::nearest_on_curve(*end, &curve, first, last);
                    deviation = deviation.max(on.distance);
                    edges.push((edge, vertex, on.parameter, i));
                }
            } else {
                // (Both faces in common: any other edge of theirs through the vertex, as a
                // sphere's seam reaching the edge, ends where the fillet's contact crosses it.)
                for (i, end) in ends.iter().enumerate() {
                    let others: Vec<EdgeId> = edges_at(model, &sa.rolling.sides[i].face, vertex)?
                        .into_iter()
                        .filter(|&e| e != sa.rolling.id && e != sb.rolling.id)
                        .collect();
                    for edge in others {
                        if edges.iter().any(|x: &(EdgeId, VertexId, f64, usize)| x.0 == edge) {
                            continue;
                        }
                        let (curve, first, last) = tq::curve_of(model, &Ref::to(edge))?.ok_or_else(|| Error::InvalidInput("a degenerate edge at a joint".into()))?;
                        let on = crate::geometry::extrema::nearest_on_curve(*end, &curve, first, last);
                        deviation = deviation.max(on.distance);
                        edges.push((edge, vertex, on.parameter, i));
                    }
                }
            }
            let m = Mitre { points: ends, curve, cut: None, edges, deviation };
            return Ok((m, stop(0, va1, on_a), stop(jb, vb1, on_b)));
        }
        let [(ia, ib)] = common[..] else {
            return Err(Error::InvalidInput("two fillets joining at a vertex without one common face".into()));
        };
        let (on_a, on_b) = (edges_at(model, &sa.rolling.sides[1 - ia].face, vertex)?, edges_at(model, &sb.rolling.sides[1 - ib].face, vertex)?);
        let shared: Vec<EdgeId> = on_a.iter().copied().filter(|e| on_b.contains(e) && *e != sa.rolling.id && *e != sb.rolling.id).collect();
        let [third] = shared[..] else {
            return Err(Error::InvalidInput("two fillets joining at a vertex whose other faces do not meet along an edge there".into()));
        };
        let (curve3, first3, last3) = tq::curve_of(model, &Ref::to(third))?.ok_or_else(|| Error::InvalidInput("a degenerate edge at a joint".into()))?;
        let third_tolerance = model.edge(third)?.tolerance();
        // Each fillet's spine parameter at the vertex, and where its far contact comes
        // nearest the edge between the far faces (from the middle of the fillet to that end).
        let far_crossing = |s: &Stripe, c: usize, k: usize| -> (f64, f64, Point) {
            let contact = &s.rolling.contacts[1 - c];
            let (mid, end) = (0.5 * (s.rolling.t0 + s.rolling.t1), at_end(s, k));
            let (lo, hi) = (s.ts[0], s.ts[s.ts.len() - 1]);
            // (Some way past the vertex too: the far contact may cross the edge beyond it.)
            let far = (end + (end - mid)).clamp(lo.min(hi), lo.max(hi));
            let gap = |w: f64| crate::geometry::extrema::nearest_on_curve(contact.point(w), &curve3, first3, last3).distance;
            let n = 256;
            let (mut best, mut at) = (f64::INFINITY, mid);
            for j in 0..=n {
                let w = mid + (far - mid) * j as f64 / n as f64;
                let d = gap(w);
                if d < best {
                    (best, at) = (d, w);
                }
            }
            let step = (far - mid).abs() / n as f64;
            let (mut x, mut y) = (at - step, at + step);
            for _ in 0..100 {
                let (p, q) = (x + (y - x) / 3.0, y - (y - x) / 3.0);
                if gap(p) < gap(q) { y = q } else { x = p }
            }
            let w = 0.5 * (x + y);
            (w, gap(w), contact.point(w))
        };
        let (wa, gap_a, qa) = far_crossing(sa, ia, a.1);
        let (wb, gap_b, qb) = far_crossing(sb, ib, b.1);
        // (Where the edge slants across the joint, one far contact crosses it before its
        // fillet's end, the other only past its own, on its face carried on past its patch,
        // which strays from the first's face there: that one's nearest approach to the first
        // crossing then.)
        let own = |s: &Stripe, w: f64| w >= s.rolling.t0.min(s.rolling.t1) - 1e-9 && w <= s.rolling.t0.max(s.rolling.t1) + 1e-9;
        let nearest_to = |s: &Stripe, c: usize, k: usize, q: Point| -> (f64, f64, Point) {
            let contact = &s.rolling.contacts[1 - c];
            let (lo, hi) = (s.ts[0].min(s.ts[s.ts.len() - 1]), s.ts[0].max(s.ts[s.ts.len() - 1]));
            let end = at_end(s, k);
            let span = (s.rolling.t1 - s.rolling.t0).abs();
            let (x0, x1) = ((end - 0.25 * span).max(lo), (end + 0.25 * span).min(hi));
            let d = |w: f64| contact.point(w).distance(q);
            let n = 256;
            let at = (0..=n).map(|j| x0 + (x1 - x0) * j as f64 / n as f64).min_by(|x, y| d(*x).total_cmp(&d(*y))).unwrap_or(end);
            let step = (x1 - x0) / n as f64;
            let (mut x, mut y) = (at - step, at + step);
            for _ in 0..100 {
                let (p, r) = (x + (y - x) / 3.0, y - (y - x) / 3.0);
                if d(p) < d(r) { y = r } else { x = p }
            }
            let w = 0.5 * (x + y);
            let p = contact.point(w);
            (w, crate::geometry::extrema::nearest_on_curve(p, &curve3, first3, last3).distance, p)
        };
        // (That one need only come near the first's crossing, which the joint goes through.)
        let near_at = |q: Point| (1e-6 * (1.0 + (q - Point::ORIGIN).length())).max(1e3 * sa.rolling.target.max(sb.rolling.target)).max(2.0 * third_tolerance);
        // (The far contacts, each square to its own spine, cross the edge a little apart:
        // within a twentieth of the fillets' width, the joint's tolerance covers that.)
        let width = sa.rolling.contacts[0].point(at_end(sa, a.1)).distance(sa.rolling.contacts[1].point(at_end(sa, a.1)));
        let meet = |gap_a: f64, gap_b: f64, qa: Point, qb: Point, q: Point| gap_a.max(gap_b) <= near_at(q) && qa.distance(qb) <= near_at(q).max(0.05 * width);
        let (((wa, _, qa), (wb, _, qb)), q) = if meet(gap_a, gap_b, qa, qb, qa + (qb - qa) * 0.5) {
            (((wa, gap_a, qa), (wb, gap_b, qb)), qa + (qb - qa) * 0.5)
        } else {
            let slant = match (own(sa, wa), own(sb, wb)) {
                (true, false) => Some((((wa, gap_a, qa), nearest_to(sb, ib, b.1, qa)), qa)),
                (false, true) => Some(((nearest_to(sa, ia, a.1, qb), (wb, gap_b, qb)), qb)),
                _ => None,
            };
            match slant {
                Some((((wa, ga, qa), (wb, gb, qb)), q)) if meet(ga.min(gb), ga.min(gb), qa, qb, q) => (((wa, ga, qa), (wb, gb, qb)), q),
                _ => return Err(Error::InvalidInput("two fillets joining at a vertex whose far contacts miss the edge between their far faces".into())),
            }
        };
        let on_edge = crate::geometry::extrema::nearest_on_curve(q, &curve3, first3, last3);
        // (Where the far faces are tangent along their edge (a side going on into a rounded
        // corner), fillets' balls (not chamfers') where their far contacts cross it are one, touching
        // the common face and that point: the fillets meet across its section, each running
        // on to it.)
        let balls = !(sa.rolling.sections.iter().any(|x| x.straight) || sb.rolling.sections.iter().any(|x| x.straight));
        let smooth = balls && matches!(
            (sa.rolling.sides[1 - ia].distance(q).map(|d| d.2), sb.rolling.sides[1 - ib].distance(q).map(|d| d.2)),
            (Ok(x), Ok(y)) if x.dot(y) >= 1.0 - crate::tolerance::ANGULAR.sqrt().max(crate::blend::KINK)
        );
        let (va1, vb1) = if smooth { (wa, wb) } else { (va1, vb1) };
        // The common face's point: both contacts at the vertex.
        let p1 = {
            let (pa, pb) = (sa.rolling.contacts[ia].point(va1), sb.rolling.contacts[ib].point(vb1));
            pa + (pb - pa) * 0.5
        };
        // Across each, straight in its parameters from the common side to the far one.
        let n = ACROSS;
        let ws: Vec<f64> = (0..=n).map(|k| k as f64 / n as f64).collect();
        let line = |c: usize, v0: f64, v1: f64| -> Vec<Point2> { ws.iter().map(|&w| Point2::new(across(c, w), v0 + (v1 - v0) * w)).collect() };
        let (uv_a, uv_b) = (line(ia, va1, wa), line(ib, vb1, wb));
        let points: Vec<Point> = uv_a.iter().zip(&uv_b).map(|(p, q)| {
            let (x, y) = (sa.surface.point(p.x, p.y), sb.surface.point(q.x, q.y));
            x + (y - x) * 0.5
        }).collect();
        let curve = fit::interpolate_with_parameters(&points, &ws)?;
        let on_a_fillet = BSplineCurve2::new(vec![uv_a[0], uv_a[n]], vec![0.0, 1.0], vec![2, 2], 1);
        let on_b_fillet = BSplineCurve2::new(vec![uv_b[0], uv_b[n]], vec![0.0, 1.0], vec![2, 2], 1);
        let mut deviation: f64 = p1.distance(sa.rolling.contacts[ia].point(va1)).max(q.distance(qa)).max(q.distance(qb));
        for k in 0..=4 * n {
            let w = k as f64 / (4 * n) as f64;
            let p = curve.point(w);
            let (x, y) = (on_a_fillet.point(w), on_b_fillet.point(w));
            deviation = deviation.max(sa.surface.point(x.x, x.y).distance(p)).max(sb.surface.point(y.x, y.y).distance(p));
        }
        let stop = |c: usize, v_common: f64, v_far: f64, on: BSplineCurve2| {
            let mut v = [0.0; 2];
            let mut at = [0; 2];
            (v[c], at[c]) = (v_common, 0);
            (v[1 - c], at[1 - c]) = (v_far, 1);
            let mut pieces = vec![(0, false, on)];
            if c == 1 {
                pieces.reverse();
                for piece in &mut pieces {
                    piece.1 = !piece.1;
                }
            }
            PendingMitre { v, at, pieces }
        };
        let pa = stop(ia, va1, wa, on_a_fillet);
        let pb = stop(ib, vb1, wb, on_b_fillet);
        let m = Mitre { points: vec![p1, q], curve, cut: None, edges: vec![(third, vertex, on_edge.parameter, 1)], deviation };
        Ok((m, pa, pb))
    })())
}

/// Where fillets `sa` and `sb` (side 0 of `sa` on side `jb` of `sb`), joined at `vertex`
/// between the same two faces, cross another edge of one of those faces through the vertex
/// (from their ends there, `va1` and `vb1`): each one's spine parameter where its contact
/// on that face meets the edge, if both do within a tenth of their lengths.
fn seam_joint(model: &Model, vertex: VertexId, sa: &Stripe, sb: &Stripe, jb: usize, va1: f64, vb1: f64) -> Option<(f64, f64)> {
    for i in 0..2 {
        let Some(edge) = edges_at(model, &sa.rolling.sides[i].face, vertex)
            .ok()?
            .into_iter()
            .find(|&e| e != sa.rolling.id && e != sb.rolling.id)
        else {
            continue;
        };
        let curve = tq::curve_of(model, &Ref::to(edge)).ok()??;
        let tenth = |s: &Stripe| 0.1 * (s.rolling.t1 - s.rolling.t0).abs();
        let (wa, gap_a) = contact_crossing(sa, i, va1, tenth(sa), &curve);
        let (wb, gap_b) = contact_crossing(sb, if i == 0 { jb } else { 1 - jb }, vb1, tenth(sb), &curve);
        let near = joint_near(model, vertex, sa, sb);
        return (gap_a.max(gap_b) <= near).then_some((wa, wb));
    }
    None
}

/// How near a contact must come to an edge at a joint at `vertex` to meet it.
fn joint_near(model: &Model, vertex: VertexId, sa: &Stripe, sb: &Stripe) -> f64 {
    let size = 1.0 + (model.point(vertex).expect("a live vertex") - Point::ORIGIN).length();
    (1e-9 * size).max(10.0 * sa.rolling.target.max(sb.rolling.target))
}

/// Where contact `c` of fillet `s` comes nearest `curve` (an edge's, over its range), within
/// `reach` of spine parameter `t` either way (sampled, then by thirds): its spine parameter
/// and how near it comes.
fn contact_crossing(s: &Stripe, c: usize, t: f64, reach: f64, (curve, first, last): &(Curve, f64, f64)) -> (f64, f64) {
    let contact = &s.rolling.contacts[c];
    let (lo, hi) = (s.ts[0].min(s.ts[s.ts.len() - 1]), s.ts[0].max(s.ts[s.ts.len() - 1]));
    let (x0, x1) = ((t - reach).max(lo), (t + reach).min(hi));
    let gap = |w: f64| crate::geometry::extrema::nearest_on_curve(contact.point(w), curve, *first, *last).distance;
    let n = 64;
    let (mut best, mut at) = (f64::INFINITY, t);
    for j in 0..=n {
        let w = x0 + (x1 - x0) * j as f64 / n as f64;
        let d = gap(w);
        if d < best {
            (best, at) = (d, w);
        }
    }
    let step = (x1 - x0) / n as f64;
    let (mut x, mut y) = ((at - step).max(x0), (at + step).min(x1));
    for _ in 0..100 {
        let (p, q) = (x + (y - x) / 3.0, y - (y - x) / 3.0);
        if gap(p) < gap(q) { y = q } else { x = p }
    }
    let w = 0.5 * (x + y);
    (w, gap(w))
}

/// Where fillets `sa` and `sb` (side 0 of `sa` on side `jb` of `sb`) join at `vertex` along
/// edges going on into one another, each of their faces going on smoothly into the other's
/// across an edge through the vertex (a tangent seam, as a wall's into its round): the ball
/// rolls on across the seams, its contacts passing from one fillet's faces onto the other's
/// where they cross the seams, which need not be in the section through the vertex (where the
/// faces lean, the contacts leave them further along). Each fillet's spine parameter where
/// both its contacts cross the seams in one section (each fillet's surface, rolled on its
/// faces carried on past them, is the ball's up to there), if both do within the fillets'
/// width of the vertex. (Contacts crossing in different sections need a piece rolled between
/// one fillet's face on one side and the other's on the other; not built here.)
fn tangent_seam_joint(model: &Model, vertex: VertexId, sa: &Stripe, sb: &Stripe, jb: usize, va1: f64, vb1: f64) -> Option<(f64, f64)> {
    let at_vertex = |face: Ref| edges_at(model, &face, vertex).ok();
    let near = joint_near(model, vertex, sa, sb);
    // (Parameters per unit of length along each spine: the reach is the fillets' width.)
    let width = sa.rolling.contacts[0].point(va1).distance(sa.rolling.contacts[1].point(va1));
    let per_length = |s: &Stripe| {
        let span = (s.rolling.t1 - s.rolling.t0).abs();
        let length = s.rolling.sections.first().zip(s.rolling.sections.last()).map(|(a, b)| a.center.distance(b.center)).unwrap_or(0.0);
        if length > 0.0 { span / length } else { span }
    };
    let (reach_a, reach_b) = (2.0 * width * per_length(sa), 2.0 * width * per_length(sb));
    let mut found = [(0.0, 0.0); 2];
    for (i, slot) in found.iter_mut().enumerate() {
        let ib = if i == 0 { jb } else { 1 - jb };
        let (fa, fb) = (sa.rolling.sides[i].face, sb.rolling.sides[ib].face);
        let on_b = at_vertex(fb)?;
        let between: Vec<EdgeId> = at_vertex(fa)?.into_iter().filter(|e| on_b.contains(e)).collect();
        let [edge] = between[..] else { return None };
        let curve = tq::curve_of(model, &Ref::to(edge)).ok()??;
        let (wa, gap_a) = contact_crossing(sa, i, va1, reach_a, &curve);
        let (wb, gap_b) = contact_crossing(sb, ib, vb1, reach_b, &curve);
        if gap_a.max(gap_b) > near {
            return None;
        }
        *slot = (wa, wb);
    }
    // (One section of each: both contacts on their seams there.)
    let (wa, wb) = (0.5 * (found[0].0 + found[1].0), 0.5 * (found[0].1 + found[1].1));
    let on_seams = (0..2).all(|i| {
        let ib = if i == 0 { jb } else { 1 - jb };
        let (pa, pb) = (sa.rolling.contacts[i].point(wa), sb.rolling.contacts[ib].point(wb));
        let (qa, qb) = (sa.rolling.contacts[i].point(found[i].0), sb.rolling.contacts[ib].point(found[i].1));
        pa.distance(qa).max(pb.distance(qb)) <= near
    });
    on_seams.then_some((wa, wb))
}

/// Fillet `s`'s end `k` (0 at its edge's start), where from its vertex each face goes on
/// only along a free edge (one no other face uses) and no face spans the two: each contact
/// curve stops where it crosses that edge.
fn free_end(model: &Model, shape: Ref, s: &Stripe, k: usize) -> Result<Option<End>> {
    let vertex = tq::id_of::<VertexId>(if k == 0 { &s.rolling.va } else { &s.rolling.vb })?;
    let mut edges: Vec<(EdgeId, f64)> = Vec::with_capacity(2);
    let mut v = [0.0; 2];
    for (i, side) in s.rolling.sides.iter().enumerate() {
        let others: Vec<EdgeId> = edges_at(model, &side.face, vertex)?.into_iter().filter(|&e| e != s.rolling.id).collect();
        let [other] = others[..] else { return Ok(None) };
        if tq::faces_using(model, &shape, other)?.len() != 1 {
            return Ok(None);
        }
        let (curve, first, last) = tq::curve_of(model, &Ref::to(other))?.ok_or_else(|| Error::InvalidInput("a degenerate edge at a fillet's end".into()))?;
        // Along the half of the contact curve towards this end (past the edge included).
        let (lo, hi) = (s.ts[0], s.ts[s.ts.len() - 1]);
        let mid = 0.5 * (lo + hi);
        let (a, b) = if k == 0 { (lo, mid) } else { (mid, hi) };
        let gap = |w: f64| crate::geometry::extrema::nearest_on_curve(s.rolling.contacts[i].point(w), &curve, first, last).distance;
        let n = 128;
        let (mut best, mut at) = (f64::INFINITY, a);
        for j in 0..=n {
            let w = a + (b - a) * j as f64 / n as f64;
            let d = gap(w);
            if d < best {
                (best, at) = (d, w);
            }
        }
        let step = (b - a) / n as f64;
        let (mut x, mut y) = ((at - step).max(a), (at + step).min(b));
        for _ in 0..100 {
            let (p, q) = (x + (y - x) / 3.0, y - (y - x) / 3.0);
            if gap(p) < gap(q) { y = q } else { x = p }
        }
        let w = 0.5 * (x + y);
        let point = s.rolling.contacts[i].point(w);
        let on = crate::geometry::extrema::nearest_on_curve(point, &curve, first, last);
        // (Within the free edge's tolerance, too: its curve strays from its faces that much.)
        let edge_tolerance = model.edge(other)?.tolerance();
        if on.distance > (1e3 * s.rolling.target).max(1e-6 * (1.0 + (point - Point::ORIGIN).length())).max(2.0 * edge_tolerance) {
            return Err(Error::InvalidInput("a fillet's contact curve does not reach the free edge at its end".into()));
        }
        v[i] = w;
        edges.push((other, on.parameter));
    }
    let edges: [(EdgeId, f64); 2] = [edges[0], edges[1]];
    // (No face joins the two edges: else it is an end face.)
    for f in model.occurrences(&shape, Kind::Face)? {
        if tq::uses_edge(model, &f, edges[0].0)? && tq::uses_edge(model, &f, edges[1].0)? {
            return Ok(None);
        }
    }
    Ok(Some(End::Free { vertex, v, edges }))
}

/// A fillet's end at a corner, before the corner is numbered.
struct PendingEnd {
    at: [usize; 2],
    v: [f64; 2],
}

impl PendingEnd {
    fn take_end(&self, corner: usize) -> End {
        End::Corner { corner, at: self.at, v: self.v }
    }
}

/// The corner where three fillets or more (`meeting`: fillet and end) meet at `vertex`, as
/// many faces meeting there, each shared by two of them.
fn corner(model: &Model, shape: Ref, vertex: VertexId, stripes: &[Stripe], meeting: &[(usize, usize)]) -> Result<(Corner, Vec<PendingEnd>)> {
    let _ = shape;
    // The faces: each shared by two of the fillets.
    let mut faces: Vec<Ref> = Vec::new();
    for &(i, _) in meeting {
        for side in &stripes[i].rolling.sides {
            if !faces.iter().any(|f| f.id == side.face.id) {
                faces.push(side.face);
            }
        }
    }
    if faces.len() != meeting.len() {
        return Err(Error::InvalidInput("a corner of fillets where other than as many faces as fillets meet".into()));
    }
    let side_on = |i: usize, face: Ref| stripes[i].rolling.sides.iter().position(|s| s.face.id == face.id);
    let mut points = Vec::with_capacity(faces.len());
    let mut v: Vec<[f64; 2]> = vec![[0.0; 2]; meeting.len()];
    let mut at: Vec<[usize; 2]> = vec![[0; 2]; meeting.len()];
    for (f, &face) in faces.iter().enumerate() {
        let on: Vec<(usize, usize)> = meeting.iter().enumerate().filter_map(|(n, &(i, _))| side_on(i, face).map(|s| (n, s))).collect();
        let [(n1, s1), (n2, s2)] = on[..] else {
            return Err(Error::InvalidInput("a corner face not shared by two of its fillets".into()));
        };
        let (a, b) = (&stripes[meeting[n1].0], &stripes[meeting[n2].0]);
        let (t1, t2, p) = crossing(&a.rolling.contacts[s1], &a.ts, meeting[n1].1, &b.rolling.contacts[s2], &b.ts, meeting[n2].1, model.point(vertex)?)?;
        let _ = model;
        points.push((face, p));
        (v[n1][s1], at[n1][s1]) = (t1, f);
        (v[n2][s2], at[n2][s2]) = (t2, f);
    }
    // (More than three meeting where their stops all close on one point, as fillets of
    // equal cylinders' crossing sections: no patch spans them.)
    let spread = points.iter().map(|(_, p)| p.distance(points[0].1)).fold(0.0, f64::max);
    let width = meeting.iter().map(|&(i, k)| {
        let s = &stripes[i];
        let t = if k == 0 { s.rolling.t0 } else { s.rolling.t1 };
        s.rolling.contacts[0].point(t).distance(s.rolling.contacts[1].point(t))
    }).fold(0.0, f64::max);
    if meeting.len() > 3 && !(spread > 1e-3 * width) {
        return Err(Error::InvalidInput("fillets meeting more than three at a corner closing on a point".into()));
    }
    let pending = (0..meeting.len()).map(|n| PendingEnd { at: at[n], v: v[n] }).collect();
    Ok((Corner { points, stripes: meeting.to_vec() }, pending))
}

/// Where two contact curves on one face cross near the ends `end_a`, `end_b` of their
/// fillets (0 the start of the edge, 1 its end): their parameters and the point. Of several
/// crossings, the one nearest `corner` (the fillets' vertex).
fn crossing(a: &BSplineCurve, ts_a: &[f64], end_a: usize, b: &BSplineCurve, ts_b: &[f64], end_b: usize, corner: Point) -> Result<(f64, f64, Point)> {
    // Over the half of each curve towards the corner (its ends past the edge included).
    let half = |ts: &[f64], end: usize| {
        let (lo, hi) = (ts[0], ts[ts.len() - 1]);
        let mid = 0.5 * (lo + hi);
        if end == 0 { (lo, mid) } else { (mid, hi) }
    };
    let ((a0, a1), (b0, b1)) = (half(ts_a, end_a), half(ts_b, end_b));
    let n = 64;
    let at = |i: usize, j: usize| (a0 + (a1 - a0) * i as f64 / n as f64, b0 + (b1 - b0) * j as f64 / n as f64);
    let grid: Vec<Vec<f64>> = (0..=n).map(|i| (0..=n).map(|j| { let (ta, tb) = at(i, j); a.point(ta).distance(b.point(tb)) }).collect()).collect();
    // Newton on the gap's square, from a sample.
    let refine = |(mut ta, mut tb): (f64, f64)| -> (f64, f64) {
        for _ in 0..50 {
            let (pa, da, dda) = a.d2(ta);
            let (pb, db, ddb) = b.d2(tb);
            let r = pa - pb;
            let g = [r.dot(da), -r.dot(db)];
            let h = [[da.dot(da) + r.dot(dda), -da.dot(db)], [-da.dot(db), db.dot(db) - r.dot(ddb)]];
            let det = h[0][0] * h[1][1] - h[0][1] * h[1][0];
            if det.abs() <= 1e-300 {
                break;
            }
            let (dx, dy) = ((g[0] * h[1][1] - g[1] * h[0][1]) / det, (h[0][0] * g[1] - h[1][0] * g[0]) / det);
            ta = (ta - dx).clamp(a0.min(a1), a0.max(a1));
            tb = (tb - dy).clamp(b0.min(b1), b0.max(b1));
            if dx.abs() + dy.abs() <= 1e-14 * (1.0 + ta.abs() + tb.abs()) {
                break;
            }
        }
        (ta, tb)
    };
    // (Fitted through sections, two contact curves on one face may pass a few millionths
    // apart where they cross.) From each of the samples' local minima, the crossings found.
    let close = |ta: f64, tb: f64| {
        let (pa, pb) = (a.point(ta), b.point(tb));
        pa.distance(pb) <= 1e-5 * (1.0 + (pa - Point::ORIGIN).length())
    };
    let mut found: Vec<(f64, f64)> = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let d = grid[i][j];
            let local = (i.saturating_sub(1)..=(i + 1).min(n)).all(|x| (j.saturating_sub(1)..=(j + 1).min(n)).all(|y| grid[x][y] >= d));
            if local {
                let (ta, tb) = refine(at(i, j));
                if close(ta, tb) {
                    found.push((ta, tb));
                }
            }
        }
    }
    let Some(&(ta, tb)) = found.iter().min_by(|x, y| a.point(x.0).distance(corner).total_cmp(&a.point(y.0).distance(corner))) else {
        return Err(Error::InvalidInput("fillets at a corner whose contact curves do not cross".into()));
    };
    let (pa, pb) = (a.point(ta), b.point(tb));
    Ok((ta, tb, pa + (pb - pa) * 0.5))
}

/// The curve across fillet `stripe` from its first side at `v0` to its second at `v1`,
/// straight in its parameters, over [0, 1]: in 3D, and on the fillet.
fn stop_curve(stripe: &Stripe, v0: f64, v1: f64) -> Result<(BSplineCurve, BSplineCurve2)> {
    let on_fillet = BSplineCurve2::new(vec![Point2::new(0.0, v0), Point2::new(1.0, v1)], vec![0.0, 1.0], vec![2, 2], 1);
    let params: Vec<f64> = (0..=ACROSS).map(|k| k as f64 / ACROSS as f64).collect();
    let points: Vec<Point> = params.iter().map(|&w| stripe.surface.point(w, v0 + (v1 - v0) * w)).collect();
    Ok((fit::interpolate_with_parameters(&points, &params)?, on_fillet))
}

/// Builds the rounded solid.
fn build(model: &mut Model, shape: Ref, stripes: &[Stripe], ends: &[[End; 2]], corners: &[Corner], mitres: &[Mitre], gaps: &[Gap]) -> Result<Ref> {
    // Within twice the contact curves' distance from their faces (between the fillet's
    // ends: past them the contacts run on through sections past the edge's ends, which may
    // stray from the faces' surfaces).
    let mut deviation: f64 = 0.0;
    let mut size: f64 = 1.0;
    let v_of = |end: &End| match end {
        End::Face(cut) => cut.v,
        End::Free { v, .. } | End::Mitre { v, .. } | End::Corner { v, .. } | End::Point { v, .. } | End::Gap { v, .. } => *v,
    };
    for (s, ends) in stripes.iter().zip(ends) {
        let (from, to) = (v_of(&ends[0]), v_of(&ends[1]));
        for i in 0..2 {
            let (a, b) = (from[i], to[i]);
            for k in 0..=100 {
                let p = s.rolling.contacts[i].point(a + (b - a) * k as f64 / 100.0);
                deviation = deviation.max(s.rolling.sides[i].distance(p)?.0.abs());
                size = size.max((p - Point::ORIGIN).length());
            }
        }
    }
    let deviation = mitres.iter().fold(deviation, |d, m| d.max(m.deviation));
    let deviation = gaps.iter().fold(deviation, |d, g| d.max(g.deviation));
    let tolerance = (deviation * 2.0).max(crate::tolerance::LINEAR).max(1e-8 * size);
    // The mitres' points as vertices, their curves as edges (each shared by two fillets).
    let mut mitre_vertices: Vec<Vec<VertexId>> = Vec::with_capacity(mitres.len());
    for m in mitres {
        let mut vs = Vec::with_capacity(m.points.len());
        for &p in &m.points {
            vs.push(model.add_vertex(p, tolerance)?);
        }
        mitre_vertices.push(vs);
    }
    let mut mitre_edges: Vec<Vec<EdgeId>> = Vec::with_capacity(mitres.len());
    // (face, edge, pcurve, the edge's vertices) inserted into end faces
    let mut inserts: Vec<(Ref, (EdgeId, Curve2, [VertexId; 2]))> = Vec::new();
    for (m, vs) in mitres.iter().zip(&mitre_vertices) {
        let e = model.add_edge(vs[0], vs[1], Some(Curve::BSpline(m.curve.clone())), (0.0, 1.0), tolerance)?;
        let mut edges = vec![e];
        if let Some(cut) = &m.cut {
            let e = model.add_edge(vs[1], vs[2], Some(Curve::BSpline(cut.curve.clone())), (0.0, 1.0), tolerance)?;
            inserts.push((cut.face, (e, cut.on_face.clone(), [vs[1], vs[2]])));
            edges.push(e);
        }
        mitre_edges.push(edges);
    }
    // The gaps' points as vertices; their pieces across the far faces as edges, put into
    // those faces.
    let mut gap_vertices: Vec<[VertexId; 5]> = Vec::with_capacity(gaps.len());
    for g in gaps {
        let mut vs = Vec::with_capacity(5);
        for p in g.points {
            vs.push(model.add_vertex(p, tolerance)?);
        }
        let mut vs: [VertexId; 5] = [vs[0], vs[1], vs[2], vs[3], vs[4]];
        // (A seam at a far end is that end; the common ends one where they meet.)
        vs[3] = vs[g.seam];
        if g.common.is_none() {
            vs[4] = vs[0];
        }
        gap_vertices.push(vs);
    }
    let mut gap_edges: Vec<Vec<EdgeId>> = Vec::with_capacity(gaps.len());
    for (g, vs) in gaps.iter().zip(&gap_vertices) {
        let mut edges = Vec::new();
        let common = g.common.as_ref().map(|(face, curve, on_face)| (*face, curve, on_face, 0, 4));
        for (face, curve, on_face, from, to) in g.pieces.iter().map(|(f, c, p, a, b)| (*f, c, p, *a, *b)).chain(common) {
            let (from, to) = (vs[from], vs[to]);
            let e = model.add_edge(from, to, Some(Curve::BSpline(curve.clone())), (0.0, 1.0), tolerance)?;
            inserts.push((face, (e, Curve2::BSpline(on_face.clone()), [from, to])));
            edges.push(e);
        }
        gap_edges.push(edges);
    }
    // The corners' points as vertices.
    let mut corner_vertices: Vec<Vec<VertexId>> = Vec::with_capacity(corners.len());
    for c in corners {
        let mut vs = Vec::with_capacity(c.points.len());
        for &(_, p) in &c.points {
            vs.push(model.add_vertex(p, tolerance)?);
        }
        corner_vertices.push(vs);
    }
    // Per fillet and end: the contacts' parameters there and their vertices; the curve
    // across (3D and on the fillet) and, for an end on a face, its pcurve there.
    struct Stop {
        v: [f64; 2],
        vertices: [VertexId; 2],
        curve: BSplineCurve,
        on_fillet: Curve2,
        /// At a mitre: its edges from the first side to the second, each with whether its
        /// use runs against the edge that way, and its pcurve on the fillet.
        mitre: Option<Vec<(EdgeId, bool, Curve2)>>,
    }
    let mut stops: Vec<[Stop; 2]> = Vec::with_capacity(stripes.len());
    // (edge, its vertex at a fillet's end, the vertex replacing it, the parameter there)
    let mut trims: Vec<(EdgeId, VertexId, VertexId, f64)> = Vec::new();
    // (edges a fillet takes away whole, its contact ending at their far vertex)
    let mut removed: Vec<EdgeId> = Vec::new();
    let mut across_edges: Vec<[EdgeId; 2]> = Vec::with_capacity(stripes.len());
    for (i, s) in stripes.iter().enumerate() {
        let mut pair = Vec::with_capacity(2);
        for end in &ends[i] {
            pair.push(match end {
                End::Face(cut) => {
                    if cut.beyond.is_some() {
                        return Err(Error::InvalidInput("a fillet running over onto the next face is not supported yet in a network".into()));
                    }
                    if cut.fan.is_some() {
                        return Err(Error::InvalidInput("a fillet ending across several faces is not supported yet in a network".into()));
                    }
                    let vertices = [contact_vertex(model, Some(cut), 0, s.rolling.contacts[0].point(cut.v[0]), tolerance)?, contact_vertex(model, Some(cut), 1, s.rolling.contacts[1].point(cut.v[1]), tolerance)?];
                    for (j, &(old, t)) in cut.edges.iter().enumerate() {
                        if cut.onto[j].is_some() {
                            removed.push(old);
                        } else if cut.extended[j] {
                            let (e, on_side, on_end, vs) = extension(model, cut, j, &s.rolling.sides[j], vertices[j], tolerance)?;
                            inserts.push((s.rolling.sides[j].face, (e, on_side, vs)));
                            inserts.push((cut.face.face, (e, on_end, vs)));
                        } else {
                            trims.push((old, cut.vertex, vertices[j], t));
                        }
                    }
                    Stop { v: cut.v, vertices, curve: cut.curve.clone(), on_fillet: Curve2::BSpline(cut.on_fillet.clone()), mitre: None }
                }
                End::Free { vertex, v, edges } => {
                    let vertices = [model.add_vertex(s.rolling.contacts[0].point(v[0]), tolerance)?, model.add_vertex(s.rolling.contacts[1].point(v[1]), tolerance)?];
                    for (j, &(old, t)) in edges.iter().enumerate() {
                        trims.push((old, *vertex, vertices[j], t));
                    }
                    let (curve, on_fillet) = stop_curve(s, v[0], v[1])?;
                    Stop { v: *v, vertices, curve, on_fillet: Curve2::BSpline(on_fillet), mitre: None }
                }
                End::Mitre { mitre, v, at, pieces } => {
                    let vertices = [mitre_vertices[*mitre][at[0]], mitre_vertices[*mitre][at[1]]];
                    let pieces = pieces.iter().map(|(k, o, p)| (mitre_edges[*mitre][*k], *o, Curve2::BSpline(p.clone()))).collect();
                    Stop { v: *v, vertices, curve: mitres[*mitre].curve.clone(), on_fillet: Curve2::BSpline(BSplineCurve2::new(vec![Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)], vec![0.0, 1.0], vec![2, 2], 1)), mitre: Some(pieces) }
                }
                End::Corner { corner, at, v } => {
                    let (curve, on_fillet) = stop_curve(s, v[0], v[1])?;
                    Stop { v: *v, vertices: [corner_vertices[*corner][at[0]], corner_vertices[*corner][at[1]]], curve, on_fillet: Curve2::BSpline(on_fillet), mitre: None }
                }
                End::Point { vertex, v } => {
                    let (curve, on_fillet) = stop_curve(s, v[0], v[1])?;
                    Stop { v: *v, vertices: [*vertex, *vertex], curve, on_fillet: Curve2::BSpline(on_fillet), mitre: None }
                }
                End::Gap { gap, v, at } => {
                    let (curve, on_fillet) = stop_curve(s, v[0], v[1])?;
                    Stop { v: *v, vertices: [gap_vertices[*gap][at[0]], gap_vertices[*gap][at[1]]], curve, on_fillet: Curve2::BSpline(on_fillet), mitre: None }
                }
            });
        }
        let [a, b]: [Stop; 2] = pair.try_into().map_err(|_| Error::Failed("a fillet's ends".into()))?;
        // The edges across at both ends.
        let mut edges: Vec<EdgeId> = Vec::with_capacity(2);
        for (k, stop) in [&a, &b].into_iter().enumerate() {
            if let Some(pieces) = &stop.mitre {
                edges.push(pieces[0].0);
                continue;
            }
            // (Where the fillet narrows to nothing: degenerate, without a curve.)
            let curve = if matches!(ends[i][k], End::Point { .. }) { None } else { Some(Curve::BSpline(stop.curve.clone())) };
            let e = model.add_edge(stop.vertices[0], stop.vertices[1], curve, (0.0, 1.0), tolerance)?;
            edges.push(e);
            if let End::Face(cut) = &ends[i][k] {
                let pcurve = match project::analytic_pcurve(&Curve::BSpline(cut.curve.clone()), &cut.face.surface) {
                    Some(p) => p,
                    None => Curve2::BSpline(cut.on_face.clone()),
                };
                inserts.push((cut.face.face, (e, pcurve, stop.vertices)));
            }
        }
        across_edges.push([edges[0], edges[1]]);
        stops.push([a, b]);
    }
    for (m, vs) in mitres.iter().zip(&mitre_vertices) {
        for &(edge, vertex, t, k) in &m.edges {
            trims.push((edge, vertex, vs[k], t));
        }
    }
    for (g, vs) in gaps.iter().zip(&gap_vertices) {
        let (edge, vertex, t) = g.third;
        trims.push((edge, vertex, vs[3], t));
    }
    // The contact curves as edges, between the fillets' stops.
    let mut contact_edges: Vec<[EdgeId; 2]> = Vec::with_capacity(stripes.len());
    for (i, s) in stripes.iter().enumerate() {
        let mut edges: Vec<EdgeId> = Vec::with_capacity(2);
        for j in 0..2 {
            let (a, b) = (&stops[i][0], &stops[i][1]);
            let e = model.add_edge(a.vertices[j], b.vertices[j], Some(Curve::BSpline(s.rolling.contacts[j].clone())), (a.v[j], b.v[j]), tolerance)?;
            edges.push(e);
        }
        contact_edges.push([edges[0], edges[1]]);
    }
    // The edges shortened at fillets' ends, each once.
    let mut shortened: Vec<(EdgeId, EdgeId, f64, f64)> = Vec::new();
    let mut done: Vec<EdgeId> = Vec::new();
    for &(old, ..) in &trims {
        if done.contains(&old) || removed.contains(&old) {
            continue;
        }
        done.push(old);
        let (a_id, b_id) = model.ends(&Ref::to(old))?;
        let (curve, first, last) = tq::curve_of(model, &Ref::to(old))?.ok_or_else(|| Error::InvalidInput("a degenerate edge at a fillet's end".into()))?;
        let (mut from, mut to, mut lo, mut hi) = (a_id, b_id, first, last);
        for &(_, at, new_vertex, t) in trims.iter().filter(|c| c.0 == old) {
            if at == a_id {
                (from, lo) = (new_vertex, t);
            } else if at == b_id {
                (to, hi) = (new_vertex, t);
            }
            reach_curve(model, new_vertex, &curve, t)?;
        }
        // (No closer than the edge it replaces holds to its faces.)
        let kept = tolerance.max(model.edge(old)?.tolerance());
        let e = model.add_edge(from, to, Some(curve), (lo, hi), kept)?;
        crate::boolean::record(model.serial(), old.into(), e.into());
        shortened.push((old, e, lo, hi));
    }
    // The faces: each touched once, with every change to it.
    let mut touched: Vec<Ref> = Vec::new();
    for s in stripes {
        for side in &s.rolling.sides {
            if !touched.iter().any(|f| f.id == side.face.id) {
                touched.push(side.face);
            }
        }
    }
    for (face, _) in &inserts {
        if !touched.iter().any(|f| f.id == face.id) {
            touched.push(*face);
        }
    }
    let mut rebuilt: Vec<(Ref, Ref)> = Vec::new();
    for &face in &touched {
        let mut replaces: Vec<(EdgeId, Vec<(EdgeId, f64, f64)>, Curve2)> = Vec::new();
        // (A side face whose contact leaves its patch takes its surface carried on.)
        let mut side_carried: Option<Surface> = None;
        for (i, s) in stripes.iter().enumerate() {
            for (j, side) in s.rolling.sides.iter().enumerate() {
                if side.face.id != face.id {
                    continue;
                }
                let pcurve = match project::analytic_pcurve(&Curve::BSpline(s.rolling.contacts[j].clone()), &side.surface) {
                    Some(p) => p,
                    None => Curve2::BSpline(fit::interpolate_with_parameters(
                        &unwrapped(s.rolling.sections.iter().map(|x| x.contact_uv[j]).collect(), &side.surface),
                        &s.ts,
                    )?),
                };
                cover_pcurve(model, contact_edges[i][j], &Curve::BSpline(s.rolling.contacts[j].clone()), &pcurve, &side.surface, stops[i][0].v[j], stops[i][1].v[j])?;
                let (a, b) = (stops[i][0].v[j], stops[i][1].v[j]);
                if off_patch(model, side, &pcurve, a.min(b), a.max(b)) {
                    side_carried = Some(side.surface.clone());
                }
                replaces.push((s.rolling.id, vec![(contact_edges[i][j], stops[i][0].v[j], stops[i][1].v[j])], pcurve));
            }
        }
        let replace_refs: Vec<(EdgeId, &[(EdgeId, f64, f64)], Curve2)> = replaces.iter().map(|(old, pieces, p)| (*old, pieces.as_slice(), p.clone())).collect();
        let face_inserts: Vec<(EdgeId, Curve2, [VertexId; 2])> = inserts.iter().filter(|(f, _)| f.id == face.id).map(|(_, x)| x.clone()).collect();
        // (An end face whose surface a cut carried on past its patch takes it.)
        let carried = ends.iter().flatten().find_map(|end| match end {
            End::Face(cut) if cut.carried && cut.face.face.id == face.id => Some(&cut.face.surface),
            _ => None,
        }).or(side_carried.as_ref());
        let new = rebuild_face(model, face, &replace_refs, &shortened, &removed, &face_inserts, carried)?;
        crate::boolean::record(model.serial(), face.id, new.id);
        rebuilt.push((face, new));
    }
    // The fillet faces: across at the start (u from 0 to 1), along the second contact, back
    // across at the end, back along the first: counter-clockwise in (u, v).
    let line = |o: (f64, f64), d: (f64, f64)| Curve2::Line(Line2::new(Point2::new(o.0, o.1), Direction2::new(d.0, d.1)));
    let mut added: Vec<Ref> = Vec::new();
    for (i, s) in stripes.iter().enumerate() {
        let [a, b] = &stops[i];
        let mut uses: Vec<Use> = Vec::new();
        match &a.mitre {
            Some(pieces) => uses.extend(pieces.iter().map(|(e, o, p)| (*e, *o, p.clone(), 0.0, 1.0))),
            None => uses.push((across_edges[i][0], false, a.on_fillet.clone(), 0.0, 1.0)),
        }
        uses.push((contact_edges[i][1], false, line((1.0, 0.0), (0.0, 1.0)), a.v[1], b.v[1]));
        match &b.mitre {
            Some(pieces) => uses.extend(pieces.iter().rev().map(|(e, o, p)| (*e, !*o, p.clone(), 0.0, 1.0))),
            None => uses.push((across_edges[i][1], true, b.on_fillet.clone(), 0.0, 1.0)),
        }
        uses.push((contact_edges[i][0], true, line((0.0, 0.0), (0.0, 1.0)), a.v[0], b.v[0]));
        let fillet = new_face(model, s.surface.clone(), vec![uses], tolerance)?;
        crate::boolean::record(model.serial(), s.rolling.id.into(), fillet.id);
        // Outward: away from the ball's centre for a convex edge (the ball is in the solid).
        // (At the section nearest the middle of the edge: not one past its ends, where the
        // ball may lie the other way.)
        let middle = 0.5 * (s.rolling.t0 + s.rolling.t1);
        let mid = s.rolling.sections.iter().min_by(|a, b| (a.t - middle).abs().total_cmp(&(b.t - middle).abs())).expect("sections");
        let (p, du, dv) = s.surface.d1(0.5, mid.t);
        let away = (p - mid.center).dot(du.cross(dv)) > 0.0;
        added.push(if away == s.rolling.convex { fillet } else { fillet.flipped() });
    }
    // The corner patches, each using the fillets' stop curves the other way from them.
    let fillet_faces = added.clone();
    for (c, corner) in corners.iter().enumerate() {
        // (Of more than three fillets, or of unlike radii, the patch passes through points on each fillet's
        // surface carried on a little past its stop (its sections run on past its edge's
        // end): nearly tangent to the fillets so.)
        let mut inside = Vec::new();
        let radii: Vec<f64> = corner.stripes.iter().map(|&(i, k)| { let s = &stripes[i].rolling.sections; if k == 0 { s[0].radius } else { s[s.len() - 1].radius } }).collect();
        if corner.stripes.len() > 3 || radii.iter().any(|r| (r - radii[0]).abs() > crate::tolerance::LINEAR) {
            let n = corner.points.len() as f64;
            let middle = Point::ORIGIN + corner.points.iter().fold(crate::math::Vector::new(0.0, 0.0, 0.0), |a, (_, p)| a + (*p - Point::ORIGIN)) * (1.0 / n);
            for &(i, k) in &corner.stripes {
                let (s, v) = (&stripes[i], v_of(&ends[i][k]));
                let (lo, hi) = (s.ts[0], s.ts[s.ts.len() - 1]);
                let size = s.surface.point(0.0, v[0]).distance(s.surface.point(1.0, v[1]));
                for j in 1..INSIDE {
                    let w = j as f64 / INSIDE as f64;
                    let t = v[0] + (v[1] - v[0]) * w;
                    let (_, _, dt) = s.surface.d1(w, t);
                    let step = ONWARD * size / dt.length().max(1e-300);
                    // (Onwards: towards the corner's middle.)
                    let (a, b) = (t + step, t - step);
                    let t = if s.surface.point(w, a).distance(middle) < s.surface.point(w, b).distance(middle) { a } else { b };
                    if t > lo && t < hi {
                        inside.push(s.surface.point(w, t));
                    }
                }
            }
        }
        let face = patch(model, corner, &corner_vertices[c], &stops.iter().map(|s| [(s[0].vertices, s[0].curve.clone()), (s[1].vertices, s[1].curve.clone())]).collect::<Vec<_>>(), &across_edges, &inside, tolerance)?;
        let (i, k) = corner.stripes[0];
        let edge = across_edges[i][k];
        let (a, b) = (direction_of(model, &fillet_faces[i], edge)?, direction_of(model, &face, edge)?);
        added.push(if a.is_some() && a == b { face.flipped() } else { face });
    }
    // The gaps' patches, oriented as the fillets beside them.
    for (g, gap) in gaps.iter().enumerate() {
        let (i, k) = gap.stripes[0];
        let stop_pairs: Vec<[Stop2; 2]> = stops.iter().map(|s| [(s[0].vertices, s[0].curve.clone()), (s[1].vertices, s[1].curve.clone())]).collect();
        let face = gap_patch(model, gap, &gap_vertices[g], &gap_edges[g], &stop_pairs, &across_edges, tolerance)?;
        let edge = across_edges[i][k];
        let (a, b) = (direction_of(model, &fillet_faces[i], edge)?, direction_of(model, &face, edge)?);
        added.push(if a.is_some() && a == b { face.flipped() } else { face });
    }
    // (A contact that stays put, as where the ball stands still on the axis of a corner's
    // cylinder as wide as it: its edge of no length collapsed to a point, the side face's
    // boundary passing through it and the fillet face closing there on a degenerate edge,
    // as at a pole.)
    // (The faces built here are all that use the contacts' vertices and edges.)
    let new_faces: Vec<FaceId> = rebuilt.iter().map(|(_, new)| *new).chain(added.iter().copied()).filter_map(|f| FaceId::from_any(f.id)).collect();
    for (i, edges) in contact_edges.iter().enumerate() {
        for &e in edges {
            let (a, b) = model.ends(&Ref::to(e))?;
            // (Of no length at all: the network's tolerance grows with the contacts' deviation,
            // far past what a contact that moves can be short of.)
            if a == b || !(crate::properties::length(model, Ref::to(e)).mass <= crate::tolerance::LINEAR) {
                continue;
            }
            let gap = model.point(a)?.distance(model.point(b)?);
            if gap > crate::tolerance::LINEAR {
                continue;
            }
            // `b` merged into `a` wherever the new faces use it.
            for &f in &new_faces {
                model.replace_within(f.into(), b.into(), Some(a.into()), Mode::InPlace)?;
            }
            // The edge's uses taken out of every face but its fillet's.
            let fillet_face = FaceId::from_any(added[i].id);
            for &f in &new_faces {
                if Some(f) == fillet_face {
                    continue;
                }
                let loops: Vec<LoopId> = model.face(f)?.loops().to_vec();
                for l in loops {
                    while let Some(k) = model.loop_(l)?.uses().iter().position(|&u| model.edge_use(u).is_ok_and(|x| x.edge() == e)) {
                        model.remove_child(l.into(), k)?;
                    }
                }
            }
            let range = model.edge(e)?.range();
            model.set_edge_curve(e, None, range)?;
        }
    }
    // The solid with the faces replaced and the new ones added (or, for a shape of shells
    // only, the shell).
    let mut solids = Vec::new();
    let mut holders: Vec<Ref> = model.occurrences(&shape, Kind::Solid)?;
    let shells_only = holders.is_empty();
    if shells_only {
        holders = model.occurrences(&shape, Kind::Shell)?;
    }
    let face_child = |f: &Ref| -> Result<crate::topo::Child<FaceId>> { Ok(child(tq::id_of::<FaceId>(f)?, f.reversed, f.placement)) };
    for solid in holders {
        let faces: Vec<Ref> = model.occurrences(&solid, Kind::Face)?;
        if shells_only && !faces.iter().any(|f| rebuilt.iter().any(|(old, _)| old.id == f.id)) {
            solids.push(solid);
            continue;
        }
        let mut members = Vec::with_capacity(faces.len() + added.len());
        for f in faces {
            match rebuilt.iter().find(|(old, _)| old.id == f.id) {
                Some(&(_, new)) => members.push(face_child(&Ref { reversed: f.reversed, ..new })?),
                None => members.push(face_child(&f)?),
            }
        }
        for f in &added {
            members.push(face_child(f)?);
        }
        let shell: ShellId = model.add_shell(&members)?;
        if shells_only {
            solids.push(Ref::oriented(shell, solid.reversed));
            continue;
        }
        let new_solid: SolidId = model.add_solid(&[crate::topo::Child::forward(shell)])?;
        solids.push(Ref::to(new_solid));
    }
    let compound = Ref::to(model.add_compound(&solids)?);
    let snapped: Vec<VertexId> = ends.iter().flatten().filter_map(|end| if let End::Face(cut) = end { Some(cut.onto) } else { None }).flat_map(|o| o.into_iter().flatten()).collect();
    reach_snapped(model, shape, compound, &snapped)?;
    let extended = ends.iter().flatten().any(|end| matches!(end, End::Face(cut) if cut.extended.iter().any(|&x| x)));
    joined_extensions(model, compound, extended)
}

/// The patch closing a corner: a Coons surface through the three fillets' stop curves
/// (the third side collapsed to a point), outward like the fillets.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn patch(
    model: &mut Model,
    corner: &Corner,
    vertices: &[VertexId],
    stops: &[[([VertexId; 2], BSplineCurve); 2]],
    across: &[[EdgeId; 2]],
    inside: &[Point],
    tolerance: f64,
) -> Result<Ref> {
    // The three stop curves, each joining two of the corner's points.
    let sides: Vec<(EdgeId, [usize; 2], BSplineCurve)> = corner
        .stripes
        .iter()
        .map(|&(i, k)| {
            let (vs, curve) = &stops[i][k];
            let index = |v: VertexId| vertices.iter().position(|&w| w == v).expect("a corner vertex");
            (across[i][k], [index(vs[0]), index(vs[1])], curve.clone())
        })
        .collect();
    if sides.len() != 3 || !inside.is_empty() {
        return n_sided_patch(model, &sides, inside);
    }
    // Corner points 0, 1, 2: the bottom from 0 to 1, the right from 1 to 2, the left from
    // 0 to 2 (each curve run from one point to the other, reversed where needed), the top
    // collapsed at 2.
    let find = |a: usize, b: usize| -> (usize, bool) {
        let k = sides.iter().position(|s| (s.1 == [a, b]) || (s.1 == [b, a])).expect("a side");
        (k, sides[k].1 == [a, b])
    };
    let side_point = |(k, forward): (usize, bool), w: f64| sides[k].2.point(if forward { w } else { 1.0 - w });
    let (bottom, right, left) = (find(0, 1), find(1, 2), find(0, 2));
    // (Where the three curves lie on one sphere, as where three fillets of one radius meet
    // between planes square to one another: the patch is that sphere.)
    if let Some(face) = sphere_patch(model, &sides, bottom, right, left, tolerance)? {
        return Ok(face);
    }
    let p = [model.point(vertices[0])?, model.point(vertices[1])?, model.point(vertices[2])?];
    let coons = |u: f64, v: f64| -> Point {
        let b = side_point(bottom, u);
        let l = side_point(left, v);
        let r = side_point(right, v);
        let sum = (b - Point::ORIGIN) * (1.0 - v) + (p[2] - Point::ORIGIN) * v + (l - Point::ORIGIN) * (1.0 - u) + (r - Point::ORIGIN) * u
            - ((p[0] - Point::ORIGIN) * ((1.0 - u) * (1.0 - v)) + (p[1] - Point::ORIGIN) * (u * (1.0 - v)) + (p[2] - Point::ORIGIN) * v);
        Point::ORIGIN + sum
    };
    // Interpolated on a grid: rows along u, then their poles along v.
    let params: Vec<f64> = (0..=PATCH).map(|k| k as f64 / PATCH as f64).collect();
    let rows: Vec<BSplineCurve> = params
        .iter()
        .map(|&v| fit::interpolate_with_parameters(&params.iter().map(|&u| coons(u, v)).collect::<Vec<_>>(), &params))
        .collect::<Result<_>>()?;
    let count = rows[0].poles().len();
    let columns: Vec<BSplineCurve> = (0..count)
        .map(|n| fit::interpolate_with_parameters(&rows.iter().map(|r| r.poles()[n]).collect::<Vec<_>>(), &params))
        .collect::<Result<_>>()?;
    let poles: Vec<Vec<Point>> = columns.iter().map(|c| c.poles().to_vec()).collect();
    let u = KnotVector::new(rows[0].knots().to_vec(), rows[0].multiplicities().to_vec(), rows[0].degree());
    let v = KnotVector::new(columns[0].knots().to_vec(), columns[0].multiplicities().to_vec(), columns[0].degree());
    let surface = Surface::BSpline(BSplineSurface::try_new(poles, u, v)?);
    // The boundary: counter-clockwise in (u, v).
    let segment = |a: (f64, f64), b: (f64, f64)| Curve2::BSpline(BSplineCurve2::new(vec![Point2::new(a.0, a.1), Point2::new(b.0, b.1)], vec![0.0, 1.0], vec![2, 2], 1));
    let along = |(k, forward): (usize, bool), from: (f64, f64), to: (f64, f64)| -> Use {
        // The edge runs from its first vertex to its second over [0, 1]: its pcurve runs
        // the same way, the coedge forward where the boundary does.
        if forward {
            (sides[k].0, false, segment(from, to), 0.0, 1.0)
        } else {
            (sides[k].0, true, segment(to, from), 0.0, 1.0)
        }
    };
    let apex = model.add_edge(vertices[2], vertices[2], None, (0.0, 1.0), tolerance)?;
    let uses: Vec<Use> = vec![
        along(bottom, (0.0, 0.0), (1.0, 0.0)),
        along(right, (1.0, 0.0), (1.0, 1.0)),
        (apex, false, segment((1.0, 1.0), (0.0, 1.0)), 0.0, 1.0),
        {
            let (k, forward) = left;
            // The left side runs from point 0 up to 2; the boundary comes down it.
            if forward {
                (sides[k].0, true, segment((0.0, 0.0), (0.0, 1.0)), 0.0, 1.0)
            } else {
                (sides[k].0, false, segment((0.0, 1.0), (0.0, 0.0)), 0.0, 1.0)
            }
        },
    ];
    let tolerance = tolerance.max(deviation_from_sides(&surface, &sides, bottom, right, left));
    new_face(model, surface, vec![uses], tolerance)
}

/// The patch closing a corner of more than three fillets: a filling surface spanning their
/// stop curves, in turn round the corner (each joining two of its points), through the
/// points `inside`.
fn n_sided_patch(model: &mut Model, sides: &[(EdgeId, [usize; 2], BSplineCurve)], inside: &[Point]) -> Result<Ref> {
    let mut runs = Vec::with_capacity(sides.len());
    let mut used = vec![false; sides.len()];
    let mut at = sides[0].1[1];
    runs.push((sides[0].0, false, Curve::BSpline(sides[0].2.clone()), 0.0, 1.0));
    used[0] = true;
    while runs.len() < sides.len() {
        let Some(next) = (0..sides.len()).find(|&n| !used[n] && sides[n].1.contains(&at)) else {
            return Err(Error::InvalidInput("a corner's stop curves do not close a loop".into()));
        };
        let forward = sides[next].1[0] == at;
        runs.push((sides[next].0, !forward, Curve::BSpline(sides[next].2.clone()), 0.0, 1.0));
        used[next] = true;
        at = sides[next].1[if forward { 1 } else { 0 }];
    }
    if at != sides[0].1[0] {
        return Err(Error::InvalidInput("a corner's stop curves do not close a loop".into()));
    }
    crate::fill::face_on_loop(model, &runs, &crate::fill::FillingOptions { points: inside.to_vec(), ..Default::default() })
}

/// A fillet's stop: its vertices at its two sides and the curve across between them.
type Stop2 = ([VertexId; 2], BSplineCurve);

/// The patch closing a gap: a Coons surface from its far side (the two pieces across the
/// far faces, from the first fillet's far end to the second's) up the fillets' stop curves to
/// the common face's point, the top collapsed there.
#[allow(clippy::too_many_arguments)]
fn gap_patch(model: &mut Model, gap: &Gap, vertices: &[VertexId; 5], edges: &[EdgeId], stops: &[[Stop2; 2]], across: &[[EdgeId; 2]], tolerance: f64) -> Result<Ref> {
    let pieces = &edges[..gap.pieces.len()];
    // The far side: its pieces in turn, each over a share of [0, 1] by its length.
    let length = |c: &BSplineCurve| (0..32).map(|k| c.point(k as f64 / 32.0).distance(c.point((k + 1) as f64 / 32.0))).sum::<f64>();
    let lengths: Vec<f64> = gap.pieces.iter().map(|p| length(&p.1)).collect();
    let total = lengths.iter().sum::<f64>().max(1e-300);
    let mut breaks = vec![0.0];
    for l in &lengths {
        breaks.push(breaks.last().expect("a break") + l / total);
    }
    *breaks.last_mut().expect("a break") = 1.0;
    let bottom = |u: f64| {
        let k = (0..gap.pieces.len()).find(|&k| u <= breaks[k + 1]).unwrap_or(gap.pieces.len() - 1);
        gap.pieces[k].1.point(((u - breaks[k]) / (breaks[k + 1] - breaks[k])).clamp(0.0, 1.0))
    };
    // The sides: each fillet's stop curve from its far end (point 1 or 2) to the common
    // point (0), with its edge and whether the edge runs that way.
    let side = |n: usize| -> (EdgeId, bool, BSplineCurve) {
        let (i, k) = gap.stripes[n];
        let (vs, curve) = &stops[i][k];
        // (Running from the far end up to the common one: its first vertex not a common end.)
        (across[i][k], vs[0] != vertices[0] && vs[0] != vertices[4], curve.clone())
    };
    let (left, right) = (side(0), side(1));
    let up = |s: &(EdgeId, bool, BSplineCurve), w: f64| s.2.point(if s.1 { w } else { 1.0 - w });
    // The top: across the common face from the first's common end to the second's, or the
    // one point.
    let top = |u: f64| match &gap.common {
        Some((_, c, _)) => c.point(u),
        None => gap.points[0],
    };
    let coons = |u: f64, v: f64| -> Point {
        let (b, l, r, t) = (bottom(u), up(&left, v), up(&right, v), top(u));
        let (p0, p1, p2, p3) = (bottom(0.0), bottom(1.0), top(1.0), top(0.0));
        let o = |p: Point| p - Point::ORIGIN;
        let sum = o(b) * (1.0 - v) + o(t) * v + o(l) * (1.0 - u) + o(r) * u
            - (o(p0) * ((1.0 - u) * (1.0 - v)) + o(p1) * (u * (1.0 - v)) + o(p2) * (u * v) + o(p3) * ((1.0 - u) * v));
        Point::ORIGIN + sum
    };
    let params: Vec<f64> = (0..=PATCH).map(|k| k as f64 / PATCH as f64).collect();
    let rows: Vec<BSplineCurve> = params
        .iter()
        .map(|&v| fit::interpolate_with_parameters(&params.iter().map(|&u| coons(u, v)).collect::<Vec<_>>(), &params))
        .collect::<Result<_>>()?;
    let count = rows[0].poles().len();
    let columns: Vec<BSplineCurve> = (0..count)
        .map(|n| fit::interpolate_with_parameters(&rows.iter().map(|r| r.poles()[n]).collect::<Vec<_>>(), &params))
        .collect::<Result<_>>()?;
    let poles: Vec<Vec<Point>> = columns.iter().map(|c| c.poles().to_vec()).collect();
    let u = KnotVector::new(rows[0].knots().to_vec(), rows[0].multiplicities().to_vec(), rows[0].degree());
    let v = KnotVector::new(columns[0].knots().to_vec(), columns[0].multiplicities().to_vec(), columns[0].degree());
    let surface = Surface::BSpline(BSplineSurface::try_new(poles, u, v)?);
    let segment = |a: (f64, f64), b: (f64, f64)| Curve2::BSpline(BSplineCurve2::new(vec![Point2::new(a.0, a.1), Point2::new(b.0, b.1)], vec![0.0, 1.0], vec![2, 2], 1));
    // A side's use from (u, 0) up to (u, 1), or down.
    let along = |s: &(EdgeId, bool, BSplineCurve), u: f64, rising: bool| -> Use {
        let (lo, hi) = ((u, 0.0), (u, 1.0));
        match (s.1, rising) {
            (true, true) => (s.0, false, segment(lo, hi), 0.0, 1.0),
            (false, true) => (s.0, true, segment(hi, lo), 0.0, 1.0),
            (true, false) => (s.0, true, segment(lo, hi), 0.0, 1.0),
            (false, false) => (s.0, false, segment(hi, lo), 0.0, 1.0),
        }
    };
    // (The top: the common piece, run from (0, 1) to (1, 1), used the other way; or a
    // degenerate edge where the common ends meet.)
    let top_use: Use = match &gap.common {
        Some(_) => (edges[gap.pieces.len()], true, segment((0.0, 1.0), (1.0, 1.0)), 0.0, 1.0),
        None => (model.add_edge(vertices[0], vertices[0], None, (0.0, 1.0), tolerance)?, false, segment((1.0, 1.0), (0.0, 1.0)), 0.0, 1.0),
    };
    let mut uses: Vec<Use> = pieces.iter().enumerate().map(|(k, &e)| (e, false, segment((breaks[k], 0.0), (breaks[k + 1], 0.0)), 0.0, 1.0)).collect();
    uses.extend([
        along(&right, 1.0, true),
        top_use,
        along(&left, 0.0, false),
    ]);
    // (Within twice how far its boundary strays from the curves it is built through.)
    let mut worst: f64 = 0.0;
    for n in 0..=64 {
        let w = n as f64 / 64.0;
        worst = worst.max(surface.point(w, 0.0).distance(bottom(w))).max(surface.point(0.0, w).distance(up(&left, w))).max(surface.point(1.0, w).distance(up(&right, w))).max(surface.point(w, 1.0).distance(top(w)));
    }
    new_face(model, surface, vec![uses], tolerance.max(2.0 * worst))
}

/// A corner patch on the sphere the three stop curves lie on (fitted to their points, all
/// within the patch's tolerance of it): its seam and poles away from the patch, its boundary
/// the three curves, bottom, right, then the left back down. `None` where they lie on no
/// one sphere.
fn sphere_patch(model: &mut Model, sides: &[(EdgeId, [usize; 2], BSplineCurve)], bottom: (usize, bool), right: (usize, bool), left: (usize, bool), tolerance: f64) -> Result<Option<Ref>> {
    use crate::geometry::surface::Sphere;
    use crate::math::{Direction, Frame, Vector};
    let points: Vec<Point> = sides.iter().flat_map(|s| (0..=16).map(move |k| s.2.point(k as f64 / 16.0))).collect();
    let n = points.len() as f64;
    let mean = points.iter().fold(Vector::new(0.0, 0.0, 0.0), |a, p| a + (*p - Point::ORIGIN)) * (1.0 / n);
    // Least squares on |q|² = 2 c·q + k, q about the mean.
    let mut m = [[0.0f64; 4]; 4];
    let mut b = [0.0f64; 4];
    for p in &points {
        let q = (*p - Point::ORIGIN) - mean;
        let row = [2.0 * q.x, 2.0 * q.y, 2.0 * q.z, 1.0];
        for i in 0..4 {
            for j in 0..4 {
                m[i][j] += row[i] * row[j];
            }
            b[i] += row[i] * q.dot(q);
        }
    }
    let Some(x) = solve4(m, b) else { return Ok(None) };
    let centre = Point::ORIGIN + mean + Vector::new(x[0], x[1], x[2]);
    let radius = (x[3] + x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    let size = points.iter().map(|p| p.distance(points[0])).fold(0.0, f64::max);
    if !(radius.is_finite() && radius > 1e-9 && radius < 1e3 * size.max(1e-9)) {
        return Ok(None);
    }
    let deviation = points.iter().map(|p| (p.distance(centre) - radius).abs()).fold(0.0, f64::max);
    if deviation > tolerance.max(1e-7 * radius) {
        return Ok(None);
    }
    let out = (Point::ORIGIN + mean) - centre;
    let Some(out) = Direction::try_from_vector(out) else { return Ok(None) };
    // (Only a patch well within the hemisphere about its middle: its poles and seam then far
    // from it, its parameters' loop round it alone.)
    if points.iter().any(|p| (*p - centre).normalized().dot(Vector::from(out)) < 15f64.to_radians().sin()) {
        return Ok(None);
    }
    let z = crate::blend::perpendicular(Vector::from(out));
    let surface = Surface::Sphere(Sphere::new(Frame::new(centre, Direction::from_vector(z), Direction::from_vector(-Vector::from(out))), radius));
    // Each side's pcurve along its edge, and its use along the boundary.
    let pcurve = |k: usize| project::pcurve_on_range_within(&Curve::BSpline(sides[k].2.clone()), &surface, 0.0, 1.0, &[1e-9, 1e-7, 1e-5]);
    let mut uses: Vec<Use> = Vec::with_capacity(3);
    for ((k, forward), along) in [(bottom, true), (right, true), (left, false)] {
        let Some(p) = pcurve(k) else { return Ok(None) };
        let reversed = forward != along;
        uses.push((sides[k].0, reversed, Curve2::BSpline(p), 0.0, 1.0));
    }
    // (Counter-clockwise round the patch in (u, v).)
    let mut area = 0.0;
    for (_, reversed, p, a, b) in &uses {
        let ws: Vec<f64> = (0..=16).map(|i| a + (b - a) * i as f64 / 16.0).collect();
        let mut pts: Vec<Point2> = ws.iter().map(|&w| p.point(w)).collect();
        if *reversed {
            pts.reverse();
        }
        for w in pts.windows(2) {
            area += w[0].x * w[1].y - w[1].x * w[0].y;
        }
    }
    if area < 0.0 {
        uses.reverse();
        for u in &mut uses {
            u.1 = !u.1;
        }
    }
    Ok(Some(new_face(model, surface, vec![uses], tolerance.max(2.0 * deviation))?))
}

/// `m x = b` by elimination with partial pivoting; `None` where `m` is singular.
fn solve4(mut m: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    let scale = m.iter().flatten().fold(0.0f64, |a, x| a.max(x.abs()));
    for col in 0..4 {
        let pivot = (col..4).max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs()))?;
        if !(m[pivot][col].abs() > 1e-14 * scale) {
            return None;
        }
        m.swap(col, pivot);
        b.swap(col, pivot);
        for row in col + 1..4 {
            let f = m[row][col] / m[col][col];
            for k in col..4 {
                m[row][k] -= f * m[col][k];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = [0.0; 4];
    for row in (0..4).rev() {
        let rest: f64 = (row + 1..4).map(|k| m[row][k] * x[k]).sum();
        x[row] = (b[row] - rest) / m[row][row];
    }
    Some(x)
}

/// How far the patch's boundary strays from the stop curves it is built through.
fn deviation_from_sides(surface: &Surface, sides: &[(EdgeId, [usize; 2], BSplineCurve)], bottom: (usize, bool), right: (usize, bool), left: (usize, bool)) -> f64 {
    let at = |(k, forward): (usize, bool), w: f64| sides[k].2.point(if forward { w } else { 1.0 - w });
    let mut worst: f64 = 0.0;
    for n in 0..=64 {
        let w = n as f64 / 64.0;
        worst = worst
            .max(surface.point(w, 0.0).distance(at(bottom, w)))
            .max(surface.point(1.0, w).distance(at(right, w)))
            .max(surface.point(0.0, w).distance(at(left, w)));
    }
    2.0 * worst
}
