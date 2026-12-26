//! L2: cutting faces that a seam closes into pieces that no longer wrap round their
//! surface.
//!
//! Everything happens in the face's parameter plane, where a face closed by a seam is a
//! region lying between the seam's two sides, one period apart. The cut is the line
//! `coordinate[axis] = at` midway between them. Per face and per cut:
//!
//! 1. Where the line crosses a boundary use away from its ends, the edge is split there
//!    with `split_edge` (every loop and wire of the model using the edge follows).
//!    Crossings are found in closed form for lines and circles, and from `point` and `d1`
//!    for every other kind of 2D curve (`param2`).
//! 2. Now every boundary use lies on one side of the line, *low* or *high* (by the sign of
//!    its point farthest from the line). Going round each loop, a junction between a low
//!    use and a high use lies on the line: it is an *event*, either a low exit
//!    (low → high) or a low entry.
//! 3. Sorted along the line, events alternate between leaving and entering the face, so
//!    consecutive pairs bound the stretches of the line inside the face. Each stretch
//!    gets a new edge on the iso-curve.
//! 4. For each side, loops are chained: a run of that side's uses ends at an event; the
//!    boundary continues along that event's stretch to the other event of the pair, where
//!    the next run of the same side starts. Loops lying wholly on one side go to that side
//!    as they are.
//! 5. Each new loop is outer or inner by its orientation in the parameter plane compared
//!    with the old outer loop's. Each outer loop makes one new face, and each inner loop
//!    goes to the outer loop that surrounds it. Usually that gives one face per side. A
//!    boundary crossing the line many times can leave a side in several separate regions,
//!    and each becomes a face.
//!
//! The face given is not changed: the new faces get new loops and new edge uses (copies
//! of the old uses' data), and take the old face's place in every holder in the shape.

#[allow(unused_imports)]
use crate::geometry::{ParametricCurve, ParametricSurface};
use std::collections::{BTreeMap, HashMap, VecDeque};

use crate::geometry::curve::Curve;
use crate::geometry::curve2::Curve2;
use crate::math::Direction2;
use crate::geometry::curve2::Line2;
use crate::math::Point;
use crate::math::Point2;
use crate::geometry::surface::Surface;
use crate::topo::{AnyId, EdgeId, EdgeUseId, Error, FaceId, Kind, LoopRole, Model, Ref, Result, VertexId};

use super::param2::{coord, crossings, lies_along, map_param, side_offset, PARAM_TOL};
use super::split_edge;

/// A junction of two boundary uses on opposite sides must lie this close to the line (in
/// parameter units).
const JUNCTION_TOL: f64 = 1e-7;

/// Relative tolerance for "one period apart" when recognising a seam.
const PERIOD_TOL: f64 = 1e-6;

/// Grid size used to find where an embedded vertex lies in the parameter plane.
const LOCATE_GRID: usize = 64;

/// Points per boundary piece in the polygons used for orientation and containment.
const OUTLINE_SAMPLES: usize = 32;

const NO_CURVE2: &str = "a boundary edge use of a face closed by a seam has no 2D curve";

/// A cut to make: along the parameter line where coordinate `axis` (0 = u, 1 = v) equals
/// `at`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Cut {
    pub(crate) axis: usize,
    pub(crate) at: f64,
}

impl Cut {
    /// The point of the line at position `along`.
    fn point(self, along: f64) -> Point2 {
        if self.axis == 0 {
            Point2::new(self.at, along)
        } else {
            Point2::new(along, self.at)
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    Low,
    High,
}

/// A boundary use of the face after the splits, with what a copy of it needs.
#[derive(Clone, Debug)]
struct Piece {
    edge: EdgeId,
    reversed: bool,
    curve2: Curve2,
    own_range: Option<(f64, f64)>,
    /// The 2D curve's range in effect.
    range: (f64, f64),
    /// Where the use ends in the parameter plane, in its direction of travel.
    end2: Point2,
    /// The vertex at which the use ends, in its direction of travel.
    end_vertex: VertexId,
    side: Side,
}

impl Piece {
    /// Points along the piece in its direction of travel, its end left out.
    fn outline_into(&self, out: &mut Vec<Point2>) {
        let (lo, hi) = self.range;
        for i in 0..OUTLINE_SAMPLES {
            let x = i as f64 / OUTLINE_SAMPLES as f64;
            let t = if self.reversed { hi - (hi - lo) * x } else { lo + (hi - lo) * x };
            out.push(self.curve2.point(t));
        }
    }
}

/// A loop of the face as pieces.
#[derive(Clone, Debug)]
struct Boundary {
    role: LoopRole,
    pieces: Vec<Piece>,
}

/// A junction on the line between pieces `after` and `after + 1` (cyclically) of
/// boundary `boundary`.
#[derive(Clone, Copy, Debug)]
struct Event {
    /// Position along the line (the other coordinate).
    along: f64,
    vertex: VertexId,
    /// Low piece before, high piece after.
    low_exit: bool,
    boundary: usize,
    after: usize,
}

/// One entry of a new loop.
#[derive(Clone, Copy, Debug)]
enum Item {
    /// A copy of a piece.
    Old { boundary: usize, piece: usize },
    /// A use of the new edge of stretch `stretch`, from event `from` to event `to`.
    Along { stretch: usize, reversed: bool, from: usize, to: usize },
}

#[derive(Clone, Debug)]
struct NewLoop {
    items: Vec<Item>,
    /// Whether it contains part of an old outer loop (used only when orientation cannot
    /// decide, see `classify`).
    has_outer_part: bool,
}

/// A run of consecutive pieces of one side in a boundary that crosses the line.
#[derive(Clone, Copy, Debug)]
struct Run {
    boundary: usize,
    first: usize,
    len: usize,
    start_event: usize,
    end_event: usize,
}

/// A new face to make: its outer loop, its inner loops (indices into the side's loops)
/// and the outer loop's outline in the parameter plane.
struct FacePlan {
    outer: usize,
    inners: Vec<usize>,
    outline: Vec<Point2>,
    area: f64,
}

/// A new face made, with the side it lies on and its outer loop's outline and area.
struct Made {
    face: FaceId,
    side: Side,
    outline: Vec<Point2>,
    area: f64,
}

// ---------------------------------------------------------------------------------------
// Entry point
// ---------------------------------------------------------------------------------------

pub(crate) fn split_closed_faces(model: &mut Model, shape: Ref) -> Result<Ref> {
    let root = shape.id;
    model.kind_of(root)?;

    // Find the faces to cut and check, before changing anything, that every cut they
    // will need can be made.
    let mut queue = VecDeque::new();
    for face in model.below::<FaceId>(root)? {
        let cuts = seam_cuts(model, face)?;
        for &cut in &cuts {
            check_cuttable(model, face, cut)?;
        }
        if !cuts.is_empty() {
            queue.push_back(face);
        }
    }
    if queue.is_empty() {
        return Ok(shape);
    }
    if root.kind() == Kind::Face {
        return Err(Error::NotAllowed(
            "a face closed by a seam given as the shape has no holder to take its pieces; \
             give a shell, solid or compound holding it",
        ));
    }

    // Each cut removes one seam direction; a face needs at most two. The budget only
    // guards against a model that keeps producing seams.
    let mut budget = 4 * queue.len() + 4;
    while let Some(face) = queue.pop_front() {
        let Some(&cut) = seam_cuts(model, face)?.first() else {
            continue;
        };
        if budget == 0 {
            return Err(Error::InvalidValue("cutting faces closed by seams did not come to an end"));
        }
        budget -= 1;
        for piece in cut_face(model, root, face, cut)? {
            queue.push_back(piece);
        }
    }
    Ok(shape)
}

// ---------------------------------------------------------------------------------------
// Recognising seams
// ---------------------------------------------------------------------------------------

/// The cuts a face needs: one per direction in which a seam closes it, u first. For each,
/// the line midway between the seam's two sides, measured at the middle of the seam edge.
pub(crate) fn seam_cuts(model: &Model, face: FaceId) -> Result<Vec<Cut>> {
    let f = model.face(face)?;
    let (pu, pv) = (f.surface().u_period(), f.surface().v_period());
    let periods = [pu, pv];
    let mut found: [Option<f64>; 2] = [None, None];
    for &lp in f.loops() {
        let mut by_edge: BTreeMap<EdgeId, Vec<EdgeUseId>> = BTreeMap::new();
        for &u in model.loop_(lp)?.uses() {
            by_edge.entry(model.edge_use(u)?.edge()).or_default().push(u);
        }
        for (&edge, uses) in &by_edge {
            if uses.len() != 2 {
                continue;
            }
            let (x, y) = (model.edge_use(uses[0])?, model.edge_use(uses[1])?);
            if x.reversed() == y.reversed() {
                continue;
            }
            let (Some(cx), Some(cy)) = (x.curve2(), y.curve2()) else {
                continue;
            };
            let range3 = model.edge(edge)?.range();
            let mid = 0.5 * (range3.0 + range3.1);
            let px = cx.point(map_param(mid, range3, model.edge_use_curve2_range(uses[0])?));
            let py = cy.point(map_param(mid, range3, model.edge_use_curve2_range(uses[1])?));
            for (axis, period) in periods.iter().enumerate() {
                let Some(period) = *period else {
                    continue;
                };
                let tol = PERIOD_TOL * period.abs().max(1.0);
                let apart = (coord(py, axis) - coord(px, axis)).abs();
                let across = (coord(py, 1 - axis) - coord(px, 1 - axis)).abs();
                if found[axis].is_none() && (apart - period.abs()).abs() <= tol && across <= tol {
                    found[axis] = Some(0.5 * (coord(px, axis) + coord(py, axis)));
                }
            }
        }
    }
    Ok((0..2).filter_map(|axis| found[axis].map(|at| Cut { axis, at })).collect())
}

/// The iso-curve of the surface along a cut, parametrised as the other coordinate.
fn iso_curve(surface: &Surface, cut: Cut) -> Result<Curve> {
    Ok(if cut.axis == 0 { surface.u_iso(cut.at) } else { surface.v_iso(cut.at) })
}

/// The edge uses of a face's loops, loop by loop.
fn boundary_uses(model: &Model, face: FaceId) -> Result<Vec<EdgeUseId>> {
    let mut out = Vec::new();
    for &lp in model.face(face)?.loops() {
        out.extend_from_slice(model.loop_(lp)?.uses());
    }
    Ok(out)
}

/// Whether the cut can be made: the surface has the iso-curve, every boundary use has a
/// 2D curve, and none runs along the line itself.
fn check_cuttable(model: &Model, face: FaceId, cut: Cut) -> Result<()> {
    iso_curve(model.face(face)?.surface(), cut)?;
    for u in boundary_uses(model, face)? {
        let range = model.edge_use_curve2_range(u)?;
        match model.edge_use(u)?.curve2() {
            None => return Err(Error::InvalidValue(NO_CURVE2)),
            Some(c) if lies_along(c, range, cut.axis, cut.at) => {
                return Err(Error::NotAllowed("a boundary edge of the face runs along the cut line"))
            }
            Some(_) => {}
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------
// Cutting one face
// ---------------------------------------------------------------------------------------

/// Cuts `face` along `cut`; returns the new faces, low side first, which have replaced it
/// in every holder at or below `scope`.
fn cut_face(model: &mut Model, scope: AnyId, face: FaceId, cut: Cut) -> Result<Vec<FaceId>> {
    check_cuttable(model, face, cut)?;
    let (surface, tolerance, flipped) = {
        let f = model.face(face)?;
        (f.surface().clone(), f.tolerance(), f.flipped())
    };
    let iso = iso_curve(&surface, cut)?;

    // 1. Split the boundary edges where the line crosses them.
    for (edge, params) in crossing_params(model, face, cut)? {
        split_at(model, edge, &params)?;
    }

    // 2. and 3. Pieces, events, and the new edges along the stretches.
    let boundaries = read_boundaries(model, face, cut)?;
    let events = junction_events(&boundaries, cut)?;
    if events.is_empty() {
        return Err(Error::InvalidValue("the cut line does not cross the boundary of the face"));
    }
    let mut stretches = Vec::with_capacity(events.len() / 2);
    for pair in events.chunks(2) {
        let (lo, hi) = (pair[0], pair[1]);
        stretches.push(model.add_edge(lo.vertex, hi.vertex, Some(iso.clone()), (lo.along, hi.along), tolerance)?);
    }
    let line = if cut.axis == 0 {
        Line2::new(Point2::new(cut.at, 0.0), Direction2::Y)
    } else {
        Line2::new(Point2::new(0.0, cut.at), Direction2::X)
    };
    let line = Curve2::Line(line);

    // 4. and 5. Loops per side, grouped into faces.
    let outer_sign = outer_orientation(&boundaries);
    let mut made: Vec<Made> = Vec::new();
    for side in [Side::Low, Side::High] {
        let loops = side_loops(&boundaries, &events, side)?;
        let outlines: Vec<Vec<Point2>> = loops.iter().map(|l| outline(&l.items, &boundaries, &events, cut)).collect();
        for plan in group_into_faces(&loops, &outlines, outer_sign) {
            let mut ids = Vec::with_capacity(1 + plan.inners.len());
            for (k, &li) in std::iter::once(&plan.outer).chain(plan.inners.iter()).enumerate() {
                let role = if k == 0 { LoopRole::Outer } else { LoopRole::Inner };
                ids.push(make_loop(model, &loops[li], role, &boundaries, &stretches, &line)?);
            }
            let f = model.add_face(surface.clone(), tolerance, flipped, &ids)?;
            made.push(Made { face: f, side, outline: plan.outline, area: plan.area });
        }
    }
    let pieces: Vec<FaceId> = made.iter().map(|m| m.face).collect();

    copy_embedded(model, face, cut, &boundaries, &made)?;
    if let Some(a) = model.attributes(face.into())?.cloned() {
        for &p in &pieces {
            model.set_attributes(p.into(), Some(a.clone()))?;
        }
    }
    replace_in_holders(model, scope, face, &pieces)?;
    Ok(pieces)
}

/// Makes one new loop of new edge uses.
fn make_loop(
    model: &mut Model,
    new_loop: &NewLoop,
    role: LoopRole,
    boundaries: &[Boundary],
    stretches: &[EdgeId],
    line: &Curve2,
) -> Result<crate::topo::LoopId> {
    let mut uses = Vec::with_capacity(new_loop.items.len());
    for item in &new_loop.items {
        let u = match *item {
            Item::Old { boundary, piece } => {
                let p = &boundaries[boundary].pieces[piece];
                let u = model.add_edge_use(p.edge, p.reversed, Some(p.curve2.clone()))?;
                if p.own_range.is_some() {
                    model.set_edge_use_curve2_range(u, p.own_range)?;
                }
                u
            }
            Item::Along { stretch, reversed, .. } => model.add_edge_use(stretches[stretch], reversed, Some(line.clone()))?,
        };
        uses.push(u);
    }
    model.add_loop(&uses, role)
}

/// For each boundary edge the line crosses away from the ends of a use, the edge
/// parameters of the crossings (increasing, without repeats), edges in the order first
/// met. A crossing seen through two uses of one edge (both sides of a seam in the other
/// direction) is one crossing of the edge.
fn crossing_params(model: &Model, face: FaceId, cut: Cut) -> Result<Vec<(EdgeId, Vec<f64>)>> {
    let mut out: Vec<(EdgeId, Vec<f64>)> = Vec::new();
    for u in boundary_uses(model, face)? {
        let eu = model.edge_use(u)?;
        let curve2 = eu.curve2().ok_or(Error::InvalidValue(NO_CURVE2))?;
        let edge = eu.edge();
        let range3 = model.edge(edge)?.range();
        let range2 = model.edge_use_curve2_range(u)?;
        let (s, e) = (curve2.point(range2.0), curve2.point(range2.1));
        for t in crossings(curve2, range2, cut.axis, cut.at) {
            let q = curve2.point(t);
            if q.distance(s) <= PARAM_TOL || q.distance(e) <= PARAM_TOL {
                continue;
            }
            let p = map_param(t, range2, range3);
            if !(p > range3.0 && p < range3.1) {
                continue;
            }
            match out.iter().position(|x| x.0 == edge) {
                Some(i) => out[i].1.push(p),
                None => out.push((edge, vec![p])),
            }
        }
    }
    for (edge, params) in out.iter_mut() {
        let (a, b) = model.edge(*edge)?.range();
        params.sort_by(f64::total_cmp);
        params.dedup_by(|x, y| (*x - *y).abs() <= PARAM_TOL * (b - a).max(1.0));
    }
    Ok(out)
}

/// Splits `edge` at every parameter of `params` (increasing) with [`split_edge`], so that
/// every loop and wire of the model follows. The largest is done first, so each further
/// parameter lies in the start half just made.
fn split_at(model: &mut Model, edge: EdgeId, params: &[f64]) -> Result<()> {
    let mut current = edge;
    for &p in params.iter().rev() {
        let (point, start, tolerance) = {
            let e = model.edge(current)?;
            (e.curve().map(|c| c.point(p)), e.start(), e.tolerance())
        };
        let vertex = match point {
            // A degenerate edge (a pole) is split at its own vertex.
            None => start,
            Some(q) => model.add_vertex(q, tolerance)?,
        };
        current = split_edge(model, current, vertex, p)?.0;
    }
    Ok(())
}

/// The face's loops as pieces, each placed on one side of the line.
fn read_boundaries(model: &Model, face: FaceId, cut: Cut) -> Result<Vec<Boundary>> {
    let mut out = Vec::new();
    for &lp in model.face(face)?.loops() {
        let l = model.loop_(lp)?;
        let mut pieces = Vec::with_capacity(l.uses().len());
        for &u in l.uses() {
            let eu = model.edge_use(u)?;
            let curve2 = eu.curve2().cloned().ok_or(Error::InvalidValue(NO_CURVE2))?;
            let range = model.edge_use_curve2_range(u)?;
            let off = side_offset(&curve2, range, cut.axis, cut.at);
            let side = if off < -PARAM_TOL {
                Side::Low
            } else if off > PARAM_TOL {
                Side::High
            } else {
                return Err(Error::InvalidValue("a boundary piece of the face lies on the cut line"));
            };
            let end2 = curve2.point(if eu.reversed() { range.0 } else { range.1 });
            let end_vertex = model.edge_use_ends(u)?.1;
            pieces.push(Piece {
                edge: eu.edge(),
                reversed: eu.reversed(),
                own_range: eu.curve2_range(),
                range,
                curve2,
                end2,
                end_vertex,
                side,
            });
        }
        out.push(Boundary { role: l.role(), pieces });
    }
    Ok(out)
}

/// The events, sorted along the line, checked to pair up as (leave, enter) stretches:
/// stretch `k` is bounded by events `2k` and `2k + 1`.
fn junction_events(boundaries: &[Boundary], cut: Cut) -> Result<Vec<Event>> {
    let mut events = Vec::new();
    for (b, bd) in boundaries.iter().enumerate() {
        let n = bd.pieces.len();
        for i in 0..n {
            let (x, y) = (&bd.pieces[i], &bd.pieces[(i + 1) % n]);
            if x.side == y.side {
                continue;
            }
            if (coord(x.end2, cut.axis) - cut.at).abs() > JUNCTION_TOL {
                return Err(Error::InvalidValue("the boundary changes side of the cut line away from the line"));
            }
            events.push(Event {
                along: coord(x.end2, 1 - cut.axis),
                vertex: x.end_vertex,
                low_exit: x.side == Side::Low,
                boundary: b,
                after: i,
            });
        }
    }
    events.sort_by(|p, q| p.along.total_cmp(&q.along).then(p.boundary.cmp(&q.boundary)).then(p.after.cmp(&q.after)));
    if events.len() % 2 != 0 {
        return Err(Error::InvalidValue("the cut line crosses the boundary of the face an odd number of times"));
    }
    for pair in events.chunks(2) {
        if pair[0].low_exit == pair[1].low_exit || pair[1].along - pair[0].along <= PARAM_TOL {
            return Err(Error::InvalidValue("the crossings of the cut line with the boundary do not pair up"));
        }
    }
    Ok(events)
}

/// The loops on `side`: chained loops first, then the loops lying wholly on that side.
fn side_loops(boundaries: &[Boundary], events: &[Event], side: Side) -> Result<Vec<NewLoop>> {
    const BROKEN: Error = Error::InvalidValue("the boundary pieces on one side of the cut do not form loops");
    let at_junction: HashMap<(usize, usize), usize> =
        events.iter().enumerate().map(|(i, e)| ((e.boundary, e.after), i)).collect();

    let mut runs = Vec::new();
    let mut whole = Vec::new();
    for (b, bd) in boundaries.iter().enumerate() {
        let n = bd.pieces.len();
        let changes: Vec<usize> = (0..n).filter(|&i| bd.pieces[i].side != bd.pieces[(i + 1) % n].side).collect();
        if changes.is_empty() {
            if n > 0 && bd.pieces[0].side == side {
                whole.push(NewLoop {
                    items: (0..n).map(|piece| Item::Old { boundary: b, piece }).collect(),
                    has_outer_part: bd.role == LoopRole::Outer,
                });
            }
            continue;
        }
        for (k, &start) in changes.iter().enumerate() {
            let end = changes[(k + 1) % changes.len()];
            let first = (start + 1) % n;
            if bd.pieces[first].side != side {
                continue;
            }
            let len = (end + n - start) % n;
            let start_event = *at_junction.get(&(b, start)).ok_or(BROKEN)?;
            let end_event = *at_junction.get(&(b, end)).ok_or(BROKEN)?;
            runs.push(Run { boundary: b, first, len, start_event, end_event });
        }
    }

    let by_start: HashMap<usize, usize> = runs.iter().enumerate().map(|(r, run)| (run.start_event, r)).collect();
    let mut used = vec![false; runs.len()];
    let mut out = Vec::new();
    for r0 in 0..runs.len() {
        if used[r0] {
            continue;
        }
        let mut items = Vec::new();
        let mut has_outer_part = false;
        let mut r = r0;
        loop {
            if used[r] {
                return Err(BROKEN);
            }
            used[r] = true;
            let run = runs[r];
            let bd = &boundaries[run.boundary];
            has_outer_part |= bd.role == LoopRole::Outer;
            for j in 0..run.len {
                items.push(Item::Old { boundary: run.boundary, piece: (run.first + j) % bd.pieces.len() });
            }
            let partner = run.end_event ^ 1;
            let reversed = events[run.end_event].along > events[partner].along;
            items.push(Item::Along { stretch: run.end_event / 2, reversed, from: run.end_event, to: partner });
            r = *by_start.get(&partner).ok_or(BROKEN)?;
            if r == r0 {
                break;
            }
        }
        out.push(NewLoop { items, has_outer_part });
    }
    out.extend(whole);
    Ok(out)
}

// ---------------------------------------------------------------------------------------
// Outer or inner, and which face a loop belongs to
// ---------------------------------------------------------------------------------------

/// A polygon following a loop in the parameter plane, in its direction of travel.
fn outline(items: &[Item], boundaries: &[Boundary], events: &[Event], cut: Cut) -> Vec<Point2> {
    let mut out = Vec::new();
    for item in items {
        match *item {
            Item::Old { boundary, piece } => boundaries[boundary].pieces[piece].outline_into(&mut out),
            Item::Along { from, to, .. } => {
                let (a, b) = (events[from].along, events[to].along);
                for i in 0..OUTLINE_SAMPLES {
                    out.push(cut.point(a + (b - a) * i as f64 / OUTLINE_SAMPLES as f64));
                }
            }
        }
    }
    out
}

/// Twice the signed area of a polygon (positive when counter-clockwise).
fn twice_area(poly: &[Point2]) -> f64 {
    poly.iter().zip(poly.iter().cycle().skip(1)).map(|(a, b)| a.x * b.y - b.x * a.y).sum()
}

/// Whether `p` lies inside the polygon (the polygon winds round it an odd number of times).
fn inside(poly: &[Point2], p: Point2) -> bool {
    let ring: Vec<[f64; 2]> = poly.iter().map(|q| [q.x, q.y]).collect();
    crate::pieces::set3::winding(&ring, [p.x, p.y]) % 2 != 0
}

/// The orientation of the old face's outer loop in the parameter plane (+1
/// counter-clockwise, −1 clockwise), or 0 if it has none or it is degenerate. The loops
/// of a face closed by a seam close up in the parameter plane (the seam's two sides join
/// them), so the orientation is well defined.
fn outer_orientation(boundaries: &[Boundary]) -> f64 {
    let Some(bd) = boundaries.iter().find(|b| b.role == LoopRole::Outer) else {
        return 0.0;
    };
    let mut poly = Vec::new();
    for p in &bd.pieces {
        p.outline_into(&mut poly);
    }
    let a = twice_area(&poly);
    if a > 0.0 {
        1.0
    } else if a < 0.0 {
        -1.0
    } else {
        0.0
    }
}

/// Groups one side's loops into faces. A loop turning the same way as the old outer loop
/// bounds a region (outer); one turning the other way bounds a hole (inner), and belongs
/// to the smallest outer loop around it, or to the first one if none is found. If the
/// orientation cannot decide, the loops holding part of an old outer loop are outer.
fn group_into_faces(loops: &[NewLoop], outlines: &[Vec<Point2>], outer_sign: f64) -> Vec<FacePlan> {
    let areas: Vec<f64> = outlines.iter().map(|p| 0.5 * twice_area(p)).collect();
    let is_outer: Vec<bool> = if outer_sign != 0.0 {
        areas.iter().map(|a| a * outer_sign > 0.0).collect()
    } else {
        loops.iter().map(|l| l.has_outer_part).collect()
    };
    let mut plans: Vec<FacePlan> = (0..loops.len())
        .filter(|&i| is_outer[i])
        .map(|i| FacePlan { outer: i, inners: Vec::new(), outline: outlines[i].clone(), area: areas[i].abs() })
        .collect();
    if plans.is_empty() {
        // Nothing turns the outer way: keep every loop in one face, the first as outer.
        if loops.is_empty() {
            return plans;
        }
        return vec![FacePlan { outer: 0, inners: (1..loops.len()).collect(), outline: outlines[0].clone(), area: areas[0].abs() }];
    }
    for i in (0..loops.len()).filter(|&i| !is_outer[i]) {
        let probe = outlines[i].first().copied().unwrap_or(Point2::ORIGIN);
        let home = (0..plans.len())
            .filter(|&k| inside(&plans[k].outline, probe))
            .min_by(|&x, &y| plans[x].area.total_cmp(&plans[y].area))
            .unwrap_or(0);
        plans[home].inners.push(i);
    }
    plans
}

/// The new face (among `made`, on the side of the line `p` lies on) whose outer outline
/// holds `p`, the smallest if several; the first face of that side otherwise (`None` only
/// when `made` is empty).
fn face_at(made: &[Made], cut: Cut, p: Point2) -> Option<FaceId> {
    let side = if coord(p, cut.axis) > cut.at { Side::High } else { Side::Low };
    let on_side: Vec<&Made> = made.iter().filter(|m| m.side == side).collect();
    let pool = if on_side.is_empty() { made.iter().collect() } else { on_side };
    pool.iter()
        .filter(|m| inside(&m.outline, p))
        .min_by(|x, y| x.area.total_cmp(&y.area))
        .or(pool.first())
        .map(|m| m.face)
}

// ---------------------------------------------------------------------------------------
// What else the new faces take over from the old one
// ---------------------------------------------------------------------------------------

/// Gives the new faces copies of the old face's embedded edge uses (by where the middle
/// of their 2D curves lies) and its embedded vertices (by where the parameter point
/// nearest to them lies). Embedded edges are not split by the cut.
fn copy_embedded(
    model: &mut Model,
    face: FaceId,
    cut: Cut,
    boundaries: &[Boundary],
    made: &[Made],
) -> Result<()> {
    let (uses, vertices, surface) = {
        let f = model.face(face)?;
        (f.embedded_uses().to_vec(), f.embedded_vertices().to_vec(), f.surface().clone())
    };
    let Some(first) = made.first().map(|m| m.face) else {
        return Ok(());
    };
    for u in uses {
        let (edge, reversed, curve2, own_range) = {
            let eu = model.edge_use(u)?;
            (eu.edge(), eu.reversed(), eu.curve2().cloned(), eu.curve2_range())
        };
        let target = match &curve2 {
            Some(c) => {
                let r = model.edge_use_curve2_range(u)?;
                face_at(made, cut, c.point(0.5 * (r.0 + r.1))).unwrap_or(first)
            }
            None => first,
        };
        let copy = model.add_edge_use(edge, reversed, curve2)?;
        if own_range.is_some() {
            model.set_edge_use_curve2_range(copy, own_range)?;
        }
        let position = {
            let f = model.face(target)?;
            f.loops().len() + f.embedded_uses().len()
        };
        model.insert_child(target.into(), position, Ref::to(copy).as_embedded())?;
    }
    for v in vertices {
        let point = model.vertex(v)?.point();
        let target = face_at(made, cut, locate(&surface, boundaries, point)).unwrap_or(first);
        let position = model.child_count(target.into())?;
        model.insert_child(target.into(), position, Ref::to(v).as_embedded())?;
    }
    Ok(())
}

/// The parameter point where the surface comes nearest to `point`, searched on a grid
/// over the box of the face's boundary in the parameter plane.
fn locate(surface: &Surface, boundaries: &[Boundary], point: Point) -> Point2 {
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    let mut samples = Vec::new();
    for p in boundaries.iter().flat_map(|b| b.pieces.iter()) {
        samples.clear();
        p.outline_into(&mut samples);
        for q in &samples {
            for axis in 0..2 {
                lo[axis] = lo[axis].min(coord(*q, axis));
                hi[axis] = hi[axis].max(coord(*q, axis));
            }
        }
    }
    if !(lo[0] <= hi[0] && lo[1] <= hi[1]) {
        return Point2::ORIGIN;
    }
    let mut best = (f64::INFINITY, Point2::ORIGIN);
    for i in 0..=LOCATE_GRID {
        for j in 0..=LOCATE_GRID {
            let u = lo[0] + (hi[0] - lo[0]) * i as f64 / LOCATE_GRID as f64;
            let v = lo[1] + (hi[1] - lo[1]) * j as f64 / LOCATE_GRID as f64;
            let d = surface.point(u, v).distance(point);
            if d < best.0 {
                best = (d, Point2::new(u, v));
            }
        }
    }
    best.1
}

/// Replaces every reference to `old` held by a shell, solid or compound at or below
/// `scope` with references to the pieces, in their order, with the same orientation,
/// placement, embedded flag and reference attributes.
fn replace_in_holders(model: &mut Model, scope: AnyId, old: FaceId, pieces: &[FaceId]) -> Result<()> {
    let old = AnyId::from(old);
    let mut holders = Vec::new();
    for kind in [Kind::Shell, Kind::Solid, Kind::Compound] {
        holders.extend(model.ids_below(scope, kind)?);
    }
    for holder in holders {
        let kids = model.children(holder)?;
        for i in (0..kids.len()).rev() {
            if kids[i].id != old {
                continue;
            }
            let attributes = model.ref_attributes(holder, i)?.cloned();
            let removed = model.remove_child(holder, i)?;
            for (k, piece) in pieces.iter().enumerate() {
                let mut r = removed;
                r.id = AnyId::from(*piece);
                model.insert_child(holder, i + k, r)?;
                if let Some(a) = &attributes {
                    model.set_ref_attributes(holder, i + k, Some(a.clone()))?;
                }
            }
        }
    }
    Ok(())
}
