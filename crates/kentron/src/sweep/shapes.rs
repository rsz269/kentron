//! Queries and builders on the topology model shared by the sweeps, lofts, projections and
//! helices: placed geometry of a referenced vertex, edge or face, the edges a wire or face
//! boundary runs through, and faces, shells and solids built from references.

use crate::error::{Error, Result};
use crate::geometry::curve::Curve;
use crate::geometry::curve2::Curve2;
use crate::geometry::surface::Surface;
use crate::math::{Point, Transform, Transformable};
use crate::topo::{self, Child, Directed, EdgeId, EdgeUseId, FaceId, Kind, LoopId, LoopRole, Model, Ref, TypedId, VertexId};

/// The typed id `r` names, or an input error naming the kind expected.
pub(crate) fn id_of<I: TypedId>(r: &Ref) -> Result<I> {
    I::from_any(r.id).ok_or_else(|| Error::InvalidInput(format!("expected a {:?}, got a {:?}", I::KIND, r.kind())))
}

/// The point of the vertex `r` names, moved by `r`'s placement.
pub(crate) fn point_of(model: &Model, r: &Ref) -> Result<Point> {
    let p = model.vertex(id_of::<VertexId>(r)?)?.point();
    Ok(r.placement.map_or(p, |t| p.transformed(&t)))
}

/// The curve of the edge `r` names, moved by `r`'s placement, in the edge's own direction,
/// with the edge's range; `None` for a degenerate edge.
pub(crate) fn curve_of(model: &Model, r: &Ref) -> Result<Option<(Curve, f64, f64)>> {
    let edge = model.edge(id_of::<EdgeId>(r)?)?;
    let (a, b) = edge.range();
    Ok(edge.curve().map(|c| (r.placement.map_or_else(|| c.clone(), |t| c.transformed(&t)), a, b)))
}

/// The parameter range of the edge `r` names.
pub(crate) fn range_of(model: &Model, r: &Ref) -> Result<(f64, f64)> {
    Ok(model.edge(id_of::<EdgeId>(r)?)?.range())
}

/// Whether the edge `r` names has no curve (a pole).
pub(crate) fn is_degenerate(model: &Model, r: &Ref) -> Result<bool> {
    Ok(model.edge(id_of::<EdgeId>(r)?)?.is_degenerate())
}

/// The tolerance of the vertex, edge or face `r` names.
pub(crate) fn tolerance_of(model: &Model, r: &Ref) -> Result<f64> {
    model.tolerance_of(r.id)?.ok_or_else(|| Error::InvalidInput(format!("a {:?} has no tolerance", r.kind())))
}

/// The first and last vertex of the edge `r` names, in the direction `r` runs it, each
/// carrying `r`'s placement.
pub(crate) fn ends_of(model: &Model, r: &Ref) -> Result<(Ref, Ref)> {
    let edge = model.edge(id_of::<EdgeId>(r)?)?;
    let (a, b) = if r.reversed { (edge.end(), edge.start()) } else { (edge.start(), edge.end()) };
    let at = |v: VertexId| Ref { placement: r.placement, ..Ref::to(v) };
    Ok((at(a), at(b)))
}

/// The surface of the face `r` names, in the face's own coordinates (apply `r`'s placement
/// for where it is).
pub(crate) fn surface_of<'m>(model: &'m Model, r: &Ref) -> Result<&'m Surface> {
    Ok(model.face(id_of::<FaceId>(r)?)?.surface())
}

/// The surface of the face `r` names, moved by `r`'s placement.
pub(crate) fn placed_surface_of(model: &Model, r: &Ref) -> Result<Surface> {
    let s = surface_of(model, r)?;
    Ok(r.placement.map_or_else(|| s.clone(), |t| s.transformed(&t)))
}

/// Whether the outward side of the face `r` names lies against its surface's normal (the
/// face's own flag and `r`'s orientation together).
pub(crate) fn outward_reversed(model: &Model, r: &Ref) -> Result<bool> {
    Ok(model.face(id_of::<FaceId>(r)?)?.flipped() != r.reversed)
}

/// The edges a wire runs through in order, each in the direction it is run, carrying the
/// wire reference's placement. A reversed wire is run from its end; a closed one still
/// starts with its first stored edge. A lone edge is a wire of one edge.
pub(crate) fn wire_edges(model: &Model, r: &Ref) -> Result<Vec<Ref>> {
    let directed: Vec<Directed<EdgeId>> = match r.kind() {
        Kind::Edge => return Ok(vec![*r]),
        Kind::Wire => model.wire(id_of(r)?)?.edges().to_vec(),
        Kind::Loop => model.loop_edges(id_of(r)?)?,
        kind => return Err(Error::InvalidInput(format!("expected a wire, got a {kind:?}"))),
    };
    let mut out: Vec<Ref> =
        directed.iter().map(|d| Ref { placement: r.placement, ..Ref::oriented(d.id, d.reversed != r.reversed) }).collect();
    if r.reversed {
        out.reverse();
        if out.len() > 1 && wire_closed(model, &Ref { reversed: false, ..*r })? {
            out.rotate_right(1);
        }
    }
    Ok(out)
}

/// Whether the wire (or lone edge) `r` names ends where it starts.
pub(crate) fn wire_closed(model: &Model, r: &Ref) -> Result<bool> {
    match r.kind() {
        Kind::Edge => {
            let edge = model.edge(id_of(r)?)?;
            Ok(edge.start() == edge.end())
        }
        Kind::Wire => Ok(model.wire_is_closed(id_of(r)?)?),
        Kind::Loop => {
            let edges = model.loop_edges(id_of(r)?)?;
            let (Some(first), Some(last)) = (edges.first(), edges.last()) else { return Ok(false) };
            let end = |d: &Directed<EdgeId>, start: bool| -> Result<VertexId> {
                let e = model.edge(d.id)?;
                Ok(if start != d.reversed { e.start() } else { e.end() })
            };
            Ok(end(first, true)? == end(last, false)?)
        }
        kind => Err(Error::InvalidInput(format!("expected a wire, got a {kind:?}"))),
    }
}

/// The loops of the face `r` names (outer first by convention).
pub(crate) fn loops_of(model: &Model, r: &Ref) -> Result<Vec<LoopId>> {
    Ok(model.face(id_of::<FaceId>(r)?)?.loops().to_vec())
}

/// Every boundary use of the face `r` names, loop after loop in order of travel, each with
/// its edge as the face runs it (the use's direction composed with `r`'s orientation),
/// carrying `r`'s placement. A seam appears twice, once each way.
pub(crate) fn face_sides(model: &Model, r: &Ref) -> Result<Vec<(EdgeUseId, Ref)>> {
    let mut out = Vec::new();
    for l in loops_of(model, r)? {
        out.extend(loop_sides(model, l, r)?);
    }
    Ok(out)
}

/// The uses of loop `l` of the face `face` names, as [`face_sides`] gives them.
pub(crate) fn loop_sides(model: &Model, l: LoopId, face: &Ref) -> Result<Vec<(EdgeUseId, Ref)>> {
    let mut out = Vec::new();
    for &u in model.loop_(l)?.uses() {
        let eu = model.edge_use(u)?;
        out.push((u, Ref { placement: face.placement, ..Ref::oriented(eu.edge(), eu.reversed() != face.reversed) }));
    }
    Ok(out)
}

/// The 2D curve of edge use `u` with the range it is parameterised over; on a plane, a use
/// without one gets its edge's curve in the plane's parameters, over the edge's range.
pub(crate) fn curve2_of(model: &Model, u: EdgeUseId) -> Result<Option<(Curve2, f64, f64)>> {
    let eu = model.edge_use(u)?;
    if let Some(c) = eu.curve2() {
        let (a, b) = model.edge_use_curve2_range(u)?;
        return Ok(Some((c.clone(), a, b)));
    }
    let Some(f) = model.edge_use_face(u)? else { return Ok(None) };
    let surface = model.face(f)?.surface();
    if !matches!(surface, Surface::Plane(_)) {
        return Ok(None);
    }
    let edge = model.edge(eu.edge())?;
    let (a, b) = edge.range();
    Ok(edge.curve().and_then(|c| crate::geometry::project::analytic_pcurve(c, surface)).map(|c| (c, a, b)))
}

/// The `(u_min, u_max, v_min, v_max)` box of face `f`'s boundary in its surface's
/// parameters (each 2D curve sampled), or the surface's own bounds if no use has one.
pub(crate) fn uv_bounds(model: &Model, f: FaceId) -> Result<(f64, f64, f64, f64)> {
    use crate::geometry::{ParametricCurve, ParametricSurface};
    let face = model.face(f)?;
    let mut b = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    for &l in face.loops() {
        for &u in model.loop_(l)?.uses() {
            let Some((c, first, last)) = curve2_of(model, u)? else { continue };
            for i in 0..=32 {
                let p = c.point(first + (last - first) * i as f64 / 32.0);
                b = (b.0.min(p.x), b.1.max(p.x), b.2.min(p.y), b.3.max(p.y));
            }
        }
    }
    if b.0 > b.1 {
        return Ok(face.surface().bounds());
    }
    Ok(b)
}

/// Every distinct occurrence of `kind` at or below `r` (entity and accumulated placement,
/// whatever its orientation), with the orientation of the first path reaching it, in
/// depth-first order. Boundary and embedded occurrences of one entity count once.
pub(crate) fn distinct(model: &Model, r: &Ref, kind: Kind) -> Result<Vec<Ref>> {
    let mut out: Vec<Ref> = Vec::new();
    for found in model.refs_below(r, kind)? {
        if !out.iter().any(|o| o.id == found.id && o.transform() == found.transform()) {
            out.push(found);
        }
    }
    Ok(out)
}

/// The distinct entities of type `I` at or below `r`, by id.
pub(crate) fn ids<I: TypedId>(model: &Model, r: &Ref) -> Result<Vec<I>> {
    Ok(model.below::<I>(r.id)?)
}

/// One use of an edge in a face boundary being built: the edge, whether the loop runs it
/// against its direction, and its 2D curve over `range` (`None`: the edge's range).
#[derive(Debug, Clone)]
pub(crate) struct Bound {
    pub edge: EdgeId,
    pub reversed: bool,
    pub curve2: Option<Curve2>,
    pub range: Option<(f64, f64)>,
}

impl Bound {
    pub(crate) fn new(edge: EdgeId, reversed: bool, curve2: Option<Curve2>, range: Option<(f64, f64)>) -> Bound {
        Bound { edge, reversed, curve2, range }
    }
}

/// The same loop run the other way: uses in the opposite order, each reversed.
pub(crate) fn run_back(bounds: Vec<Bound>) -> Vec<Bound> {
    bounds.into_iter().rev().map(|b| Bound { reversed: !b.reversed, ..b }).collect()
}

/// A new loop of new edge uses (not yet in a face).
pub(crate) fn add_loop(model: &mut Model, bounds: &[Bound], role: LoopRole) -> Result<LoopId> {
    let mut uses = Vec::with_capacity(bounds.len());
    for b in bounds {
        let u = model.add_edge_use(b.edge, b.reversed, b.curve2.clone())?;
        if let Some(range) = b.range {
            if b.curve2.is_some() && model.edge(b.edge)?.range() != range {
                model.set_edge_use_curve2_range(u, Some(range))?;
            }
        }
        uses.push(u);
    }
    Ok(model.add_loop(&uses, role)?)
}

/// A new face on `surface` (outward along its normal) bounded by `loops`, the first outer.
pub(crate) fn add_face(model: &mut Model, surface: Surface, tolerance: f64, loops: &[Vec<Bound>]) -> Result<FaceId> {
    let mut ids = Vec::with_capacity(loops.len());
    for (i, l) in loops.iter().enumerate() {
        ids.push(add_loop(model, l, if i == 0 { LoopRole::Outer } else { LoopRole::Inner })?);
    }
    Ok(model.add_face(surface, tolerance, false, &ids)?)
}

/// A new free-standing wire through `edges` (each run as its reference says; placements of
/// the references are not allowed inside a wire and must be absent).
pub(crate) fn add_wire(model: &mut Model, edges: &[Ref]) -> Result<Ref> {
    let mut directed = Vec::with_capacity(edges.len());
    for e in edges {
        if e.placement.is_some_and(|t| t != Transform::IDENTITY) {
            return Err(Error::InvalidInput("a placed edge cannot go into a wire".into()));
        }
        directed.push(Directed { id: id_of::<EdgeId>(e)?, reversed: e.reversed });
    }
    Ok(Ref::to(model.add_wire(&directed)?))
}

fn children<I: TypedId>(refs: &[Ref]) -> Result<Vec<Child<I>>> {
    refs.iter().map(|r| Ok(topo::kernel::child_of::<I>(r)?)).collect()
}

/// A new shell of the faces `faces` names, each with its reference's orientation and
/// placement.
pub(crate) fn add_shell(model: &mut Model, faces: &[Ref]) -> Result<Ref> {
    let faces = children(faces)?;
    Ok(Ref::to(model.add_shell(&faces)?))
}

/// A new solid of the shells `shells` names (the first outer).
pub(crate) fn add_solid(model: &mut Model, shells: &[Ref]) -> Result<Ref> {
    let shells = children(shells)?;
    Ok(Ref::to(model.add_solid(&shells)?))
}

/// A new solid group of the solids `solids` names.
pub(crate) fn add_solid_group(model: &mut Model, solids: &[Ref]) -> Result<Ref> {
    let solids = children(solids)?;
    Ok(Ref::to(model.add_solid_group(&solids)?))
}

/// A new compound of `members`.
pub(crate) fn add_compound(model: &mut Model, members: &[Ref]) -> Result<Ref> {
    Ok(Ref::to(model.add_compound(members)?))
}

/// The direct children of `r` with `r`'s orientation and placement composed in (the
/// shells of a solid, the faces of a shell, the members of a compound, ...).
pub(crate) fn parts(model: &Model, r: &Ref) -> Result<Vec<Ref>> {
    Ok(model
        .children(r.id)?
        .into_iter()
        .map(|c| {
            let reversed = if c.kind() == Kind::Vertex { false } else { c.reversed != r.reversed };
            let placed = match r.placement {
                Some(t) => c.placed(&t),
                None => c,
            };
            Ref { reversed, ..placed }
        })
        .collect())
}

/// A hashable key for the occurrence `r` names: its entity and placement (whatever its
/// orientation), `-0.0` counted as `0.0`.
pub(crate) fn occurrence_key(r: &Ref) -> (topo::AnyId, [u64; 12]) {
    let rows = r.transform().rows();
    let mut key = [0u64; 12];
    for (i, x) in rows.iter().flatten().enumerate() {
        key[i] = (x + 0.0).to_bits();
    }
    (r.id, key)
}
