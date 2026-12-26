//! What a reference to an entity says of it, in the frame and direction the reference uses
//! it: the booleans, distances and properties read shapes this way. A reference's
//! placement moves what is read (points, curves, surfaces); its orientation turns edges
//! and faces round.
//!
//! The readers panic on an id the model does not hold: references handed to these
//! operations come from the model they are read in.

use crate::error::Result;
use crate::geometry::curve::Curve;
use crate::geometry::curve2::Curve2;
use crate::geometry::surface::Surface;
use crate::math::{Point, Transform, Transformable};
use crate::topo::{AnyId, EdgeId, EdgeUseId, FaceId, Kind, LoopId, Model, Ref, TypedId, VertexId};

/// `x` (in the referenced entity's own frame) moved by `r`'s placement.
pub(crate) fn placed<T: Transformable>(r: &Ref, x: T) -> T {
    match &r.placement {
        Some(t) => x.transformed(t),
        None => x,
    }
}

/// The typed id `r` names; panics for another kind.
pub(crate) fn id_of<I: TypedId>(r: &Ref) -> I {
    I::from_any(r.id).unwrap_or_else(|| panic!("{} is not a {:?}", r.id, I::KIND))
}

/// `r` forward and unplaced: the entity in its own frame.
pub(crate) fn local(r: Ref) -> Ref {
    Ref::to(r.id)
}

/// `r` used forward, at its placement.
pub(crate) fn forward(r: Ref) -> Ref {
    Ref { reversed: false, ..r }
}

/// `r` at its orientation, unplaced.
pub(crate) fn unplaced(r: Ref) -> Ref {
    Ref { placement: None, ..r }
}

/// `r` with `placement` instead of its own.
pub(crate) fn with_placement(r: Ref, placement: Transform) -> Ref {
    Ref { placement: None, ..r }.placed(&placement)
}

/// Whether two references name the same entity at the same placement, whatever their
/// orientations.
pub(crate) fn same(a: &Ref, b: &Ref) -> bool {
    a.id == b.id && a.transform() == b.transform()
}

/// The point of the vertex `v` names, placed.
pub(crate) fn point(model: &Model, v: &Ref) -> Point {
    let p = model.vertex(id_of::<VertexId>(v)).unwrap_or_else(|e| panic!("{e}")).point();
    placed(v, p)
}

/// The tolerance of a vertex, edge or face (0 for other kinds).
pub(crate) fn tolerance(model: &Model, r: &Ref) -> f64 {
    model.tolerance_of(r.id).unwrap_or_else(|e| panic!("{e}")).unwrap_or(0.0)
}

/// The 3D curve of the edge `e` names, placed, with its parameter range (in the edge's own
/// direction, whatever `e`'s orientation); `None` for a degenerate edge.
pub(crate) fn edge_curve(model: &Model, e: &Ref) -> Option<(Curve, f64, f64)> {
    let edge = model.edge(id_of::<EdgeId>(e)).unwrap_or_else(|x| panic!("{x}"));
    let (a, b) = edge.range();
    edge.curve().map(|c| (placed(e, c.clone()), a, b))
}

/// The parameter range of an edge.
pub(crate) fn edge_range(model: &Model, e: &Ref) -> (f64, f64) {
    model.edge(id_of::<EdgeId>(e)).unwrap_or_else(|x| panic!("{x}")).range()
}

/// The surface of the face `f` names, in the face's own frame.
pub(crate) fn local_surface<'a>(model: &'a Model, f: &Ref) -> &'a Surface {
    model.face(id_of::<FaceId>(f)).unwrap_or_else(|e| panic!("{e}")).surface()
}

/// The surface of the face `f` names, placed.
pub(crate) fn surface(model: &Model, f: &Ref) -> Surface {
    placed(f, local_surface(model, f).clone())
}

/// Whether the outward side of the face `f` names (as `f` uses it) lies against its
/// surface's normal.
pub(crate) fn against_normal(model: &Model, f: &Ref) -> bool {
    model.face(id_of::<FaceId>(f)).unwrap_or_else(|e| panic!("{e}")).flipped() != f.reversed
}

/// The first and last vertex of the edge `e` names, in the direction `e` uses it, at its
/// placement.
pub(crate) fn edge_ends(model: &Model, e: &Ref) -> (Ref, Ref) {
    let edge = model.edge(id_of::<EdgeId>(e)).unwrap_or_else(|x| panic!("{x}"));
    let (a, b) = if e.reversed { (edge.end(), edge.start()) } else { (edge.start(), edge.end()) };
    let at = |v: VertexId| Ref { placement: e.placement, ..Ref::to(v) };
    (at(a), at(b))
}

/// Whether the edge `e` names starts and ends at one vertex.
pub(crate) fn is_closed_edge(model: &Model, e: &Ref) -> bool {
    model.edge(id_of::<EdgeId>(e)).unwrap_or_else(|x| panic!("{x}")).is_closed()
}

/// Whether the edge `e` names is degenerate (has no curve: collapsed to its vertex).
pub(crate) fn is_degenerate(model: &Model, e: &Ref) -> bool {
    model.edge(id_of::<EdgeId>(e)).unwrap_or_else(|x| panic!("{x}")).is_degenerate()
}

/// The children of the entity `r` names, as `r` uses them: each child's orientation and
/// placement composed with `r`'s (see [`Model::children`] for what the children are).
pub(crate) fn children(model: &Model, r: &Ref) -> Vec<Ref> {
    let kids = model.children(r.id).unwrap_or_else(|e| panic!("{e}"));
    kids.into_iter()
        .map(|c| {
            let c = if r.reversed && c.kind() != Kind::Vertex { c.flipped() } else { c };
            match &r.placement {
                Some(t) => c.placed(t),
                None => c,
            }
        })
        .collect()
}

/// Every occurrence of `kind` at or below `root`, with orientation and placement
/// accumulated (see [`Model::refs_below`]).
pub(crate) fn below(model: &Model, root: &Ref, kind: Kind) -> Vec<Ref> {
    model.refs_below(root, kind).unwrap_or_else(|e| panic!("{e}"))
}

/// The points of the vertices at or below `root`, placed.
pub(crate) fn points(model: &Model, root: &Ref) -> Vec<Point> {
    below(model, root, Kind::Vertex).iter().map(|v| point(model, v)).collect()
}

/// A compound of `members`, as a reference.
pub(crate) fn compound(model: &mut Model, members: &[Ref]) -> Result<Ref> {
    Ok(Ref::to(model.add_compound(members)?))
}

/// The loops of a face, outer first, as stored.
pub(crate) fn face_loops(model: &Model, f: FaceId) -> Vec<LoopId> {
    model.face(f).unwrap_or_else(|e| panic!("{e}")).loops().to_vec()
}

/// The boundary edge uses of a face, loop by loop, in order of travel.
pub(crate) fn face_uses(model: &Model, f: FaceId) -> Vec<EdgeUseId> {
    face_loops(model, f)
        .into_iter()
        .flat_map(|l| model.loop_(l).unwrap_or_else(|e| panic!("{e}")).uses().to_vec())
        .collect()
}

/// Each boundary use of the face `f` names, as a reference to its edge turned the way the
/// face, as `f` uses it, travels it (a seam's edge twice, once each way), at `f`'s
/// placement; loop by loop, in order of travel.
pub(crate) fn face_edges(model: &Model, f: &Ref) -> Vec<Ref> {
    face_uses(model, id_of::<FaceId>(f))
        .into_iter()
        .map(|u| use_edge(model, f, u))
        .collect()
}

/// The edge of the use `u` of the face `f` names, turned the way `f` travels it, at `f`'s
/// placement.
pub(crate) fn use_edge(model: &Model, f: &Ref, u: EdgeUseId) -> Ref {
    let x = model.edge_use(u).unwrap_or_else(|e| panic!("{e}"));
    Ref { placement: f.placement, ..Ref::oriented(x.edge(), x.reversed() != f.reversed) }
}

/// Whether, in the parameters of its face's surface, the face's material lies to the right
/// of the use `u` as it runs (its loop travels against the surface's own sense: the use is
/// reversed or the face flipped, not both).
pub(crate) fn runs_right_in_uv(model: &Model, u: EdgeUseId) -> bool {
    let x = model.edge_use(u).unwrap_or_else(|e| panic!("{e}"));
    let flipped = model.edge_use_face(u).ok().flatten().and_then(|f| model.face(f).ok()).is_some_and(|f| f.flipped());
    x.reversed() != flipped
}

/// The 2D curve of an edge use with its parameter range: the stored one or, on a planar face
/// without one, the projection of the edge's 3D curve. `None` if neither is there.
pub(crate) fn effective_curve2(model: &Model, u: EdgeUseId) -> Option<(Curve2, f64, f64)> {
    let x = model.edge_use(u).ok()?;
    if let Some(c) = x.curve2() {
        let (a, b) = model.edge_use_curve2_range(u).ok()?;
        return Some((c.clone(), a, b));
    }
    let face = model.edge_use_face(u).ok()??;
    let surface = model.face(face).ok()?.surface();
    if !matches!(surface, Surface::Plane(_)) {
        return None;
    }
    let edge = model.edge(x.edge()).ok()?;
    let (a, b) = edge.range();
    let curve = crate::geometry::project::analytic_pcurve(edge.curve()?, surface)?;
    Some((curve, a, b))
}

/// The face an edge use bounds, if any.
pub(crate) fn face_of_use(model: &Model, u: EdgeUseId) -> Option<FaceId> {
    model.edge_use_face(u).ok().flatten()
}

/// The uses of edge `e` among the boundary uses of face `f`.
pub(crate) fn uses_of_edge(model: &Model, f: FaceId, e: EdgeId) -> Vec<EdgeUseId> {
    face_uses(model, f).into_iter().filter(|&u| model.edge_use(u).is_ok_and(|x| x.edge() == e)).collect()
}

/// Whether `e` is a seam of face `f`: used by two of its boundary uses, one each way.
pub(crate) fn is_seam(model: &Model, f: FaceId, e: EdgeId) -> bool {
    let uses = uses_of_edge(model, f, e);
    uses.iter().any(|&u| model.edge_use(u).is_ok_and(|x| !x.reversed()))
        && uses.iter().any(|&u| model.edge_use(u).is_ok_and(|x| x.reversed()))
}

/// The id `r` names as an `AnyId` (for keys).
pub(crate) fn key(r: &Ref) -> AnyId {
    r.id
}

/// Every use of an entity of `kind` at or below `root`, once per path that reaches it
/// (an edge between two faces twice, a seam's edge twice on its face), with orientation and
/// placement accumulated along that path, depth first with children in stored order. An
/// entity of `kind` is not entered (nothing of its kind lies below it, but in compounds).
/// [`below`] gives each occurrence once instead.
pub(crate) fn every_use(model: &Model, root: &Ref, kind: Kind) -> Vec<Ref> {
    let mut out = Vec::new();
    let mut stack = vec![*root];
    while let Some(r) = stack.pop() {
        let k = r.kind();
        if k == kind {
            out.push(r);
            if k != Kind::Compound {
                continue;
            }
        }
        if k.can_contain(kind) {
            let kids = children(model, &r);
            stack.extend(kids.into_iter().rev());
        }
    }
    out
}

/// A reference to `id` used as `r` is: its orientation, placement and embedded flag (not
/// the stored reference's attribute slot).
pub(crate) fn retargeted(r: &Ref, id: impl Into<AnyId>) -> Ref {
    let mut out = Ref::oriented(id, r.reversed);
    out.placement = r.placement;
    out.embedded = r.embedded;
    out
}

/// The (u, v) bounds of a face, `(u_min, u_max, v_min, v_max)`: of its boundary's 2D curves
/// (sampled), or without any, its surface's domain.
pub(crate) fn face_uv_bounds(model: &Model, f: FaceId) -> (f64, f64, f64, f64) {
    use crate::geometry::ParametricCurve;
    let mut bounds = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    for u in face_uses(model, f) {
        let Some((c, a, b)) = effective_curve2(model, u) else { continue };
        for i in 0..=32 {
            let p = c.point(a + (b - a) * i as f64 / 32.0);
            bounds = (bounds.0.min(p.x), bounds.1.max(p.x), bounds.2.min(p.y), bounds.3.max(p.y));
        }
    }
    if bounds.0 > bounds.1 {
        if let Ok(face) = model.face(f) {
            return crate::geometry::ParametricSurface::bounds(face.surface());
        }
    }
    bounds
}

/// Adds `shell` to `solid` as one more of its shells (after those it has).
pub(crate) fn add_shell_to(model: &mut Model, solid: &Ref, shell: &Ref) -> Result<()> {
    let s = id_of::<crate::topo::SolidId>(solid);
    let at = model.solid(s)?.shells().len();
    let mut r = Ref::oriented(shell.id, shell.reversed != solid.reversed);
    r.placement = shell.placement;
    model.insert_child(s.into(), at, r)?;
    Ok(())
}

/// A shell of `faces` (each as the reference uses it) as a reference.
pub(crate) fn shell_of(model: &mut Model, faces: &[Ref]) -> Result<Ref> {
    let children: Vec<crate::topo::Child<FaceId>> = faces.iter().map(|f| crate::topo::child(id_of::<FaceId>(f), f.reversed, f.placement)).collect();
    Ok(Ref::to(model.add_shell(&children)?))
}

/// A solid of `shells` (each as the reference uses it) as a reference.
pub(crate) fn solid_of(model: &mut Model, shells: &[Ref]) -> Result<Ref> {
    let children: Vec<crate::topo::Child<crate::topo::ShellId>> = shells.iter().map(|s| crate::topo::child(id_of(s), s.reversed, s.placement)).collect();
    Ok(Ref::to(model.add_solid(&children)?))
}
