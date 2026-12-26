//! The questions the blend code asks of the topology model, answered through the model's
//! public operations: typed ids of references, placed geometry of an occurrence, the edge
//! uses of a face and the faces of a shape that use an edge.

use crate::error::{Error, Result};
use crate::geometry::curve::Curve;
use crate::geometry::curve2::Curve2;
use crate::geometry::surface::Surface;
use crate::geometry::ParametricCurve;
use crate::math::{Point, Transformable};
use crate::topo::{EdgeId, EdgeUseId, FaceId, Kind, LoopId, Model, Ref, TypedId, VertexId};

/// The typed id `r` refers to; an error if it refers to another kind of entity.
pub(crate) fn id_of<I: TypedId>(r: &Ref) -> Result<I> {
    I::from_any(r.id).ok_or_else(|| Error::InvalidInput(format!("expected a {:?}, got a {:?}", I::KIND, r.id.kind())))
}

/// The point of the vertex `v` refers to, moved by `v`'s placement.
pub(crate) fn point_of(model: &Model, v: &Ref) -> Result<Point> {
    let p = model.point(id_of::<VertexId>(v)?)?;
    Ok(match v.placement {
        Some(t) => p.transformed(&t),
        None => p,
    })
}

/// The points where the edge `e` refers to starts and ends, in `e`'s direction of travel
/// and moved by its placement.
pub(crate) fn end_points(model: &Model, e: &Ref) -> Result<(Point, Point)> {
    let (a, b) = model.ends(e)?;
    let (a, b) = (model.point(a)?, model.point(b)?);
    Ok(match e.placement {
        Some(t) => (a.transformed(&t), b.transformed(&t)),
        None => (a, b),
    })
}

/// The 3D curve of the edge `e` refers to, moved by `e`'s placement, with its parameter
/// range (in the edge's own direction, whatever `e`'s); `None` for a degenerate edge.
pub(crate) fn curve_of(model: &Model, e: &Ref) -> Result<Option<(Curve, f64, f64)>> {
    let (curve, (a, b)) = model.curve_and_range(id_of::<EdgeId>(e)?)?;
    Ok(curve.map(|c| {
        let c = match e.placement {
            Some(t) => c.transformed(&t),
            None => c.clone(),
        };
        (c, a, b)
    }))
}

/// The parameter range of the edge `e` refers to.
pub(crate) fn range_of(model: &Model, e: &Ref) -> Result<(f64, f64)> {
    Ok(model.edge(id_of::<EdgeId>(e)?)?.range())
}

/// Whether the edge `e` refers to is degenerate (a point: no 3D curve).
pub(crate) fn is_degenerate(model: &Model, e: &Ref) -> Result<bool> {
    Ok(model.edge(id_of::<EdgeId>(e)?)?.is_degenerate())
}

/// The surface of the face `f` refers to, in the face's own frame (not moved by `f`'s
/// placement).
pub(crate) fn surface_of<'m>(model: &'m Model, f: &Ref) -> Result<&'m Surface> {
    Ok(model.face(id_of::<FaceId>(f)?)?.surface())
}

/// The surface of the face `f` refers to, moved by `f`'s placement.
pub(crate) fn placed_surface(model: &Model, f: &Ref) -> Result<Surface> {
    let s = surface_of(model, f)?;
    Ok(match f.placement {
        Some(t) => s.transformed(&t),
        None => s.clone(),
    })
}

/// The tolerance of the vertex, edge or face `r` refers to.
pub(crate) fn tolerance_of(model: &Model, r: &Ref) -> Result<f64> {
    model.tolerance_of(r.id)?.ok_or_else(|| Error::InvalidInput(format!("a {:?} has no tolerance", r.id.kind())))
}

/// One use of an edge by a face's boundary.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FaceSide {
    /// The edge use.
    pub use_id: EdgeUseId,
    /// The loop it belongs to.
    pub loop_id: LoopId,
    /// The edge, in the direction the face reference runs it (the use's direction, turned
    /// when the face reference is reversed), placed as the face reference is.
    pub edge: Ref,
}

impl FaceSide {
    /// The edge's id.
    pub fn edge_id(&self) -> EdgeId {
        EdgeId::from_any(self.edge.id).expect("an edge use's edge")
    }
}

/// Every edge use of the boundary loops of the face `face` refers to, loop by loop in
/// order of travel. A seam edge is listed twice, once each way.
pub(crate) fn sides_of(model: &Model, face: &Ref) -> Result<Vec<FaceSide>> {
    let f = model.face(id_of::<FaceId>(face)?)?;
    let mut out = Vec::new();
    for &l in f.loops() {
        for &u in model.loop_(l)?.uses() {
            let eu = model.edge_use(u)?;
            let edge = Ref { reversed: eu.reversed() != face.reversed, placement: face.placement, ..Ref::to(eu.edge()) };
            out.push(FaceSide { use_id: u, loop_id: l, edge });
        }
    }
    Ok(out)
}

/// The edge uses of one loop with the edges as `face` runs them (see [`sides_of`]).
pub(crate) fn sides_of_loop(model: &Model, face: &Ref, l: LoopId) -> Result<Vec<FaceSide>> {
    let mut out = Vec::new();
    for &u in model.loop_(l)?.uses() {
        let eu = model.edge_use(u)?;
        let edge = Ref { reversed: eu.reversed() != face.reversed, placement: face.placement, ..Ref::to(eu.edge()) };
        out.push(FaceSide { use_id: u, loop_id: l, edge });
    }
    Ok(out)
}

/// The face occurrences at or below `root` whose boundary uses the edge `edge`, in listing
/// order.
pub(crate) fn faces_using(model: &Model, root: &Ref, edge: EdgeId) -> Result<Vec<Ref>> {
    let mut out = Vec::new();
    for f in model.occurrences(root, Kind::Face)? {
        if uses_edge(model, &f, edge)? {
            out.push(f);
        }
    }
    Ok(out)
}

/// How many times the boundary of the face `face` refers to uses the edge `edge` (2 for a
/// seam).
pub(crate) fn uses_of_edge(model: &Model, face: &Ref, edge: EdgeId) -> Result<usize> {
    let f = model.face(id_of::<FaceId>(face)?)?;
    let mut n = 0;
    for &l in f.loops() {
        for &u in model.loop_(l)?.uses() {
            if model.edge_use(u)?.edge() == edge {
                n += 1;
            }
        }
    }
    Ok(n)
}

/// Whether the boundary of the face `face` refers to uses the edge `edge`.
pub(crate) fn uses_edge(model: &Model, face: &Ref, edge: EdgeId) -> Result<bool> {
    Ok(uses_of_edge(model, face, edge)? > 0)
}

/// The 2D curve of an edge use with the parameter range it is given over. On a plane, a
/// use stored without one gets the exact image of its edge's 3D curve. `None` when there
/// is no curve.
pub(crate) fn curve2_of(model: &Model, u: EdgeUseId) -> Result<Option<(Curve2, f64, f64)>> {
    let eu = model.edge_use(u)?;
    if let Some(c) = eu.curve2() {
        let (a, b) = model.edge_use_curve2_range(u)?;
        return Ok(Some((c.clone(), a, b)));
    }
    let Some(face) = model.edge_use_face(u)? else { return Ok(None) };
    let surface = model.face(face)?.surface();
    if !matches!(surface, Surface::Plane(_)) {
        return Ok(None);
    }
    let edge = model.edge(eu.edge())?;
    let Some(curve) = edge.curve() else { return Ok(None) };
    let (a, b) = edge.range();
    Ok(crate::geometry::project::analytic_pcurve(curve, surface).map(|c| (c, a, b)))
}

/// Sets an edge use's 2D curve together with the parameter range it is given over.
pub(crate) fn set_curve2(model: &mut Model, u: EdgeUseId, curve: Curve2, first: f64, last: f64) -> Result<()> {
    model.set_edge_use_curve2(u, Some(curve))?;
    model.set_edge_use_curve2_range(u, Some((first, last)))?;
    Ok(())
}

/// The box `(u_min, u_max, v_min, v_max)` of a face's boundary in its surface's
/// parameters, from samples of its edge uses' 2D curves; the surface's own bounds when
/// no use has one.
pub(crate) fn uv_bounds(model: &Model, face: FaceId) -> Result<(f64, f64, f64, f64)> {
    const STEPS: usize = 32;
    let mut b = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    for &l in model.face(face)?.loops() {
        for &u in model.loop_(l)?.uses() {
            let Some((c, first, last)) = curve2_of(model, u)? else { continue };
            for i in 0..=STEPS {
                let p = c.point(first + (last - first) * i as f64 / STEPS as f64);
                b = (b.0.min(p.x), b.1.max(p.x), b.2.min(p.y), b.3.max(p.y));
            }
        }
    }
    if b.0 > b.1 {
        return Ok(crate::geometry::ParametricSurface::bounds(model.face(face)?.surface()));
    }
    Ok(b)
}

/// Whether the shell encloses a volume: every edge that is not degenerate is used by its
/// faces as often in one direction as in the other.
pub(crate) fn is_closed_shell(model: &Model, shell: &Ref) -> Result<bool> {
    let mut balance: crate::hashing::FastMap<EdgeId, i64> = Default::default();
    for f in model.occurrences(shell, Kind::Face)? {
        for side in sides_of(model, &f)? {
            let e = side.edge_id();
            if model.edge(e)?.is_degenerate() {
                continue;
            }
            *balance.entry(e).or_default() += if side.edge.reversed { -1 } else { 1 };
        }
    }
    Ok(!balance.is_empty() && balance.values().all(|&c| c == 0))
}
