//! Rounding and bevelling edges of solids: fillets and chamfers.

mod ball;
mod exact;
mod g2_corner;
mod corner2d;
mod runover;
mod sections;
mod setback;
mod setback_g2;
mod tight;
#[cfg(test)]
mod setback_tests;
#[cfg(test)]
mod tight_tests;
#[cfg(test)]
mod seam_tests;

pub use corner2d::{chamfer_2d, fillet_2d, fillet_wire_2d, Corner2d};
pub use sections::{fillet_conic, fillet_conic_edges, fillet_g2, ConicFilletEdge, ConicSection};
pub use setback::fillet_setback;
pub use setback_g2::fillet_setback_g2;

use crate::error::{Error, Result};
use crate::geometry::curve::{Circle, Curve};
use crate::geometry::surface::{Plane, Surface};
use std::f64::consts::TAU;

use crate::geometry::ParametricSurface;
use crate::math::{Axis, BoundingBox, Direction, Frame, Point, Transform, Transformable, Vector};
use crate::topology::{CoEdgeId, EdgeId, Model, NodeId, NodeKind, Orientation, Shape};
use crate::{boolean, make, sweep, tolerance};

/// `shape` with `edges` rounded by a rolling ball of `radius`.
///
/// Supported where the fillet is a cylinder or a torus: straight edges between planes, or
/// between a plane and a cylinder parallel to the edge; circular edges between faces
/// coaxial with them (planes, cylinders, cones, spheres, tori). No two of the edges may
/// share a vertex (no corner blends yet). The fillet is made by cutting away (at a convex
/// edge) or adding (at a concave one) the solid swept by the region between the edge and
/// the ball's arc in the edge's cross-section. A cut runs past the edge's ends so that the
/// faces there trim it; added material stops at them (exact where the end faces are square
/// to the edge). The result is a compound of solids, like a boolean operation's.
///
/// As in OCCT, the rounding runs on along edges continuing an edge tangentially (a
/// rounded outline's lines and arcs): those are filleted too, their tools meeting exactly
/// at the joints.
#[doc(alias = "BRepFilletAPI_MakeFillet")]
pub fn fillet(model: &mut Model, shape: Shape, edges: &[Shape], radius: f64) -> Result<Shape> {
    let pairs: Vec<(Shape, f64)> = edges.iter().map(|&e| (e, radius)).collect();
    fillet_edges(model, shape, &pairs)
}

/// `shape` rounded between two of its faces, `face_a` and `face_b`, that need not share an
/// edge: a ball of `radius` rolls touching both, and what lies outside its path between the
/// two contacts is cut away, faces between the contacts included (a chamfer narrower than
/// the round goes, leaving the sharp edge's round).
///
/// OCCT's rolling ball between faces is `BiTgte_Blend`, built on its offset algorithm's
/// machinery, which kentron has not ported; this is built instead from the run-over fillet's
/// (the ball rolled between the faces as bounded, the wedge beyond its contacts cut away and
/// the lens under its arc kept). Planar faces only for now, meeting at a convex angle: the
/// ball rolls along the line where their planes meet, as far as both faces lie beside it.
/// Refused where the radius is not positive, the faces are the same, or the ball does not fit
/// between them (touching either face past its rim).
#[doc(alias = "BiTgte_Blend")]
pub fn fillet_faces(model: &mut Model, shape: Shape, face_a: Shape, face_b: Shape, radius: f64) -> Result<Shape> {
    runover::fillet_faces(model, shape, face_a, face_b, radius)
}

/// `shape` with its face `middle` replaced by a full round: the arc of the circle touching
/// `middle` and the faces `side_a` and `side_b` either side of it, from one side's contact
/// over the middle to the other's. The sides stay where they are. Between parallel sides `w`
/// apart the round is a half cylinder of radius `w/2`; between sides closing toward the
/// middle, the arc of the circle touching all three.
///
/// OCCT has no such call. It is built from the run-over fillet's machinery, by the round's
/// definition: the wedge from the contacts out over the middle face cut away, and the lens
/// under the arc kept within the solid. Planar faces along one direction only for now (a rib
/// whose circle is the same all along it). Refused where the faces are not three different
/// ones, the middle face does not share an edge with each side, or no circle touches all
/// three within them.
pub fn full_round(model: &mut Model, shape: Shape, side_a: Shape, middle: Shape, side_b: Shape) -> Result<Shape> {
    runover::full_round(model, shape, side_a, middle, side_b)
}

/// [`fillet`] with a radius per edge.
#[doc(alias = "BRepFilletAPI_MakeFillet::Add")]
pub fn fillet_edges(model: &mut Model, shape: Shape, edges: &[(Shape, f64)]) -> Result<Shape> {
    let edges = &sharp(model, shape, edges, |e| e.0)?;
    // (An open shell's free edges, bounding one face, left out, as OCCT leaves them: no
    // fillet runs along them.)
    let edges = &bounded_twice(model, shape, edges)?;
    // An edge where a face meets itself at an angle (a prism of an outline closing at a
    // corner): rounded on a copy with such faces split in two, as at any edge between two
    // faces, the pieces of each merged back after.
    if edges.iter().any(|e| self_meeting_at_angle(model, shape, e.0)) {
        let copy = crate::modify::copy(model, shape, false)?;
        crate::heal::split_closed_faces(model, copy)?;
        // (The pieces of a face each on its surface trimmed to its own range: the fillet's
        // feet on either side then lie on the piece on that side, where on the surface they
        // would be on either at the corner.)
        let faces = model.unique_subshapes(copy, NodeKind::Face);
        let surfaces: Vec<Option<Surface>> = faces.iter().map(|&f| model.surface(f).cloned()).collect();
        let mut bases: Vec<Surface> = Vec::new();
        for (i, &f) in faces.iter().enumerate() {
            let Some(surface) = &surfaces[i] else { continue };
            if surfaces.iter().enumerate().any(|(j, s)| j != i && s.as_ref() == Some(surface)) {
                // (Trimmed only the way the split cut it: the fillet's sections run on past the
                // edge's ends.)
                let (u0, u1, v0, v1) = model.face_uv_bounds(Shape { placement: Transform::IDENTITY, ..f });
                let (su0, su1, sv0, sv1) = surface.bounds();
                let narrower = |a: f64, b: f64, lo: f64, hi: f64| (b - a) < 0.999 * (hi - lo);
                let (u0, u1) = if narrower(u0, u1, su0, su1) { (u0, u1) } else { (su0, su1) };
                let (v0, v1) = if narrower(v0, v1, sv0, sv1) { (v0, v1) } else { (sv0, sv1) };
                let tol = model.tolerance(f);
                model.set_face_surface(f, Surface::Trimmed(crate::geometry::surface::TrimmedSurface::new(surface.clone(), u0, u1, v0, v1)), tol)?;
                if !bases.contains(surface) {
                    bases.push(surface.clone());
                }
            }
        }
        let mut found = Vec::with_capacity(edges.len());
        for &(edge, radius) in edges {
            let (curve, first, last) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }).ok_or_else(|| Error::InvalidInput("a fillet edge without a curve".into()))?;
            let piece = find_edge(model, copy, &curve, first, last).ok_or_else(|| Error::Failed("a fillet edge not found again on its faces split".into()))?;
            found.push((piece, radius));
        }
        let rounded = fillet_edges(model, copy, &found)?;
        // The pieces back on their surface, and merged.
        for f in model.unique_subshapes(rounded, NodeKind::Face) {
            if let Some(Surface::Trimmed(t)) = model.surface(f) {
                if bases.contains(t.basis()) {
                    let (basis, tol) = (t.basis().clone(), model.tolerance(f));
                    model.set_face_surface(f, basis, tol)?;
                }
            }
        }
        let merged = crate::unify::unify_same_domain_with(model, rounded, crate::unify::UnifyOptions { faces: true, edges: false, same_surface_only: true })?;
        // (Then the edges the split cut, once the split's own edges are gone.)
        return crate::unify::unify_same_domain_with(model, merged, crate::unify::UnifyOptions { faces: false, edges: true, same_surface_only: true });
    }
    let reach = edges.iter().map(|e| e.1).fold(0.0, f64::max);
    on_solids(model, shape, reach, |model, shape, found| {
        let edges = remapped(model, shape, edges, |e| e.0, |e, c| Some((c, e.1)), found)?;
        each_solid(model, shape, &edges, |e| e.0, |e, c| Some((c, e.1)), fillet_solid_edges)
    })
}

thread_local! {
    /// Set while [`fillet_all`] or [`fillet_all_on_open_shell`] rounds an offset's parting
    /// edges: there the rounds stand for the offset's distance, the points within it of the
    /// faces before they moved, and two meeting over a concave edge's end meet in a mitre
    /// (each point past the corner lies nearest one of the two edges), not in the torus a
    /// ball rolling in the moved solid sweeps (see [`toric_corners`]).
    static ROUNDING_AN_OFFSET: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// `op` with [`ROUNDING_AN_OFFSET`] set, as it was again after.
fn as_offset_rounds<T>(op: impl FnOnce() -> T) -> T {
    let before = ROUNDING_AN_OFFSET.with(|f| f.replace(true));
    let out = op();
    ROUNDING_AN_OFFSET.with(|f| f.set(before));
    out
}

/// [`fillet`] of all `edges`, those where the faces meet smoothly too (as an offset's
/// parting edges, which may meet so but for rounding), as an offset's rounds: two meeting
/// over a concave edge's end meet in a mitre.
pub(crate) fn fillet_all(model: &mut Model, shape: Shape, edges: &[Shape], radius: f64) -> Result<Shape> {
    let edges: Vec<(Shape, f64)> = edges.iter().map(|&e| (e, radius)).collect();
    as_offset_rounds(|| {
        on_solids(model, shape, radius, |model, shape, found| {
            let edges = remapped(model, shape, &edges, |e| e.0, |e, c| Some((c, e.1)), found)?;
            each_solid(model, shape, &edges, |e| e.0, |e, c| Some((c, e.1)), fillet_solid_edges)
        })
    })
}

/// [`fillet_all`] on an open shell (alone) as the solid it bounds with its offset back by twice
/// `radius` and walls between the two's free edges, the faces of the offset and the walls then
/// left out (see [`on_solids`]): the rounds made on the shell's side and ending at its free
/// edges, with no faces of their own there (the tools' ends merged into the walls). (Cut by
/// their tools as it is, the open shell keeps what lies inside them at its free edges and
/// corners: the tools' faces there, past the rounds' ends.)
pub(crate) fn fillet_all_on_open_shell(model: &mut Model, shell: Shape, edges: &[Shape], radius: f64) -> Result<Shape> {
    let edges: Vec<(Shape, f64)> = edges.iter().map(|&e| (e, radius)).collect();
    as_offset_rounds(|| {
        on_open_shell(model, shell, 2.0 * radius, |model, shape, found| {
            let edges = remapped(model, shape, &edges, |e| e.0, |e, c| Some((c, e.1)), found)?;
            each_solid(model, shape, &edges, |e| e.0, |e, c| Some((c, e.1)), fillet_solid_edges)
        })
    })
}

/// `op` on each solid of `shape` with the edges of `edges` it has (by node and placement:
/// one solid placed twice has the same edges twice, each pair apart), the solids without
/// any left as they are; `op` on `shape` itself where it has one solid, or more than solids.
fn each_solid<T: Copy>(model: &mut Model, shape: Shape, edges: &[T], edge: impl Fn(&T) -> Shape, with_edge: impl Fn(&T, Shape) -> Option<T>, op: impl Fn(&mut Model, Shape, &[T]) -> Result<Shape>) -> Result<Shape> {
    // Edges placed apart from the shape (in a placed solid of a compound, or a placed face of
    // a solid) are rounded on a copy with the placements applied, where all are as the
    // copy is: nowhere (where each can be taken onto the copy).
    let placement = shape.placement;
    if edges.iter().any(|e| edge(e).placement != placement) {
        let wanted: Vec<Shape> = edges.iter().map(&edge).collect();
        let (copy, copies) = crate::modify::copy_unplaced(model, shape, &wanted)?;
        let moved: Option<Vec<T>> = edges.iter().zip(copies).map(|(e, c)| with_edge(e, c)).collect();
        if let Some(moved) = moved {
            return each_solid(model, copy, &moved, edge, with_edge, op);
        }
    }
    let solids: Vec<Shape> = model.explore(shape, NodeKind::Solid).collect();
    let shells_in = |model: &Model, s: Shape| model.explore(s, NodeKind::Shell).count();
    let only_solids = shells_in(model, shape) == solids.iter().map(|&s| shells_in(model, s)).sum::<usize>();
    if solids.len() < 2 || !only_solids {
        return op(model, shape, edges);
    }
    let mut pieces = Vec::new();
    for &solid in &solids {
        let own: Vec<Shape> = model.explore(solid, NodeKind::Edge).collect();
        let mine: Vec<T> = edges.iter().copied().filter(|e| own.iter().any(|o| o.is_same(&edge(e)))).collect();
        if mine.is_empty() {
            pieces.push(solid);
        } else {
            let done = op(model, solid, &mine)?;
            pieces.extend(model.explore(done, NodeKind::Solid));
        }
    }
    let out = model.new_empty(NodeKind::Compound);
    for piece in pieces {
        model.add(out, piece)?;
    }
    Ok(out)
}

/// Whether the faces at `edge` (of `shape`) meet smoothly there: a seam (a face meeting
/// itself), or two faces tangent along it. As OCCT, such edges are left out of fillets and
/// chamfers (there is no corner to round).
pub(crate) fn smooth(model: &Model, shape: Shape, edge: Shape) -> bool {
    use crate::geometry::ParametricCurve;
    let mut uses: Vec<NodeId> = Vec::new();
    for face in model.explore(shape, NodeKind::Face) {
        for e in model.explore(face, NodeKind::Edge) {
            if e.node == edge.node {
                uses.push(face.node);
            }
        }
    }
    match uses[..] {
        // (A face meeting itself: smooth where its normals on the edge's two sides agree, as
        // across a seam; not where it closes at a corner, as a prism of an outline ending
        // where it began at an angle.)
        [a, b] if a == b => edge_normals(model, shape, edge).is_none_or(|pairs| pairs.iter().all(|(n, m)| n.dot(*m).abs() >= 1.0 - tolerance::ANGULAR.sqrt())),
        // (By the faces' pcurves where both have them: faces on one surface, as a face split
        // in two, meet at an angle where the surface's own point there is ambiguous.)
        [_, _] if edge_normals(model, shape, edge).is_some() => {
            edge_normals(model, shape, edge).is_some_and(|pairs| pairs.iter().all(|(n, m)| n.dot(*m).abs() >= 1.0 - tolerance::ANGULAR.sqrt()))
        }
        [a, b] => {
            let Some((curve, first, last)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }) else { return false };
            [0.2, 0.5, 0.8].iter().all(|&s| {
                let p = curve.point(first + (last - first) * s);
                match (normal_at(model, shape, a, p), normal_at(model, shape, b, p)) {
                    (Some(n), Some(m)) => n.dot(m).abs() >= 1.0 - tolerance::ANGULAR.sqrt(),
                    _ => false,
                }
            })
        }
        // (More than two: where all are tangent there, a pinch between surfaces touching
        // along it, as two round holes side by side: OCCT leaves it as it is.)
        ref more if more.len() > 2 => {
            let Some((curve, first, last)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }) else { return false };
            [0.2, 0.5, 0.8].iter().all(|&s| {
                let p = curve.point(first + (last - first) * s);
                let normals: Option<Vec<Vector>> = more.iter().map(|&f| normal_at(model, shape, f, p)).collect();
                normals.is_some_and(|ns| ns.iter().all(|n| n.dot(ns[0]).abs() >= 1.0 - tolerance::ANGULAR.sqrt()))
            })
        }
        _ => false,
    }
}

/// The unit normals of the faces of `shape` on `edge`'s two sides (of one face on both
/// where it uses the edge twice), by the pcurves of its two uses, at points along it; `None`
/// where they cannot be found (not two uses, a use without a pcurve).
fn edge_normals(model: &Model, shape: Shape, edge: Shape) -> Option<Vec<(Vector, Vector)>> {
    use crate::geometry::ParametricCurve;
    let mut uses = Vec::new();
    for face in model.explore(shape, NodeKind::Face) {
        for wire in model.children(face) {
            for coedge in model.children(wire) {
                let id = CoEdgeId::try_from(coedge.node).ok()?;
                if NodeId::from(model[id].edge) == edge.node {
                    uses.push((face, model.effective_pcurve(id)?));
                }
            }
        }
    }
    let [(f, (p, a0, a1)), (g, (q, b0, b1))] = <[_; 2]>::try_from(uses).ok()?;
    let normal = |face: Shape, uv: crate::math::Point2| {
        let surface = model.surface(face)?.transformed(&face.placement);
        let (_, du, dv) = surface.d1(uv.x, uv.y);
        let n = du.cross(dv);
        (n.length() > 1e-300).then(|| n.normalized())
    };
    [0.2, 0.5, 0.8]
        .iter()
        .map(|&s| Some((normal(f, p.point(a0 + (a1 - a0) * s))?, normal(g, q.point(b0 + (b1 - b0) * s))?)))
        .collect()
}

/// Whether a face of `shape` uses `edge` twice, meeting itself there at an angle.
fn self_meeting_at_angle(model: &Model, shape: Shape, edge: Shape) -> bool {
    let faces: Vec<NodeId> = model
        .explore(shape, NodeKind::Face)
        .flat_map(|f| model.explore(f, NodeKind::Edge).filter(move |e| e.node == edge.node).map(move |_| f.node).collect::<Vec<_>>())
        .collect();
    matches!(faces[..], [a, b] if a == b) && !smooth(model, shape, edge)
}

/// `edges` less the free edges of `shape` (each bounding one face only); an error if that
/// leaves none.
fn bounded_twice(model: &Model, shape: Shape, edges: &[(Shape, f64)]) -> Result<Vec<(Shape, f64)>> {
    // (Faces using each, in one pass over the faces.)
    let mut uses: std::collections::HashMap<NodeId, usize> = edges.iter().map(|e| (e.0.node, 0)).collect();
    for f in model.unique_subshapes(shape, NodeKind::Face) {
        let mut seen: Vec<NodeId> = model.explore(f, NodeKind::Edge).map(|e| e.node).filter(|n| uses.contains_key(n)).collect();
        seen.sort_unstable();
        seen.dedup();
        for n in seen {
            *uses.get_mut(&n).expect("an edge") += 1;
        }
    }
    let kept: Vec<(Shape, f64)> = edges.iter().copied().filter(|e| uses[&e.0.node] != 1).collect();
    if kept.is_empty() && !edges.is_empty() {
        return Err(Error::InvalidInput("a fillet edge must bound two faces, it bounds 1".into()));
    }
    Ok(kept)
}

/// `edges` less those where the faces meet smoothly; an error if that leaves none.
fn sharp<T: Copy>(model: &Model, shape: Shape, edges: &[T], edge: impl Fn(&T) -> Shape) -> Result<Vec<T>> {
    if let Some(e) = edges.iter().map(&edge).find(|&e| touches_itself_along(model, shape, e)) {
        use crate::geometry::ParametricCurve;
        let (curve, first, last) = model.edge_curve(Shape { orientation: Orientation::Forward, ..e }).ok_or_else(|| Error::InvalidInput("an edge without a curve".into()))?;
        let at = curve.point(0.5 * (first + last));
        return Err(Error::InvalidInput(format!("the solid touches itself along the edge at {at:?}: no blend runs along it")));
    }
    let kept: Vec<T> = edges.iter().copied().filter(|e| !smooth(model, shape, edge(e))).collect();
    if kept.is_empty() && !edges.is_empty() {
        return Err(Error::InvalidInput("the faces at a fillet edge are tangent".into()));
    }
    Ok(kept)
}

/// Whether another edge of `shape` runs along `edge`, between the same ends: the solid touches
/// itself there (two cubes sharing only an edge, each stored with its own), and the edge
/// bounds four faces, two of each part, with no one corner between two faces to blend.
fn touches_itself_along(model: &Model, shape: Shape, edge: Shape) -> bool {
    use crate::geometry::ParametricCurve;
    let ends = |e: Shape| {
        model.edge_curve(Shape { orientation: Orientation::Forward, ..e }).map(|(curve, first, last)| {
            let (a, m, b) = (curve.point(first), curve.point(0.5 * (first + last)), curve.point(last));
            (curve, first, last, a, m, b)
        })
    };
    let Some((curve, first, last, a, m, b)) = ends(edge) else { return false };
    if a.distance(m) <= tolerance::LINEAR {
        return false;
    }
    let near = |p: Point, q: Point| p.distance(q) <= tolerance::LINEAR;
    model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|o| o.node != edge.node).any(|other| {
        let Some((oc, of, ol, oa, om, ob)) = ends(other) else { return false };
        ((near(a, oa) && near(b, ob)) || (near(a, ob) && near(b, oa)))
            && crate::geometry::extrema::nearest_on_curve(m, &oc, of, ol).distance <= tolerance::LINEAR
            && crate::geometry::extrema::nearest_on_curve(om, &curve, first, last).distance <= tolerance::LINEAR
    })
}

/// [`fillet_edges`] of a shape with solids.
fn fillet_solid_edges(model: &mut Model, shape: Shape, edges: &[(Shape, f64)]) -> Result<Shape> {
    for &(edge, radius) in edges {
        if let Some(corner) = Corner::of(model, shape, edge, false)? {
            if ball_cannot_fit(model, shape, &corner, &|_| radius)? {
                return Err(Error::InvalidInput(format!("a fillet of radius {radius} does not fit between the faces at its edge")));
            }
        }
    }
    // (Edges ending on fillets made before, as a pocket's rim rounded one edge at a time:
    // those fillets undone and made again with the edges, meeting them as OCCT's do.)
    let found = with_earlier_fillets(model, shape, edges, false)?;
    let plain = fillet_solid_edges_once(model, shape, edges);
    // (Where rounding the edges alone fails, those the rounding runs on along undone too and
    // made again with the edges. Not first: in the public CadQuery scripts rounding alone
    // there succeeded every time (147 roundings, lattices' and gridfinity bins'), at about
    // two thirds of the time; only OCCT's blend complex F2 fails so, after 4 s.)
    let found = match found {
        None if plain.is_ok() => return plain,
        None => with_earlier_fillets(model, shape, edges, true)?,
        found => found,
    };
    let Some((restored, together, core, radii)) = found else { return plain };
    // (The fillets meeting otherwise differ only about the corners where they meet, by less
    // than the cube of their radii there: more would be material put back and not taken
    // away again.)
    let near = |model: &Model, rounded: Shape| match &plain {
        Ok(p) => (volume_of(model, rounded) - volume_of(model, *p)).abs() <= radii.iter().map(|r| 0.5 * r * r * r).sum::<f64>(),
        Err(_) => true,
    };
    // (The half of each fillet left and its half made again, on one cylinder, one face.
    // Failing with the edges continuing the given ones, without them.)
    for edges in [&together[..], &together[..core]] {
        let r = fillet_solid_edges_once(model, restored, edges).and_then(|r| crate::unify::unify_same_domain(model, r));
            if let Ok(rounded) = r {
            if crate::validity::check(model, rounded).is_valid() && near(model, rounded) {
                return Ok(rounded);
            }
        }
    }
    plain
}

/// Where a straight edge to round (or one continuing it tangentially) ends on the cylinder
/// of an earlier fillet of about its radius, convex or concave as it is, the fillet of a
/// straight edge between planes, one of them the edge's own face (a pocket's rim or floor
/// rounded one edge at a time): `shape` with that fillet undone over its half towards the
/// edge (the material it took away put back, or what it added taken away), `edges` with the
/// sharp edges so made back (the first `core` of them; then those continuing them as they
/// ran on before), and those fillets' radii. With `along_too`, also the fillets the edges'
/// rounding runs on along. Rounded together, the fillets meet as at once, as OCCT's do; one
/// rounded after the other, the later would run on square into the earlier's cylinder.
#[allow(clippy::type_complexity)]
fn with_earlier_fillets(model: &mut Model, shape: Shape, edges: &[(Shape, f64)], along_too: bool) -> Result<Option<(Shape, Vec<(Shape, f64)>, usize, Vec<f64>)>> {
    use crate::geometry::ParametricCurve;
    let faces: Vec<Shape> = model.explore(shape, NodeKind::Face).collect();
    let mut by_edge: std::collections::HashMap<NodeId, Vec<usize>> = std::collections::HashMap::new();
    let mut by_vertex: std::collections::HashMap<NodeId, Vec<usize>> = std::collections::HashMap::new();
    for (i, f) in faces.iter().enumerate() {
        for (kind, by) in [(NodeKind::Edge, &mut by_edge), (NodeKind::Vertex, &mut by_vertex)] {
            for s in model.unique_subshapes(*f, kind) {
                let at = by.entry(s.node).or_default();
                if !at.contains(&i) {
                    at.push(i);
                }
            }
        }
    }
    // The outward normal of face `i` at `p` (on it).
    let normal = |model: &Model, i: usize, p: Point| -> Option<Vector> {
        let face = faces[i];
        let surface = untrimmed(model.surface(face)?).transformed(&face.placement);
        let (u, v) = surface.parameters(p)?;
        let (_, du, dv) = surface.d1(u, v);
        Some(du.cross(dv).normalized() * if face.orientation == Orientation::Reversed { -1.0 } else { 1.0 })
    };
    let is_plane = |model: &Model, i: usize| matches!(model.surface(faces[i]).map(untrimmed), Some(Surface::Plane(_)));
    // A fillet's cylinder of about `radius`, convex (its normals away from its axis) as
    // `convex` says or concave: its axis and its own radius.
    let fillet_cylinder = |model: &Model, i: usize, radius: f64, convex: bool| -> Option<(Axis, f64)> {
        let Some(Surface::Cylinder(c)) = model.surface(faces[i]).map(untrimmed) else { return None };
        if (c.radius() - radius).abs() > 0.05 * radius || faces[i].placement != Transform::IDENTITY {
            return None;
        }
        let axis = surface_axis(&Surface::Cylinder(c.clone()));
        let p = model.point(model.explore(faces[i], NodeKind::Vertex).next()?);
        let n = normal(model, i, p)?;
        ((n.dot(p - foot(axis, p)) > 0.0) == convex).then_some((axis, c.radius()))
    };
    // The earlier fillets the edges end on (or the edges continuing them tangentially).
    let mut found: Vec<(usize, Axis, f64, Point, bool)> = Vec::new();
    let chain = tangent_chains(model, shape, edges, 0.0);
    for &(edge, radius) in &chain {
        let Some(line) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }).and_then(|c| line_of(&c.0)) else { continue };
        let Some(own) = by_edge.get(&edge.node) else { continue };
        if own.len() != 2 || !own.iter().all(|&i| is_plane(model, i)) {
            continue;
        }
        let Some(convex) = Corner::of(model, shape, edge, true)?.map(|c| c.convex) else { continue };
        let (a, b) = model.edge_vertices(edge);
        for vertex in [a, b] {
            let p = model.point(vertex);
            // (Faces of no area there, slivers left by earlier steps, aside.)
            let others: Vec<usize> = by_vertex
                .get(&vertex.node)
                .into_iter()
                .flatten()
                .copied()
                .filter(|i| !own.contains(i) && crate::properties::area(model, faces[*i]).mass > tolerance::LINEAR * radius)
                .collect();
            let [f] = others[..] else { continue };
            let Some((axis, own_radius)) = fillet_cylinder(model, f, radius, convex) else { continue };
            if Vector::from(axis.direction).cross(Vector::from(line.direction)).length() <= tolerance::ANGULAR {
                continue;
            }
            // (Not where the edges run on along its own: the rounding carries on round it.)
            if !along_too && chain.iter().any(|c| by_edge.get(&c.0.node).is_some_and(|at| at.contains(&f))) {
                continue;
            }
            // (Tangent to one of the edge's faces.)
            if !own.iter().any(|&i| model.unique_subshapes(faces[i], NodeKind::Edge).iter().any(|e| by_edge.get(&e.node).is_some_and(|at| at.contains(&f)))) {
                continue;
            }
            if !found.iter().any(|g| g.0 == f) {
                found.push((f, axis, own_radius, p, convex));
            }
        }
    }
    if found.is_empty() {
        return Ok(None);
    }
    // Each fillet's material put back over its half towards the edge: the prism between its
    // planes and its cylinder, cut to the plane of that end and to the plane square to it
    // halfway. (The other half stays as it is, meeting the fillet made again on the same
    // cylinder, its other end as it was.)
    let mut restored = shape;
    let mut sharp_edges = Vec::new();
    let mut added = 0.0;
    for &(f, axis, radius, meeting, convex) in &found {
        // (A convex fillet's axis lies within the material, behind its planes; a concave
        // one's in front of them.)
        let side = if convex { 1.0 } else { -1.0 };
        let d = Vector::from(axis.direction);
        let mut planes: Vec<Vector> = Vec::new();
        let mut ends: Vec<(Point, Vector)> = Vec::new();
        let mut ends_at: Vec<Point> = Vec::new();
        for e in model.unique_subshapes(faces[f], NodeKind::Edge) {
            let Some((curve, a, b)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..e }) else { return Ok(None) };
            let along = line_of(&curve).is_some_and(|l| Vector::from(l.direction).cross(d).length() <= tolerance::ANGULAR);
            if along {
                let Some(&g) = by_edge.get(&e.node).and_then(|at| at.iter().find(|&&g| g != f)) else { return Ok(None) };
                let q = curve.point(0.5 * (a + b));
                if !is_plane(model, g) {
                    return Ok(None);
                }
                let Some(n) = normal(model, g, q) else { return Ok(None) };
                if n.dot(d).abs() > tolerance::ANGULAR || (foot(axis, q).distance(q) - radius).abs() > 1e-7 * radius.max(1.0) {
                    return Ok(None);
                }
                planes.push(n);
            } else {
                // (An end.)
                for k in 0..=8 {
                    ends_at.push(curve.point(a + (b - a) * k as f64 / 8.0));
                }
            }
        }
        let [n1, n2] = planes[..] else { return Ok(None) };
        // The fillet's extent along its axis.
        let ts: Vec<f64> = model.explore(faces[f], NodeKind::Vertex).map(|v| (model.point(v) - axis.origin).dot(d)).collect();
        let (t0, t1) = ts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &t| (lo.min(t), hi.max(t)));
        // Its end towards the edge a plane curve (of one edge or several): its plane. (The
        // other half is left as it is, the other end with it.)
        let near = (meeting - axis.origin).dot(d) > 0.5 * (t0 + t1);
        {
            let side = near;
            let at: Vec<Point> = ends_at.iter().copied().filter(|p| ((*p - axis.origin).dot(d) > 0.5 * (t0 + t1)) == side).collect();
            let Some(&p0) = at.first() else { return Ok(None) };
            let far = |from: &dyn Fn(Point) -> f64| at.iter().copied().max_by(|x, y| from(*x).total_cmp(&from(*y))).expect("points");
            let p1 = far(&|p| p.distance(p0));
            let u = (p1 - p0).normalized();
            let p2 = far(&|p| ((p - p0) - u * (p - p0).dot(u)).length());
            let m = u.cross(p2 - p0);
            if !(m.length() > 1e-9 * radius) {
                return Ok(None);
            }
            let m = m.normalized();
            if at.iter().any(|p| (*p - p0).dot(m).abs() > 1e-6 * radius.max(1.0)) {
                return Ok(None);
            }
            ends.push((p0, m));
        }
        let mid = axis.origin + d * (0.5 * (t0 + t1));
        let towards = if (meeting - mid).dot(d) > 0.0 { d } else { -d };
        ends.push((mid, towards));
        let c = n1.dot(n2);
        let corner = (n1 + n2) * (side * radius);
        let at = |t: f64| axis.origin + d * t;
        let start = t0 - 2.0 * radius;
        let kite = [at(start) + corner * (1.0 / (1.0 + c)), at(start) + n1 * (side * radius), at(start), at(start) + n2 * (side * radius)];
        let sides: Vec<Shape> = (0..4).map(|i| make::edge_between(model, kite[i], kite[(i + 1) % 4])).collect::<Result<_>>()?;
        let wire = make::wire(model, &sides)?;
        let section = make::planar_face(model, wire)?;
        let length = t1 - t0 + 4.0 * radius;
        let prism = sweep::extrude(model, section, d * length)?.shape;
        let cylinder = crate::primitives::Cylinder::new(radius, length).with_frame(Frame::new(at(start), axis.direction, Direction::from_vector(perpendicular(d)))).build(model)?;
        let mut back = boolean::difference(model, prism, cylinder)?;
        let middle = mid + towards * (0.25 * (t1 - t0));
        for &(p, m) in &ends {
            let m = if m.dot(middle - p) > 0.0 { m } else { -m };
            back = mitred_tool(model, back, &[Some((p, m)), None])?;
        }
        added += side * volume_of(model, back);
        restored = if convex { boolean::union(model, restored, back)? } else { boolean::difference(model, restored, back)? };
        let sharp = Curve::Line(crate::geometry::curve::Line { origin: at(0.0) + corner * (1.0 / (1.0 + c)), direction: axis.direction });
        sharp_edges.push((sharp, t0 - 2.0 * radius, t1 + 2.0 * radius, radius));
    }
    let before = volume_of(model, shape);
    if (volume_of(model, restored) - before - added).abs() > 1e-7 * before.abs().max(1.0) {
        return Ok(None);
    }
    let restored = crate::unify::unify_same_domain(model, restored)?;
    let mut together: Vec<(Shape, f64)> = Vec::with_capacity(edges.len() + sharp_edges.len());
    // (An edge run on where it met a fillet put back: sought as far again as the fillets
    // reached past its ends.)
    let reach = found.iter().map(|f| 2.0 * f.2).fold(0.0, f64::max);
    for &(edge, radius) in edges {
        let Some((curve, a, b)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }) else { return Ok(None) };
        let length = curve.point(a).distance(curve.point(0.5 * (a + b))) + curve.point(0.5 * (a + b)).distance(curve.point(b));
        let past = if length > 0.0 { reach * (b - a) / length } else { 0.0 };
        let Some(found) = find_edge(model, restored, &curve, a - past, b + past) else { return Ok(None) };
        together.push((found, radius));
    }
    for (curve, a, b, radius) in sharp_edges {
        let Some(found) = find_edge(model, restored, &curve, a, b) else { return Ok(None) };
        if !together.iter().any(|e| e.0.node == found.node) {
            together.push((found, radius));
        }
    }
    let core = together.len();
    // (And the edges continuing them tangentially as they were, straight or circular: the
    // sharp edges put back break the run of those beyond them.)
    for (edge, radius) in chain {
        let Some((curve, a, b)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }) else { continue };
        let length = curve.point(a).distance(curve.point(0.5 * (a + b))) + curve.point(0.5 * (a + b)).distance(curve.point(b));
        let past = if length > 0.0 { reach * (b - a) / length } else { 0.0 };
        if let Some(found) = find_edge(model, restored, &curve, a - past, b + past) {
            if !together.iter().any(|e| e.0.node == found.node) && !smooth(model, restored, found) && Corner::of(model, restored, found, true)?.is_some() {
                together.push((found, radius));
            }
        }
    }
    let radii = found.iter().map(|f| f.2).collect();
    Ok(Some((restored, together, core, radii)))
}

/// The line `curve` lies on, if it is one (or a piece of one).
fn line_of(curve: &Curve) -> Option<crate::geometry::curve::Line> {
    match curve {
        Curve::Line(l) => Some(l.clone()),
        Curve::Trimmed(t) => line_of(t.basis()),
        _ => None,
    }
}

/// [`fillet_solid_edges`] of the edges as they are.
fn fillet_solid_edges_once(model: &mut Model, shape: Shape, edges: &[(Shape, f64)]) -> Result<Shape> {
    let before: std::collections::HashSet<NodeId> = model.unique_subshapes(shape, NodeKind::Face).into_iter().map(|f| f.node).collect();
    let before_edges: std::collections::HashSet<NodeId> = model.unique_subshapes(shape, NodeKind::Edge).into_iter().map(|e| e.node).collect();
    let rounded = fillet_solid_edges_inner(model, shape, edges)?;
    made_exact(model, rounded, &before, &before_edges);
    Ok(rounded)
}

/// The rolled fillets of `rounded` (its faces not among `before`) that are cylinders, tori
/// or spheres made so (as OCCT's are), where that leaves the solid as sound as they found
/// it.
fn made_exact(model: &mut Model, rounded: Shape, before: &std::collections::HashSet<NodeId>, before_edges: &std::collections::HashSet<NodeId>) {
    // (Nor changing what they enclose more than their surfaces moved, within the faces'
    // tolerance: a face turned the wrong way round would.)
    // (Measured only where some are: made, measured, undone, measured as rolled, and made
    // again if they pass.)
    let done = exact::exact_faces(model, rounded, before, before_edges);
    if !done.is_empty() {
        let (exact_faults, exact_volume) = (fault_kinds(model, rounded), volume_of(model, rounded));
        exact::undo(model, done);
        let faults = fault_kinds(model, rounded);
        let (volume, area) = (volume_of(model, rounded), crate::properties::area(model, rounded).mass);
        let moved = (exact_volume - volume).abs();
        if exact_faults.is_subset(&faults) && moved <= 1e-6 * volume.abs().max(1.0) + 1e-5 * area {
            exact::exact_faces(model, rounded, before, before_edges);
        }
    }
}

/// [`fillet_solid_edges`] with the fillets as they are rolled.
fn fillet_solid_edges_inner(model: &mut Model, shape: Shape, edges: &[(Shape, f64)]) -> Result<Shape> {
    // Where three of the edges meet at a vertex, one convex and two concave or one concave
    // and two convex, the odd one rounded first: the other two then go on into each other
    // smoothly round its fillet's end, as OCCT rounds them (by a torus round a straight
    // fillet's end).
    // (Rounded at once, where that was tried first: what is returned if staging fails too,
    // not made again.)
    // Where three convex edges of radii not all the same meet at a corner, the pivot's
    // fillet first, then the other two with the corner blend between them (OCCT's
    // three-fillet corner).
    if let Some(stages) = unequal_corner_stages(model, shape, edges) {
        let before = fault_kinds(model, shape);
        if let Ok(rounded) = unequal_corners_staged(model, shape, &stages).and_then(|r| sound(model, &before, r)) {
            return Ok(rounded);
        }
    }
    let mut at_once: Option<Result<Shape>> = None;
    if let Some((first, then, probed)) = mixed_corner_stages(model, shape, edges) {
        let before = fault_kinds(model, shape);
        // (Where an edge's turn was told only by probing the material beside it (a free-form
        // edge's), rounded at once first, as such corners were before: staged only where that
        // splits the solid, fails or leaves it unsound.)
        if probed {
            let solids = |model: &Model, s: Shape| model.explore(s, NodeKind::Solid).count();
            let count = solids(model, shape);
            let rounded = fillet_solid_edges_unstaged(model, shape, edges);
            if let Ok(sound) = rounded.clone().and_then(|r| sound(model, &before, r)) {
                if solids(model, sound) <= count {
                    return Ok(sound);
                }
            }
            at_once = Some(rounded);
        }
        // (A saddle's fillets rolled in the first stage made cylinders, tori or spheres where
        // they are: the fillets after meet them as they would OCCT's.)
        let saddled = !saddle_edges(model, &first.iter().map(|&(e, _)| (e, edge_turn(model, shape, e))).collect::<Vec<_>>()).is_empty();
        let (before_faces, before_edges) = if saddled {
            (model.unique_subshapes(shape, NodeKind::Face).into_iter().map(|f| f.node).collect(), model.unique_subshapes(shape, NodeKind::Edge).into_iter().map(|e| e.node).collect())
        } else {
            Default::default()
        };
        let staged = fillet_solid_edges_unstaged(model, shape, &first).map(|rounded| {
            if saddled {
                made_exact(model, rounded, &before_faces, &before_edges);
            }
            rounded
        }).and_then(|rounded| {
            // (The first fillets' tools end on faces they leave split where they meet them,
            // as on a hole's wall: one face again, for the others to go on along the edges
            // the first fillets left.)
            let rounded = crate::unify::unify_same_domain(model, rounded)?;
            let mut found = Vec::with_capacity(then.len());
            for (curve, a, b, radius) in &then {
                let edge = find_edge(model, rounded, curve, *a, *b).ok_or_else(|| Error::Failed("a filleted edge was lost by another fillet".into()))?;
                found.push((edge, *radius));
            }
            // (Not carried on, round the first fillets' ends, onto edges of the solid not to be
            // rounded: a pocket's floor edges beside rounded corners stay sharp.)
            let chosen: Vec<NodeId> = tangent_chains(model, shape, edges, 0.0).iter().map(|e| e.0.node).collect();
            let sharp: Vec<(Curve, f64, f64)> = model
                .unique_subshapes(shape, NodeKind::Edge)
                .into_iter()
                .filter(|e| !chosen.contains(&e.node))
                .filter_map(|e| model.edge_curve(Shape { orientation: Orientation::Forward, ..e }))
                .collect();
            fillet_solid_edges_keeping(model, rounded, &found, &sharp)
        });
        if let Ok(rounded) = staged.and_then(|r| sound(model, &before, r)) {
            return Ok(rounded);
        }
    }
    at_once.unwrap_or_else(|| fillet_solid_edges_unstaged(model, shape, edges))
}

/// Which way `edge` of `shape` turns (convex or concave), from its curve (a trimmed one's
/// basis too, as a chamfer's), else from the material beside it; `None` where that cannot
/// be told.
fn edge_turn(model: &Model, shape: Shape, edge: Shape) -> Option<bool> {
    Corner::of(model, shape, edge, false).ok().flatten().or_else(|| Corner::of(model, shape, edge, true).ok().flatten()).map(|c| c.convex).or_else(|| turns_convex(model, shape, edge))
}

/// The indices of the edges (each with the way it turns: convex, concave or not known) that
/// meet at saddles: vertices where two convex edges or more and as many concave ones meet.
fn saddle_edges(model: &Model, edges: &[(Shape, Option<bool>)]) -> Vec<usize> {
    let mut at: Vec<(NodeId, [usize; 2], Vec<usize>)> = Vec::new();
    for (i, &(edge, convex)) in edges.iter().enumerate() {
        let (Some(convex), (a, b)) = (convex, model.edge_vertices(edge)) else { continue };
        if a.node == b.node {
            continue;
        }
        for v in [a.node, b.node] {
            let k = match at.iter().position(|(w, _, _)| *w == v) {
                Some(k) => k,
                None => {
                    at.push((v, [0, 0], Vec::new()));
                    at.len() - 1
                }
            };
            at[k].1[usize::from(!convex)] += 1;
            at[k].2.push(i);
        }
    }
    let mut found: Vec<usize> = at.into_iter().filter(|(_, [convex, concave], _)| *convex >= 2 && *concave >= 2).flat_map(|(_, _, here)| here).collect();
    found.sort_unstable();
    found.dedup();
    found
}

/// The edges (with the edges going on from them tangentially) to round first and those to
/// round after, found again by their curves and ranges, where three meet at a vertex with
/// one of them convex and the others concave, or the other way round ([`fillet_solid_edges`]);
/// `None` where there is no such vertex, or an edge rounded first at one would be rounded
/// after at another.
#[allow(clippy::type_complexity)]
fn mixed_corner_stages(model: &Model, shape: Shape, edges: &[(Shape, f64)]) -> Option<(Vec<(Shape, f64)>, Vec<(Curve, f64, f64, f64)>, bool)> {
    let edges = tangent_chains(model, shape, edges, 0.0);
    // (Which way each turns, from its curve: a trimmed one's basis too, as a chamfer's.)
    // (Else, as a B-spline edge between a plane and a torus, from the material beside it.)
    let of_corner: Vec<Option<bool>> = edges.iter().map(|&(e, _)| Corner::of(model, shape, e, false).ok().flatten().or_else(|| Corner::of(model, shape, e, true).ok().flatten()).map(|c| c.convex)).collect();
    let convex: Vec<Option<bool>> = edges.iter().zip(&of_corner).map(|(&(e, _), c)| c.or_else(|| turns_convex(model, shape, e))).collect();
    let mut at: Vec<(NodeId, Vec<usize>)> = Vec::new();
    for (i, &(edge, _)) in edges.iter().enumerate() {
        let (a, b) = model.edge_vertices(edge);
        if a.node == b.node {
            continue;
        }
        for v in [a.node, b.node] {
            match at.iter_mut().find(|(w, _)| *w == v) {
                Some((_, here)) => here.push(i),
                None => at.push((v, vec![i])),
            }
        }
    }
    let (mut odd, mut paired) = (Vec::new(), Vec::new());
    for (_, here) in &at {
        let Ok(three) = <[usize; 3]>::try_from(here.clone()) else { continue };
        let [Some(x), Some(y), Some(z)] = three.map(|i| convex[i]) else { continue };
        let (i, others) = match (x == y, y == z, x == z) {
            (true, true, _) => continue,
            (true, false, _) => (here[2], [here[0], here[1]]),
            (false, true, _) => (here[0], [here[1], here[2]]),
            _ => (here[1], [here[0], here[2]]),
        };
        odd.push(i);
        paired.extend(others);
    }
    // (A saddle's edges, two convex or more and as many concave, all first: rolled together,
    // their corner patched; the concave ones odd at their other ends, the convex ones then
    // with them.)
    if !odd.is_empty() {
        let turns: Vec<(Shape, Option<bool>)> = edges.iter().zip(&convex).map(|(&(e, _), &c)| (e, c)).collect();
        for i in saddle_edges(model, &turns) {
            if !odd.contains(&i) {
                odd.push(i);
            }
        }
    }
    if odd.is_empty() || odd.iter().any(|i| paired.contains(i)) {
        return None;
    }
    // (With the edges going on from them tangentially, of the same turn, at vertices where
    // only the two meet: rounded first along with them, else the first fillets would run on
    // into them and they be lost.)
    let direction_at = |i: usize, v: NodeId| -> Option<Vector> {
        use crate::geometry::ParametricCurve;
        let (curve, first, last) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edges[i].0 })?;
        let (a, b) = model.edge_vertices(Shape { orientation: Orientation::Forward, ..edges[i].0 });
        let d = if a.node == v { curve.d1(first).1 } else if b.node == v { curve.d1(last).1 * -1.0 } else { return None };
        Some(d.normalized())
    };
    loop {
        let mut grown = false;
        for (v, here) in &at {
            let [x, y] = here[..] else { continue };
            for (i, j) in [(x, y), (y, x)] {
                if odd.contains(&i) && !odd.contains(&j) && !paired.contains(&j) && convex[i] == convex[j] {
                    if let (Some(di), Some(dj)) = (direction_at(i, *v), direction_at(j, *v)) {
                        if di.dot(dj) <= -1.0 + 1e-6 {
                            odd.push(j);
                            grown = true;
                        }
                    }
                }
            }
        }
        if !grown {
            break;
        }
    }
    // (All the odd edges of one kind, none paired: every edge of that kind first, as a
    // pocket's concave edges all, its rim's convex ones going round their ends after.)
    if let Some(kind) = convex[odd[0]] {
        if odd.iter().all(|&i| convex[i] == Some(kind)) && paired.iter().all(|&i| convex[i] != Some(kind)) {
            for i in 0..edges.len() {
                if convex[i] == Some(kind) && !odd.contains(&i) {
                    odd.push(i);
                }
            }
        }
    }
    let first: Vec<(Shape, f64)> = edges.iter().enumerate().filter(|(i, _)| odd.contains(i)).map(|(_, &e)| e).collect();
    let mut then = Vec::new();
    for (i, &(edge, radius)) in edges.iter().enumerate() {
        if !odd.contains(&i) {
            let (curve, a, b) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge })?;
            then.push((curve, a, b, radius));
        }
    }
    // (Whether a turn at a corner staged was found only by probing.)
    let probed = odd.iter().chain(&paired).any(|&i| of_corner[i].is_none());
    Some((first, then, probed))
}

/// The stages of rounding corners where three convex edges of radii not all the same meet
/// ([`unequal_corner_stages`]): the edges rounded first (each corner's pivot, and every edge
/// not at such a corner), then the others found again by their curves and ranges, with their
/// radii, and each corner's two such edges (indices into `then`).
struct UnequalStages {
    first: Vec<(Shape, f64)>,
    then: Vec<(Curve, f64, f64, f64)>,
    corners: Vec<[usize; 2]>,
}

/// OCCT's corner of three fillets of radii not all the same (`ChFi3d_FilBuilder::
/// PerformThreeCorner`), where three convex straight edges between planes meet: the pivot
/// is the fillet whose contacts the other two cross farthest from the vertex on the faces
/// it shares with them (`SearchPivot`: the largest radius, the first of equal ones). The two
/// others stop at their sections through those crossings, and a ball rolls between the face
/// they share and the pivot's fillet, round the circle (`ChFi3d_CircularSpine`) whose normal
/// planes hold the line where their end sections' planes meet, its radius going from the one
/// fillet's to the other's by `Law_S` (the cubic flat at both ends; `ChFiKPart`'s torus where
/// the two are the same). Where the two others are square to the pivot that line is the
/// pivot's axis, the circle's normal planes those through it square to the face the two
/// share, and the corner blend is the fillet, so varying, of the edge the pivot's fillet
/// leaves on that face: the pivot rounded first, then the two others and that edge as one
/// chain. Other corners of this kind (the two not square to the pivot, whose blend's
/// sections OCCT takes on planes not square to that edge) are not staged here. `None` where
/// there is no such corner, or an edge would be the pivot at one corner and not at another.
fn unequal_corner_stages(model: &Model, shape: Shape, edges: &[(Shape, f64)]) -> Option<UnequalStages> {
    let edges = tangent_chains(model, shape, edges, 0.0);
    let mut at: Vec<(NodeId, Vec<usize>)> = Vec::new();
    for (i, &(edge, _)) in edges.iter().enumerate() {
        let (a, b) = model.edge_vertices(edge);
        if a.node == b.node {
            continue;
        }
        for v in [a.node, b.node] {
            match at.iter_mut().find(|(w, _)| *w == v) {
                Some((_, here)) => here.push(i),
                None => at.push((v, vec![i])),
            }
        }
    }
    let mut pivots: Vec<usize> = Vec::new();
    let mut pairs: Vec<[usize; 2]> = Vec::new();
    for (_, here) in &at {
        let Ok(three) = <[usize; 3]>::try_from(here.clone()) else { continue };
        let radii = three.map(|i| edges[i].1);
        if radii.iter().all(|r| (r - radii[0]).abs() <= tolerance::LINEAR) {
            continue;
        }
        let corners: Vec<Corner> = three.iter().filter_map(|&i| Corner::of(model, shape, edges[i].0, false).ok().flatten()).collect();
        if corners.len() != 3 || !corners.iter().all(|c| c.convex && matches!(c.path, Path::Line { .. }) && c.faces.iter().all(|f| matches!(f.1, Surface::Plane(_)))) {
            continue;
        }
        let mut faces: Vec<NodeId> = corners.iter().flat_map(|c| c.faces.iter().map(|f| f.0)).collect();
        faces.sort_unstable();
        faces.dedup();
        if faces.len() != 3 {
            continue;
        }
        // (SearchPivot: on each other fillet the crossing with the pivot's contact no nearer
        // the vertex than the crossing with the third's, which between planes square to one
        // another lie their radii from it.)
        let Some(p) = (0..3).find(|&p| (0..3).all(|j| radii[p] >= radii[j] - tolerance::LINEAR)) else { continue };
        let others = [(p + 1) % 3, (p + 2) % 3];
        let square = |j: usize| {
            let (a, b) = (corners[p].tangent, corners[j].tangent);
            a.dot(b).abs() <= tolerance::ANGULAR * a.length() * b.length()
        };
        if !others.iter().all(|&j| square(j)) {
            return None;
        }
        pivots.push(three[p]);
        pairs.push(others.map(|j| three[j]));
    }
    if pairs.is_empty() || pairs.iter().flatten().any(|i| pivots.contains(i)) {
        return None;
    }
    let mut later: Vec<usize> = pairs.iter().flatten().copied().collect();
    later.sort_unstable();
    later.dedup();
    let first = (0..edges.len()).filter(|i| !later.contains(i)).map(|i| edges[i]).collect();
    let mut then = Vec::with_capacity(later.len());
    for &i in &later {
        let (curve, a, b) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edges[i].0 })?;
        then.push((curve, a, b, edges[i].1));
    }
    let corners = pairs.iter().map(|pair| pair.map(|i| later.iter().position(|&k| k == i).expect("a later edge"))).collect();
    Some(UnequalStages { first, then, corners })
}

/// The rounding [`unequal_corner_stages`] stages: the first edges rounded, then the others
/// with, at each corner, the edge the pivot's fillet left between them on the face they
/// share, its radius going from the one's to the other's by OCCT's `Law_S` over its length
/// (its circle's angle).
fn unequal_corners_staged(model: &mut Model, shape: Shape, stages: &UnequalStages) -> Result<Shape> {
    let rounded = fillet_solid_edges_unstaged(model, shape, &stages.first)?;
    let mut found = Vec::with_capacity(stages.then.len());
    for (curve, a, b, _) in &stages.then {
        found.push(find_edge(model, rounded, curve, *a, *b).ok_or_else(|| Error::Failed("an edge at a corner was lost by the pivot's fillet".into()))?);
    }
    let vertices = |model: &Model, e: Shape| {
        let (a, b) = model.edge_vertices(Shape { orientation: Orientation::Forward, ..e });
        [a.node, b.node]
    };
    // (Law_S::Set(first, from, last, to): the cubic Bézier through from, from, to, to.)
    let s_law = |from: f64, to: f64| move |s: f64| { let s = s.clamp(0.0, 1.0); from + (to - from) * s * s * (3.0 - 2.0 * s) };
    let mut laws: Vec<Box<dyn Fn(f64) -> f64>> = stages.then.iter().map(|&(_, _, _, r)| Box::new(move |_: f64| r) as Box<dyn Fn(f64) -> f64>).collect();
    let mut chain: Vec<Shape> = found.clone();
    for &[d, f] in &stages.corners {
        let (vd, vf) = (vertices(model, found[d]), vertices(model, found[f]));
        let arc = model
            .unique_subshapes(rounded, NodeKind::Edge)
            .into_iter()
            .filter(|e| !found.iter().any(|g| g.node == e.node))
            .find(|&e| {
                let [a, b] = vertices(model, e);
                (vd.contains(&a) && vf.contains(&b)) || (vf.contains(&a) && vd.contains(&b))
            })
            .ok_or_else(|| Error::Failed("no edge left by the pivot's fillet between a corner's other two".into()))?;
        let starts_at_first = vd.contains(&vertices(model, arc)[0]);
        let (rd, rf) = (stages.then[d].3, stages.then[f].3);
        let (from, to) = if starts_at_first { (rd, rf) } else { (rf, rd) };
        chain.push(Shape { orientation: Orientation::Forward, ..arc });
        laws.push(Box::new(s_law(from, to)));
    }
    let edges: Vec<(Shape, &dyn Fn(f64) -> f64)> = chain.iter().zip(&laws).map(|(&e, law)| (e, law.as_ref())).collect();
    fillet_solid_evolving(model, rounded, &edges)
}

/// Whether `edge` of `shape` is convex (the material between its two faces), from where a
/// point just beside its middle lies: off it along the one face's outward normal and back
/// along the other's, outside at a convex edge, inside at a concave one (and the other way
/// round the same). `None` where that cannot be told.
fn turns_convex(model: &Model, shape: Shape, edge: Shape) -> Option<bool> {
    use crate::geometry::ParametricCurve;
    let faces: Vec<Shape> = model.explore(shape, NodeKind::Face).filter(|f| model.explore(*f, NodeKind::Edge).any(|e| e.node == edge.node)).collect();
    let [f, g] = faces[..] else { return None };
    if f.node == g.node {
        return None;
    }
    let (curve, first, last) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge })?;
    let p = curve.point(0.5 * (first + last));
    let outward = |face: Shape| normal_at(model, shape, face.node, p).map(|n| if face.orientation == Orientation::Reversed { n * -1.0 } else { n });
    let (n, m) = (outward(f)?, outward(g)?);
    if n.cross(m).length() <= tolerance::ANGULAR.sqrt() {
        return None;
    }
    let h = (1e-3 * curve.point(first).distance(curve.point(last))).clamp(10.0 * tolerance::LINEAR, 1e-2);
    let classifier = boolean::PointClassifier::new(model, shape).ok()?;
    let outside = |q: Point| match classifier.locate(q) {
        boolean::PointLocation::Outside => Some(true),
        boolean::PointLocation::Inside => Some(false),
        _ => None,
    };
    let (a, b) = (outside(p + (n - m) * h)?, outside(p + (m - n) * h)?);
    (a == b).then_some(a)
}

/// [`fillet_solid_edges`] all at once.
fn fillet_solid_edges_unstaged(model: &mut Model, shape: Shape, edges: &[(Shape, f64)]) -> Result<Shape> {
    fillet_solid_edges_keeping(model, shape, edges, &[])
}

/// [`fillet_solid_edges_unstaged`], not carried on onto edges lying along the pieces of
/// curves `sharp` (edges to stay sharp).
fn fillet_solid_edges_keeping(model: &mut Model, shape: Shape, edges: &[(Shape, f64)], sharp: &[(Curve, f64, f64)]) -> Result<Shape> {
    let before = fault_kinds(model, shape);
    // (Where the edges go on at a slight kink between faces as nearly tangent, as between the
    // faces of a loft through rounded outlines, the fillets carried on over it first: ending
    // there, on a face so nearly its own face's continuation, a fillet can hardly be ended
    // on it. Ended there where that fails.)
    let kinked = tangent_chains_keeping(model, shape, edges, KINK, sharp).len() > tangent_chains_keeping(model, shape, edges, 0.0, sharp).len();
    let carried = if kinked { fillet_solid_edges_as(model, shape, edges, true, true, sharp).and_then(|r| sound(model, &before, r)).ok() } else { None };
    let over_kinks = carried.is_some();
    let rounded = match carried {
        Some(r) => r,
        None => fillet_solid_edges_as(model, shape, edges, true, false, sharp)?,
    };
    // (Where the cylinder and torus fillets' tools leave a face's boundary crossing itself,
    // as where a fillet runs over another feature of its faces: all rolled instead, which
    // goes round such features.)
    // (Either taken only where it leaves the solid as sound as it was.)
    let crossing = crate::validity::ProblemKind::SelfIntersection;
    if !before.contains(&crossing) && crosses_itself(model, rounded) {
        if let Ok(rolled) = fillet_solid_edges_as(model, shape, edges, false, over_kinks, sharp).and_then(|r| sound(model, &before, r)) {
            return Ok(rolled);
        }
    }
    Ok(rounded)
}

/// How far a fillet of radius `r` along a straight convex edge reaches across its planar
/// face `k`, where its other face is a cylinder along the edge (a hole's wall breaking
/// through the face, or a boss's): exactly, the ball's centre `r` off the plane and `r` off
/// the cylinder (outside a hole's, inside a boss's), not by the cylinder's tangent plane at
/// the edge, which a hole's wall curves away from. `None` where the cylinder is not along
/// the edge or the ball fits nowhere.
fn reach_by_cylinder(c: &Corner, k: usize, r: f64, cylinder: &crate::geometry::surface::Cylinder, sense: f64) -> Option<f64> {
    let frame = cylinder.frame();
    let axis = Vector::from(frame.z());
    if axis.cross(c.tangent).length() > 1e-9 * c.tangent.length() {
        return None;
    }
    let unit = |v: Vector| (v.length() > tolerance::RESOLUTION).then(|| v / v.length());
    let along = unit(c.into[k])?;
    // (The plane's side the material lies on: towards the other face, the corner convex.)
    let other = c.into[1 - k];
    let normal = unit(other - along * other.dot(along))?;
    let centre = c.origin + normal * r;
    let w = centre - frame.origin();
    let w = w - axis * w.dot(axis);
    // (The surface's normal, outward from the axis, points out of a boss and into the
    // material round a hole.)
    let reach = if sense > 0.0 { cylinder.radius() - r } else { cylinder.radius() + r };
    if reach <= 0.0 {
        return None;
    }
    let (b, q) = (along.dot(w), w.dot(w) - reach * reach);
    let discriminant = b * b - q;
    if discriminant < 0.0 {
        return None;
    }
    let root = discriminant.sqrt();
    [-b - root, -b + root].into_iter().filter(|&x| x > tolerance::LINEAR).min_by(|x, y| x.total_cmp(y))
}

/// How far from tangent (one less the cosine of the angle) edges may meet, with their faces,
/// for a fillet to be carried on from one to the other where it cannot end between them.
pub(crate) const KINK: f64 = 2e-5;

/// The fillet of the two edges `pair` of the planar face `narrow`, at `radius`, where the
/// ball is too big to roll on `narrow` (the two fillets' contacts on it would pass each other):
/// the ball rests on the faces `beyond` (the faces past `narrow` at each edge), bridging over
/// `narrow`, and rolls touching them alone, as if they ran on to meet with `narrow` not there.
/// `narrow` lies wholly in what the ball's sweep removes, so none of it is left.
///
/// OCCT's ChFi3d fails here (the walk along each edge leaves `narrow` across its far edge);
/// this is built instead from the definition, by [`runover::fillet_faces`], the ball rolled
/// between the two faces beyond and everything past its contacts cut away. `None` where that
/// does not apply (the faces beyond are not planes, or the round leaves some of `narrow`: a
/// ball too big for the two fillets and too small to bridge the face, which no fillet fits).
fn swallowing(model: &mut Model, shape: Shape, narrow: NodeId, pair: [Shape; 2], beyond: [NodeId; 2], radius: f64) -> Result<Option<Shape>> {
    let faces = model.unique_subshapes(shape, NodeKind::Face);
    let find = |id: NodeId| faces.iter().copied().find(|f| f.node == id);
    let (Some(n), Some(a), Some(b)) = (find(narrow), find(beyond[0]), find(beyond[1])) else { return Ok(None) };
    let planar = |f: Shape| matches!(model.surface(f), Some(Surface::Plane(_)));
    if !planar(a) || !planar(b) {
        return Ok(None);
    }
    // (The narrow face between the two edges alone: both of them its edges.)
    let own = model.unique_subshapes(n, NodeKind::Edge);
    if !pair.iter().all(|e| own.iter().any(|o| o.node == e.node)) {
        return Ok(None);
    }
    let Ok(rounded) = runover::fillet_faces(model, shape, a, b, radius) else { return Ok(None) };
    // None of the narrow face left: its corners and the middles of its edges outside.
    let mut points: Vec<Point> = model.unique_subshapes(n, NodeKind::Vertex).into_iter().map(|v| model.point(v)).collect();
    for e in &own {
        use crate::geometry::ParametricCurve;
        if let Some((curve, first, last)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..*e }) {
            points.push(curve.point(0.5 * (first + last)));
        }
    }
    let classifier = boolean::PointClassifier::new(model, rounded)?;
    if points.iter().any(|&p| classifier.locate(p) != boolean::PointLocation::Outside) {
        return Ok(None);
    }
    Ok(Some(rounded))
}

/// The edges `rest` (of the solid a swallowing fillet was made on) found again on `rounded`
/// and filleted there: each as the edge of `rounded` that its ends and middle lie on.
fn fillet_rest(model: &mut Model, rounded: Shape, rest: &[(Shape, f64)], elementary: bool, over_kinks: bool, sharp: &[(Curve, f64, f64)]) -> Result<Shape> {
    use crate::geometry::ParametricCurve;
    if rest.is_empty() {
        return Ok(rounded);
    }
    let edges = model.unique_subshapes(rounded, NodeKind::Edge);
    let mut found = Vec::with_capacity(rest.len());
    for &(edge, radius) in rest {
        let (curve, first, last) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }).ok_or_else(|| Error::InvalidInput("a fillet edge without a curve".into()))?;
        let points = [curve.point(first), curve.point(0.5 * (first + last)), curve.point(last)];
        let tol = 1e-6 * points[0].distance(points[1]).max(1.0);
        let on = edges.iter().copied().find(|&e| {
            let Some((c, a, b)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..e }) else { return false };
            points.iter().all(|&p| crate::geometry::extrema::nearest_on_curve(p, &c, a, b).distance <= tol)
        });
        found.push((on.ok_or_else(|| Error::Failed("a fillet edge not found again past a swallowed face".into()))?, radius));
    }
    fillet_solid_edges_as(model, rounded, &found, elementary, over_kinks, sharp)
}

/// [`fillet_solid_edges`], the cylinder and torus fillets made as tools for boolean
/// operations where `elementary`, else rolled as the others; carried on over slight kinks
/// (within [`KINK`]) where `over_kinks`; not onto edges along the curves `sharp`.
fn fillet_solid_edges_as(model: &mut Model, shape: Shape, edges: &[(Shape, f64)], elementary: bool, over_kinks: bool, sharp: &[(Curve, f64, f64)]) -> Result<Shape> {
    if edges.is_empty() {
        return Err(Error::InvalidInput("no edges to fillet".into()));
    }
    let edges = &tangent_chains_keeping(model, shape, edges, if over_kinks { KINK } else { 0.0 }, sharp);
    // The edges' geometry and adjacent faces, all taken from the original shape. Edges
    // whose fillet is a cylinder or a torus get a tool for a boolean operation; the others
    // a rolling-ball fillet, built first (it keeps the other edges).
    let mut classified: Vec<(Shape, f64, Option<Corner>)> = Vec::new();
    for &(edge, radius) in edges {
        if !(radius > tolerance::LINEAR) {
            return Err(Error::InvalidInput(format!("fillet radius must be positive, got {radius}")));
        }
        let corner = Corner::of(model, shape, edge, false)?.filter(|_| elementary && elementary_around(model, shape, edge));
        classified.push((edge, radius, corner));
    }
    // (A round along an arc ending on a plane whose contact on a face never reaches that
    // plane, carried on round the arc's axis as far as it goes: the round has no end there.)
    for &(edge, radius) in edges.iter() {
        if let Some(corner) = Corner::of(model, shape, edge, false)? {
            if !contacts_reach_end_planes(model, shape, &corner, radius, edges) {
                return Err(Error::InvalidInput(format!("a fillet of {radius} along the arc never reaches the face at its end")));
            }
            // (Nor a ball rolling all round a closed circle whose contact would pass the
            // circle's axis, as a cylinder's rim rounded past its radius: no ball of the radius
            // fits. Its centre may pass the axis where the round between the contacts does not,
            // as a shallow round of a turned step. On the axis, the end taken whole. An arc
            // short of a circle may round tighter, its neighbours carrying the round on.)
            if let (&Path::Arc { axis, .. }, Ok((_, c0, c1)), true) = (&corner.path, corner.ball(radius), corner.ends().is_empty()) {
                let out = corner.origin - foot(axis, corner.origin);
                if out.length() > tolerance::LINEAR && [c0, c1].iter().any(|&c| (c - foot(axis, c)).dot(out.normalized()) < -tolerance::LINEAR) {
                    return Err(Error::InvalidInput(format!("no ball of radius {radius} fits the arc: its contact would pass the arc's axis")));
                }
            }
        }
    }
    // Fillets of parallel straight edges across one planar face, apart, whose contacts on
    // it pass each other (as round both long edges of a strip narrower than twice the
    // radius): no fillet there leaves the face between them, as OCCT finds. (Contacts
    // meeting, a strip rounded right across, are a fillet each still.)
    let straight: Vec<(Corner, f64, usize)> = classified
        .iter()
        .enumerate()
        .filter_map(|(k, &(edge, radius, _))| Corner::of(model, shape, edge, false).ok().flatten().filter(|c| matches!(c.path, Path::Line { .. }) && c.convex).map(|c| (c, radius, k)))
        .collect();
    for (i, (a, ra, ia)) in straight.iter().enumerate() {
        for (b, rb, ib) in &straight[i + 1..] {
            if a.tangent.cross(b.tangent).length() > 1e-9 * a.tangent.length() * b.tangent.length() {
                continue;
            }
            for (ka, fa) in a.faces.iter().enumerate() {
                let Some(kb) = b.faces.iter().position(|fb| fb.0 == fa.0) else { continue };
                if !matches!(fa.1, Surface::Plane(_)) {
                    continue;
                }
                // How far each contact lies from its edge across the face, and the edges
                // apart across it (the second into the face from the first).
                let reach = |c: &Corner, k: usize, r: f64| {
                    let half = 0.5 * c.into[0].angle(c.into[1]);
                    let flat = r / half.tan();
                    match &c.faces[1 - k] {
                        (_, Surface::Cylinder(cylinder), sense) => reach_by_cylinder(c, k, r, cylinder, *sense).unwrap_or(flat),
                        _ => flat,
                    }
                };
                let apart = (b.origin - a.origin).dot(a.into[ka]);
                let facing = (a.origin - b.origin).dot(b.into[kb]) > tolerance::LINEAR;
                // (Side by side along the edges, not one on past the other's end.)
                let along = |p: Point| (p - a.origin).dot(a.tangent) / a.tangent.length();
                let (lo, hi) = (along(b.origin).min(along(b.end)), along(b.origin).max(along(b.end)));
                let beside = hi > tolerance::LINEAR && lo < a.origin.distance(a.end) - tolerance::LINEAR;
                if apart > tolerance::LINEAR && facing && beside && reach(a, ka, *ra) + reach(b, kb, *rb) > apart + tolerance::LINEAR {
                    // Both edges of a narrow face, between two others, at one radius: the ball
                    // bridges over the face, rolling on the two beyond it, and swallows it.
                    let rest: Vec<(Shape, f64)> = classified.iter().enumerate().filter(|&(k, _)| k != *ia && k != *ib).map(|(_, &(e, r, _))| (e, r)).collect();
                    let (pair, beyond) = ([classified[*ia].0, classified[*ib].0], [a.faces[1 - ka].0, b.faces[1 - kb].0]);
                    if (ra - rb).abs() <= tolerance::LINEAR && beyond[0] != beyond[1] && beyond.iter().all(|&f| f != fa.0) {
                        if let Some(swallowed) = swallowing(model, shape, fa.0, pair, beyond, *ra)? {
                            return fillet_rest(model, swallowed, &rest, elementary, over_kinks, sharp);
                        }
                    }
                    return Err(Error::InvalidInput("two fillets passing each other across a face".into()));
                }
            }
        }
    }
    // The edges meeting at their ends, in groups. A group with a rolling-ball edge is
    // rounded edge by edge, each fillet ending on the faces (and fillets) at its ends, where
    // that succeeds; otherwise, and for groups of cylinder and torus fillets, the fillets
    // are tools for boolean operations meeting as they cut each other.
    let ends_of = |model: &Model, edge: Shape| -> Vec<Point> {
        let (a, b) = model.edge_vertices(edge);
        if a.node == b.node { Vec::new() } else { vec![model.point(a), model.point(b)] }
    };
    let n = classified.len();
    let mut group: Vec<usize> = (0..n).collect();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            group[i] = group[group[i]];
            i = group[i];
        }
        i
    }
    for i in 0..n {
        for j in i + 1..n {
            let (pi, pj) = (ends_of(model, classified[i].0), ends_of(model, classified[j].0));
            if pi.iter().any(|p| pj.iter().any(|q| p.distance(*q) <= tolerance::LINEAR)) {
                let (a, b) = (root(&mut group, i), root(&mut group, j));
                group[a.max(b)] = a.min(b);
            }
        }
    }
    let placement = shape.placement;
    if classified.iter().any(|(e, _, c)| c.is_none() && e.placement != placement) {
        todo!("rolling-ball fillets of edges placed apart from their shape");
    }
    // (Radii in the shape's own units, where its placement scales it.)
    let unscale = 1.0 / placement.scale_factor().abs();
    let mut local = Shape { placement: Transform::IDENTITY, ..shape };
    let mut corners = Vec::new();
    let mut rolling_tools = Vec::new();
    let roots: Vec<usize> = { let mut r: Vec<usize> = (0..n).map(|i| root(&mut group, i)).collect(); r.sort_unstable(); r.dedup(); r };
    // (Groups with a saddle among their vertices, two convex edges or more and as many
    // concave ones meeting there: rolled, all together, their fillets' ends there closed by
    // a patch spanning them; as tools cutting one another they would meet in creases.)
    let turns: Vec<(Shape, Option<bool>)> = classified.iter().map(|(e, _, c)| (*e, c.as_ref().map(|c| c.convex).or_else(|| edge_turn(model, shape, *e)))).collect();
    let saddled: Vec<usize> = saddle_edges(model, &turns).into_iter().map(|i| root(&mut group, i)).collect();
    for r in roots {
        let members: Vec<usize> = (0..n).filter(|&i| root(&mut group, i) == r).collect();
        // A chain with rounds tighter than its ball: rolled with the ball as wide as each
        // round round it, growing back to the radius along the straight edges on from it
        // (see `tight`), where that leaves the solid as sound as it was. (Not an offset's
        // rounds: theirs are the points within the offset's distance, as they are.)
        if let ([first, ..], false) = (&members[..], ROUNDING_AN_OFFSET.with(|f| f.get())) {
            let radius = classified[*first].1;
            if members.iter().all(|&i| classified[i].1 == radius) {
                let chain: Vec<Shape> = members.iter().map(|&i| Shape { placement: Transform::IDENTITY, ..classified[i].0 }).collect();
                if let Some(laws) = tight::tight_laws(model, local, &chain, radius * unscale) {
                    let edges: Vec<(Shape, &dyn Fn(f64) -> f64)> = chain.iter().zip(&laws).map(|(&e, law)| (e, law.as_ref())).collect();
                    let before = fault_kinds(model, local);
                    if let Ok(rounded) = ball::fillet_network(model, local, &edges).and_then(|r| sound(model, &before, r)) {
                        local = rounded;
                        continue;
                    }
                }
            }
        }
        // A chain of several edges of one radius whose ball would touch faces beyond the
        // edges' own somewhere rolls on onto them, all along the chain (where that can be
        // built and leaves the solid as sound as it was).
        if let [first, ..] = members[..] {
            let radius = classified[first].1;
            if members.len() > 1 && members.iter().all(|&i| classified[i].1 == radius) {
                let chain: Vec<Shape> = members.iter().map(|&i| Shape { placement: Transform::IDENTITY, ..classified[i].0 }).collect();
                // (Tried only where a straight edge among them, its fillet a cylinder, would
                // touch its faces off their bounds: a cheap test, rolling the ball along a
                // whole chain to find out is not.)
                let off = runover::is_chain(model, &chain) && {
                    let (faces, known) = (model.unique_subshapes(local, NodeKind::Face), runover::KnownFaces::default());
                    members.iter().any(|&i| classified[i].2.as_ref().is_some_and(|c| rolls_off_among(model, local, &faces, c, radius, &known, true)))
                };
                if off && runover::chain_needed(model, local, &chain, radius * unscale) {
                    let before = fault_kinds(model, local);
                    if let Ok(rounded) = runover::fillet_chain(model, local, &chain, radius * unscale).and_then(|r| sound(model, &before, r)) {
                        local = rounded;
                        continue;
                    }
                }
            }
        }
        if members.iter().all(|&i| classified[i].2.is_some()) && !saddled.contains(&r) {
            // An edge alone whose ball would touch its faces off their bounds rolls on onto
            // the faces beyond (where that can be built).
            if let [i] = members[..] {
                let (edge, radius, corner) = &classified[i];
                let corner = corner.as_ref().expect("an elementary fillet");
                let local_edge = Shape { placement: Transform::IDENTITY, ..*edge };
                // (Along a straight convex edge, from the corner's own ball.)
                let rolls = match corner.path {
                    Path::Line { .. } if corner.convex => rolls_off(model, local, corner, *radius),
                    _ => runover::needed(model, local, local_edge, radius * unscale),
                };
                if rolls {
                    let before = fault_kinds(model, local);
                    if let Ok(rounded) = runover::fillet(model, local, local_edge, radius * unscale).and_then(|r| sound(model, &before, r)) {
                        local = rounded;
                        continue;
                    }
                }
            }
            for &i in &members {
                let (_, radius, corner) = &classified[i];
                corners.push((corner.clone().expect("an elementary fillet"), *radius));
            }
            continue;
        }
        // Edge by edge on the solid as it is rebuilt (the edges found again by their
        // geometry: a fillet shortens the edges at its ends).
        let radii: Vec<f64> = members.iter().map(|&i| classified[i].1 * unscale).collect();
        let laws: Vec<Box<dyn Fn(f64) -> f64>> = radii.iter().map(|&r| Box::new(move |_| r) as Box<dyn Fn(f64) -> f64>).collect();
        let edges: Vec<(Shape, &dyn Fn(f64) -> f64)> = members.iter().zip(&laws).map(|(&i, law)| (Shape { placement: Transform::IDENTITY, ..classified[i].0 }, law.as_ref())).collect();
        // (Each way taken only where it leaves the solid as sound as it was.)
        let before = fault_kinds(model, local);
        // (One edge whose ball touches the faces beyond is rolled on onto them only where
        // rolling on its own faces fails or leaves them crossing themselves: rolling on
        // further is the slower way, and fails where the ball only grazes the faces beyond.)
        let roll = |model: &mut Model, shape: Shape, edges: &[(Shape, &dyn Fn(f64) -> f64)]| {
            ball::fillet_network(model, shape, edges).or_else(|e| if not_in_turn(&e) { Err(e) } else { fillet_in_turn(model, shape, edges) })
        };
        let rounded = roll(model, local, &edges);
        // (Round a saddle, where that fails on faces on one surface left apart, as a union
        // leaves them, those faces made one first: a fillet's end may cross them.)
        let rounded = match rounded {
            Err(e) if saddled.contains(&r) => match unified_edges(model, local, &edges) {
                Some((unified, found)) => {
                    let edges: Vec<(Shape, &dyn Fn(f64) -> f64)> = found.iter().map(|&(e, k)| (e, edges[k].1)).collect();
                    let rolled = roll(model, unified, &edges);
                    rolled.map_err(|_| e)
                }
                None => Err(e),
            },
            other => other,
        };
        let rounded = rounded.or_else(|e| match &members[..] {
            // One edge whose ball rolls off its faces: on onto the faces beyond.
            [i] => runover::fillet(model, local, Shape { placement: Transform::IDENTITY, ..classified[*i].0 }, radii[0]).map_err(|_| e),
            _ => Err(e),
        });
        // (Where a face's boundary now crosses itself, the fillets run over another feature
        // on their faces: rounded without it, the feature then put back; or one runs off its
        // faces: on onto the faces beyond.)
        let crossing = crate::validity::ProblemKind::SelfIntersection;
        let rounded = match rounded {
            Ok(r) if !before.contains(&crossing) && fault_kinds(model, r).contains(&crossing) => over_features(model, local, r, &edges, &roll, 3).or_else(|e| match &members[..] {
                [i] => runover::fillet(model, local, Shape { placement: Transform::IDENTITY, ..classified[*i].0 }, radii[0]),
                _ => Err(e),
            }),
            other => other,
        };
        let rounded = rounded.and_then(|r| sound(model, &before, r));
        match rounded {
            Ok(rounded) => local = rounded,
            Err(_) => {
                // As tools instead (made on the shape as it was).
                for &i in &members {
                    let (edge, radius, corner) = &classified[i];
                    match corner {
                        Some(c) => corners.push((c.clone(), *radius)),
                        None => {
                            let filleted: Vec<Shape> = classified.iter().map(|(e, _, _)| Shape { placement: Transform::IDENTITY, ..*e }).collect();
                            let (local_shape, local_edge) = (Shape { placement: Transform::IDENTITY, ..shape }, Shape { placement: Transform::IDENTITY, ..*edge });
                            let (tool, convex) = ball::rolling_tool(model, local_shape, local_edge, &|_| radius * unscale, &filleted, false)?;
                            rolling_tools.push((tool.moved(&placement), convex, local_shape, local_edge, radius * unscale, filleted));
                        }
                    }
                }
            }
        }
    }
    let shape = local.moved(&placement);
    let corners = merge_arcs(corners);
    // Where filleted edges meet: two make a mitre (the fillets cut one after the other meet
    // along their intersection); three need a corner patch.
    let mut meetings: Vec<(Point, Vec<usize>)> = Vec::new();
    for (i, (corner, _)) in corners.iter().enumerate() {
        for p in corner.ends() {
            match meetings.iter_mut().find(|(q, _)| q.distance(p) <= tolerance::LINEAR) {
                Some((_, at)) => at.push(i),
                None => meetings.push((p, vec![i])),
            }
        }
    }
    let mut patches = Vec::new();
    let mut fills = Vec::new();
    for (p, at) in &meetings {
        match at.len() {
            1 => {}
            3 => {
                patches.extend(CornerPatch::of(&corners, at, *p)?);
                fills.extend(concave_corner_fill(model, &corners, at, *p)?);
            }
            // (More than three: closed by the ball touching all their faces where there is
            // one, else left meeting as they cut each other.)
            n if n > 3 => patches.extend(CornerPatch::of(&corners, at, *p)?),
            _ => {}
        }
    }
    let mut result = shape;
    // (A step leaving the solid's shells open, where they were closed, and the solid in
    // pieces: the steps after it split those pieces by one another, and by the open edges
    // ever further, and the fillet fails there. A step only leaving them open may be undone
    // by the next, which takes the open part away.)
    let closed = boolean::closed_shells(model, shape);
    let keep = |model: &Model, result: Shape| -> Result<Shape> {
        if closed && model.explore(result, NodeKind::Solid).nth(1).is_some() && !boolean::closed_shells(model, result) {
            return Err(Error::Failed("a fillet's tool left the solid's shells open".into()));
        }
        Ok(result)
    };
    let mut mitred = mitres(&corners);
    // (Two concave fillets ending at a sharp outside corner meet where their surfaces cross,
    // not on a mitre plane: see `outside_corner_partners`.)
    let partners = outside_corner_partners(&corners);
    for (ends, partnered) in mitred.iter_mut().zip(&partners) {
        for (end, partner) in ends.iter_mut().zip(partnered) {
            if partner.is_some() {
                *end = None;
            }
        }
    }
    // (Where the ball swings round a pivot from one fillet on to the other, no mitre: the
    // tools end square at the vertex, the torus between them. Not for an offset's rounds.)
    let toric = if ROUNDING_AN_OFFSET.with(|f| f.get()) { Vec::new() } else { toric_corners(model, shape, &corners, &mitred) };
    let mut extended = extensions(model, shape, &corners);
    for &(i, ki, j, kj, _, _) in &toric {
        mitred[i][ki] = None;
        mitred[j][kj] = None;
        extended[i][ki] = 0.0;
        extended[j][kj] = 0.0;
    }
    let mut overhangs = overhanging_ends(model, shape, &corners, &extended, &mitred);
    // (Ends on a plane leaning forward over a face: run on and cut by it.)
    let leaning = leaning_ends(model, shape, &corners, &extended, &mitred);
    for (i, ends) in leaning.iter().enumerate() {
        for (k, end) in ends.iter().enumerate() {
            if let Some((plane, run)) = *end {
                overhangs[i][k] = Some(plane);
                extended[i][k] = run;
            }
        }
    }
    let runs = extended.clone();
    // (The planes of the tools' ends, where the faces the tools leave there may lie on the
    // solid's own: merged into them at the end.)
    let mut caps: Vec<Plane> = Vec::new();
    // (The tools of a run of edges turning the same way, taken together at its end.)
    let mut pending: (Vec<Shape>, bool) = (Vec::new(), true);
    let sound = std::cell::OnceCell::new();
    for (i, ((((corner, radius), extend), mitre), overhang)) in corners.iter().zip(extended).zip(&mitred).zip(&overhangs).enumerate() {
        let (extend, beyond) = if corner.convex { (extend, Vec::new()) } else { concave_ends(model, shape, &corners, i)? };
        let extend = outside_corner_runs(corner, *radius, extend, &partners[i]);
        let tool = corner.tool(model, *radius, mitre_runs(corner, *radius, extend, mitre))?;
        let tool = met_past_outside_corners(model, &corners, &partners, i, tool)?;
        // (Where the other fillet at a mitred end has another radius, the two surfaces do not
        // meet on the mitre plane: the tool cut back square at the other edge instead, and
        // with what lies in both tools run on past the corner, which the fillets take away
        // between them there.)
        let (mitre, shared) = unequal_mitres(&corners, &mitred, i);
        let mut taken = Vec::with_capacity(shared.len());
        for (j, ends) in shared {
            let (other, r) = &corners[j];
            let theirs = other.tool(model, *r, mitre_runs(other, *r, runs[j], &ends))?;
            taken.push(boolean::intersection(model, tool, theirs)?);
        }
        let mut tool = mitred_tool(model, tool, &mitre)?;
        for piece in taken {
            tool = boolean::union(model, tool, piece)?;
        }
        let mut tool = mitred_tool(model, tool, overhang)?;
        record_tool(model, tool, &corner.edges);
        for (solid, keep_inside) in beyond {
            tool = if keep_inside { boolean::intersection(model, tool, solid)? } else { boolean::difference(model, tool, solid)? };
        }
        if let Path::Line { .. } = corner.path {
            caps.extend(cap_planes(model, tool, corner.tangent));
            if !corner.convex {
                caps.extend(planes_ended_on(model, shape, tool, corner.tangent));
            }
        }
        if corner.convex != pending.1 {
            result = take_tools(model, result, shape, &sound, &pending.0, pending.1, closed, &keep)?;
            pending = (Vec::new(), corner.convex);
        }
        pending.0.push(tool);
    }
    for &(i, ki, j, _, axis, angle) in &toric {
        let tool = toric_tool(model, &corners[i].0, ki, corners[i].1, axis, angle)?;
        record_tool(model, tool, &[corners[i].0.edges.clone(), corners[j].0.edges.clone()].concat());
        if !pending.1 {
            result = take_tools(model, result, shape, &sound, &pending.0, pending.1, closed, &keep)?;
            pending = (Vec::new(), true);
        }
        pending.0.push(tool);
    }
    result = take_tools(model, result, shape, &sound, &pending.0, pending.1, closed, &keep)?;
    result = inward_corners(model, result, &corners, &meetings, &mitred, &runs, &keep, &|model: &mut Model, k: usize, run: [f64; 2]| corners[k].0.tool(model, corners[k].1, run))?;
    for (tool, convex, local_shape, edge, radius, filleted) in rolling_tools {
        record_tool(model, tool, &[edge.node]);
        // (Where the close tool leaves the boolean taking it failed, or the solid unsound
        // where it was sound, the loose one instead; neither leaving a sound solid sound,
        // the fillet fails.)
        let take = |model: &mut Model, tool: Shape| -> Result<Shape> {
            let taken = if convex { boolean::difference(model, result, tool)? } else { boolean::union(model, result, tool)? };
            keep(model, taken)
        };
        // (On an open shell, as it is: the tools are the same.)
        if !(model.explore(local_shape, NodeKind::Solid).next().is_some() && boolean::closed_shells(model, local_shape)) {
            result = take(model, tool)?;
            continue;
        }
        let sound_before = crate::validity::check(model, result).is_valid();
        let sound = |model: &Model, r: &Result<Shape>| r.as_ref().is_ok_and(|&r| !sound_before || crate::validity::check(model, r).is_valid());
        let first = take(model, tool);
        result = if sound(model, &first) {
            first?
        } else {
            let second = ball::rolling_tool(model, local_shape, edge, &|_| radius, &filleted, true).and_then(|(loose, _)| take(model, loose.moved(&placement)));
            match (first, second) {
                (_, Ok(r)) if !sound_before || crate::validity::check(model, r).is_valid() => r,
                (Ok(_), Ok(_)) => return Err(Error::Failed("a fillet's tool left the solid unsound".into())),
                (Err(e), Err(_)) => return Err(e),
                (Ok(r), Err(_)) | (Err(_), Ok(r)) if !sound_before => r,
                (Err(e), _) | (_, Err(e)) => return Err(e),
            }
        };
    }
    let mut made = Vec::new();
    let tools = patches.iter().map(|patch| patch.tool(model, &mut made)).collect::<Result<Vec<_>>>()?;
    result = take_tools(model, result, shape, &sound, &tools, true, closed, &keep)?;
    result = take_tools(model, result, shape, &sound, &fills, false, closed, &keep)?;
    let result = merged_at_caps(model, result, &caps)?;
    let result = merged_past_outside_corners(model, result, &corners, &partners)?;
    // (A concave fillet whose edge ends at the apex of a rim's horn torus, rolled on past
    // it, over the rim's cylinders, to where its ball sits in the torus.)
    let apexes = if ROUNDING_AN_OFFSET.with(|f| f.get()) { Vec::new() } else { apex_ends(model, shape, &corners) };
    apexes.iter().try_fold(result, |result, apex| runover::roll_past(model, result, apex))
}

/// `tools` cut from `result` (`convex`) or added to it, those well apart from one another in
/// one operation: each operation goes through the whole solid, and a box's parallel edges or
/// corners need not wait for one another. A group failing, or leaving a sound solid's shells
/// open, is taken one tool at a time. So is every tool where `shape`, what is being rounded,
/// is not sound (`sound`, found when first needed): on the inside-out walls an offset hands
/// over, passing through one another, where a point lies depends on what was cut before it.
#[allow(clippy::too_many_arguments)]
fn take_tools(model: &mut Model, mut result: Shape, shape: Shape, sound: &std::cell::OnceCell<bool>, tools: &[Shape], convex: bool, closed: bool, keep: &impl Fn(&Model, Shape) -> Result<Shape>) -> Result<Shape> {
    let take = |model: &mut Model, result: Shape, tool: Shape| -> Result<Shape> {
        let taken = if convex { boolean::difference(model, result, tool)? } else { boolean::union(model, result, tool)? };
        keep(model, taken)
    };
    let mut groups: Vec<(Vec<Shape>, Vec<BoundingBox>)> = Vec::new();
    for &tool in tools {
        let b = crate::properties::bounding_box(model, tool);
        let apart = |o: &BoundingBox| {
            let gap = 10.0 * tolerance::LINEAR;
            b.min.x > o.max.x + gap || o.min.x > b.max.x + gap || b.min.y > o.max.y + gap || o.min.y > b.max.y + gap || b.min.z > o.max.z + gap || o.min.z > b.max.z + gap
        };
        match groups.iter_mut().find(|(_, boxes)| boxes.iter().all(apart)) {
            Some((group, boxes)) => {
                group.push(tool);
                boxes.push(b);
            }
            None => groups.push((vec![tool], vec![b])),
        }
    }
    // (In their order, as there it matters.)
    if groups.iter().any(|(group, _)| group.len() > 1) && !*sound.get_or_init(|| crate::validity::check_unmeasured(model, shape).is_valid()) {
        for &tool in tools {
            result = take(model, result, tool)?;
        }
        return Ok(result);
    }
    for (group, _) in groups {
        if let [tool] = group[..] {
            result = take(model, result, tool)?;
            continue;
        }
        let together = model.new_empty(NodeKind::Compound);
        for &tool in &group {
            model.add(together, tool)?;
        }
        match take(model, result, together) {
            Ok(r) if !closed || boolean::closed_shells(model, r) => result = r,
            _ => {
                for &tool in &group {
                    result = take(model, result, tool)?;
                }
            }
        }
    }
    Ok(result)
}

/// The planes of `tool`'s planar faces square to `along` (the straight edge it rounds): its
/// ends cut square, not its sides along the edge's faces nor ends cut slanting by a face
/// over them (as a chamfer's, which OCCT leaves a face of its own there).
fn cap_planes(model: &Model, tool: Shape, along: Vector) -> Vec<Plane> {
    let along = along.normalized();
    model
        .unique_subshapes(tool, NodeKind::Face)
        .into_iter()
        .filter_map(|f| plane_of_face(model, f))
        .filter(|p| Vector::from(p.normal()).dot(along).abs() >= 1.0 - tolerance::ANGULAR)
        .collect()
}

/// The planes of `tool`'s planar faces that lie on a planar face of `shape` across the
/// straight edge it rounds (along `along`), not along it: where a concave fillet's tool, added
/// to the solid, ends on a face its edge runs into at a slant (an upright edge of a drafted
/// wall on the floor), its end is a face of its own on that face's plane, to be merged with it.
fn planes_ended_on(model: &Model, shape: Shape, tool: Shape, along: Vector) -> Vec<Plane> {
    let along = along.normalized();
    let reach = crate::properties::bounding_box(model, tool).enlarged(10.0 * tolerance::LINEAR);
    let theirs: Vec<Plane> = model
        .unique_subshapes(shape, NodeKind::Face)
        .into_iter()
        .filter(|&f| crate::properties::bounding_box(model, f).overlaps(&reach))
        .filter_map(|f| plane_of_face(model, f))
        .collect();
    let same = |a: &Plane, b: &Plane| a.normal().dot(b.normal()).abs() >= 1.0 - tolerance::ANGULAR && a.distance(b.origin()).abs() <= tolerance::LINEAR;
    model
        .unique_subshapes(tool, NodeKind::Face)
        .into_iter()
        .filter_map(|f| plane_of_face(model, f))
        .filter(|p| Vector::from(p.normal()).dot(along).abs() >= 0.5 && theirs.iter().any(|q| same(p, q)))
        .collect()
}

/// A planar face's plane, where it is.
fn plane_of_face(model: &Model, face: Shape) -> Option<Plane> {
    match untrimmed(model.surface(face)?) {
        Surface::Plane(p) => Some(if face.placement == Transform::IDENTITY { p.clone() } else { p.transformed(&face.placement) }),
        _ => None,
    }
}

/// `result` with its faces on the planes `caps` (where fillet tools ended) merged with the
/// faces beside them on the same plane, the others left as they are: a tool ending on a
/// face square to its edge (as a pocket's rim rounded up to the pocket's end wall) leaves its
/// end there as a face of its own, which OCCT's fillet, extending the wall, does not.
fn merged_at_caps(model: &mut Model, result: Shape, caps: &[Plane]) -> Result<Shape> {
    if caps.is_empty() {
        return Ok(result);
    }
    let faces = model.unique_subshapes(result, NodeKind::Face);
    let on_cap = |p: &Plane| caps.iter().any(|c| c.normal().dot(p.normal()).abs() >= 1.0 - tolerance::ANGULAR && c.distance(p.origin()).abs() <= tolerance::LINEAR);
    let kept: crate::hashing::FastSet<NodeId> = faces.iter().filter(|&&f| !plane_of_face(model, f).is_some_and(|p| on_cap(&p))).map(|f| f.node).collect();
    if kept.len() + 1 >= faces.len() {
        return Ok(result);
    }
    crate::unify::unify_same_domain_keeping(model, result, crate::unify::UnifyOptions { faces: true, edges: false, same_surface_only: false }, &kept)
}

/// Where two convex fillets meet at a corner the material carries on past (a rim turning
/// inward), not mitred (a straight one and a circular one): past the corner, what either
/// takes away where the other would too, or where it lies beyond the other's wall, as the
/// fillets run on until they cross. (Between two straight ones, what their mitre plane
/// leaves.) (The solid's volume carried from one corner to the next.)
/// `corners` (each with its size: a fillet's radius, a chamfer's larger distance) met in
/// pairs at `meetings`, `mitred` and run past their ends as `runs`; `tool` makes corner
/// `k`'s tool run past its ends as given; `keep` checks each step's result. (What each
/// corner takes depends on the tools alone, so all of it is cut at once, in as few cuts as
/// keep the solids of each cut apart (solids meeting are first split by one another, which
/// for many is slow), unless that takes away more than all of it holds: then each corner's
/// is cut in turn, kept only where it takes away no more than it holds.)
fn inward_corners(
    model: &mut Model,
    shape: Shape,
    corners: &[(Corner, f64)],
    meetings: &[(Point, Vec<usize>)],
    mitred: &[[Option<(Point, Vector)>; 2]],
    runs: &[[f64; 2]],
    keep: &dyn Fn(&Model, Shape) -> Result<Shape>,
    tool: &dyn Fn(&mut Model, usize, [f64; 2]) -> Result<Shape>,
) -> Result<Shape> {
    let mut pieces: Vec<(Vec<Shape>, f64)> = Vec::new();
    for (p, at) in meetings {
        let [i, j] = at[..] else { continue };
        let end_of = |c: &Corner| usize::from(c.origin.distance(*p) > tolerance::LINEAR);
        let (ki, kj) = (end_of(&corners[i].0), end_of(&corners[j].0));
        if !corners[i].0.convex || !corners[j].0.convex || mitred[i][ki].is_some() || mitred[j][kj].is_some() || runs[i][ki] > 0.0 || runs[j][kj] > 0.0 {
            continue;
        }
        // (One of them circular, of the same radius, on a plane they share.)
        let circular = |c: &Corner| matches!(c.path, Path::Arc { .. });
        let shared = corners[i].0.faces.iter().find(|f| corners[j].0.faces.iter().any(|g| g.0 == f.0));
        if !(circular(&corners[i].0) || circular(&corners[j].0)) || (corners[i].1 - corners[j].1).abs() > tolerance::LINEAR || !shared.is_some_and(|f| matches!(f.1, Surface::Plane(_))) {
            continue;
        }
        // (Turning inward on that plane: each edge leaves the corner away from the other's
        // side of the plane's material.)
        let shared = shared.expect("a shared face").0;
        let leaving = |c: &Corner, k: usize| {
            let d = c.direction_at(*p);
            let other = if k == 0 { c.end } else { c.origin };
            if (other - *p).dot(d) < 0.0 { -d } else { d }
        };
        let inward = |c: &Corner, k: usize| {
            let (_, into) = c.past(k == 1, 0.0);
            c.faces.iter().position(|f| f.0 == shared).map(|s| into[s])
        };
        let turning_in = match (inward(&corners[i].0, ki), inward(&corners[j].0, kj)) {
            (Some(a), Some(b)) => leaving(&corners[j].0, kj).dot(a) < -tolerance::ANGULAR.sqrt() && leaving(&corners[i].0, ki).dot(b) < -tolerance::ANGULAR.sqrt(),
            _ => false,
        };
        if !turning_in {
            continue;
        }
        let reach = 3.0 * corners[i].1.max(corners[j].1);
        // (Each run on past the corner no further than most of the other's edge: run on to
        // that edge's far end, it would graze what the other's tool leaves there.)
        let run_at = |k: usize, l: usize| {
            let other = &corners[l].0;
            let chord = other.origin.distance(other.end);
            let run = if chord > tolerance::LINEAR { reach.min(0.6 * chord) } else { reach };
            if k == 0 { [run, 0.0] } else { [0.0, run] }
        };
        // (Everything taken lies within `near` of the corner: the tools cut down to it first,
        // so that the operations between them are on what is near the corner alone.)
        let near = crate::primitives::Cuboid::from_corners(*p - Vector::new(reach, reach, reach), *p + Vector::new(reach, reach, reach)).build(model)?;
        let mut on = Vec::with_capacity(2);
        for (k, l, end) in [(i, j, ki), (j, i, kj)] {
            let tool = tool(model, k, run_at(end, l))?;
            let tool = boolean::intersection(model, tool, near)?;
            let wall = corners[k].0.faces.iter().find(|f| !corners[l].0.faces.iter().any(|g| g.0 == f.0)).cloned();
            let Some(beyond) = (match wall {
                Some(w) => beyond_wall(model, &w, *p, reach)?,
                None => None,
            }) else {
                break;
            };
            on.push((tool, Some(beyond)));
        }
        if on.len() != 2 {
            continue;
        }
        // (What either takes where the other would too, or beyond the other's wall: the
        // tools' common part and each tool's part beyond the other's wall. As one solid,
        // unless that comes out unsound (the union of parts sharing much of their faces is
        // the hardest operation to get right): then the three apart, which are only cut away.)
        let [(t0, b0), (t1, b1)] = [(on[0].0, on[0].1.expect("a wall")), (on[1].0, on[1].1.expect("a wall"))];
        let whole = (|model: &mut Model| -> Result<Shape> {
            let other = boolean::union(model, t1, b1)?;
            let p0 = boolean::intersection(model, t0, other)?;
            let other = boolean::union(model, t0, b0)?;
            let p1 = boolean::intersection(model, t1, other)?;
            boolean::union(model, p0, p1)
        })(model);
        let mut parts = Vec::with_capacity(3);
        let mut failed = false;
        match whole {
            Ok(taken) if crate::validity::check(model, taken).is_valid() => {
                if model.explore(taken, NodeKind::Face).next().is_some() {
                    parts.push(taken);
                }
            }
            _ => {
                for (a, b) in [(t0, t1), (t0, b1), (t1, b0)] {
                    match boolean::intersection(model, a, b) {
                        Ok(part) if model.explore(part, NodeKind::Face).next().is_some() => parts.push(part),
                        Ok(_) => {}
                        Err(_) => failed = true,
                    }
                }
            }
        }
        if failed {
            continue;
        }
        // (Only a sliver at the corner, no more than it holds taken away; each part a sound
        // solid, which cut away does not take what lies around it.)
        let size: f64 = parts.iter().map(|&part| volume_of(model, part)).sum();
        if parts.is_empty() || !(size > 0.0 && size < reach * reach * reach) || !parts.iter().all(|&part| crate::validity::check(model, part).is_valid()) {
            continue;
        }
        let edges = [corners[i].0.edges.clone(), corners[j].0.edges.clone()].concat();
        for &part in &parts {
            record_tool(model, part, &edges);
        }
        pieces.push((parts, size));
    }
    if pieces.is_empty() {
        return Ok(shape);
    }
    let takes_no_more = |before: f64, after: f64, size: f64| before - after <= size * (1.0 + 1e-6) + 1e-9;
    let volume_before = volume_of(model, shape);
    if pieces.len() > 1 {
        // (Each part into the first cut whose parts' boxes are all apart from its own.)
        let mut cuts: Vec<(Vec<Shape>, Vec<crate::math::BoundingBox>)> = Vec::new();
        for &part in pieces.iter().flat_map(|(parts, _)| parts) {
            let bounds = crate::properties::bounding_box(model, part).enlarged(1e-4);
            match cuts.iter_mut().find(|(_, boxes)| boxes.iter().all(|b| !b.overlaps(&bounds))) {
                Some((parts, boxes)) => {
                    parts.push(part);
                    boxes.push(bounds);
                }
                None => cuts.push((vec![part], vec![bounds])),
            }
        }
        let size: f64 = pieces.iter().map(|&(_, size)| size).sum();
        let mut cut = Ok(shape);
        for (parts, _) in &cuts {
            let all = model.new_empty(NodeKind::Compound);
            for &part in parts {
                model.add(all, part)?;
            }
            cut = cut.and_then(|so_far| boolean::difference(model, so_far, all));
        }
        if let Ok(cut) = cut.and_then(|cut| keep(model, cut)) {
            if takes_no_more(volume_before, volume_of(model, cut), size) {
                return Ok(cut);
            }
        }
    }
    let (mut result, mut before) = (shape, volume_before);
    for (parts, size) in pieces {
        let mut cut = result;
        for part in parts {
            cut = boolean::difference(model, cut, part)?;
        }
        let cut = keep(model, cut)?;
        let after = volume_of(model, cut);
        if takes_no_more(before, after, size) {
            result = cut;
            before = after;
        }
    }
    Ok(result)
}

/// The side of a fillet's wall `wall` (a plane or a cylinder, with its sign outward) away
/// from its material, within `reach` of `p`: `None` for other surfaces.
fn beyond_wall(model: &mut Model, wall: &(NodeId, Surface, f64), p: Point, reach: f64) -> Result<Option<Shape>> {
    let near = crate::primitives::Cuboid::from_corners(p - Vector::new(reach, reach, reach), p + Vector::new(reach, reach, reach)).build(model)?;
    let (u, v) = wall.1.parameters(p).unwrap_or((0.0, 0.0));
    let (_, du, dv) = wall.1.d1(u, v);
    let out = du.cross(dv).normalized() * wall.2;
    match &wall.1 {
        Surface::Plane(_) => {
            let x = perpendicular(out);
            let frame = Frame::new(p - x * (2.0 * reach) - out.cross(x) * (2.0 * reach), Direction::from_vector(out), Direction::from_vector(x));
            let half = crate::primitives::Cuboid::new(4.0 * reach, 4.0 * reach, 2.0 * reach).with_frame(frame).build(model)?;
            Ok(Some(boolean::intersection(model, half, near)?))
        }
        Surface::Cylinder(c) => {
            let axis = c.frame().z_axis();
            let z = Vector::from(axis.direction);
            let base = foot(axis, p) - z * (2.0 * reach);
            let solid = crate::primitives::Cylinder::new(c.radius(), 4.0 * reach).with_frame(Frame::new(base, axis.direction, Direction::from_vector(perpendicular(z)))).build(model)?;
            // (Facing its axis, the wall of a hole: beyond it, within; else without.)
            let inward = out.dot(foot(axis, p) - p) > 0.0;
            Ok(Some(if inward { boolean::intersection(model, solid, near)? } else { boolean::difference(model, near, solid)? }))
        }
        _ => Ok(None),
    }
}

/// Where three concave straight fillets of one radius meet at a corner of three planes (a
/// pocket's floor corner rounded along its walls and up its side): the material the ball
/// touching the three planes leaves in the corner, as OCCT's corner (an eighth of a sphere
/// at a square corner), past what the three fillets add, which stop square at the corner.
/// The solid between the planes and the planes through the ball's centre alongside them
/// (a box at a square corner), less the ball. (Where the fillets run along arcs or the faces
/// are cylinders, as [`concave_round_corner_fill`] finds it.)
fn concave_corner_fill(model: &mut Model, corners: &[(Corner, f64)], at: &[usize], vertex: Point) -> Result<Option<Shape>> {
    match concave_plane_corner_fill(model, corners, at, vertex)? {
        Some(fill) => Ok(Some(fill)),
        None => concave_round_corner_fill(model, corners, at, vertex),
    }
}

/// [`concave_corner_fill`] at three planes along straight fillets.
fn concave_plane_corner_fill(model: &mut Model, corners: &[(Corner, f64)], at: &[usize], vertex: Point) -> Result<Option<Shape>> {
    let radius = corners[at[0]].1;
    let mut faces: Vec<(NodeId, Surface, f64)> = Vec::new();
    let mut along = Vec::with_capacity(3);
    for &i in at {
        let (corner, r) = &corners[i];
        if corner.convex || (r - radius).abs() > tolerance::LINEAR || !matches!(corner.path, Path::Line { .. }) {
            return Ok(None);
        }
        for face in &corner.faces {
            if !faces.iter().any(|f| f.0 == face.0) {
                faces.push(face.clone());
            }
        }
        // (The edge's direction away from the corner.)
        along.push(if corner.origin.distance(vertex) <= tolerance::LINEAR { corner.tangent } else { -corner.tangent });
    }
    if faces.len() != 3 || faces.iter().any(|f| !matches!(f.1, Surface::Plane(_))) {
        return Ok(None);
    }
    // The ball's centre: `radius` out from each plane (their normals facing out of the
    // material, into the corner's opening).
    let normals: Vec<Vector> = faces
        .iter()
        .map(|f| {
            let (u, v) = f.1.parameters(vertex).unwrap_or((0.0, 0.0));
            let (_, du, dv) = f.1.d1(u, v);
            du.cross(dv).normalized() * f.2
        })
        .collect();
    // (Columns: the normals' x, y and z components.)
    let Some(c) = solve3([0, 1, 2].map(|k| [normals[0], normals[1], normals[2]].map(|n| [n.x, n.y, n.z][k])), [radius; 3]) else { return Ok(None) };
    let center = vertex + Vector::new(c[0], c[1], c[2]);
    // The box: from the corner along its three edges as far as reaches the centre.
    let Some(t) = solve3([0, 1, 2].map(|k| [along[k].x, along[k].y, along[k].z]), c) else { return Ok(None) };
    if t.iter().any(|&t| !(t > tolerance::LINEAR)) {
        return Ok(None);
    }
    let sides = [0, 1, 2].map(|k| along[k] * t[k]);
    let mut points = Vec::with_capacity(8);
    for mask in 0..8 {
        points.push((0..3).filter(|k| mask & (1 << k) != 0).fold(vertex, |p, k| p + sides[k]));
    }
    let Some(solid) = convex_solid(model, &points)? else { return Ok(None) };
    let frame = Frame::new(center, Direction::Z, Direction::X);
    let ball = crate::primitives::Sphere::new(radius).with_frame(frame).build(model)?;
    let mut fill = boolean::difference(model, solid, ball)?;
    // (Where the edges are not square to one another the box reaches past the centre along
    // them, where the ball rolling away along each edge (from the centre on) leaves room:
    // that taken from it too.)
    let square = (0..3).all(|i| (0..i).all(|j| along[i].normalized().dot(along[j].normalized()).abs() <= tolerance::ANGULAR.sqrt()));
    if !square {
        let reach = 2.0 * t.iter().zip(&along).map(|(t, a)| t * a.length()).sum::<f64>() + radius;
        for a in &along {
            let Some(z) = Direction::try_from_vector(*a) else { continue };
            let rolled = crate::primitives::Cylinder::new(radius, reach).with_frame(Frame::from_z(center, z)).build(model)?;
            fill = boolean::difference(model, fill, rolled)?;
        }
    }
    Ok(Some(fill))
}

/// [`concave_corner_fill`] where the three fillets may run along arcs and the faces may be
/// cylinders (a hub standing on a plate against a rib's side, rounded at its root and the
/// rib's): the ball touching the three faces, and the region whose nearest point among the
/// ball's possible centres is that centre (on the corner's side of the planes through it
/// square to the three paths the ball rolls away along), within the corner's opening (on the
/// air's side of the three faces), less the ball. The fillets stop square at the corner, as
/// before.
fn concave_round_corner_fill(model: &mut Model, corners: &[(Corner, f64)], at: &[usize], vertex: Point) -> Result<Option<Shape>> {
    let [first, ..] = at[..] else { return Ok(None) };
    let radius = corners[first].1;
    let mut faces: Vec<(NodeId, Surface, f64)> = Vec::new();
    for &i in at {
        let (corner, r) = &corners[i];
        if corner.convex || (r - radius).abs() > tolerance::LINEAR {
            return Ok(None);
        }
        for face in &corner.faces {
            if !faces.iter().any(|f| f.0 == face.0) {
                faces.push(face.clone());
            }
        }
    }
    if at.len() != 3 || faces.len() != 3 || faces.iter().any(|f| !matches!(f.1, Surface::Plane(_) | Surface::Cylinder(_)) || f.1.parameters(vertex).is_none()) {
        return Ok(None);
    }
    // Signed distances from the surfaces, positive in the air; the centre lies `radius` out
    // from each (Newton, from where it would lie between their tangent planes).
    let outward = |(_, surface, sign): &(NodeId, Surface, f64), p: Point| -> Option<(Point, Vector)> {
        let (u, v) = surface.parameters(p)?;
        let (foot, du, dv) = surface.d1(u, v);
        Some((foot, du.cross(dv).normalized() * *sign))
    };
    let distance = |face: &(NodeId, Surface, f64), p: Point| outward(face, p).map(|(foot, n)| (p - foot).dot(n));
    let normals: Vec<Vector> = faces.iter().map(|f| outward(f, vertex).map(|(_, n)| n)).collect::<Option<_>>().ok_or_else(|| Error::Failed("no normal at a corner".into()))?;
    let Some(c) = solve3([0, 1, 2].map(|k| [normals[0], normals[1], normals[2]].map(|n| [n.x, n.y, n.z][k])), [radius; 3]) else { return Ok(None) };
    let mut center = vertex + Vector::new(c[0], c[1], c[2]);
    let residual = |p: Point| -> Option<[f64; 3]> { Some([distance(&faces[0], p)? - radius, distance(&faces[1], p)? - radius, distance(&faces[2], p)? - radius]) };
    let h = 1e-7 * radius.max(1.0);
    let mut converged = false;
    for _ in 0..50 {
        let Some(f) = residual(center) else { return Ok(None) };
        if f.iter().all(|x| x.abs() <= 1e-12 * radius.max(1.0)) {
            converged = true;
            break;
        }
        let mut columns = [[0.0; 3]; 3];
        for (k, d) in [Vector::new(h, 0.0, 0.0), Vector::new(0.0, h, 0.0), Vector::new(0.0, 0.0, h)].into_iter().enumerate() {
            let Some(g) = residual(center + d) else { return Ok(None) };
            columns[k] = [(g[0] - f[0]) / h, (g[1] - f[1]) / h, (g[2] - f[2]) / h];
        }
        let Some(step) = solve3(columns, f) else { return Ok(None) };
        center = center - Vector::new(step[0], step[1], step[2]);
    }
    if !converged {
        return Ok(None);
    }
    // The paths the ball rolls away along from the centre, one per fillet: their directions
    // there, away from the corner.
    let mut away = Vec::with_capacity(3);
    for &i in at {
        let corner = &corners[i].0;
        let from_origin = corner.origin.distance(vertex) <= tolerance::LINEAR;
        let along_edge = corner.direction_at(vertex) * if from_origin { 1.0 } else { -1.0 };
        let d = match &corner.path {
            Path::Line { .. } => along_edge,
            Path::Arc { axis, .. } => {
                let z = Vector::from(axis.direction);
                let t = z.cross(center - foot(*axis, center));
                if t.dot(along_edge) >= 0.0 { t } else { -t }
            }
        };
        let Some(d) = Direction::try_from_vector(d) else { return Ok(None) };
        // (The centre past the corner along every path.)
        if (center - vertex).dot(Vector::from(d)) <= tolerance::LINEAR {
            return Ok(None);
        }
        away.push(d);
    }
    let reach = 4.0 * (center.distance(vertex) + radius);
    let mut fill = half_space(model, center, -Vector::from(away[0]), reach)?;
    for d in &away[1..] {
        let side = half_space(model, center, -Vector::from(*d), reach)?;
        fill = boolean::intersection(model, fill, side)?;
    }
    for (face, n) in faces.iter().zip(&normals) {
        fill = match &face.1 {
            Surface::Plane(_) => {
                let side = half_space(model, vertex, *n, reach)?;
                boolean::intersection(model, fill, side)?
            }
            Surface::Cylinder(cylinder) => {
                let axis = surface_axis(&face.1);
                let z = Vector::from(axis.direction);
                let foot = foot(axis, vertex);
                // (Its normal facing its axis, a hole: the air inside it.)
                let hole = n.dot(foot - vertex) > 0.0;
                let frame = Frame::new(foot - z * reach, axis.direction, Direction::from_vector(perpendicular(z)));
                let solid = crate::primitives::Cylinder::new(cylinder.radius(), 2.0 * reach).with_frame(frame).build(model)?;
                if hole { boolean::intersection(model, fill, solid)? } else { boolean::difference(model, fill, solid)? }
            }
            _ => unreachable!(),
        };
    }
    let ball = crate::primitives::Sphere::new(radius).with_frame(Frame::new(center, Direction::Z, Direction::X)).build(model)?;
    let fill = boolean::difference(model, fill, ball)?;
    Ok(model.explore(fill, NodeKind::Solid).next().is_some().then_some(fill))
}

/// A fillet tool's faces as made from the `edges` it rounds (for the history: the faces the
/// tool leaves in the result, its fillet, come from them).
fn record_tool(model: &Model, tool: Shape, edges: &[NodeId]) {
    for face in model.explore(tool, NodeKind::Face) {
        for &edge in edges {
            boolean::record(model.uid(), edge, face.node);
        }
    }
}

/// Failures of fillets rolled all at once after which rolling them one after another does
/// not succeed either (on OCCT's tests and the public CadQuery scripts, never once), only
/// slowly: the tools are tried next instead.
const NOT_IN_TURN: &[&str] = &[
    "a fillet's end passing from face to face away from the edge between them",
    "two fillets joining at a vertex whose far contacts miss the edge between their far faces",
    "the fillet turns too sharply",
    "a fillet ending across several faces where a contact misses its edge",
    "a fillet edge must bound two faces",
    "two fillets of opposite kinds meeting at a vertex",
    "a fillet's contact curve does not reach the free edge",
    "no fillet section here (no convergence)",
    ball::NOT_REACHED,
    "a fillet's end not found passing from face to face round its vertex",
    "rolling-ball fillets ending at vertices with more than three faces",
    "a degenerate edge has no fillet",
];

/// Whether fillets rolled all at once failed as [`NOT_IN_TURN`] has it.
fn not_in_turn(e: &Error) -> bool {
    matches!(e, Error::InvalidInput(m) if NOT_IN_TURN.iter().any(|known| m.starts_with(known)))
}

/// Whether `corner`'s fillet of `radius` (along a straight edge) would touch its faces off
/// their bounds: where the ball must roll on onto the faces beyond. (At a concave edge, only
/// across a smooth edge onto a face bulging out of the solid: see [`runover::rolls_off`].)
fn rolls_off(model: &Model, shape: Shape, corner: &Corner, radius: f64) -> bool {
    rolls_off_among(model, shape, &model.unique_subshapes(shape, NodeKind::Face), corner, radius, &runover::KnownFaces::default(), false)
}

/// [`rolls_off`], the shape's faces given (and those measured already).
fn rolls_off_among(model: &Model, shape: Shape, faces: &[Shape], corner: &Corner, radius: f64, known: &runover::KnownFaces, narrowing: bool) -> bool {
    let Path::Line { length } = corner.path else { return false };
    let Ok((_, t1, t2)) = corner.ball(radius) else { return false };
    let find = |node: NodeId| faces.iter().copied().find(|f| f.node == node);
    let (Some(a), Some(b)) = (find(corner.faces[0].0), find(corner.faces[1].0)) else { return false };
    runover::rolls_off(model, Some((shape, corner.convex)), [a, b], corner.tangent, length, [t1, t2], [corner.origin, corner.end], known, narrowing)
}

/// Whether the ball of the fillet along `corner` (straight and convex), of radius `radius(s)`
/// at the fraction `s` of the edge's length from its start, cannot fit between the edge's
/// faces of `shape`. A fillet's ball must touch each face on the face. It cannot where,
/// somewhere along the edge (but for its very ends), it would touch one off its bounds with
/// nothing of that face past the contact (the face narrower than the ball's reach; not a
/// groove the ball passes over, which OCCT rounds across, as blend simple Y2) while its
/// centre lies outside the solid: the ball then touches the faces from beyond the material,
/// as round an edge of a box with a radius wider than one of the faces there. OCCT's fillet
/// fails there (`StdFail_NotDone`: on a 5.3 x 5.33 box edge it rounds r 5.29 and refuses
/// 5.31). A ball rolling on over a narrow face it swallows keeps its centre within the solid,
/// and is left to the run-over fillet. (Not a port of OCCT's walking: the fillet's own
/// condition, its contacts on its faces, told from the ball's sections.)
fn ball_cannot_fit(model: &Model, shape: Shape, corner: &Corner, radius: &dyn Fn(f64) -> f64) -> Result<bool> {
    let Path::Line { length } = corner.path else { return Ok(false) };
    if !corner.convex {
        return Ok(false);
    }
    let faces = model.unique_subshapes(shape, NodeKind::Face);
    let find = |node: NodeId| faces.iter().copied().find(|f| f.node == node);
    let (Some(a), Some(b)) = (find(corner.faces[0].0), find(corner.faces[1].0)) else { return Ok(false) };
    let known = runover::KnownFaces::default();
    let mut solid = None;
    const SAMPLES: usize = 16;
    for i in 0..=SAMPLES {
        let f = 0.02 + 0.96 * i as f64 / SAMPLES as f64;
        let Ok((center, t1, t2)) = corner.ball(radius(f)) else { continue };
        let along = corner.tangent.normalized() * (f * length);
        // (A contact off its face with nothing of the face past it: the face too narrow for
        // the ball there, not a groove or hole the ball passes over.)
        let off = [(a, t1), (b, t2)].into_iter().any(|(face, t)| {
            runover::off_face(model, face, t + along, length, [corner.origin, corner.end], &known, false) && !runover::face_beyond(model, face, t + along, t - corner.origin, &known)
        });
        if !off {
            continue;
        }
        let classifier = match &solid {
            Some(c) => c,
            None => solid.insert(boolean::PointClassifier::new(model, shape)?),
        };
        if classifier.locate(center + along) == boolean::PointLocation::Outside {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the chamfer along `corner` (straight), cut `distances` back along its two faces,
/// cuts a face of `shape` off its bounds into nothing: somewhere along the edge (but for its
/// very ends, and where a face narrows to the edge's end) a line the cut runs through lies off
/// its face and outside the solid, beyond the face's far edge, as along an edge of a box
/// chamfered deeper than a face there is wide. Each cut must stay on its faces; the chamfer
/// has no answer otherwise, and OCCT's fails there too, its walking finding no section. (A
/// line off its face but within the solid, as where the face narrows toward the edge's end
/// and the cut runs on into the face beyond, is left to the chamfer as OCCT makes it. This is
/// the chamfer's own condition, not a port of that walking.)
fn cut_off_faces(model: &Model, shape: Shape, corner: &Corner, distances: [f64; 2]) -> Result<bool> {
    let Path::Line { length } = corner.path else { return Ok(false) };
    let faces = model.unique_subshapes(shape, NodeKind::Face);
    let find = |node: NodeId| faces.iter().copied().find(|f| f.node == node);
    let (Some(a), Some(b)) = (find(corner.faces[0].0), find(corner.faces[1].0)) else { return Ok(false) };
    let feet = [corner.chamfer_foot(0, distances[0])?, corner.chamfer_foot(1, distances[1])?];
    let known = runover::KnownFaces::default();
    let mut solid = None;
    const SAMPLES: usize = 16;
    for i in 0..=SAMPLES {
        let along = corner.tangent.normalized() * (length * (0.02 + 0.96 * i as f64 / SAMPLES as f64));
        for (face, t) in [(a, feet[0]), (b, feet[1])] {
            if !runover::off_face(model, face, t + along, length, [corner.origin, corner.end], &known, false) {
                continue;
            }
            let classifier = match &solid {
                Some(c) => c,
                None => solid.insert(boolean::PointClassifier::new(model, shape)?),
            };
            if classifier.locate(t + along) == boolean::PointLocation::Outside {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// `op` on `shape` where it has solids; on the solids closed shells bound, given back as
/// shells; and on an open shell (alone) as the solid it bounds with its offset back by
/// twice `reach` (the largest radius or distance) and walls between the two's free edges,
/// the faces of the offset and the walls then left out of the result: the rounding made on
/// the shell's side and ending at its free edges. `op` is given how to find an edge of
/// `shape` again in what it is given (itself but on an open shell, where the faces are sewn
/// anew).
fn on_solids(model: &mut Model, shape: Shape, reach: f64, op: impl Fn(&mut Model, Shape, &dyn Fn(&Model, Shape, Shape) -> Option<Shape>) -> Result<Shape>) -> Result<Shape> {
    let same = |_: &Model, _: Shape, edge: Shape| Some(edge);
    if !model.unique_subshapes(shape, NodeKind::Solid).is_empty() {
        return op(model, shape, &same);
    }
    let shells = model.unique_subshapes(shape, NodeKind::Shell);
    let closed = |model: &Model, s: Shape| crate::topology::ShellId::try_from(s.node).is_ok_and(|id| model.is_closed_shell(id));
    if let [shell] = shells[..] {
        if !closed(model, shell) && reach > 0.0 {
            // (Directly first: cut by their tools, a shell's convex edges are rounded as
            // they are.)
            if let Ok(direct) = op(model, shape, &same) {
                return Ok(direct);
            }
            return on_open_shell(model, shell, 2.0 * reach, op);
        }
    }
    if shells.is_empty() || !shells.iter().all(|&s| closed(model, s)) {
        return op(model, shape, &same);
    }
    let compound = model.new_empty(NodeKind::Compound);
    for shell in shells {
        let solid = model.new_empty(NodeKind::Solid);
        model.add(solid, shell)?;
        // (Its faces facing out.)
        let solid = if volume_of(model, solid) < 0.0 {
            let turned = model.new_empty(NodeKind::Solid);
            model.add(turned, shell.reversed())?;
            turned
        } else {
            solid
        };
        model.add(compound, solid)?;
    }
    let result = op(model, compound, &same)?;
    let shells = model.unique_subshapes(result, NodeKind::Shell);
    match &shells[..] {
        [one] => Ok(*one),
        many => {
            let out = model.new_empty(NodeKind::Compound);
            for &s in many {
                model.add(out, s)?;
            }
            Ok(out)
        }
    }
}

/// [`on_solids`] on an open shell: `shell` closed by its offset back by `depth` and the walls
/// between the two's free edges into a solid, `op` on it, and the faces of the result not on
/// the offset or the walls as a shell.
fn on_open_shell(model: &mut Model, shell: Shape, depth: f64, op: impl Fn(&mut Model, Shape, &dyn Fn(&Model, Shape, Shape) -> Option<Shape>) -> Result<Shape>) -> Result<Shape> {
    use crate::geometry::ParametricCurve;
    let back = crate::offset::shape(model, shell, -depth, crate::offset::Join::Intersection)?;
    // The free edges: used once (a seam twice, in its face).
    let free = |model: &Model, s: Shape| -> Vec<Shape> {
        let mut uses: Vec<(NodeId, usize, Shape)> = Vec::new();
        for e in model.explore(s, NodeKind::Edge) {
            match uses.iter_mut().find(|u| u.0 == e.node) {
                Some(u) => u.1 += 1,
                None => uses.push((e.node, 1, e)),
            }
        }
        uses.into_iter().filter(|u| u.1 == 1 && !model.is_degenerate(u.2)).map(|u| u.2).collect()
    };
    let middle = |model: &Model, e: Shape| model.edge_curve(Shape { orientation: Orientation::Forward, ..e }).map(|(c, a, b)| c.point(0.5 * (a + b)));
    let theirs: Vec<(Shape, Point)> = free(model, back).into_iter().filter_map(|e| Some((e, middle(model, e)?))).collect();
    let mut faces: Vec<Shape> = model.unique_subshapes(shell, NodeKind::Face);
    let mut left_out: Vec<Surface> = model.unique_subshapes(back, NodeKind::Face).iter().filter_map(|&f| model.surface(f).map(|s| s.transformed(&f.placement))).collect();
    faces.extend(model.unique_subshapes(back, NodeKind::Face));
    for e in free(model, shell) {
        let Some(m) = middle(model, e) else { continue };
        let Some(&(other, _)) = theirs.iter().min_by(|a, b| a.1.distance(m).total_cmp(&b.1.distance(m))) else {
            return Err(Error::Failed("a free edge of the shell without its offset".into()));
        };
        let (a, b) = (crate::make::wire(model, &[e])?, crate::make::wire(model, &[other])?);
        let wall = crate::loft::loft(model, &[a, b], &crate::loft::LoftOptions { solid: false, ruled: true, ..Default::default() })?.shape;
        for f in model.unique_subshapes(wall, NodeKind::Face) {
            left_out.extend(model.surface(f).map(|s| s.transformed(&f.placement)));
            faces.push(f);
        }
    }
    // (Sewn within the shell's tolerances: a tolerant shell's edges stray from its faces.)
    let gap = model.unique_subshapes(shell, NodeKind::Edge).iter().map(|&e| model.tolerance(e)).fold(tolerance::LINEAR, f64::max);
    let sewn = crate::sew::sew(model, &faces, &crate::sew::SewOptions { tolerance: 2.0 * gap + tolerance::LINEAR, ..Default::default() })?;
    let shells = model.unique_subshapes(sewn, NodeKind::Shell);
    let [closed] = shells[..] else {
        return Err(Error::Failed(format!("the shell and its offset back sewn into {} shells, not one", shells.len())));
    };
    let solid = model.new_empty(NodeKind::Solid);
    model.add(solid, closed)?;
    let solid = if volume_of(model, solid) < 0.0 {
        let turned = model.new_empty(NodeKind::Solid);
        model.add(turned, closed.reversed())?;
        turned
    } else {
        solid
    };
    // An edge of the shell found again on the solid by its curve (within the tolerances it
    // was sewn within).
    let found = move |model: &Model, solid: Shape, edge: Shape| -> Option<Shape> {
        let (curve, first, last) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge })?;
        let size = curve.point(first).distance(curve.point(0.5 * (first + last))) + curve.point(0.5 * (first + last)).distance(curve.point(last));
        let tol = (1e-6 * size.max(1.0)).max(2.0 * gap + tolerance::LINEAR);
        model
            .unique_subshapes(solid, NodeKind::Edge)
            .into_iter()
            .filter_map(|e| {
                let (c, a, b) = model.edge_curve(Shape { orientation: Orientation::Forward, ..e })?;
                let near = |p: Point| crate::geometry::extrema::nearest_on_curve(p, &curve, first, last).distance;
                let gap = near(c.point(a)).max(near(c.point(b))).max(near(c.point(0.5 * (a + b))));
                (gap <= tol).then_some((e, gap))
            })
            .min_by(|x, y| x.1.total_cmp(&y.1))
            .map(|(e, _)| Shape { orientation: edge.orientation, ..e })
    };
    // (Taken only where the solid comes out as sound as it went in: else a wrong shell.)
    let before = fault_kinds(model, solid);
    let result = op(model, solid, &found).and_then(|r| sound(model, &before, r))?;
    // The result's faces on neither the offset nor the walls (the middle of their surface's
    // range over them on one of those: a face of the shell's side is no nearer them than the
    // depth, but at their edges), as a shell.
    let on_left_out = |model: &Model, f: Shape| -> bool {
        let Some(surface) = model.surface(f).map(|s| s.transformed(&f.placement)) else { return false };
        let (u0, u1, v0, v1) = model.face_uv_bounds(f);
        let points = [surface.point(0.5 * (u0 + u1), 0.5 * (v0 + v1))];
        let tol = 1e-6 * depth + 2.0 * gap + tolerance::LINEAR;
        left_out.iter().any(|w| points.iter().all(|&p| crate::geometry::extrema::nearest_on_surface(p, w, None).2 <= tol))
    };
    let kept: Vec<Shape> = model.explore(result, NodeKind::Face).filter(|&f| !on_left_out(model, f)).collect();
    let out = model.new_empty(NodeKind::Shell);
    for f in kept {
        model.add(out, f)?;
    }
    Ok(out)
}

/// `edges`, each found again on `shape` by `found` (see [`on_solids`]).
fn remapped<T: Copy>(model: &Model, shape: Shape, edges: &[T], edge: impl Fn(&T) -> Shape, with_edge: impl Fn(&T, Shape) -> Option<T>, found: &dyn Fn(&Model, Shape, Shape) -> Option<Shape>) -> Result<Vec<T>> {
    edges
        .iter()
        .map(|e| found(model, shape, edge(e)).and_then(|c| if c == edge(e) { Some(*e) } else { with_edge(e, c) }))
        .collect::<Option<Vec<T>>>()
        .ok_or_else(|| Error::Failed("an edge to round not found again on the shell made solid".into()))
}

/// Where two straight corners' tools meet at an end of their edges, at an angle, on a plane
/// they share, at a corner concave on that plane (a pocket's rim), and no third there: per
/// corner and end, the vertex and the normal of the mitre plane there (through the vertex,
/// along the bisector of the two edges and the plane's normal), pointing to the corner's own
/// edge. The tools then run past the vertex and are cut back to the mitre, as OCCT mitres
/// them.
fn mitres(corners: &[(Corner, f64)]) -> Vec<[Option<(Point, Vector)>; 2]> {
    // The direction from an end of the edge into it.
    let inward = |c: &Corner, at_end: bool| -> Vector {
        let p = if at_end { c.end } else { c.origin };
        c.direction_at(p) * if at_end { -1.0 } else { 1.0 }
    };
    corners
        .iter()
        .enumerate()
        .map(|(i, (corner, _))| {
            [false, true].map(|at_end| -> Option<(Point, Vector)> {
                // (Straight edges only: where an arc's blend meets another's, their surfaces
                // meet otherwise.)
                // (Concave ones too: two root rounds meeting at a sharp outside corner of a
                // boss, run on past it and cut back to the mitre, where
                // `outside_corner_partners` does not meet them otherwise.)
                if !matches!(corner.path, Path::Line { .. }) {
                    return None;
                }
                let p = if at_end { corner.end } else { corner.origin };
                let others: Vec<(usize, bool)> = corners
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| *j != i)
                    .flat_map(|(j, (o, _))| {
                        let mut ends = Vec::new();
                        if !o.ends().is_empty() {
                            if o.origin.distance(p) <= tolerance::LINEAR {
                                ends.push((j, false));
                            }
                            if o.end.distance(p) <= tolerance::LINEAR {
                                ends.push((j, true));
                            }
                        }
                        ends
                    })
                    .collect();
                let [(j, other_end)] = others[..] else { return None };
                let other = &corners[j].0;
                if other.convex != corner.convex || !matches!(other.path, Path::Line { .. }) {
                    return None;
                }
                let (di, dj) = (inward(corner, at_end), inward(other, other_end));
                if di.dot(dj).abs() >= 1.0 - tolerance::ANGULAR {
                    return None;
                }
                // The plane both edges bound (one face, or faces lying on one plane on the same
                // side of it, as a union leaves a face split along its seam).
                let k = corner.faces.iter().position(|f| other.faces.iter().any(|g| g.0 == f.0 || on_one_plane(f, g)))?;
                let Surface::Plane(plane) = untrimmed(&corner.faces[k].1) else { return None };
                // (Only where the corner is concave on it: the other edge leaving the vertex
                // away from the side of this one the plane's face lies on. At a convex corner
                // the tools, square at their ends, meet as they should cutting each other.)
                if dj.dot(corner.into[k]) >= 0.0 {
                    return None;
                }
                let n = Vector::from(plane.normal());
                let b = di + dj;
                let m = b.cross(n);
                if !(m.length() > 1e-9) {
                    return None;
                }
                let m = m.normalized();
                Some((p, if m.dot(di) > 0.0 { m } else { -m }))
            })
        })
        .collect()
}

/// Where two straight convex fillets of one radius meet at a vertex on a plane they share,
/// concave on it (as [`mitres`] finds them), their other faces planes square to it meeting
/// in a concave edge from the vertex (the pivot) at least the radius long: the ball rolling
/// along either fillet reaches the pivot at the vertex, a radius below the plane, and swings
/// round it on to the other, its centre on a circle of the radius about the pivot. What it
/// sweeps there is a horn torus, of the radius both ways, about the pivot. Per such vertex,
/// the two corners and their ends there (`(i, end of i, j, end of j)`), the pivot's axis
/// (from the vertex, oriented for the ball to turn about it from corner `i`'s wall to corner
/// `j`'s), and the angle it turns through.
///
/// The test is OCCT's `ToricRotule` (ChFi3d_FilBuilder_C2.cxx: three planes, the third square
/// to the other two, two constant fillets of one radius; here to kentron's linear tolerance) at a vertex OCCT finds
/// `c1rotule` (both fillets ending on one face, their ends on one pivot). OCCT tries
/// `PerformTwoCornerbyInter` there first, the two fillets cut where they meet (a mitre), and
/// builds the torus only where that fails: on an L-prism it succeeds, and leaves material
/// out under the fillets at the corner, which the ball rolling in the solid does reach (the
/// mitre lies within the rolling ball's opening of the solid and is short of it by exactly
/// 2(1 − π/4)(5/3 − π/2)r³ over an L-prism's two corners: 89.92708 mm³ against the
/// opening's 89.94815 for w 6.355, t 3.347, d 9.662, h 2.348, r 0.8, OCCT 8.1 and the mitre
/// alike; a voxel rolling-ball opening of the unfilleted prism finds the mitred results
/// missing material there and nowhere extra). kentron departs from OCCT's branch order
/// here: it builds the torus (OCCT's `ChFiKPart_MakeRotule`) wherever `ToricRotule` holds,
/// and leaves the mitre for the other vertices.
fn toric_corners(model: &Model, shape: Shape, corners: &[(Corner, f64)], mitred: &[[Option<(Point, Vector)>; 2]]) -> Vec<(usize, usize, usize, usize, Axis, f64)> {
    // Radii equal, and walls square to the shared plane (unit normals' products), to
    // kentron's linear tolerance.
    let tol = tolerance::LINEAR;
    let mut found = Vec::new();
    let plane_normal = |f: &(NodeId, Surface, f64)| match untrimmed(&f.1) {
        // (Pointing out of the material.)
        Surface::Plane(p) => Some(Vector::from(p.normal()) * f.2),
        _ => None,
    };
    let edges = model.unique_subshapes(shape, NodeKind::Edge);
    for (i, (corner, radius)) in corners.iter().enumerate() {
        for ki in 0..2 {
            let Some((p, _)) = mitred[i][ki] else { continue };
            let Some((j, kj)) = corners.iter().enumerate().find_map(|(j, (o, _))| {
                (j > i).then_some(())?;
                [o.origin, o.end].iter().position(|q| q.distance(p) <= tolerance::LINEAR).filter(|&e| mitred[j][e].is_some()).map(|e| (j, e))
            }) else {
                continue;
            };
            let (other, other_radius) = &corners[j];
            if (radius - other_radius).abs() >= tol {
                continue;
            }
            // The shared face (one plane), and each fillet's other face, its wall.
            let Some((fi, fj)) = (0..2).find_map(|a| (0..2).find(|&b| corner.faces[a].0 == other.faces[b].0 || on_one_plane(&corner.faces[a], &other.faces[b])).map(|b| (a, b))) else { continue };
            let (face, wall_i, wall_j) = (&corner.faces[fi], &corner.faces[1 - fi], &other.faces[1 - fj]);
            let (Some(n), Some(ni), Some(nj)) = (plane_normal(face), plane_normal(wall_i), plane_normal(wall_j)) else { continue };
            if n.dot(ni).abs() >= tol || n.dot(nj).abs() >= tol {
                continue;
            }
            // The pivot: the one other edge at the vertex where faces meet at an angle (seams
            // of a face split along one plane aside), the walls' concave edge, square to the
            // plane, reaching the ball's contact a radius below it (OCCT's common points of
            // both fillets on one arc).
            let mut pivot = None;
            let mut others = 0;
            for &e in &edges {
                if corner.edges.contains(&e.node) || other.edges.contains(&e.node) {
                    continue;
                }
                let (a, b) = model.edge_vertices(e);
                let (pa, pb) = (model.point(a), model.point(b));
                let far = if pa.distance(p) <= tolerance::LINEAR {
                    pb
                } else if pb.distance(p) <= tolerance::LINEAR {
                    pa
                } else {
                    continue;
                };
                if smooth(model, shape, e) {
                    continue;
                }
                others += 1;
                let Ok(Some(c)) = Corner::of(model, shape, e, false) else { continue };
                let walls = |f: &(NodeId, Surface, f64)| [wall_i, wall_j].map(|w| f.0 == w.0 || on_one_plane(f, w));
                let ([a0, b0], [a1, b1]) = (walls(&c.faces[0]), walls(&c.faces[1]));
                if matches!(c.path, Path::Line { .. }) && !c.convex && ((a0 && b1) || (b0 && a1)) && c.tangent.normalized().dot(n).abs() >= 1.0 - tolerance::ANGULAR && (far - p).dot(n) < 0.0 && far.distance(p) >= radius - tolerance::LINEAR {
                    pivot = Some(c);
                }
            }
            if others != 1 || pivot.is_none() {
                continue;
            }
            // (OCCT's `dpl1`, `dpl2`: the walls' normals into the material, along which the
            // ball's centre lies from the pivot; the angle between them is what it turns.)
            let (di, dj) = (-ni.normalized(), -nj.normalized());
            let alpha = di.angle(dj);
            let d = di.cross(dj);
            if !(alpha > tolerance::ANGULAR && d.length() > 1e-9) {
                continue;
            }
            found.push((i, ki, j, kj, Axis::new(p, Direction::from_vector(d)), alpha));
        }
    }
    found
}

/// The ends of the concave straight `corners` at the apex of a horn torus (see
/// [`runover::roll_past`]): no other fillet meeting the end, the edge's faces planes, and the
/// end's other faces a torus of equal radii about the edge's line, centred at the end, and
/// a cylinder of that radius along each wall, its axis that radius into the material from
/// the end, square to the edge (a rim rounded by `toric_corners`'s torus before), all three
/// convex.
fn apex_ends(model: &Model, shape: Shape, corners: &[(Corner, f64)]) -> Vec<runover::Apex> {
    let mut found = Vec::new();
    let outward = |face: Shape, surface: &Surface, q: Point| -> Option<Vector> {
        let (u, v) = surface.parameters(q)?;
        let (_, du, dv) = surface.d1(u, v);
        let n = du.cross(dv);
        (n.length() > 1e-12).then(|| n.normalized() * if face.orientation == Orientation::Reversed { -1.0 } else { 1.0 })
    };
    for (i, (corner, radius)) in corners.iter().enumerate() {
        if corner.convex || !matches!(corner.path, Path::Line { .. }) {
            continue;
        }
        let walls = corner.faces.each_ref().map(|f| match untrimmed(&f.1) {
            // (Into the material.)
            Surface::Plane(p) => Some(Vector::from(p.normal()) * -f.2),
            _ => None,
        });
        let [Some(d0), Some(d1)] = walls else { continue };
        for (k, p) in [corner.origin, corner.end].into_iter().enumerate() {
            if corners.iter().enumerate().any(|(j, (other, _))| j != i && other.ends().iter().any(|q| q.distance(p) <= tolerance::LINEAR)) {
                continue;
            }
            let out = corner.tangent * if k == 0 { -1.0 } else { 1.0 };
            let mut faces: Vec<Shape> = Vec::new();
            for face in model.explore(shape, NodeKind::Face) {
                if corner.faces.iter().any(|f| f.0 == face.node) || faces.iter().any(|f| f.node == face.node) {
                    continue;
                }
                if model.explore(face, NodeKind::Vertex).any(|v| model.point(v).distance(p) <= tolerance::LINEAR) {
                    faces.push(face);
                }
            }
            if faces.len() != 3 {
                continue;
            }
            let surfaces: Vec<Option<Surface>> = faces.iter().map(|&f| model.surface(f).map(|s| untrimmed(s).transformed(&f.placement))).collect();
            let Some(t) = surfaces.iter().position(|s| matches!(s, Some(Surface::Torus(_)))) else { continue };
            let Some(Surface::Torus(torus)) = &surfaces[t] else { continue };
            let (origin, z, major, r) = (torus.frame().origin(), Vector::from(torus.frame().z()), torus.major_radius(), torus.minor_radius());
            if (major - r).abs() > tolerance::LINEAR || origin.distance(p) > tolerance::LINEAR || z.cross(corner.tangent).length() > tolerance::ANGULAR {
                continue;
            }
            // (Convex: its normal out of the material along the edge at the top of its tube
            // halfway round.)
            let bisector = (d0 + d1).normalized();
            if !outward(faces[t], surfaces[t].as_ref().expect("a torus"), p + out * r + bisector * r).is_some_and(|n| n.dot(out) > 1.0 - tolerance::ANGULAR) {
                continue;
            }
            // Each wall's cylinder.
            let mut cylinders = [None, None];
            for (w, d) in [d0, d1].into_iter().enumerate() {
                let foot = p + d * r;
                let along = corner.into[w];
                cylinders[w] = (0..3).filter(|&f| f != t).find(|&f| match &surfaces[f] {
                    Some(Surface::Cylinder(c)) => {
                        let axis = Vector::from(c.frame().z());
                        let off = (foot - c.frame().origin()) - axis * (foot - c.frame().origin()).dot(axis);
                        let top = foot + out * r;
                        (c.radius() - r).abs() <= tolerance::LINEAR
                            && off.length() <= tolerance::LINEAR
                            && axis.cross(along).length() <= tolerance::ANGULAR
                            && outward(faces[f], surfaces[f].as_ref().expect("a cylinder"), top).is_some_and(|n| n.dot(out) > 1.0 - tolerance::ANGULAR)
                    }
                    _ => false,
                });
            }
            let [Some(c0), Some(c1)] = cylinders else { continue };
            if c0 == c1 {
                continue;
            }
            found.push(runover::Apex { vertex: p, out, inward: [d0, d1], along: corner.into, rim: r, radius: *radius, faces: [faces[c0], faces[c1], faces[t]] });
        }
    }
    found
}

/// The tool OCCT's `ChFiKPart_MakeRotule` corner leaves to cut: the region between the corner
/// and the horn torus about `axis` (through the vertex, the pivot's line), swept by corner
/// `i`'s cross-section at its end `ki` turned about the pivot through `angle` on to the other
/// fillet's. The section's leg on the wall lies on the pivot itself, the torus's apex where
/// the ball touches it a radius below the plane.
fn toric_tool(model: &mut Model, corner: &Corner, ki: usize, radius: f64, axis: Axis, angle: f64) -> Result<Shape> {
    let section = corner.section(model, radius)?;
    let section = match corner.path {
        Path::Line { length } if ki == 1 => section.moved(&Transform::translation(corner.tangent * length)),
        _ => section,
    };
    Ok(sweep::revolve(model, section, axis, angle)?.shape)
}

/// Corner `i`'s mitres, with those at ends where the other corner's radius differs (by more
/// than the linear tolerance) replaced by the plane through the end square to the other
/// edge, along the face both bound (its normal facing this corner's own edge); and those
/// other corners, each with the end of theirs to run its tool on past.
fn unequal_mitres(corners: &[(Corner, f64)], mitred: &[[Option<(Point, Vector)>; 2]], i: usize) -> ([Option<(Point, Vector)>; 2], Vec<(usize, [Option<(Point, Vector)>; 2])>) {
    let (corner, radius) = &corners[i];
    let mut mitre = mitred[i];
    let mut shared = Vec::new();
    for k in 0..2 {
        let Some((p, _)) = mitre[k] else { continue };
        let found = corners.iter().enumerate().find_map(|(j, (other, _))| {
            if j == i || mitred[j].iter().all(Option::is_none) {
                return None;
            }
            [other.origin, other.end].iter().position(|q| q.distance(p) <= tolerance::LINEAR).filter(|&e| mitred[j][e].is_some()).map(|e| (j, e))
        });
        let Some((j, e)) = found else { continue };
        let (other, r) = &corners[j];
        if (r - radius).abs() <= tolerance::LINEAR {
            continue;
        }
        // The other edge's direction from the end, and the normal of the face both bound.
        let q = if e == 1 { other.end } else { other.origin };
        let dj = other.direction_at(q) * if e == 1 { -1.0 } else { 1.0 };
        let di = corner.direction_at(p) * if k == 1 { -1.0 } else { 1.0 };
        let n = di.cross(dj);
        let square = dj.cross(n);
        if !(square.length() > 1e-9) {
            continue;
        }
        let square = square.normalized();
        mitre[k] = Some((p, if square.dot(di) > 0.0 { square } else { -square }));
        let mut ends = [None, None];
        ends[e] = mitred[j][e];
        shared.push((j, ends));
    }
    (mitre, shared)
}

/// One concave fillet's end at a sharp outside corner where another concave fillet ends
/// (see [`outside_corner_partners`]): the other fillet, and the normals, pointing to each
/// fillet's own side, of the planes through the vertex bounding where each fillet's wall
/// stands beside it.
#[derive(Clone, Copy)]
struct OutsideEnd {
    other: usize,
    own: Vector,
    theirs: Vector,
}

/// Where two concave fillets end at one vertex, no third there, the vertex a sharp outside
/// corner on a face both fillets bound (the root rounds of a boss meeting at its outside
/// corner): per corner and end, the other fillet there.
///
/// The two fillets meet there as CAD parts draw them: each surface carries on past the
/// corner until it meets the other, the material under both. A point beside one fillet's
/// wall (the face other than the shared one), and not beside the other's, lies under that
/// fillet; elsewhere near the corner it lies under both. Beside a wall means on its side of
/// the plane through the edge where the two walls meet (the corner's edge) and along the
/// wall's normal: for a box boss the other wall's plane, for a leaning wall the leaning
/// plane, for a drum's wall the plane through its axis, for walls meeting at a shallow
/// crease the plane square to each across the crease. Where both walls stand square to the
/// shared face and the fillets are straight and of one radius, the fillets so meet on the
/// mitre plane bisecting the corner.
fn outside_corner_partners(corners: &[(Corner, f64)]) -> Vec<[Option<OutsideEnd>; 2]> {
    let end_point = |c: &Corner, k: usize| if k == 1 { c.end } else { c.origin };
    // (From the end into the edge.)
    let inward = |c: &Corner, k: usize| c.direction_at(end_point(c, k)) * if k == 1 { -1.0 } else { 1.0 };
    // (A face's normal out of the material at `p`.)
    let outward = |(_, surface, sign): &(NodeId, Surface, f64), p: Point| -> Option<Vector> {
        let (u, v) = surface.parameters(p)?;
        let (_, du, dv) = surface.d1(u, v);
        Some(du.cross(dv).normalized() * *sign)
    };
    let mut found = vec![[None; 2]; corners.len()];
    for (i, (corner, _)) in corners.iter().enumerate() {
        if corner.convex || corner.ends().is_empty() {
            continue;
        }
        for k in 0..2 {
            let p = end_point(corner, k);
            let at: Vec<(usize, usize)> = corners
                .iter()
                .enumerate()
                .filter(|&(j, (other, _))| j != i && !other.ends().is_empty())
                .flat_map(|(j, (other, _))| (0..2).filter(move |&e| end_point(other, e).distance(p) <= tolerance::LINEAR).map(move |e| (j, e)))
                .collect();
            let [(j, e)] = at[..] else { continue };
            let other = &corners[j].0;
            if other.convex {
                continue;
            }
            let (di, dj) = (inward(corner, k), inward(other, e));
            if di.dot(dj).abs() >= 1.0 - tolerance::ANGULAR {
                continue;
            }
            // The face both bound (or faces on one plane, as a union leaves a face split).
            let shared = (0..2).flat_map(|a| (0..2).map(move |b| (a, b))).find(|&(a, b)| corner.faces[a].0 == other.faces[b].0 || on_one_plane(&corner.faces[a], &other.faces[b]));
            let Some((fi, fj)) = shared else { continue };
            // (Outside on it: each edge leaves the vertex away from the side of the other the
            // shared face lies on. At an inside corner the tools, square at their ends, meet
            // as they should adding to each other.)
            let (_, into_i) = corner.past(k == 1, 0.0);
            let (_, into_j) = other.past(e == 1, 0.0);
            if !(dj.dot(into_i[fi]) < -tolerance::ANGULAR && di.dot(into_j[fj]) < -tolerance::ANGULAR) {
                continue;
            }
            let (Some(ni), Some(nj)) = (outward(&corner.faces[1 - fi], p), outward(&other.faces[1 - fj], p)) else { continue };
            // The corner's edge, and the planes through it along each wall's normal.
            let along = ni.cross(nj);
            if along.length() <= tolerance::ANGULAR.sqrt() {
                continue;
            }
            let (own, theirs) = (ni.cross(along).normalized(), nj.cross(along).normalized());
            let own = if own.dot(di) >= 0.0 { own } else { -own };
            let theirs = if theirs.dot(dj) >= 0.0 { theirs } else { -theirs };
            found[i][k] = Some(OutsideEnd { other: j, own, theirs });
        }
    }
    found
}

/// A concave tool's runs past its edge's ends, on past an outside corner far enough to meet
/// the other fillet there across its whole section (see [`outside_corner_partners`]).
fn outside_corner_runs(corner: &Corner, size: f64, run: [f64; 2], partners: &[Option<OutsideEnd>; 2]) -> [f64; 2] {
    let far = match corner.path {
        Path::Line { .. } => 4.0 * size,
        // (An arc's not round to meet itself.)
        Path::Arc { radius, angle, .. } => (4.0 * size).min(0.5 * (TAU - angle) * radius),
    };
    [0, 1].map(|k| if partners[k].is_some() { run[k].max(far) } else { run[k] })
}

/// How far about an outside corner its fillets' tools are cut to where their walls stand
/// (see [`outside_corner_partners`]): past their runs on past it.
fn outside_corner_reach(size: f64, other: f64) -> f64 {
    6.0 * size.max(other)
}

/// Corner `i`'s tool, run on past its outside corners, kept near each where its wall stands
/// beside it and the other fillet's does not, and with what it shares there with the other
/// fillet's tool run on (taken by the first of the two): see [`outside_corner_partners`].
fn met_past_outside_corners(model: &mut Model, corners: &[(Corner, f64)], partners: &[[Option<OutsideEnd>; 2]], i: usize, tool: Shape) -> Result<Shape> {
    if partners[i].iter().all(Option::is_none) {
        return Ok(tool);
    }
    let mut kept = tool;
    let mut pieces = Vec::new();
    for (k, partner) in partners[i].iter().enumerate() {
        let Some(OutsideEnd { other: j, own, theirs }) = *partner else { continue };
        let p = if k == 1 { corners[i].0.end } else { corners[i].0.origin };
        let reach = outside_corner_reach(corners[i].1, corners[j].1);
        let near = |model: &mut Model| crate::primitives::Cuboid::from_corners(p - Vector::new(reach, reach, reach), p + Vector::new(reach, reach, reach)).build(model);
        // (About the corner, all but where this wall stands beside the tool and the other's
        // does not, taken from it.)
        let beside = half_space(model, p, own, 2.0 * reach)?;
        let not_theirs = half_space(model, p, -theirs, 2.0 * reach)?;
        let beside = boolean::intersection(model, beside, not_theirs)?;
        let around = near(model)?;
        let elsewhere = boolean::difference(model, around, beside)?;
        kept = boolean::difference(model, kept, elsewhere)?;
        if j > i {
            let (other, r) = &corners[j];
            let theirs = other.tool(model, *r, outside_corner_runs(other, *r, [0.0; 2], &partners[j]))?;
            let both = boolean::intersection(model, tool, theirs)?;
            let around = near(model)?;
            pieces.push(boolean::intersection(model, both, around)?);
        }
    }
    let mut joined = false;
    for piece in pieces {
        if model.explore(piece, NodeKind::Solid).next().is_some() {
            kept = boolean::union(model, kept, piece)?;
            joined = true;
        }
    }
    // (The tool's faces on one surface either side of where the piece joins it made one.)
    if joined {
        kept = crate::unify::unify_same_domain(model, kept)?;
    }
    Ok(kept)
}

/// The half-space on the side `towards` points to of the plane through `p` square to it, as
/// a box reaching `reach` about `p`.
fn half_space(model: &mut Model, p: Point, towards: Vector, reach: f64) -> Result<Shape> {
    let x = perpendicular(towards);
    let y = towards.cross(x);
    let frame = Frame::new(p - x * reach - y * reach, Direction::from_vector(towards), Direction::from_vector(x));
    crate::primitives::Cuboid::new(2.0 * reach, 2.0 * reach, reach).with_frame(frame).build(model)
}

/// `result` with the faces of fillets met past an outside corner (see
/// [`outside_corner_partners`]) made one with the pieces of their surfaces the other fillet's
/// tool carried there.
fn merged_past_outside_corners(model: &mut Model, result: Shape, corners: &[(Corner, f64)], partners: &[[Option<OutsideEnd>; 2]]) -> Result<Shape> {
    let near: Vec<(Point, f64)> = corners
        .iter()
        .zip(partners)
        .flat_map(|((corner, radius), ends)| [(corner.origin, ends[0]), (corner.end, ends[1])].into_iter().filter(|(_, partner)| partner.is_some()).map(move |(p, _)| (p, outside_corner_reach(*radius, *radius))))
        .collect();
    if near.is_empty() {
        return Ok(result);
    }
    let faces = model.unique_subshapes(result, NodeKind::Face);
    let merged = |model: &Model, f: Shape| {
        if matches!(model.surface(f).map(untrimmed), Some(Surface::Plane(_)) | None) {
            return false;
        }
        let b = crate::properties::bounding_box(model, f);
        near.iter().any(|&(p, reach)| [(p.x, b.min.x, b.max.x), (p.y, b.min.y, b.max.y), (p.z, b.min.z, b.max.z)].iter().all(|&(q, lo, hi)| q >= lo - reach && q <= hi + reach))
    };
    let kept: crate::hashing::FastSet<NodeId> = faces.iter().filter(|&&f| !merged(model, f)).map(|f| f.node).collect();
    if kept.len() + 1 >= faces.len() {
        return Ok(result);
    }
    crate::unify::unify_same_domain_keeping(model, result, crate::unify::UnifyOptions { faces: true, edges: false, same_surface_only: false }, &kept)
}

/// The tool's runs past its edge's ends, far enough past a mitred end for the mitre to cut
/// it back across its whole section.
fn mitre_runs(corner: &Corner, size: f64, run: [f64; 2], mitre: &[Option<(Point, Vector)>; 2]) -> [f64; 2] {
    // (A concave tool, mitred, runs on as a straight convex one does.)
    let cap = match corner.path {
        Path::Line { length } if !corner.convex => size + length,
        _ => corner.run_cap(size),
    };
    [0, 1].map(|k| if mitre[k].is_some() { run[k].max((4.0 * size).min(cap)) } else { run[k] })
}

/// The tool cut back to its mitres: what lies on its own edge's side of each.
fn mitred_tool(model: &mut Model, tool: Shape, mitre: &[Option<(Point, Vector)>; 2]) -> Result<Shape> {
    let mut tool = tool;
    for &(p, m) in mitre.iter().flatten() {
        let b = crate::properties::bounding_box(model, tool);
        let reach = 4.0 * (b.max - b.min).length().max(1.0);
        let frame = Frame::from_z(p, Direction::from_vector(m));
        let corner = p - Vector::from(frame.x()) * reach - Vector::from(frame.y()) * reach;
        let half = crate::primitives::Cuboid::new(2.0 * reach, 2.0 * reach, reach)
            .with_frame(Frame::new(corner, frame.z(), frame.x()))
            .build(model)?;
        tool = boolean::intersection(model, tool, half)?;
    }
    Ok(tool)
}

/// For each corner (with its tool's size), how far its tool runs past the edge's start and
/// end (0 for not at all): not where another of the edges continues it tangentially (the
/// tools meet there), nor where there is material just past the end, within the strip the
/// tool takes away (a cut would carve a groove into the material carrying on there). Else
/// as far as it may, unless its path comes back into the solid (as an arc's circle may):
/// then only until its cross-section is clear of the solid, and as far again.
fn extensions(model: &Model, shape: Shape, corners: &[(Corner, f64)]) -> Vec<[f64; 2]> {
    let joints: Vec<[bool; 2]> = corners
        .iter()
        .enumerate()
        .map(|(i, (corner, _))| {
            [corner.origin, corner.end].map(|p| {
                let d = corner.direction_at(p);
                corners.iter().enumerate().any(|(j, (other, _))| {
                    j != i
                        && other.ends().iter().any(|q| q.distance(p) <= tolerance::LINEAR)
                        && d.dot(other.direction_at(p)).abs() >= 1.0 - tolerance::ANGULAR
                })
            })
        })
        .collect();
    // (The shape prepared once for all the points.)
    let classifier = std::cell::OnceCell::new();
    let inside = |p: Point| matches!(classifier.get_or_init(|| boolean::PointClassifier::new(model, shape)), Ok(c) if c.locate(p) == boolean::PointLocation::Inside);
    let run = |corner: &Corner, size: f64, at_end: bool| -> f64 {
        let cap = corner.run_cap(size);
        if cap <= 0.0 {
            return 0.0;
        }
        let probes = |s: f64| {
            let (p, into) = corner.past(at_end, s);
            let inward = (into[0] + into[1]).normalized();
            (p + inward * (0.3 * size), [p + into[0] * (0.8 * size) + inward * (0.1 * size), p + into[1] * (0.8 * size) + inward * (0.1 * size)])
        };
        // (Material along the edge's line carrying on: no run at all. Half as far too, for
        // material only as deep as the tool is wide, as a floor as thick as the radius.)
        if inside(probes(0.5 * size).0) || inside(probes(size).0) {
            return 0.0;
        }
        // All the way, unless the path comes back into material (as an arc's circle may):
        // then until the tool's cross-section is clear of the solid, and as far again (short
        // of where it comes back).
        let step = (0.5 * size).max(cap / 64.0);
        let mut s = size;
        let mut clear = None;
        while s <= cap {
            let (along, section) = probes(s);
            if inside(along) {
                return clear.map_or(0.0, |c: f64| (2.0 * c).min(s - size).max(c));
            }
            if clear.is_none() && !section.iter().any(|&q| inside(q)) {
                clear = Some(s);
            }
            s += step;
        }
        cap
    };
    corners
        .iter()
        .zip(&joints)
        .map(|((corner, size), joint)| [if joint[0] { 0.0 } else { run(corner, *size, false) }, if joint[1] { 0.0 } else { run(corner, *size, true) }])
        .collect()
}

/// For each convex corner, at each end its tool stops square (material carrying on past it,
/// no mitre, no other edge meeting it) and the edge ends on one other face, a plane leaning
/// back over the tool's cross-section (an overhang, as a chamfer's face above a box's side
/// edge): that plane, facing the side of it the tool keeps. The tool ends on it, as OCCT
/// ends a fillet on the face at its edge's end, instead of square under it.
fn overhanging_ends(model: &Model, shape: Shape, corners: &[(Corner, f64)], extended: &[[f64; 2]], mitred: &[[Option<(Point, Vector)>; 2]]) -> Vec<[Option<(Point, Vector)>; 2]> {
    (0..corners.len())
        .map(|i| [0, 1].map(|k| end_plane(model, shape, corners, extended, mitred, i, k).filter(|e| e.leaning.iter().all(|&l| l <= tolerance::ANGULAR) && e.leaning.iter().any(|&l| l < -tolerance::ANGULAR.sqrt())).map(|e| (e.point, e.normal))))
        .collect()
}

/// The plane a convex tool's end lies on, past which material carries on (see
/// [`end_plane`]).
struct EndPlane {
    point: Point,
    /// Out of the material, facing back along the edge: the side the tool keeps.
    normal: Vector,
    /// The normal's component along each face's direction from the edge in the end's
    /// cross-section: negative where the plane leans back over that face, positive where it
    /// leans forward, the face running on past the edge's end beside the edge.
    leaning: [f64; 2],
}

/// At end `k` of convex corner `i`, where its tool stops square (material carrying on past
/// it, no mitre, no other edge meeting it) and the edge ends on one other face, a plane
/// facing back along the edge but not square to it: that plane.
fn end_plane(model: &Model, shape: Shape, corners: &[(Corner, f64)], extended: &[[f64; 2]], mitred: &[[Option<(Point, Vector)>; 2]], i: usize, k: usize) -> Option<EndPlane> {
    let corner = &corners[i].0;
    if !corner.convex || corner.ends().is_empty() {
        return None;
    }
    let p = if k == 1 { corner.end } else { corner.origin };
    if extended[i][k] > 0.0 || mitred[i][k].is_some() || corners.iter().enumerate().any(|(j, (other, _))| j != i && other.ends().iter().any(|q| q.distance(p) <= tolerance::LINEAR)) {
        return None;
    }
    let mut faces: Vec<Shape> = Vec::new();
    for face in model.explore(shape, NodeKind::Face) {
        if corner.faces.iter().any(|f| f.0 == face.node) || faces.iter().any(|f| f.node == face.node) {
            continue;
        }
        if model.explore(face, NodeKind::Vertex).any(|v| model.point(v).distance(p) <= tolerance::LINEAR) {
            faces.push(face);
        }
    }
    let [face] = faces[..] else { return None };
    let Some(Surface::Plane(_)) = model.surface(face).map(untrimmed) else { return None };
    let surface = model.surface(face).map(|s| untrimmed(s).transformed(&face.placement))?;
    let (u, v) = surface.parameters(p)?;
    let (_, du, dv) = surface.d1(u, v);
    let n = du.cross(dv).normalized() * if face.orientation == Orientation::Reversed { -1.0 } else { 1.0 };
    let out = corner.direction_at(p) * if k == 0 { -1.0 } else { 1.0 };
    // (Facing back along the edge; square to it, nothing to cut.)
    let (_, into) = corner.past(k == 1, 0.0);
    let leaning = into.map(|d| d.dot(n));
    (n.dot(out) < -tolerance::ANGULAR.sqrt() && n.dot(out) > -1.0 + tolerance::ANGULAR).then_some(EndPlane { point: p, normal: n, leaning })
}

/// For each convex fillet's corner, at each end where it stops square on a plane leaning
/// forward over one of its faces (see [`end_plane`]; the overhangs of [`overhanging_ends`]
/// lean back over both): the fillet runs on as if its faces did and is cut by that plane,
/// the face at its end continued, as a hole's rim rounded where a side wall of the hole
/// stands slanting across the round's cross-section. That plane, and how far to run the
/// tool on past the end for its cross-section to lie wholly beyond the plane (along the
/// edge's path, within its run's cap): `None` where it never does.
fn leaning_ends(model: &Model, shape: Shape, corners: &[(Corner, f64)], extended: &[[f64; 2]], mitred: &[[Option<(Point, Vector)>; 2]]) -> Vec<[Option<((Point, Vector), f64)>; 2]> {
    (0..corners.len())
        .map(|i| {
            [0, 1].map(|k| {
                let end = end_plane(model, shape, corners, extended, mitred, i, k)?;
                if end.leaning.iter().all(|&l| l <= tolerance::ANGULAR) {
                    return None;
                }
                let (corner, radius) = &corners[i];
                let outline = corner.section_outline(*radius, 16).ok()?;
                let cap = corner.run_cap(*radius);
                // (Each step a tenth of the radius, then as far again as the last step for
                // the plane's cut to lie inside the tool.)
                let step = 0.1 * radius;
                let mut s = 0.0;
                while s <= cap {
                    let moved = corner.carried(k == 1, s);
                    if outline.iter().all(|q| (q.transformed(&moved) - end.point).dot(end.normal) <= -tolerance::LINEAR) {
                        return Some(((end.point, end.normal), (s + step).min(cap)));
                    }
                    s += step;
                }
                None
            })
        })
        .collect()
}

/// For the tool of concave fillet `corners[i]` (added material, which stops square at the
/// edge's ends): at each end where no other fillet meets it and the edge ends on one other
/// face, a cylinder or a plane not square to it, facing on past the end, how far to run the
/// tool on past it, and the solid to take from the tool then (with true where the tool is
/// to keep what lies inside that solid instead): the fillet ending on that face, as a slot's
/// floor rounded on into a round hole.
#[allow(clippy::type_complexity)]
fn concave_ends(model: &mut Model, shape: Shape, corners: &[(Corner, f64)], i: usize) -> Result<([f64; 2], Vec<(Shape, bool)>)> {
    let (corner, radius) = &corners[i];
    let mut run = [0.0; 2];
    let mut beyond = Vec::new();
    let reach = 4.0 * radius
        + match corner.path {
            Path::Line { length } => length,
            Path::Arc { radius, .. } => 2.0 * radius,
        };
    for (k, p) in [corner.origin, corner.end].into_iter().enumerate() {
        if corner.ends().is_empty() || corners.iter().enumerate().any(|(j, (other, _))| j != i && other.ends().iter().any(|q| q.distance(p) <= tolerance::LINEAR)) {
            continue;
        }
        let mut faces: Vec<Shape> = Vec::new();
        for face in model.explore(shape, NodeKind::Face) {
            if corner.faces.iter().any(|f| f.0 == face.node) || faces.iter().any(|f| f.node == face.node) {
                continue;
            }
            if model.explore(face, NodeKind::Vertex).any(|v| model.point(v).distance(p) <= tolerance::LINEAR) {
                faces.push(face);
            }
        }
        // (Pieces of one surface, as a torus's on either side of its seam, are one face here.)
        let carrier = |f: Shape| model.surface(f).map(|s| (untrimmed(s).transformed(&f.placement), f.orientation));
        let Some(&face) = faces.first().filter(|&&f| faces.iter().all(|&g| carrier(g) == carrier(f))) else { continue };
        let Some(surface) = model.surface(face).map(|s| untrimmed(s).transformed(&face.placement)) else { continue };
        let Some((u, v)) = surface.parameters(p) else { continue };
        let (_, du, dv) = surface.d1(u, v);
        let n = du.cross(dv).normalized() * if face.orientation == Orientation::Reversed { -1.0 } else { 1.0 };
        // (On past the end: along the edge out of it.)
        let out = corner.direction_at(p) * if k == 0 { -1.0 } else { 1.0 };
        let facing = n.dot(out);
        // (A plane leaning back over the end, as a pocket's wall at an inside corner wider
        // than square: the pocket runs on past the end under it, and the fillet with it,
        // until it meets that wall: the tool run on past it, then cut back to its open side.)
        if facing < -tolerance::ANGULAR.sqrt() && facing > -1.0 + tolerance::ANGULAR && matches!(surface, Surface::Plane(_)) {
            let (_, into) = corner.past(k == 1, 0.0);
            let ahead = into.iter().map(|d| d.dot(n).abs()).fold(0.0, f64::max);
            run[k] = radius * (1.0 + ahead / -facing) * 1.5;
            let x = perpendicular(n);
            let y = (-n).cross(x);
            let frame = Frame::new(p - x * reach - y * reach, Direction::from_vector(-n), Direction::from_vector(x));
            beyond.push((crate::primitives::Cuboid::new(2.0 * reach, 2.0 * reach, reach).with_frame(frame).build(model)?, false));
            continue;
        }
        if !(facing > tolerance::ANGULAR.sqrt()) {
            continue;
        }
        // (A torus or a sphere, as a rim's rounded top the edge runs up into: the tool run on
        // until its cross-section is past the surface all across, measured from the tube's
        // or the sphere's centre, and kept on the material's side of it. No further: run on
        // through a tube, the tool would come out of it again.)
        type Centre = Box<dyn Fn(Point) -> Option<Point>>;
        type Build = Box<dyn Fn(&mut Model) -> Result<Shape>>;
        let round: Option<(Centre, f64, Build)> = match &surface {
            Surface::Torus(t) if t.minor_radius() < t.major_radius() => {
                let (o, z, big, small, frame) = (t.frame().origin(), Vector::from(t.frame().z()), t.major_radius(), t.minor_radius(), *t.frame());
                let centre = move |q: Point| {
                    let flat = (q - o) - z * (q - o).dot(z);
                    (flat.length() > tolerance::LINEAR).then(|| o + flat.normalized() * big)
                };
                Some((Box::new(centre), small, Box::new(move |model: &mut Model| crate::primitives::Torus::new(big, small).with_frame(frame).build(model))))
            }
            Surface::Sphere(s) => {
                let (o, r, frame) = (s.frame().origin(), s.radius(), *s.frame());
                Some((Box::new(move |_: Point| Some(o)), r, Box::new(move |model: &mut Model| crate::primitives::Sphere::new(r).with_frame(frame).build(model))))
            }
            _ => None,
        };
        if let Some((centre, r, build)) = round {
            let Some(c) = centre(p) else { continue };
            // (Facing its centre, the material outside it: past the surface is inside.)
            let inward = n.dot(c - p) > 0.0;
            let past = |q: Point| centre(q).is_some_and(|c| (q.distance(c) < r) == inward);
            // (The cross-section's corner on the edge, its ends on the faces and between.)
            let between = corner.into[0].dot(corner.into[1]).clamp(-1.0, 1.0).acos();
            let along = if between > 1e-3 { radius / (0.5 * between).tan() } else { *radius };
            let step = radius / 16.0;
            let cleared = |(x, y): (f64, f64)| {
                (1..=128).map(|j| j as f64 * step).find(|&s| {
                    let (q, into) = corner.past(k == 1, s);
                    past(q + into[0] * x + into[1] * y)
                })
            };
            let cross = [(0.0, 0.0), (along, 0.0), (0.0, along), (0.5 * along, 0.5 * along)];
            let Some(far) = cross.into_iter().map(cleared).collect::<Option<Vec<f64>>>().map(|s| s.into_iter().fold(0.0, f64::max)) else { continue };
            let solid = build(model)?;
            run[k] = far + 0.25 * radius;
            beyond.push((solid, !inward));
            continue;
        }
        let solid = match &surface {
            Surface::Plane(_) if facing >= 1.0 - tolerance::ANGULAR => continue,
            Surface::Plane(_) => {
                let x = perpendicular(n);
                let y = n.cross(x);
                let frame = Frame::new(p - x * reach - y * reach, Direction::from_vector(n), Direction::from_vector(x));
                (crate::primitives::Cuboid::new(2.0 * reach, 2.0 * reach, reach).with_frame(frame).build(model)?, false)
            }
            Surface::Cylinder(c) => {
                let axis = surface_axis(&surface);
                let z = Vector::from(axis.direction);
                let foot = foot(axis, p);
                // (Facing its axis, a hole: the tool less the cylinder; else the tool within it.)
                let inward = n.dot(foot - p) > 0.0;
                let frame = Frame::new(foot - z * reach, axis.direction, Direction::from_vector(perpendicular(z)));
                (crate::primitives::Cylinder::new(c.radius(), 2.0 * reach).with_frame(frame).build(model)?, !inward)
            }
            _ => continue,
        };
        run[k] = 2.0 * radius;
        beyond.push(solid);
    }
    // Within a face's outline carried out from it, where the fillet's contact on it runs
    // off it (as a fillet up a leg whose top corners are rounded, its contact passing above
    // where the leg's front ends at them): the fillet adds material over the face only, as
    // far as the radius from it, and there the material is bounded by the outline's rounding
    // carried out, not by the fillet's end planes. (Planes without holes only.)
    let between = corner.into[0].dot(corner.into[1]).clamp(-1.0, 1.0).acos();
    let along = if between > 1e-3 { radius / (0.5 * between).tan() } else { *radius };
    for (k, (node, surface, sign)) in corner.faces.iter().enumerate() {
        let Surface::Plane(plane) = untrimmed(surface) else { continue };
        let Some(face) = model.explore(shape, NodeKind::Face).find(|f| f.node == *node) else { continue };
        if model.unique_subshapes(face, NodeKind::Wire).len() != 1 {
            continue;
        }
        let out = Vector::from(plane.normal()) * *sign;
        let copy = crate::modify::copy(model, face, false)?;
        // (Its lines and circles as such, not trimmed as a file may have them: the prism's
        // sides planes and cylinders, one with the faces they carry on.)
        for edge in model.unique_subshapes(copy, NodeKind::Edge) {
            if let Some((Curve::Trimmed(t), first, last)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }) {
                if matches!(t.basis(), Curve::Line(_) | Curve::Circle(_)) {
                    let tolerance = model.tolerance(edge);
                    model.set_edge_curve(edge, t.basis().clone(), tolerance)?;
                    model.set_edge_range(edge, first, last)?;
                }
            }
        }
        let prism = crate::sweep::extrude(model, copy, out * (2.0 * radius))?.shape;
        // (Swept from the face as the solid uses it, against its surface's normal or with it:
        // turned outward.)
        let prism = if volume_of(model, prism) < 0.0 { prism.reversed() } else { prism };
        // (The contact on the face in the edge's middle, but off the face's outline carried
        // out a tenth of the edge in from either end: run off the face's sides. Nearer the
        // ends, a leaning edge's contact may stand past the face's own ends; and off it in the
        // middle too, the face is narrower than the fillet, which runs on over its far edge.)
        let length = match corner.path {
            Path::Line { length } => length,
            Path::Arc { radius, angle, .. } => radius * angle.abs(),
        };
        let outside = |model: &Model, at_end: bool, s: f64| {
            let (p, into) = corner.past(at_end, s);
            let q = p + into[k] * along + out * (0.5 * radius);
            matches!(crate::boolean::classify_point(model, prism, q), Ok(crate::boolean::PointLocation::Outside))
        };
        let off = !outside(model, false, -0.5 * length) && (outside(model, false, -0.1 * length) || outside(model, true, -0.1 * length));
        if off {
            beyond.push((prism, true));
        }
    }
    Ok((run, beyond))
}

/// An edge to chamfer, with how far: measured from `face` (one of the two faces at the edge;
/// either if `None`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChamferedEdge {
    pub edge: Shape,
    pub size: ChamferSize,
    pub face: Option<Shape>,
}

/// How far a chamfer cuts back along the faces at its edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ChamferSize {
    /// The distance along the face, and along the other face.
    Distances(f64, f64),
    /// The distance along the face, and the angle (radians) the chamfer makes with it.
    #[doc(alias = "SetDistAngle")]
    DistanceAngle(f64, f64),
}

/// `shape` with `edges` bevelled: a flat face (a cone along circular edges) from the
/// faces' points `distance` away from each edge (measured along the faces, square to the
/// edge).
///
/// Supported where the edge is straight or circular and the faces' cross-sections there
/// are lines or circles, as for [`fillet`]; edges continuing an edge tangentially are
/// chamfered too. Two chamfered edges meeting at a vertex meet in a mitre; three or more,
/// every face at the vertex between two of them, are closed by a flat polygon through where
/// each two meet their common face (where those points lie on one plane; else in a mitre). The result is a compound of solids, like a boolean
/// operation's.
#[doc(alias = "BRepFilletAPI_MakeChamfer")]
pub fn chamfer(model: &mut Model, shape: Shape, edges: &[Shape], distance: f64) -> Result<Shape> {
    let edges: Vec<ChamferedEdge> = edges.iter().map(|&edge| ChamferedEdge { edge, size: ChamferSize::Distances(distance, distance), face: None }).collect();
    chamfer_edges(model, shape, &edges)
}

/// [`chamfer`] with two distances per edge, the first along a given face.
#[doc(alias = "BRepFilletAPI_MakeChamfer::Add")]
pub fn chamfer_edges(model: &mut Model, shape: Shape, edges: &[ChamferedEdge]) -> Result<Shape> {
    if edges.is_empty() {
        return Err(Error::InvalidInput("no edges to chamfer".into()));
    }
    let edges = &sharp(model, shape, edges, |e| e.edge)?;
    let reach = edges
        .iter()
        .map(|e| match e.size {
            ChamferSize::Distances(a, b) => a.max(b),
            ChamferSize::DistanceAngle(d, angle) => d * (1.0 + angle.tan().abs().min(10.0)),
        })
        .fold(0.0, f64::max);
    let with_edge = |e: &ChamferedEdge, c: Shape| e.face.is_none().then_some(ChamferedEdge { edge: c, ..*e });
    on_solids(model, shape, reach, |model, shape, found| {
        let edges = remapped(model, shape, edges, |e| e.edge, with_edge, found)?;
        each_solid(model, shape, &edges, |e| e.edge, with_edge, chamfer_solid_edges)
    })
}

/// [`chamfer_edges`] of a shape with solids.
fn chamfer_solid_edges(model: &mut Model, shape: Shape, edges: &[ChamferedEdge]) -> Result<Shape> {
    if edges.is_empty() {
        return Err(Error::InvalidInput("no edges to chamfer".into()));
    }
    for e in edges {
        let valid = match e.size {
            ChamferSize::Distances(a, b) => a > tolerance::LINEAR && b > tolerance::LINEAR,
            ChamferSize::DistanceAngle(d, angle) => d > tolerance::LINEAR && angle > 0.0 && angle < std::f64::consts::PI,
        };
        if !valid {
            return Err(Error::InvalidInput(format!("invalid chamfer size {:?}", e.size)));
        }
    }
    // The edges continuing them tangentially (indices into `edges` as their "radius").
    let indexed: Vec<(Shape, f64)> = edges.iter().enumerate().map(|(i, e)| (e.edge, i as f64)).collect();
    let chains = tangent_chains(model, shape, &indexed, 0.0);
    // Where an edge's faces have other cross-sections than lines and circles: every edge
    // chamfered in turn, section by section along it.
    let mut elementary = true;
    for &(edge, _) in &chains {
        if Corner::of(model, shape, edge, true)?.is_none() {
            elementary = false;
            break;
        }
    }
    let chosen: Vec<Option<Shape>> = edges.iter().map(|e| e.face).collect();
    let firsts = chain_faces(model, shape, &chains, &chosen);
    if !elementary {
        return chamfer_in_turn(model, shape, &chains, edges, &firsts);
    }
    let mut corners: Vec<(Corner, [f64; 2])> = Vec::new();
    for (k, (edge, index)) in chains.into_iter().enumerate() {
        let wanted = edges[index as usize];
        let Some(corner) = Corner::of(model, shape, edge, true)? else {
            return Err(Error::Failed("a chamfered edge's faces changed kind".into()));
        };
        // The first distance along the chosen face (for an edge carrying the chosen one on,
        // the face on the same side).
        let chosen = firsts[k];
        let first_on_second = chosen.is_some_and(|f| corner.faces[1].0 == f);
        let (d1, d2) = match wanted.size {
            ChamferSize::Distances(a, b) => (a, b),
            ChamferSize::DistanceAngle(d, angle) => {
                // The chamfer cut from the point `d` along the chosen face at `angle` to it
                // there, to where it meets the other face: that point's chord from the edge.
                let first = usize::from(first_on_second);
                (d, corner.angle_foot(first, d, angle)?.distance(corner.origin))
            }
        };
        let distances = if first_on_second { [d2, d1] } else { [d1, d2] };
        if cut_off_faces(model, shape, &corner, distances)? {
            return Err(Error::InvalidInput(format!("a chamfer of {d1} and {d2} cuts its faces off their bounds")));
        }
        corners.push((corner, distances));
    }
    let sized: Vec<(Corner, f64)> = corners.iter().map(|(c, d)| (c.clone(), d[0].max(d[1]))).collect();
    let mut mitred = mitres(&sized);
    // (Where convex and concave chamfers meet, each ends at its section and a cap closes the
    // corner.)
    let mixed = mixed_chamfer_corners(model, &corners)?;
    for m in &mixed {
        for &(i, at_end, plane) in &m.ends {
            mitred[i][usize::from(at_end)] = Some(plane);
        }
    }
    let runs = extensions(model, shape, &sized);
    let mut tools = Vec::with_capacity(corners.len());
    for (i, (((corner, distances), &extend), mitre)) in corners.iter().zip(&runs).zip(&mitred).enumerate() {
        // (A concave one ends on the face at its end as a concave fillet does: run on past it
        // and cut back to it.)
        let (extend, beyond) = if corner.convex || mixed.iter().any(|m| m.ends.iter().any(|e| e.0 == i)) { (extend, Vec::new()) } else { concave_ends(model, shape, &sized, i)? };
        let section = corner.bevel_section(model, *distances)?;
        let tool = corner.sweep_section(model, section, mitre_runs(corner, distances[0].max(distances[1]), extend, mitre))?;
        let mut tool = mitred_tool(model, tool, mitre)?;
        for (solid, keep_inside) in beyond {
            tool = if keep_inside { boolean::intersection(model, tool, solid)? } else { boolean::difference(model, tool, solid)? };
        }
        record_tool(model, tool, &corner.edges);
        tools.push((tool, corner.convex));
    }
    tools.extend(chamfer_corner_tools(model, &corners)?.into_iter().map(|tool| (tool, true)));
    // (The caps' parts beyond them cut away after the chamfers, those short of them added
    // last.)
    for m in &mixed {
        let edges: Vec<NodeId> = m.ends.iter().flat_map(|&(i, _, _)| corners[i].0.edges.clone()).collect();
        for t in [m.cut, m.add].into_iter().flatten() {
            record_tool(model, t, &edges);
        }
    }
    tools.extend(mixed.iter().filter_map(|m| m.cut).map(|t| (t, true)));
    tools.extend(mixed.iter().filter_map(|m| m.add).map(|t| (t, false)));
    let chamfered = with_tools(model, shape, &tools)?;
    // (Where a straight and a circular chamfer meet at a corner turning inward, they run on
    // until their faces cross, as fillets do there.)
    let mut meetings: Vec<(Point, Vec<usize>)> = Vec::new();
    for (i, (corner, _)) in sized.iter().enumerate() {
        for p in corner.ends() {
            match meetings.iter_mut().find(|(q, _)| q.distance(p) <= tolerance::LINEAR) {
                Some((_, at)) => at.push(i),
                None => meetings.push((p, vec![i])),
            }
        }
    }
    let chamfered = inward_corners(model, chamfered, &sized, &meetings, &mitred, &runs, &|_, s| Ok(s), &|model: &mut Model, k: usize, run: [f64; 2]| {
        let section = corners[k].0.bevel_section(model, corners[k].1)?;
        corners[k].0.sweep_section(model, section, run)
    })?;
    // (The faces the caps, the chamfers ending at their sections and the tools' square ends
    // flush with a face at their edge's end split, one again.)
    let merged = crate::unify::unify_same_domain_with(model, chamfered, crate::unify::UnifyOptions { faces: true, edges: false, same_surface_only: false })?;
    crate::unify::unify_same_domain_with(model, merged, crate::unify::UnifyOptions { faces: false, edges: true, same_surface_only: true })
}

/// `shape` with `tools` cut away (each convex) or added (concave) in turn; a run of one kind
/// in one boolean operation with all of them (each on its own, an edge's tool after
/// another's, the solid grew more to split each time).
fn with_tools(model: &mut Model, shape: Shape, tools: &[(Shape, bool)]) -> Result<Shape> {
    let mut result = shape;
    for run in tools.chunk_by(|a, b| a.1 == b.1) {
        // (Tools cut away in layers of tools whose boxes are apart: those meeting one another
        // would be split by one another first, all at once.)
        let layers: Vec<Vec<Shape>> = if run[0].1 {
            // (Grown by a twentieth of their size: tools nearly touching, cut at once, can leave
            // the solid invalid where one after the other would not.)
            let boxes: Vec<crate::math::BoundingBox> = run
                .iter()
                .map(|&(t, _)| {
                    let b = crate::properties::bounding_box(model, t);
                    b.enlarged(1e-4 + 0.05 * (b.max - b.min).length())
                })
                .collect();
            let mut layers: Vec<Vec<usize>> = Vec::new();
            for i in 0..run.len() {
                match layers.iter_mut().find(|layer| layer.iter().all(|&j| !boxes[i].overlaps(&boxes[j]))) {
                    Some(layer) => layer.push(i),
                    None => layers.push(vec![i]),
                }
            }
            layers.into_iter().map(|l| l.into_iter().map(|i| run[i].0).collect()).collect()
        } else {
            vec![run.iter().map(|&(t, _)| t).collect()]
        };
        for layer in layers {
            let tool = match layer.as_slice() {
                [one] => *one,
                many => {
                    let compound = model.new_empty(NodeKind::Compound);
                    for t in many {
                        model.add(compound, *t)?;
                    }
                    compound
                }
            };
            result = if run[0].1 { boolean::difference(model, result, tool)? } else { boolean::union(model, result, tool)? };
        }
    }
    Ok(result)
}

/// Each of `chains`' edges' face for its chamfer's (or conic fillet's) first distance: the
/// chosen face of the edge it carries on (`chosen`, by index), carried along the chain from
/// vertex to vertex: the same face where the next edge has it, else the face across from the
/// other one, else the face tangent to it there.
fn chain_faces(model: &Model, shape: Shape, chains: &[(Shape, f64)], chosen: &[Option<Shape>]) -> Vec<Option<NodeId>> {
    let faces_of = |edge: Shape| -> Vec<NodeId> {
        model.explore(shape, NodeKind::Face).filter(|&f| model.explore(f, NodeKind::Edge).any(|e| e.node == edge.node)).map(|f| f.node).collect()
    };
    let faces: Vec<Vec<NodeId>> = chains.iter().map(|&(e, _)| faces_of(e)).collect();
    let mut firsts: Vec<Option<NodeId>> = chains
        .iter()
        .map(|&(e, index)| {
            let chosen = chosen[index as usize].map(|f| f.node)?;
            faces_of(e).contains(&chosen).then_some(chosen)
        })
        .collect();
    // (Never set where none was chosen.)
    let chosen_any = |k: usize| chosen[chains[k].1 as usize].is_some();
    loop {
        let mut changed = false;
        for k in 0..chains.len() {
            if firsts[k].is_some() || !chosen_any(k) || faces[k].len() != 2 {
                continue;
            }
            let (a, b) = model.edge_vertices(chains[k].0);
            for j in 0..chains.len() {
                let Some(f) = firsts[j] else { continue };
                if chains[j].1 != chains[k].1 || faces[j].len() != 2 {
                    continue;
                }
                let (c, d) = model.edge_vertices(chains[j].0);
                let shared = [a, b].into_iter().find(|v| v.node == c.node || v.node == d.node);
                let Some(v) = shared else { continue };
                let other = if faces[j][0] == f { faces[j][1] } else { faces[j][0] };
                let face = if faces[k].contains(&f) {
                    Some(f)
                } else if faces[k].contains(&other) {
                    faces[k].iter().copied().find(|&g| g != other)
                } else {
                    // (The one whose normal there is nearer the chosen face's.)
                    let p = model.point(v);
                    let n = normal_at(model, shape, f, p);
                    faces[k].iter().copied().max_by(|&x, &y| {
                        let m = |g| n.zip(normal_at(model, shape, g, p)).map_or(0.0, |(n, q)| n.dot(q).abs());
                        m(x).total_cmp(&m(y))
                    })
                };
                if face.is_some() {
                    firsts[k] = face;
                    changed = true;
                    break;
                }
            }
        }
        if !changed {
            return firsts;
        }
    }
}

/// [`chamfer_solid_edges`] edge by edge on the solid as it is rebuilt (each found again by
/// its curve), section by section along it; in the order given, else in reverse.
fn chamfer_in_turn(model: &mut Model, shape: Shape, chains: &[(Shape, f64)], edges: &[ChamferedEdge], firsts: &[Option<NodeId>]) -> Result<Shape> {
    // (On the shape unplaced, in its own units, the result placed as the shape is.)
    let placement = shape.placement;
    if chains.iter().any(|(e, _)| e.placement != placement) {
        todo!("chamfers of edges placed apart from their shape, between faces of this kind");
    }
    let unscale = 1.0 / placement.scale_factor().abs();
    let shape = Shape { placement: Transform::IDENTITY, ..shape };
    let mut wanted = Vec::with_capacity(chains.len());
    for (k, &(edge, index)) in chains.iter().enumerate() {
        let edge = Shape { placement: Transform::IDENTITY, orientation: Orientation::Forward, ..edge };
        let (curve, first, last) = model.edge_curve(edge).ok_or_else(|| Error::InvalidInput("a degenerate edge has no chamfer".into()))?;
        let e = edges[index as usize];
        let (distance, second) = match e.size {
            ChamferSize::Distances(a, b) => (a * unscale, ball::ChamferSecond::Distance(b * unscale)),
            ChamferSize::DistanceAngle(d, angle) => (d * unscale, ball::ChamferSecond::Angle(angle)),
        };
        wanted.push((curve, first, last, firsts[k], distance, second));
    }
    // All together first (meeting in mitres and corners, ending on free boundaries).
    let profiles: Vec<(Shape, ball::Profile)> = chains
        .iter()
        .zip(&wanted)
        .map(|(&(edge, _), (_, _, _, face, distance, second))| (Shape { placement: Transform::IDENTITY, ..edge }, ball::Profile::Chamfer { first: *face, distance: *distance, second: *second }))
        .collect();
    // (Each way taken only where it leaves the shape as sound as it was.)
    let before = fault_kinds(model, shape);
    let mut failure = match ball::blend_network(model, shape, &profiles).and_then(|done| sound(model, &before, done)) {
        Ok(done) => return Ok(done.moved(&placement)),
        Err(e) => Some(e),
    };
    // Else the chains meeting one another together, apart from those they do not meet, one
    // group after another (as fillets are rolled: a closed edge, as round a hole, is no part
    // of a network, and the edges of a rim beside it cannot be chamfered one by one).
    let ends_of = |edge: Shape| -> Vec<Point> {
        let (a, b) = model.edge_vertices(edge);
        if a.node == b.node { Vec::new() } else { vec![model.point(a), model.point(b)] }
    };
    let ends: Vec<Vec<Point>> = profiles.iter().map(|(edge, _)| ends_of(*edge)).collect();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for i in 0..ends.len() {
        let meeting: Vec<usize> = (0..groups.len()).filter(|&g| groups[g].iter().any(|&j| ends[i].iter().any(|p| ends[j].iter().any(|q| p.distance(*q) <= tolerance::LINEAR)))).collect();
        let mut joined = vec![i];
        for &g in meeting.iter().rev() {
            joined.extend(groups.remove(g));
        }
        joined.sort_unstable();
        groups.push(joined);
    }
    if groups.len() > 1 {
        let mut result = Ok(shape);
        for group in &groups {
            let Ok(current) = result else { break };
            let mut found = Vec::with_capacity(group.len());
            for &k in group {
                let (curve, first, last, face, distance, second) = &wanted[k];
                match find_edge(model, current, curve, *first, *last) {
                    Some(edge) => found.push((edge, ball::Profile::Chamfer { first: *face, distance: *distance, second: *second })),
                    None => {
                        result = Err(Error::Failed("a chamfered edge was lost by another chamfer".into()));
                        break;
                    }
                }
            }
            if result.is_err() {
                break;
            }
            result = match found.as_slice() {
                [(edge, profile)] => ball::rolling_chamfer(model, current, *edge, profile),
                _ => ball::blend_network(model, current, &found),
            };
        }
        match result.and_then(|done| sound(model, &before, done)) {
            Ok(done) => return Ok(done.moved(&placement)),
            Err(e) => failure = Some(e),
        }
    }
    let orders: &[bool] = if wanted.len() > 1 { &[false, true] } else { &[false] };
    'orders: for &reverse in orders {
        let mut sequence: Vec<_> = wanted.iter().collect();
        if reverse {
            sequence.reverse();
        }
        let mut result = shape;
        for (curve, first, last, face, distance, second) in sequence {
            let Some(edge) = find_edge(model, result, curve, *first, *last) else {
                failure = Some(Error::Failed("a chamfered edge was lost by another chamfer".into()));
                continue 'orders;
            };
            let profile = ball::Profile::Chamfer { first: *face, distance: *distance, second: *second };
            match ball::rolling_chamfer(model, result, edge, &profile) {
                Ok(done) => result = done,
                Err(e) => {
                    failure = Some(e);
                    continue 'orders;
                }
            }
        }
        match sound(model, &before, result) {
            Ok(result) => return Ok(result.moved(&placement)),
            Err(e) => failure = Some(e),
        }
    }
    Err(failure.expect("a failure"))
}

/// Where three or more convex chamfers of straight edges between planes meet at a vertex,
/// every face there between two of them, the corner closed by a flat polygon (a triangle for
/// three, as OCCT closes it): through the points where each two chamfers meet their common
/// face, where those lie on one plane (four or more need not: elsewhere the chamfers are left
/// to meet as they cross, a mitre). The tools cutting it: pyramids from the polygon to a point
/// just outside the vertex (their sides within what the chamfers took away).
fn chamfer_corner_tools(model: &mut Model, corners: &[(Corner, [f64; 2])]) -> Result<Vec<Shape>> {
    let planar = |c: &Corner| c.convex && matches!(c.path, Path::Line { .. }) && c.traces.iter().all(|t| matches!(t, Trace::Line));
    let mut vertices: Vec<(Point, Vec<usize>)> = Vec::new();
    for (i, (corner, _)) in corners.iter().enumerate() {
        for p in corner.ends() {
            match vertices.iter_mut().find(|(q, _)| q.distance(p) <= tolerance::LINEAR) {
                Some((_, at)) => at.push(i),
                None => vertices.push((p, vec![i])),
            }
        }
    }
    let mut tools = Vec::new();
    for (v, at) in vertices {
        if at.len() < 3 || !at.iter().all(|&i| planar(&corners[i].0)) {
            continue;
        }
        // The point where chamfers `a` and `b` meet their common face.
        let meeting = |a: usize, b: usize| -> Option<Point> {
            let ((ca, da), (cb, db)) = (&corners[a], &corners[b]);
            let ia = (0..2).find(|&k| (0..2).any(|l| ca.faces[k].0 == cb.faces[l].0))?;
            let ib = (0..2).find(|&l| cb.faces[l].0 == ca.faces[ia].0)?;
            // v + into_a d_a + s t_a = v + into_b d_b + t t_b, in the face's plane.
            let (pa, ta) = (v + ca.into[ia] * da[ia], ca.tangent);
            let (pb, tb) = (v + cb.into[ib] * db[ib], cb.tangent);
            let (aa, ab, bb) = (ta.dot(ta), ta.dot(tb), tb.dot(tb));
            let r = pb - pa;
            let det = aa * bb - ab * ab;
            if det.abs() <= 1e-12 {
                return None;
            }
            let s = (r.dot(ta) * bb - r.dot(tb) * ab) / det;
            Some(pa + ta * s)
        };
        // The chamfers in turn round the vertex, each two in turn sharing a face: each with
        // two neighbours, and as many such pairs as chamfers.
        let shares = |a: usize, b: usize| (0..2).any(|k| (0..2).any(|l| corners[a].0.faces[k].0 == corners[b].0.faces[l].0));
        let mut pairs = Vec::new();
        for x in 0..at.len() {
            for y in x + 1..at.len() {
                if shares(at[x], at[y]) {
                    pairs.push((at[x], at[y]));
                }
            }
        }
        let neighbours = |i: usize| pairs.iter().filter(|&&(a, b)| a == i || b == i).count();
        if pairs.len() != at.len() || !at.iter().all(|&i| neighbours(i) == 2) {
            continue;
        }
        let Some(points) = pairs.iter().map(|&(a, b)| meeting(a, b)).collect::<Option<Vec<Point>>>() else { continue };
        let size = at.iter().flat_map(|&i| corners[i].1).fold(0.0f64, f64::max);
        let weighted: Vec<(Point, f64)> = points.iter().map(|&p| (p, 1.0)).collect();
        let inward = Point::barycenter(&weighted) - v;
        if inward.length() <= tolerance::LINEAR {
            continue;
        }
        let apex = v - inward.normalized() * size;
        if let [p, q, r] = points[..] {
            tools.push(tetrahedron(model, [p, q, r, apex])?);
            continue;
        }
        // (More than three: the cap only where their meeting points lie on one plane.)
        let (a, b, c) = (points[0], points[1], points[2]);
        let normal = (b - a).cross(c - a);
        if !(normal.length() > tolerance::LINEAR * (b - a).length().max((c - a).length())) {
            continue;
        }
        let normal = normal.normalized();
        if points.iter().any(|&p| (p - a).dot(normal).abs() > tolerance::LINEAR) {
            continue;
        }
        let mut hull = points;
        hull.push(apex);
        if let Some(pyramid) = convex_solid(model, &hull)? {
            tools.push(pyramid);
        }
    }
    Ok(tools)
}

/// A corner where three chamfered straight edges between planes meet, some convex and some
/// concave (a column standing on a block, a post on a plate): each chamfer ends at its
/// section as far along its edge from the vertex as it is wide, and one plane through those
/// sections' ends caps the corner, as OCCT's does. The edges' ends there (corner, at its end,
/// and the section plane, with its normal into the edge), and the solids to cut away and to
/// add: the hull of the vertex and the chamfers' ends at it and at the sections, beyond the
/// cap and short of it.
struct MixedCorner {
    ends: Vec<(usize, bool, (Point, Vector))>,
    cut: Option<Shape>,
    add: Option<Shape>,
}

/// The [`MixedCorner`]s of the chamfers of `corners` (each with its distances).
fn mixed_chamfer_corners(model: &mut Model, corners: &[(Corner, [f64; 2])]) -> Result<Vec<MixedCorner>> {
    let straight = |c: &Corner| matches!(c.path, Path::Line { .. }) && c.traces.iter().all(|t| matches!(t, Trace::Line));
    // The vertices and the corners ending there (at their ends or not).
    let mut vertices: Vec<(Point, Vec<(usize, bool)>)> = Vec::new();
    for (i, (corner, _)) in corners.iter().enumerate() {
        if corner.ends().is_empty() {
            continue;
        }
        for (at_end, p) in [(false, corner.origin), (true, corner.end)] {
            match vertices.iter_mut().find(|(q, _)| q.distance(p) <= tolerance::LINEAR) {
                Some((_, at)) => at.push((i, at_end)),
                None => vertices.push((p, vec![(i, at_end)])),
            }
        }
    }
    let mut out = Vec::new();
    for (v, at) in vertices {
        let convex = at.iter().filter(|&&(i, _)| corners[i].0.convex).count();
        // (Each chamfer as wide on both its faces.)
        if at.len() != 3 || convex == 0 || convex == 3 || !at.iter().all(|&(i, _)| straight(&corners[i].0) && (corners[i].1[0] - corners[i].1[1]).abs() <= tolerance::LINEAR) {
            continue;
        }
        // Each chamfer's ends on its faces at the vertex and at its section.
        let along = |i: usize, at_end: bool| corners[i].0.tangent * if at_end { -1.0 } else { 1.0 };
        let mut points = vec![v];
        let mut sections: Vec<Point> = Vec::new();
        let mut ends = Vec::new();
        for &(i, at_end) in &at {
            let (corner, d) = &corners[i];
            let t = along(i, at_end);
            for k in 0..2 {
                let p = v + corner.into[k] * d[k];
                let q = p + t * d[0];
                points.extend([p, q]);
                if !sections.iter().any(|s| s.distance(q) <= tolerance::LINEAR) {
                    sections.push(q);
                }
            }
            ends.push((i, at_end, (v + t * d[0], t)));
        }
        // The cap: the plane through the sections' four ends.
        let [a, b, c, d] = sections[..] else { continue };
        let n = (b - a).cross(c - a);
        if !(n.length() > 0.0) {
            continue;
        }
        let n = n.normalized();
        if (d - a).dot(n).abs() > tolerance::LINEAR {
            continue;
        }
        // Its normal towards what is cut away: the side of the convex edges, the concave ones
        // on the other.
        let mut sign = 0.0;
        let consistent = at.iter().all(|&(i, at_end)| {
            let (corner, d) = &corners[i];
            let s = (v + along(i, at_end) * (0.5 * d[0]) - a).dot(n) * if corner.convex { 1.0 } else { -1.0 };
            if s.abs() <= tolerance::LINEAR {
                return false;
            }
            if sign == 0.0 {
                sign = s.signum();
            }
            s.signum() == sign
        });
        if !consistent {
            continue;
        }
        let n = n * sign;
        let Some(facets) = hull_facets(&points) else { continue };
        // The hull's corners each side of the cap, and where its edges cross the cap.
        let side = |p: Point| (p - a).dot(n);
        let mut beyond: Vec<Point> = Vec::new();
        let mut short: Vec<Point> = Vec::new();
        for (_, polygon) in &facets {
            for (k, &p) in polygon.iter().enumerate() {
                let q = polygon[(k + 1) % polygon.len()];
                let (sp, sq) = (side(p), side(q));
                if sp >= -tolerance::LINEAR {
                    beyond.push(p);
                }
                if sp <= tolerance::LINEAR {
                    short.push(p);
                }
                if (sp > tolerance::LINEAR && sq < -tolerance::LINEAR) || (sp < -tolerance::LINEAR && sq > tolerance::LINEAR) {
                    let x = p + (q - p) * (sp / (sp - sq));
                    beyond.push(x);
                    short.push(x);
                }
            }
        }
        let cut = convex_solid(model, &beyond)?;
        let add = convex_solid(model, &short)?;
        out.push(MixedCorner { ends, cut, add });
    }
    Ok(out)
}

/// The facets of the convex hull of `points`: each one's outward normal and its corners in
/// order round it (none in line with their neighbours); `None` where the points are flat.
fn hull_facets(points: &[Point]) -> Option<Vec<(Vector, Vec<Point>)>> {
    let mut distinct: Vec<Point> = Vec::new();
    for &p in points {
        if !distinct.iter().any(|q| q.distance(p) <= tolerance::LINEAR) {
            distinct.push(p);
        }
    }
    let eps = tolerance::LINEAR;
    let mut facets: Vec<(Vector, Vec<Point>)> = Vec::new();
    let n = distinct.len();
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let (a, b, c) = (distinct[i], distinct[j], distinct[k]);
                let normal = (b - a).cross(c - a);
                if !(normal.length() > eps * (b - a).length().max((c - a).length())) {
                    continue;
                }
                let normal = normal.normalized();
                let (mut above, mut below) = (false, false);
                for &p in &distinct {
                    let s = (p - a).dot(normal);
                    above |= s > eps;
                    below |= s < -eps;
                }
                if above && below {
                    continue;
                }
                let normal = if above { -normal } else { normal };
                if facets.iter().any(|(m, poly)| m.dot(normal) >= 1.0 - 1e-9 && (poly[0] - a).dot(normal).abs() <= eps) {
                    continue;
                }
                // The facet's points in order round its centre, those in line with their
                // neighbours left out.
                let on: Vec<Point> = distinct.iter().copied().filter(|&p| (p - a).dot(normal).abs() <= eps).collect();
                let centre = Point::barycenter(&on.iter().map(|&p| (p, 1.0)).collect::<Vec<_>>());
                // (From the point farthest from the centre: one may be at it.)
                let far = on.iter().copied().max_by(|p, q| p.distance(centre).total_cmp(&q.distance(centre))).expect("points");
                let x = (far - centre).normalized();
                let y = normal.cross(x);
                let mut ordered = on.clone();
                ordered.sort_by(|p, q| {
                    let angle = |p: &Point| (*p - centre).dot(y).atan2((*p - centre).dot(x));
                    angle(p).total_cmp(&angle(q))
                });
                let mut corners: Vec<Point> = Vec::new();
                for (m, &p) in ordered.iter().enumerate() {
                    let before = ordered[(m + ordered.len() - 1) % ordered.len()];
                    let after = ordered[(m + 1) % ordered.len()];
                    if (p - before).cross(after - p).dot(normal) > eps * (after - before).length() {
                        corners.push(p);
                    }
                }
                if corners.len() >= 3 {
                    facets.push((normal, corners));
                }
            }
        }
    }
    (facets.len() >= 4).then_some(facets)
}

/// The solid convex hull of `points`; `None` where they are flat.
pub(crate) fn convex_solid(model: &mut Model, points: &[Point]) -> Result<Option<Shape>> {
    let Some(facets) = hull_facets(points) else { return Ok(None) };
    let mut faces = Vec::with_capacity(facets.len());
    for (_, polygon) in &facets {
        let sides = (0..polygon.len()).map(|k| make::edge_between(model, polygon[k], polygon[(k + 1) % polygon.len()])).collect::<Result<Vec<_>>>()?;
        let wire = make::wire(model, &sides)?;
        faces.push(make::planar_face(model, wire)?);
    }
    let sewn = crate::sew::sew(model, &faces, &crate::sew::SewOptions::default())?;
    let shell = model.explore(sewn, NodeKind::Shell).next().ok_or_else(|| Error::Failed("a corner's faces did not sew".into()))?;
    let solid = model.new_empty(NodeKind::Solid);
    model.add(solid, shell)?;
    // (Outward: a positive volume.)
    if volume_of(model, solid) < 0.0 {
        let solid = model.new_empty(NodeKind::Solid);
        model.add(solid, shell.reversed())?;
        return Ok(Some(solid));
    }
    Ok(Some(solid))
}

/// The solid tetrahedron with corners `points`.
pub(crate) fn tetrahedron(model: &mut Model, points: [Point; 4]) -> Result<Shape> {
    let mut faces = Vec::with_capacity(4);
    for [a, b, c] in [[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]] {
        let (a, b, c) = (points[a], points[b], points[c]);
        let sides = [make::edge_between(model, a, b)?, make::edge_between(model, b, c)?, make::edge_between(model, c, a)?];
        let wire = make::wire(model, &sides)?;
        faces.push(make::planar_face(model, wire)?);
    }
    let sewn = crate::sew::sew(model, &faces, &crate::sew::SewOptions::default())?;
    let shell = model.explore(sewn, NodeKind::Shell).next().ok_or_else(|| Error::Failed("a tetrahedron's faces did not sew".into()))?;
    let solid = model.new_empty(NodeKind::Solid);
    model.add(solid, shell)?;
    // (Outward: a positive volume.)
    if volume_of(model, solid) < 0.0 {
        let solid = model.new_empty(NodeKind::Solid);
        model.add(solid, shell.reversed())?;
        return Ok(solid);
    }
    Ok(solid)
}

/// `shape` with `edges` rounded one after another by rolling-ball fillets, each found again
/// in the solid as the ones before left it.
fn fillet_in_turn(model: &mut Model, shape: Shape, edges: &[(Shape, &dyn Fn(f64) -> f64)]) -> Result<Shape> {
    // Each edge's curve and range, to find it by.
    let mut wanted = Vec::with_capacity(edges.len());
    for &(edge, radius) in edges {
        let (curve, first, last) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }).ok_or_else(|| Error::InvalidInput("a degenerate edge has no fillet".into()))?;
        wanted.push((curve, first, last, radius));
    }
    // In the order given, else in reverse (the later fillet may be the one that has to roll
    // over onto the earlier; one edge has one order).
    let mut failure = None;
    let orders: &[bool] = if wanted.len() > 1 { &[false, true] } else { &[false] };
    for &order in orders {
        let mut sequence: Vec<_> = wanted.iter().collect();
        if order {
            sequence.reverse();
        }
        match in_order(model, shape, &sequence) {
            Ok(rounded) => return Ok(rounded),
            Err(e) => failure = Some(e),
        }
    }
    Err(failure.expect("a failure"))
}

/// [`fillet_in_turn`] in the given order: each edge's ball rolling on its faces, or rolling
/// on over the faces beyond them (a constant radius).
fn in_order(model: &mut Model, shape: Shape, sequence: &[&(Curve, f64, f64, &dyn Fn(f64) -> f64)]) -> Result<Shape> {
    let mut shape = shape;
    for &(curve, first, last, radius) in sequence {
        let edge = find_edge(model, shape, curve, *first, *last).ok_or_else(|| Error::Failed("a filleted edge was lost by another fillet".into()))?;
        let r0 = radius(0.0);
        let constant = [0.25, 0.5, 0.75, 1.0].iter().all(|&s| (radius(s) - r0).abs() <= tolerance::LINEAR);
        shape = match ball::rolling_ball(model, shape, edge, *radius) {
            Ok(rounded) => rounded,
            Err(e) if constant => runover::fillet(model, shape, edge, r0).map_err(|_| e)?,
            Err(e) => return Err(e),
        };
    }
    Ok(shape)
}

/// `shape` with its faces on one surface, and its edges on one curve, merged, and the edges
/// of it that `edges` (of `shape`) lie along: each with the index of an edge of `edges` on it
/// (an edge of `edges` in several pieces found as one). `None` where nothing was merged, or
/// an edge is not found, or one is found along edges of different radii.
fn unified_edges(model: &mut Model, shape: Shape, edges: &[(Shape, &dyn Fn(f64) -> f64)]) -> Option<(Shape, Vec<(Shape, usize)>)> {
    use crate::geometry::ParametricCurve;
    let unified = crate::unify::unify_same_domain(model, shape).ok()?;
    if model.unique_subshapes(unified, NodeKind::Face).len() == model.unique_subshapes(shape, NodeKind::Face).len() {
        return None;
    }
    let candidates = model.unique_subshapes(unified, NodeKind::Edge);
    let mut found: Vec<(Shape, usize)> = Vec::new();
    for (k, &(edge, law)) in edges.iter().enumerate() {
        let (curve, first, last) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge })?;
        let (mid, size) = (curve.point(0.5 * (first + last)), curve.point(first).distance(curve.point(last)));
        let tol = 1e-6 * size.max(1.0);
        // (The edge through this one's middle, lying along its curve.)
        let on = candidates.iter().copied().find(|&e| {
            let Some((c, a, b)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..e }) else { return false };
            let through = crate::geometry::extrema::nearest_on_curve(mid, &c, a, b).distance <= tol;
            // (Its points on that curve carried on past the edge's ends.)
            let reach = 1e3 * size.max(1.0);
            through && (0..=4).all(|j| crate::geometry::extrema::nearest_on_curve(c.point(a + (b - a) * j as f64 / 4.0), &curve, first - reach, last + reach).distance <= tol)
        })?;
        let on = Shape { orientation: Orientation::Forward, ..on };
        match found.iter().find(|(e, _)| e.node == on.node) {
            Some(&(_, other)) => {
                let (r0, r1) = (edges[other].1(0.5), law(0.5));
                if (r0 - r1).abs() > 1e-12 * r0.abs().max(1.0) {
                    return None;
                }
            }
            None => found.push((on, k)),
        }
    }
    Some((unified, found))
}

/// The edge of `shape` on `curve` within `[first, last]` (the longest such: what is left of
/// an edge of that curve and range).
fn find_edge(model: &Model, shape: Shape, curve: &Curve, first: f64, last: f64) -> Option<Shape> {
    use crate::geometry::ParametricCurve;
    let size = curve.point(first).distance(curve.point(0.5 * (first + last))) + curve.point(0.5 * (first + last)).distance(curve.point(last));
    let tol = 1e-6 * size.max(1.0);
    model
        .explore(shape, NodeKind::Edge)
        .filter_map(|e| {
            let (c, a, b) = model.edge_curve(Shape { orientation: Orientation::Forward, ..e })?;
            let mid = c.point(0.5 * (a + b));
            let on = crate::geometry::extrema::nearest_on_curve(mid, curve, first, last);
            let ends_on = [c.point(a), c.point(b)].iter().all(|p| crate::geometry::extrema::nearest_on_curve(*p, curve, first, last).distance <= tol);
            (on.distance <= tol && ends_on).then(|| (e, c.point(a).distance(c.point(b)) + c.point(a).distance(mid)))
        })
        .max_by(|x, y| x.1.total_cmp(&y.1))
        .map(|(e, _)| Shape { orientation: Orientation::Forward, ..e })
}

/// The unit normal of face `face` (a node of `shape`) at its point nearest `p`, pointing out
/// of the material: the surface's, turned where the face is reversed in `shape`.
fn outward_normal_at(model: &Model, shape: Shape, face: NodeId, p: Point) -> Option<Vector> {
    let reversed = model.explore(shape, NodeKind::Face).find(|f| f.node == face)?.orientation == Orientation::Reversed;
    normal_at(model, shape, face, p).map(|n| if reversed { n * -1.0 } else { n })
}

/// The unit normal of face `face` (a node of `shape`) at its point nearest `p`.
fn normal_at(model: &Model, shape: Shape, face: NodeId, p: Point) -> Option<Vector> {
    let face = model.explore(shape, NodeKind::Face).find(|f| f.node == face)?;
    let surface = model.surface(face)?.transformed(&face.placement);
    let (u, v, _) = crate::geometry::extrema::nearest_on_surface(p, &surface, None);
    let (_, du, dv) = surface.d1(u, v);
    let n = du.cross(dv);
    (n.length() > 1e-300).then(|| n.normalized())
}

/// `edges` with the edges continuing them tangentially (sharing a face, their directions
/// parallel at the common vertex), with the same radius, repeatedly; or, `kink` above
/// zero, within that much (one less the cosine of the angle between them, and between their
/// faces).
fn tangent_chains(model: &Model, shape: Shape, edges: &[(Shape, f64)], kink: f64) -> Vec<(Shape, f64)> {
    tangent_chains_keeping(model, shape, edges, kink, &[])
}

/// [`tangent_chains`], not carried on onto edges lying along the pieces of curves `sharp`
/// (their middles on one).
fn tangent_chains_keeping(model: &Model, shape: Shape, edges: &[(Shape, f64)], kink: f64, sharp: &[(Curve, f64, f64)]) -> Vec<(Shape, f64)> {
    use crate::geometry::ParametricCurve;
    let kept_sharp = |edge: Shape| {
        !sharp.is_empty()
            && model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }).is_some_and(|(c, a, b)| {
                let middle = c.point(0.5 * (a + b));
                sharp.iter().any(|(curve, first, last)| crate::geometry::extrema::nearest_on_curve(middle, curve, *first, *last).distance <= 1e-6)
            })
    };
    let all: Vec<Shape> = model.explore(shape, NodeKind::Edge).collect();
    // Each edge's end vertices with its direction there, out of the edge (away from the
    // vertex along it), and its faces.
    let ends = |edge: Shape| -> Vec<(NodeId, Vector)> {
        let Some((curve, first, last)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }) else { return Vec::new() };
        let (a, b) = model.edge_vertices(Shape { orientation: Orientation::Forward, ..edge });
        [(a.node, first, 1.0), (b.node, last, -1.0)].into_iter().map(|(v, t, out)| (v, curve.d1(t).1.normalized() * out)).collect()
    };
    // (Each edge's faces, and each of the shape's edges' ends, found once.)
    let mut faces_by_edge: crate::hashing::FastMap<NodeId, Vec<NodeId>> = Default::default();
    for f in model.explore(shape, NodeKind::Face) {
        let mut seen: Vec<NodeId> = Vec::new();
        for e in model.explore(f, NodeKind::Edge) {
            if !seen.contains(&e.node) {
                seen.push(e.node);
                faces_by_edge.entry(e.node).or_default().push(f.node);
            }
        }
    }
    let faces_of = |edge: Shape| -> Vec<NodeId> { faces_by_edge.get(&edge.node).cloned().unwrap_or_default() };
    let all_ends: Vec<Vec<(NodeId, Vector)>> = all.iter().map(|&e| ends(e)).collect();
    let mut out: Vec<(Shape, f64)> = edges.to_vec();
    let mut i = 0;
    while i < out.len() {
        let (edge, radius) = out[i];
        let (mine, my_faces) = (ends(edge), faces_of(edge));
        for (j, &other) in all.iter().enumerate() {
            let theirs = &all_ends[j];
            // (Only an edge from one of this one's vertices.)
            if !mine.iter().any(|(v, _)| theirs.iter().any(|(w, _)| w == v)) {
                continue;
            }
            if out.iter().any(|(e, _)| e.node == other.node) || kept_sharp(other) {
                continue;
            }
            let their_faces = faces_of(other);
            // (Between the same two faces, as nearly tangent as the faces' normals below: an
            // edge carried on by a fitted curve leaves its vertex very nearly, not exactly, as
            // the edge arrives.)
            let same_faces = their_faces.len() == 2 && their_faces.iter().all(|f| my_faces.contains(f));
            // (Elsewhere within about 1/2000 rad: edges of models made elsewhere meet that nearly
            // tangent, as continuous as the faces either side.)
            let tangent = if same_faces { tolerance::ANGULAR.sqrt() } else { 1e5 * tolerance::ANGULAR }.max(kink);
            // (Carried on, not turned back: out of this edge one way, out of the other the
            // opposite way, as OCCT's contours.)
            let Some(at) = mine.iter().find_map(|(v, d)| {
                theirs.iter().any(|(w, e)| w == v && -d.dot(*e) >= 1.0 - tangent).then_some(*v)
            }) else {
                continue;
            };
            // Between the same faces, or faces tangent there to the other edge's (a rounded
            // outline's line and arc; a box's edge and the mitre where two fillets of its
            // sides meet): the fillet carries on smoothly.
            // (By the faces' outward normals: faces tangent back to back, the material on
            // either side of them, meet where the edge's line turns from convex to concave, as
            // a boss overhanging a block's side; the chain stops there.)
            // (Placed as the shape is, where the faces' normals are taken.)
            let Some(vertex) = model.explore(shape, NodeKind::Vertex).find(|v| v.node == at) else { continue };
            let point = model.point(vertex);
            let tangent_to = |f: NodeId, g: NodeId| match (outward_normal_at(model, shape, f, point), outward_normal_at(model, shape, g, point)) {
                (Some(a), Some(b)) => a.dot(b) >= 1.0 - tolerance::ANGULAR.sqrt().max(kink),
                _ => false,
            };
            let (new, old): (Vec<NodeId>, Vec<NodeId>) = (
                their_faces.iter().copied().filter(|f| !my_faces.contains(f)).collect(),
                my_faces.iter().copied().filter(|g| !their_faces.contains(g)).collect(),
            );
            let carries_on = match (their_faces.len() - new.len(), &new[..], &old[..]) {
                (1.., _, _) => new.iter().all(|&f| old.iter().any(|&g| tangent_to(f, g))),
                (0, &[f1, f2], &[g1, g2]) => (tangent_to(f1, g1) && tangent_to(f2, g2)) || (tangent_to(f1, g2) && tangent_to(f2, g1)),
                _ => false,
            };
            if carries_on {
                out.push((other, radius));
            }
        }
        i += 1;
    }
    out
}

/// A trimmed surface's basis (a face's boundary trims it already), other surfaces as they
/// are.
fn untrimmed(surface: &Surface) -> &Surface {
    match surface {
        Surface::Trimmed(t) => untrimmed(t.basis()),
        s => s,
    }
}

/// Whether two faces (with their surfaces and senses, as a [`Corner`] holds them) lie on one
/// plane with the material on the same side: the pieces of one face, split along a seam.
fn on_one_plane(a: &(NodeId, Surface, f64), b: &(NodeId, Surface, f64)) -> bool {
    let (Surface::Plane(p), Surface::Plane(q)) = (untrimmed(&a.1), untrimmed(&b.1)) else { return false };
    let (n, m) = (Vector::from(p.normal()) * a.2, Vector::from(q.normal()) * b.2);
    n.dot(m) >= 1.0 - tolerance::ANGULAR && (q.origin() - p.origin()).dot(n).abs() <= tolerance::LINEAR
}

/// True if every face at the edge's vertices is elementary (a plane, quadric or torus), so
/// that booleans meet a fillet tool there in closed form.
fn elementary_around(model: &Model, shape: Shape, edge: Shape) -> bool {
    let (a, b) = model.edge_vertices(edge);
    model.explore(shape, NodeKind::Face).all(|face| {
        let touches = model.explore(face, NodeKind::Vertex).any(|v| v.node == a.node || v.node == b.node);
        !touches
            || matches!(
                model.surface(face).map(untrimmed),
                Some(Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_))
            )
    })
}

/// Joins arcs of one circle that follow each other with the same faces' traces and radius
/// (a section circle split at seams) into one edge, swept by one revolution.
fn merge_arcs(mut corners: Vec<(Corner, f64)>) -> Vec<(Corner, f64)> {
    loop {
        let mut joined = false;
        'pairs: for i in 0..corners.len() {
            for j in 0..corners.len() {
                if i == j {
                    continue;
                }
                let ((a, ra), (b, rb)) = (&corners[i], &corners[j]);
                let (Path::Arc { axis: xa, radius: ka, angle: aa }, Path::Arc { axis: xb, radius: kb, angle: ab }) = (&a.path, &b.path) else { continue };
                let same_circle = Vector::from(xa.direction).dot(Vector::from(xb.direction)) > 1.0 - tolerance::ANGULAR
                    && coaxial(*xa, *xb)
                    && (ka - kb).abs() <= tolerance::LINEAR;
                let same_traces = a.traces.iter().zip(&b.traces).all(|(s, t)| std::mem::discriminant(s) == std::mem::discriminant(t));
                if !same_circle || !same_traces || a.convex != b.convex || (ra - rb).abs() > tolerance::LINEAR || a.end.distance(b.origin) > tolerance::LINEAR {
                    continue;
                }
                let angle = (aa + ab).min(TAU);
                let (axis, radius, end) = (*xa, *ka, b.end);
                corners[i].0.path = Path::Arc { axis, radius, angle };
                corners[i].0.end = end;
                let edges = corners[j].0.edges.clone();
                corners[i].0.edges.extend(edges);
                corners.remove(j);
                joined = true;
                break 'pairs;
            }
        }
        if !joined {
            return corners;
        }
    }
}

/// `shape` with edges rounded by a ball whose radius varies along each: through the given
/// `(u, r)` pairs, `u` the position along the edge (rescaled so that the first and last pairs
/// are at its ends, by length), with a cubic spline flat at both ends (one pair gives a
/// constant radius). On a closed edge the spline is periodic and, as in OCCT, the last pair
/// takes the first's radius (it lies where the edge closes). A radius of nought at an end of
/// an open edge (the radius above nought between) narrows the fillet to a point at the
/// vertex there: between planes along a straight edge, with the radius falling evenly, a
/// cone's piece with its apex at the vertex.
#[doc(alias = "BRepFilletAPI_MakeFillet::Add")]
#[doc(alias = "BRepFilletAPI_MakeFillet::SetRadius")]
pub fn fillet_evolving(model: &mut Model, shape: Shape, edges: &[(Shape, Vec<(f64, f64)>)]) -> Result<Shape> {
    let reach = edges.iter().flat_map(|(_, law)| law.iter().map(|&(_, r)| r)).fold(0.0, f64::max);
    on_solids(model, shape, reach, |model, shape, found| {
        let edges: Option<Vec<(Shape, Vec<(f64, f64)>)>> = edges.iter().map(|(e, law)| found(model, shape, *e).map(|c| (c, law.clone()))).collect();
        let edges = edges.ok_or_else(|| Error::Failed("an edge to fillet not found again on the shell made solid".into()))?;
        let laws: Vec<RadiusLaw> = edges
            .iter()
            .map(|(edge, law)| {
                let (a, b) = model.edge_vertices(*edge);
                RadiusLaw::new(law, a.node == b.node)
            })
            .collect::<Result<_>>()?;
        let radii: Vec<Box<dyn Fn(f64) -> f64 + '_>> = laws.iter().map(|law| Box::new(move |s: f64| law.at(s)) as Box<dyn Fn(f64) -> f64>).collect();
        let edges: Vec<(Shape, &dyn Fn(f64) -> f64)> = edges.iter().zip(&radii).map(|(&(e, _), radius)| (e, radius.as_ref())).collect();
        fillet_solid_evolving(model, shape, &edges)
    })
}

/// `shape` with a straight edge between two planar faces blended by a given section: the
/// planar curve `section` swept along the edge, the corner outside it taken off.
///
/// `section` is a B-spline (or Bézier) curve in the coordinates `(s, t)` of the plane across
/// the edge at its start: `s` the distance into `face` (one of the edge's two faces) square to
/// the edge, `t` the distance into the other face likewise (along each face's plane, as an
/// oblique frame where the faces are not square). It runs from a point of one face (`t` = 0, or
/// `s` = 0) to a point of the other, within the corner; its shape is the blend's, whatever its
/// continuity with the faces (a curve whose first three poles lie on one face and last three
/// on the other meets both with continuous curvature). The faces at the edge's two ends must be
/// planes square to it.
pub fn fillet_section(model: &mut Model, shape: Shape, edge: Shape, face: Shape, section: &crate::geometry::curve2::Curve2) -> Result<Shape> {
    use crate::geometry::curve2::Curve2;
    use crate::geometry::ParametricCurve;
    let invalid = |m: &str| Error::InvalidInput(format!("a blend by a section: {m}"));
    let (curve, a, b) = model.edge_curve(edge).ok_or_else(|| invalid("an edge without a curve"))?;
    let Curve::Line(_) = curve else { return Err(invalid("the edge is not straight")) };
    let (p0, p1) = (curve.point(a), curve.point(b));
    let along = p1 - p0;
    if !(along.length() > tolerance::LINEAR) {
        return Err(invalid("the edge has no length"));
    }
    let d = along * (1.0 / along.length());
    // The edge's two faces, `face` first, both planar.
    let has_edge = |model: &Model, f: Shape| model.explore(f, NodeKind::Edge).any(|e| e.node == edge.node);
    let faces: Vec<Shape> = model.unique_subshapes(shape, NodeKind::Face).into_iter().filter(|&f| has_edge(model, f)).collect();
    let [f0, f1] = faces[..] else { return Err(invalid("the edge does not bound two faces")) };
    let (first, other) = if f0.node == face.node { (f0, f1) } else if f1.node == face.node { (f1, f0) } else { return Err(invalid("the face is not one of the edge's")) };
    // Into each face, square to the edge, along its plane: the side its farthest vertex lies.
    let into = |model: &Model, f: Shape| -> Result<Vector> {
        let Some(Surface::Plane(plane)) = model.surface(f) else { return Err(invalid("a face of the edge is not planar")) };
        let across = d.cross(Vector::from(plane.normal()));
        let across = across * (1.0 / across.length());
        let reach = model.explore(f, NodeKind::Vertex).map(|v| (model.point(v) - p0).dot(across)).fold(0.0, |m: f64, x| if x.abs() > m.abs() { x } else { m });
        if reach.abs() <= tolerance::LINEAR {
            return Err(invalid("a face of the edge has no breadth"));
        }
        Ok(if reach > 0.0 { across } else { -across })
    };
    let (x, y) = (into(model, first)?, into(model, other)?);
    // The faces at the edge's ends: planes square to it.
    let (start, end) = model.edge_vertices(edge);
    for v in [start, end] {
        for f in model.unique_subshapes(shape, NodeKind::Face) {
            if f.node == f0.node || f.node == f1.node || !model.explore(f, NodeKind::Vertex).any(|u| u.node == v.node) {
                continue;
            }
            let square = matches!(model.surface(f), Some(Surface::Plane(plane)) if Vector::from(plane.normal()).cross(d).length() <= tolerance::ANGULAR);
            if !square {
                return Err(invalid("a face at an end of the edge is not a plane square to it"));
            }
        }
    }
    // The section in space at the edge's start, an affine image of its poles.
    let spline = match section {
        Curve2::BSpline(c) => c.clone(),
        Curve2::Bezier(c) => crate::geometry::curve2::BSplineCurve2::try_new(c.poles().to_vec(), vec![0.0, 1.0], vec![c.degree() + 1, c.degree() + 1], c.degree())?,
        _ => return Err(invalid("the section is not a B-spline or Bézier curve")),
    };
    if spline.is_periodic() {
        return Err(invalid("the section is periodic"));
    }
    let place = |q: crate::math::Point2| p0 + x * q.x + y * q.y;
    let mut in_space = crate::geometry::curve::BSplineCurve::try_new(spline.poles().iter().map(|&q| place(q)).collect(), spline.knots().to_vec(), spline.multiplicities().to_vec(), spline.degree())?;
    if let (Some(w), Some(_)) = (spline.weights(), section_weighted(&spline)) {
        in_space = in_space.with_weights(w.to_vec());
    }
    let (q0, q1) = (spline.point(spline.first_parameter()), spline.point(spline.last_parameter()));
    let on = |q: crate::math::Point2| q.x.abs() <= tolerance::LINEAR || q.y.abs() <= tolerance::LINEAR;
    if !on(q0) || !on(q1) || (q0.x.abs() <= tolerance::LINEAR) == (q1.x.abs() <= tolerance::LINEAR) {
        return Err(invalid("the section does not run from one face to the other"));
    }
    // The corner the blend takes off: the section and the two straight runs back to the edge,
    // swept along it, cut from the shape.
    let corner = p0;
    let rim = make::edge_from_curve(model, Curve::BSpline(in_space))?;
    let back = make::edge_between(model, place(q1), corner)?;
    let out = make::edge_between(model, corner, place(q0))?;
    let wire = make::wire_within(model, &[rim, back, out], 10.0 * tolerance::LINEAR)?;
    let region = make::planar_face(model, wire)?;
    let cutter = sweep::extrude(model, region, along)?.shape;
    boolean::difference(model, shape, cutter)
}

/// Whether a section's weights are not all one (a rational section).
fn section_weighted(spline: &crate::geometry::curve2::BSplineCurve2) -> Option<()> {
    spline.weights().filter(|w| w.iter().any(|&x| (x - 1.0).abs() > 1e-15)).map(|_| ())
}

/// `shape` with edges rounded with a radius that changes evenly with length along each: in
/// each section square to the edge, the circle of the radius there tangent to both faces (as
/// OCCT defines a variable fillet; not the envelope of balls of those radii rolled along the
/// edge, which removes less where the radius changes: on a box edge 6 long, 0.5 to 3.5, the
/// sections leave 113.884 and the balls' envelope 114.334). `(edge, first, last)`, the radius `first` at the edge's start (its first vertex, as
/// `Model::edge_vertices` gives them) and `last` at its end, linear in the fraction of the edge's length between. Both radii must be
/// positive; along a closed edge they must be the same (the radius would jump where the edge
/// closes). Otherwise as [`fillet_evolving`], whose radius runs between two values along a
/// cubic flat at both ends.
///
/// (OCCT's `Law_Linear` set on the edge's spine by `BRepFilletAPI_MakeFillet::SetLaw`, in
/// place of the law `SetRadius` gives it: the spine's parameter is its length, so the radius
/// is linear in length.)
#[doc(alias = "Law_Linear")]
#[doc(alias = "BRepFilletAPI_MakeFillet::SetLaw")]
pub fn fillet_linear(model: &mut Model, shape: Shape, edges: &[(Shape, f64, f64)]) -> Result<Shape> {
    for &(edge, first, last) in edges {
        if !(first > 0.0 && last > 0.0) {
            return Err(Error::InvalidInput("fillet radii must be positive".into()));
        }
        let (a, b) = model.edge_vertices(edge);
        if a.node == b.node && first != last {
            return Err(Error::InvalidInput("a radius changing along a closed edge would jump where the edge closes".into()));
        }
    }
    let reach = edges.iter().map(|&(_, first, last)| first.max(last)).fold(0.0, f64::max);
    on_solids(model, shape, reach, |model, shape, found| {
        let found: Option<Vec<Shape>> = edges.iter().map(|&(e, _, _)| found(model, shape, e)).collect();
        let found = found.ok_or_else(|| Error::Failed("an edge to fillet not found again on the shell made solid".into()))?;
        // The rolling runs along the edge's curve, from its first vertex forward: a reversed
        // edge's first vertex (the radius `first`) is the curve's end.
        let found: Vec<(Shape, f64, f64)> = found
            .into_iter()
            .zip(edges)
            .map(|(e, &(_, first, last))| if e.orientation == Orientation::Reversed { (Shape { orientation: Orientation::Forward, ..e }, last, first) } else { (e, first, last) })
            .collect();
        // (Law_Linear::Value, from the start of the edge's length to its end.)
        let radii: Vec<Box<dyn Fn(f64) -> f64 + '_>> =
            found.iter().map(|&(_, first, last)| Box::new(move |s: f64| first + (last - first) * s.clamp(0.0, 1.0)) as Box<dyn Fn(f64) -> f64>).collect();
        let edges: Vec<(Shape, &dyn Fn(f64) -> f64)> = found.iter().zip(&radii).map(|(&(e, _, _), radius)| (e, radius.as_ref())).collect();
        fillet_solid_evolving(model, shape, &edges)
    })
}

/// [`fillet_evolving`] (or [`fillet_linear`]) of a shape with solids, each edge's radius by
/// the fraction of the edge's length from its start.
fn fillet_solid_evolving(model: &mut Model, shape: Shape, edges: &[(Shape, &dyn Fn(f64) -> f64)]) -> Result<Shape> {
    if edges.is_empty() {
        return Err(Error::InvalidInput("no edges to fillet".into()));
    }
    // A placed shape is filleted where it is defined, then placed back.
    let placement = shape.placement;
    if edges.iter().any(|(e, _)| e.placement != placement) {
        todo!("rolling-ball fillets of edges placed apart from their shape");
    }
    for &(edge, law) in edges {
        if let Some(corner) = Corner::of(model, shape, edge, false)? {
            if ball_cannot_fit(model, shape, &corner, law)? {
                return Err(Error::InvalidInput("a fillet's ball does not fit between the faces at its edge".into()));
            }
        }
    }
    let unscale = 1.0 / placement.scale_factor().abs();
    let radii: Vec<Box<dyn Fn(f64) -> f64 + '_>> = edges.iter().map(|&(_, law)| Box::new(move |s: f64| law(s) * unscale) as Box<dyn Fn(f64) -> f64>).collect();
    // Edges meeting at their ends, in groups, rounded together (as `fillet_edges` does).
    let ends_of = |model: &Model, edge: Shape| -> Vec<Point> {
        let (a, b) = model.edge_vertices(edge);
        if a.node == b.node { Vec::new() } else { vec![model.point(a), model.point(b)] }
    };
    let n = edges.len();
    let mut group: Vec<usize> = (0..n).collect();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            group[i] = group[group[i]];
            i = group[i];
        }
        i
    }
    for i in 0..n {
        for j in i + 1..n {
            let (pi, pj) = (ends_of(model, edges[i].0), ends_of(model, edges[j].0));
            if pi.iter().any(|p| pj.iter().any(|q| p.distance(*q) <= tolerance::LINEAR)) {
                let (a, b) = (root(&mut group, i), root(&mut group, j));
                group[a.max(b)] = a.min(b);
            }
        }
    }
    let mut result = Shape { placement: Transform::IDENTITY, ..shape };
    let roots: Vec<usize> = { let mut r: Vec<usize> = (0..n).map(|i| root(&mut group, i)).collect(); r.sort_unstable(); r.dedup(); r };
    for r in roots {
        let members: Vec<usize> = (0..n).filter(|&i| root(&mut group, i) == r).collect();
        let group_edges: Vec<(Shape, &dyn Fn(f64) -> f64)> = members.iter().map(|&i| (Shape { placement: Transform::IDENTITY, ..edges[i].0 }, radii[i].as_ref())).collect();
        let roll = |model: &mut Model, shape: Shape, edges: &[(Shape, &dyn Fn(f64) -> f64)]| match edges {
            [(edge, law)] => ball::rolling_ball(model, shape, *edge, *law),
            _ => ball::fillet_network(model, shape, edges).or_else(|_| fillet_in_turn(model, shape, edges)),
        };
        let built = roll(model, result, &group_edges);
        let before = fault_kinds(model, result);
        let crossing = crate::validity::ProblemKind::SelfIntersection;
        // (Where a face's boundary now crosses itself, the fillet runs over another
        // feature on its faces: rounded without it, the feature then put back; or off its
        // faces: rolling on onto the faces beyond.)
        let built = match built {
            Ok(rounded) if !before.contains(&crossing) && fault_kinds(model, rounded).contains(&crossing) => {
                over_features(model, result, rounded, &group_edges, &roll, 3).or_else(|e| match &group_edges[..] {
                    [(edge, law)] => runover::fillet_along(model, result, *edge, *law),
                    _ => Err(e),
                })
            }
            other => other,
        };
        // (Taken only where it leaves the solid as sound as it was.)
        let built = built.and_then(|r| sound(model, &before, r));
        result = match built {
            Ok(rounded) => rounded,
            // Else as tools, cut away or added (the booleans meeting them).
            Err(_) => {
                let original = result;
                let mut rounded = result;
                let filleted: Vec<Shape> = edges.iter().map(|e| Shape { placement: Transform::IDENTITY, ..e.0 }).collect();
                for &(edge, law) in &group_edges {
                    // (The loose tool where the close one leaves the boolean failed, or the
                    // solid unsound where it was sound; neither leaving a sound solid sound,
                    // the fillet fails.)
                    let (tool, convex) = ball::rolling_tool(model, original, edge, law, &filleted, false)?;
                    let take = |model: &mut Model, tool: Shape| if convex { boolean::difference(model, rounded, tool) } else { boolean::union(model, rounded, tool) };
                    // (On an open shell, as it is: the tools are the same.)
                    if !(model.explore(original, NodeKind::Solid).next().is_some() && boolean::closed_shells(model, original)) {
                        rounded = take(model, tool)?;
                        continue;
                    }
                    let sound_before = crate::validity::check(model, rounded).is_valid();
                    let sound = |model: &Model, r: &Result<Shape>| r.as_ref().is_ok_and(|&r| !sound_before || crate::validity::check(model, r).is_valid());
                    let first = take(model, tool);
                    rounded = if sound(model, &first) {
                        first?
                    } else {
                        let second = ball::rolling_tool(model, original, edge, law, &filleted, true).and_then(|(loose, _)| take(model, loose));
                        match (first, second) {
                            (_, Ok(r)) if !sound_before || crate::validity::check(model, r).is_valid() => r,
                            (Ok(_), Ok(_)) => return Err(Error::Failed("a fillet's tool left the solid unsound".into())),
                            (Err(e), Err(_)) => return Err(e),
                            (Ok(r), Err(_)) | (Err(_), Ok(r)) if !sound_before => r,
                            (Err(e), _) | (_, Err(e)) => return Err(e),
                        }
                    };
                }
                rounded
            }
        };
    }
    Ok(result.moved(&placement))
}

/// `solid` with `edges` rounded by `fillet` where the fillets run over other features on
/// their faces (a boss or a pocket whose loop the ball's contacts cross, which `fillet`
/// leaves whole, as in `crossed`): the features beyond the loops crossed removed, the
/// edges rounded on what remains, and the features put back (the pockets cut again, the
/// bosses joined again and carried on down to the fillets).
fn over_features(
    model: &mut Model,
    solid: Shape,
    crossed: Shape,
    edges: &[(Shape, &dyn Fn(f64) -> f64)],
    fillet: &dyn Fn(&mut Model, Shape, &[(Shape, &dyn Fn(f64) -> f64)]) -> Result<Shape>,
    depth: usize,
) -> Result<Shape> {
    let failed = || Error::Failed("a fillet running over other features of its faces".into());
    let is_edge = |e: &Shape| edges.iter().any(|(f, _)| f.node == e.node);
    // The faces along the edges, the inner loops of theirs the fillets cross, and the faces
    // beyond those.
    let faces = model.unique_subshapes(solid, NodeKind::Face);
    let along: Vec<Shape> = faces.iter().copied().filter(|&f| model.unique_subshapes(f, NodeKind::Edge).iter().any(is_edge)).collect();
    let crossing: std::collections::HashSet<NodeId> =
        crate::validity::boundary_crossings(model, crossed).into_iter().flat_map(|(_, pair)| pair.map(|e| e.node)).collect();
    let mut loops = std::collections::HashSet::new();
    for &face in &along {
        for wire in model.explore(face, NodeKind::Wire).skip(1).collect::<Vec<_>>() {
            let wire_edges = model.unique_subshapes(wire, NodeKind::Edge);
            if !wire_edges.iter().any(is_edge) && wire_edges.iter().any(|e| crossing.contains(&e.node)) {
                loops.extend(wire_edges.into_iter().map(|e| e.node));
            }
        }
    }
    let features: Vec<Shape> = faces
        .iter()
        .copied()
        .filter(|f| !along.iter().any(|g| g.node == f.node))
        .filter(|&f| model.unique_subshapes(f, NodeKind::Edge).iter().any(|e| loops.contains(&e.node)))
        .collect();
    if features.is_empty() {
        return Err(failed());
    }
    let plain = crate::defeature::remove_faces(model, solid, &features)?.shape;
    let [plain] = model.unique_subshapes(plain, NodeKind::Solid)[..] else { return Err(failed()) };
    // The edges again on the plain solid (by their ends and middles), each radius law
    // turned round where its edge is.
    let ends = |model: &Model, e: Shape| -> Option<[Point; 3]> {
        let (a, b) = model.edge_vertices(e);
        let (curve, t0, t1) = model.edge_curve(e)?;
        Some([model.point(a), crate::geometry::ParametricCurve::point(&curve, 0.5 * (t0 + t1)), model.point(b)])
    };
    let candidates = model.unique_subshapes(plain, NodeKind::Edge);
    let mut found: Vec<(Shape, bool)> = Vec::new();
    for &(edge, _) in edges {
        let [a, m, b] = ends(model, edge).ok_or_else(failed)?;
        let reach = 10.0 * model.tolerance(edge).max(tolerance::LINEAR);
        let same = candidates.iter().find_map(|&c| {
            let [p, n, q] = ends(model, c)?;
            (n.distance(m) <= reach).then_some(())?;
            match (p.distance(a) <= reach && q.distance(b) <= reach, p.distance(b) <= reach && q.distance(a) <= reach) {
                (true, _) => Some((c, false)),
                (_, true) => Some((c, true)),
                _ => None,
            }
        });
        found.push(same.ok_or_else(failed)?);
    }
    let laws: Vec<Box<dyn Fn(f64) -> f64 + '_>> = found
        .iter()
        .zip(edges)
        .map(|(&(_, turned), &(_, law))| if turned { Box::new(move |s: f64| law(1.0 - s)) as Box<dyn Fn(f64) -> f64> } else { Box::new(law) })
        .collect();
    let plain_edges: Vec<(Shape, &dyn Fn(f64) -> f64)> = found.iter().zip(&laws).map(|(&(e, _), law)| (e, law.as_ref())).collect();
    let mut rounded = fillet(model, plain, &plain_edges)?;
    // (Running over more features: those taken away in turn.)
    if crosses_itself(model, rounded) {
        if depth <= 1 {
            return Err(failed());
        }
        rounded = over_features(model, plain, rounded, &plain_edges, fillet, depth - 1)?;
    }
    // The pockets (in the plain solid, not in `solid`) and the bosses (the other way).
    let pockets = boolean::difference(model, plain, solid)?;
    let bosses = boolean::difference(model, solid, plain)?;
    // (Only their solids: what else a difference leaves, as faces where the solids touch,
    // is nothing to cut or join.)
    let some = |model: &Model, s: Shape| {
        !model.unique_subshapes(s, NodeKind::Solid).is_empty() && volume_of(model, s).abs() > tolerance::LINEAR.powi(3)
    };
    let solids_of = |model: &mut Model, s: Shape| -> Result<Shape> {
        let compound = model.new_empty(NodeKind::Compound);
        for solid in model.unique_subshapes(s, NodeKind::Solid) {
            model.add(compound, solid)?;
        }
        Ok(compound)
    };
    let (pockets, bosses) = (solids_of(model, pockets)?, solids_of(model, bosses)?);
    if some(model, pockets) {
        rounded = boolean::difference(model, rounded, pockets)?;
    }
    if some(model, bosses) {
        // (A boss standing on a face along the edges is carried on down to the fillet, as
        // its footprint on the face, pushed into the plain solid past the fillet's reach.)
        let reach = 4.0 * edges.iter().flat_map(|(_, law)| (0..=8).map(move |i| law(i as f64 / 8.0))).fold(0.0, f64::max);
        let planes: Vec<(crate::geometry::surface::Plane, Vector)> = along
            .iter()
            .filter_map(|&f| match model.surface(f)? {
                Surface::Plane(plane) => {
                    let outward = Vector::from(plane.normal()) * if f.orientation == Orientation::Reversed { -1.0 } else { 1.0 };
                    Some((plane.clone(), outward))
                }
                _ => None,
            })
            .collect();
        for face in model.unique_subshapes(bosses, NodeKind::Face) {
            let Some(Surface::Plane(own)) = model.surface(face) else { continue };
            let Some(&(_, outward)) = planes.iter().find(|(plane, _)| {
                Vector::from(plane.normal()).cross(Vector::from(own.normal())).length() <= tolerance::ANGULAR && plane.distance(own.frame().origin()) <= tolerance::LINEAR
            }) else {
                continue;
            };
            let footprint = crate::modify::copy(model, face, false)?;
            let prism = crate::sweep::extrude(model, footprint, outward * -reach)?.shape;
            let below = boolean::intersection(model, prism, plain)?;
            let below = solids_of(model, below)?;
            if some(model, below) {
                rounded = boolean::union(model, rounded, below)?;
            }
        }
        rounded = boolean::union(model, rounded, bosses)?;
    }
    match crate::validity::check(model, rounded).is_valid() {
        true => Ok(rounded),
        false => Err(failed()),
    }
}

/// The kinds of fault `shape` has.
fn fault_kinds(model: &Model, shape: Shape) -> std::collections::HashSet<crate::validity::ProblemKind> {
    crate::validity::check(model, shape).errors().map(|p| p.kind).collect()
}

/// `result` if it has no kind of fault the shape it was made from had not (`before`, that
/// shape's): an operation leaves a shape as sound as it found it, else fails.
fn sound(model: &Model, before: &std::collections::HashSet<crate::validity::ProblemKind>, result: Shape) -> Result<Shape> {
    let new: Vec<_> = fault_kinds(model, result).into_iter().filter(|k| !before.contains(k)).collect();
    match new[..] {
        [] => Ok(result),
        _ => Err(Error::Failed(format!("the fillet left the shape with faults it had not: {new:?}"))),
    }
}

/// Whether a face of `shape` has a boundary crossing itself.
fn crosses_itself(model: &Model, shape: Shape) -> bool {
    crate::validity::check_unmeasured(model, shape).errors().any(|p| p.kind == crate::validity::ProblemKind::SelfIntersection)
}

/// An edge to chamfer by distances varying along it: `first` along `face` (one of the two
/// faces at the edge; either if `None`) and `second` along the other, each through `(u, d)`
/// pairs, `u` the position along the edge (rescaled so that the first and last pairs are at
/// its ends, by length, from its start as its curve runs) and the distance linear between
/// them (one pair gives a constant distance).
#[derive(Debug, Clone, PartialEq)]
pub struct EvolvingChamfer {
    pub edge: Shape,
    pub face: Option<Shape>,
    pub first: Vec<(f64, f64)>,
    pub second: Vec<(f64, f64)>,
}

/// `shape` with edges bevelled by distances varying along each (see [`EvolvingChamfer`]):
/// section by section along the edge, as [`chamfer_edges`] bevels edges between faces of
/// other kinds than planes, cylinders, cones, spheres and tori, each section square to the
/// edge the straight line between the faces' points at its distances from the edge (chords,
/// in that section). The chamfer is the surface ruled by those lines.
///
/// (OCCT has no such chamfer: `BRepFilletAPI_MakeChamfer` takes distances constant along
/// each edge.)
pub fn chamfer_evolving(model: &mut Model, shape: Shape, edges: &[EvolvingChamfer]) -> Result<Shape> {
    if edges.is_empty() {
        return Err(Error::InvalidInput("no edges to chamfer".into()));
    }
    let reach = edges.iter().flat_map(|e| e.first.iter().chain(&e.second).map(|&(_, d)| d)).fold(0.0, f64::max);
    on_solids(model, shape, reach, |model, shape, found| {
        let edges: Option<Vec<EvolvingChamfer>> = edges
            .iter()
            .map(|e| found(model, shape, e.edge).and_then(|c| (c == e.edge || e.face.is_none()).then(|| EvolvingChamfer { edge: c, ..e.clone() })))
            .collect();
        let edges = edges.ok_or_else(|| Error::Failed("an edge to chamfer not found again on the shell made solid".into()))?;
        chamfer_solid_evolving(model, shape, &edges)
    })
}

/// [`chamfer_evolving`] of a shape with solids: the edges all together (meeting in mitres
/// and corners), else one after another, in the order given and then in reverse; each way
/// taken only where it leaves the shape as sound as it was.
fn chamfer_solid_evolving(model: &mut Model, shape: Shape, edges: &[EvolvingChamfer]) -> Result<Shape> {
    // (On the shape unplaced, in its own units, the result placed as the shape is.)
    let placement = shape.placement;
    if edges.iter().any(|e| e.edge.placement != placement) {
        todo!("chamfers of edges placed apart from their shape, varying along them");
    }
    let unscale = 1.0 / placement.scale_factor().abs();
    let shape = Shape { placement: Transform::IDENTITY, ..shape };
    let laws: Vec<[DistanceLaw; 2]> = edges.iter().map(|e| Ok([DistanceLaw::new(&e.first)?, DistanceLaw::new(&e.second)?])).collect::<Result<_>>()?;
    let distances: Vec<[Box<dyn Fn(f64) -> f64 + '_>; 2]> = laws.iter().map(|[a, b]| [Box::new(move |s: f64| a.at(s) * unscale) as Box<dyn Fn(f64) -> f64>, Box::new(move |s: f64| b.at(s) * unscale) as Box<dyn Fn(f64) -> f64>]).collect();
    let profile = |k: usize| ball::Profile::ChamferLaw { first: edges[k].face.map(|f| f.node), distances: [distances[k][0].as_ref(), distances[k][1].as_ref()] };
    let mut wanted = Vec::with_capacity(edges.len());
    for e in edges {
        let edge = Shape { placement: Transform::IDENTITY, orientation: Orientation::Forward, ..e.edge };
        let (curve, first, last) = model.edge_curve(edge).ok_or_else(|| Error::InvalidInput("a degenerate edge has no chamfer".into()))?;
        wanted.push((curve, first, last));
    }
    let before = fault_kinds(model, shape);
    let together: Vec<(Shape, ball::Profile)> = edges.iter().enumerate().map(|(k, e)| (Shape { placement: Transform::IDENTITY, ..e.edge }, profile(k))).collect();
    let all = match together.as_slice() {
        [(edge, profile)] => ball::rolling_chamfer(model, shape, *edge, profile),
        _ => ball::blend_network(model, shape, &together),
    };
    let mut failure = match all.and_then(|done| sound(model, &before, done)) {
        Ok(done) => return Ok(done.moved(&placement)),
        Err(e) => e,
    };
    if edges.len() == 1 {
        return Err(failure);
    }
    'orders: for reverse in [false, true] {
        let mut order: Vec<usize> = (0..edges.len()).collect();
        if reverse {
            order.reverse();
        }
        let mut result = shape;
        for k in order {
            let (curve, first, last) = &wanted[k];
            let Some(edge) = find_edge(model, result, curve, *first, *last) else {
                failure = Error::Failed("a chamfered edge was lost by another chamfer".into());
                continue 'orders;
            };
            match ball::rolling_chamfer(model, result, edge, &profile(k)) {
                Ok(done) => result = done,
                Err(e) => {
                    failure = e;
                    continue 'orders;
                }
            }
        }
        match sound(model, &before, result) {
            Ok(result) => return Ok(result.moved(&placement)),
            Err(e) => failure = e,
        }
    }
    Err(failure)
}

/// A distance along an edge: linear between `(s, d)` pairs (`s` from 0 to 1), and on past
/// the first and last pairs as between them and their neighbours.
struct DistanceLaw {
    s: Vec<f64>,
    d: Vec<f64>,
}

impl DistanceLaw {
    fn new(pairs: &[(f64, f64)]) -> Result<DistanceLaw> {
        let (first, last) = match pairs {
            [] => return Err(Error::InvalidInput("a distance law needs at least one value".into())),
            [(_, d)] => return Ok(DistanceLaw { s: vec![0.0, 1.0], d: vec![*d, *d] }),
            [f, .., l] => (f.0, l.0),
        };
        if !(last > first) {
            return Err(Error::InvalidInput("distance law parameters must increase".into()));
        }
        let s: Vec<f64> = pairs.iter().map(|p| (p.0 - first) / (last - first)).collect();
        let d: Vec<f64> = pairs.iter().map(|p| p.1).collect();
        if s.windows(2).any(|w| !(w[0] < w[1])) || d.iter().any(|&d| !(d > 0.0)) {
            return Err(Error::InvalidInput("distance law parameters must increase and distances be positive".into()));
        }
        Ok(DistanceLaw { s, d })
    }

    fn at(&self, s: f64) -> f64 {
        let k = self.s.partition_point(|&x| x <= s).clamp(1, self.s.len() - 1);
        let (s0, s1, d0, d1) = (self.s[k - 1], self.s[k], self.d[k - 1], self.d[k]);
        d0 + (d1 - d0) * (s - s0) / (s1 - s0)
    }
}

/// A radius along an edge: the B-spline through `(s, r)` pairs (`s` from 0 to 1) as OCCT's
/// `Law_Interpol` makes it (cubic, its inner knots at the pairs but the second and the last
/// but one), or, along a closed edge, the periodic cubic spline (OCCT's periodic
/// `Law_Interpol`).
#[doc(alias = "Law_Interpol")]
struct RadiusLaw {
    s: Vec<f64>,
    r: Vec<f64>,
    /// Second derivatives at the pairs (along a closed edge).
    m: Vec<f64>,
    periodic: bool,
    /// Along an open edge: the B-spline through the pairs instead (flat knots, coefficients,
    /// degree).
    spline: Option<(Vec<f64>, Vec<f64>, usize)>,
}

impl RadiusLaw {
    fn new(pairs: &[(f64, f64)], closed: bool) -> Result<RadiusLaw> {
        let (first, last) = match pairs {
            [] => return Err(Error::InvalidInput("a radius law needs at least one value".into())),
            [(_, r)] => return Ok(RadiusLaw { s: vec![0.0, 1.0], r: vec![*r, *r], m: vec![0.0, 0.0], periodic: false, spline: None }),
            [f, .., l] => (f.0, l.0),
        };
        if !(last > first) {
            return Err(Error::InvalidInput("radius law parameters must increase".into()));
        }
        let s: Vec<f64> = pairs.iter().map(|p| (p.0 - first) / (last - first)).collect();
        let r: Vec<f64> = pairs.iter().map(|p| p.1).collect();
        // (A radius of zero at an end of an open edge: the fillet narrows to nothing there,
        // to a point at the edge's vertex, where the law stays above zero between. Else, at
        // a pair within, round a closed edge, or where the law would dip to zero between, a
        // thousandth of the largest radius.)
        if !closed && s.len() > 1 && r.iter().all(|&r| r >= 0.0) && r[1..r.len() - 1].iter().all(|&r| r > 0.0) && (r[0] > 0.0 || r[r.len() - 1] > 0.0) {
            let exact = RadiusLaw::with_radii(s.clone(), r.clone(), false)?;
            const SAMPLES: usize = 1024;
            if (1..SAMPLES).all(|k| exact.at(k as f64 / SAMPLES as f64) > 0.0) {
                return Ok(exact);
            }
        }
        let largest = r.iter().copied().fold(0.0, f64::max);
        let r = r.into_iter().map(|r| if r == 0.0 && largest > 0.0 { 1e-3 * largest } else { r }).collect();
        RadiusLaw::with_radii(s, r, closed)
    }

    /// The law through radii `r` at fractions `s` (from 0 to 1) of the edge's length, the
    /// radii positive but at an open edge's ends.
    fn with_radii(s: Vec<f64>, mut r: Vec<f64>, closed: bool) -> Result<RadiusLaw> {
        let n = r.len();
        if s.windows(2).any(|w| !(w[0] < w[1])) || r.iter().enumerate().any(|(i, &r)| !(r > 0.0 || (r == 0.0 && !closed && (i == 0 || i + 1 == n)))) {
            return Err(Error::InvalidInput("radius law parameters must increase and radii be positive".into()));
        }
        if closed {
            // The last pair is where the edge closes: OCCT gives it the first's radius
            // (ChFiDS_FilSpine::ComputeLaw), and the spline goes on smoothly round the seam.
            let n = s.len() - 1;
            r[n] = r[0];
            let h: Vec<f64> = s.windows(2).map(|w| w[1] - w[0]).collect();
            // Second derivatives m[0..n] (m[n] = m[0]): a cyclic tridiagonal system, small
            // enough to solve densely.
            let mut a = vec![vec![0.0; n + 1]; n];
            for i in 0..n {
                let prev = (i + n - 1) % n;
                let hp = h[prev];
                let rp = if i == 0 { r[n - 1] } else { r[i - 1] };
                a[i][prev] += hp / 6.0;
                a[i][i] += (hp + h[i]) / 3.0;
                a[i][(i + 1) % n] += h[i] / 6.0;
                a[i][n] = (r[i + 1] - r[i]) / h[i] - (r[i] - rp) / hp;
            }
            // Gaussian elimination with partial pivoting.
            for c in 0..n {
                let p = (c..n).max_by(|&x, &y| a[x][c].abs().total_cmp(&a[y][c].abs())).expect("a row");
                a.swap(c, p);
                for row in c + 1..n {
                    let f = a[row][c] / a[c][c];
                    for k in c..=n {
                        a[row][k] -= f * a[c][k];
                    }
                }
            }
            let mut m = vec![0.0; n + 1];
            for i in (0..n).rev() {
                let tail: f64 = (i + 1..n).map(|k| a[i][k] * m[k]).sum();
                m[i] = (a[i][n] - tail) / a[i][i];
            }
            m[n] = m[0];
            return Ok(RadiusLaw { s, r, m, periodic: true, spline: None });
        }
        // As OCCT's (Law_Interpolate, as GeomAPI_Interpolate without tangents): the B-spline
        // of degree 3 (2 through three pairs, 1 through two) through the pairs at their
        // parameters, its inner knots at the pairs but the second and the last but one.
        let n = s.len();
        let degree = (n - 1).min(3);
        let mut flat = vec![s[0]; degree + 1];
        if degree == 3 {
            flat.extend_from_slice(&s[2..n - 2]);
        }
        flat.extend(std::iter::repeat(s[n - 1]).take(degree + 1));
        let span_of = |x: f64| (degree..n).rev().find(|&k| flat[k] <= x).unwrap_or(degree).min(n - 1);
        // The collocation matrix, dense (a law has few pairs).
        let mut a = vec![vec![0.0; n + 1]; n];
        for (i, &x) in s.iter().enumerate() {
            let span = span_of(x);
            let (basis, _) = crate::geometry::basis_and_first::<4>(&flat, 0, span, x, degree, false);
            for j in 0..=degree {
                a[i][span - degree + j] = basis[j];
            }
            a[i][n] = r[i];
        }
        for c in 0..n {
            let p = (c..n).max_by(|&x, &y| a[x][c].abs().total_cmp(&a[y][c].abs())).expect("a row");
            a.swap(c, p);
            if a[c][c].abs() < 1e-300 {
                return Err(Error::InvalidInput("a radius law that cannot be interpolated".into()));
            }
            for row in 0..n {
                if row != c {
                    let f = a[row][c] / a[c][c];
                    for k in c..=n {
                        a[row][k] -= f * a[c][k];
                    }
                }
            }
        }
        let coefficients: Vec<f64> = (0..n).map(|i| a[i][n] / a[i][i]).collect();
        Ok(RadiusLaw { s, r, m: Vec::new(), periodic: false, spline: Some((flat, coefficients, degree)) })
    }

    fn at(&self, x: f64) -> f64 {
        let x = if self.periodic { x.rem_euclid(1.0) } else { x.clamp(0.0, 1.0) };
        if let Some((flat, coefficients, degree)) = &self.spline {
            let n = coefficients.len();
            let span = (*degree..n).rev().find(|&k| flat[k] <= x).unwrap_or(*degree).min(n - 1);
            let (basis, _) = crate::geometry::basis_and_first::<4>(flat, 0, span, x, *degree, false);
            return (0..=*degree).map(|j| basis[j] * coefficients[span - degree + j]).sum();
        }
        let k = self.s.windows(2).position(|w| x <= w[1]).unwrap_or(self.s.len() - 2);
        let (a, b) = (self.s[k], self.s[k + 1]);
        let h = b - a;
        let (p, q) = ((b - x) / h, (x - a) / h);
        p * self.r[k] + q * self.r[k + 1] + ((p * p * p - p) * self.m[k] + (q * q * q - q) * self.m[k + 1]) * h * h / 6.0
    }
}

/// Where three convex edges filleted with the same radius meet (or more, each face between
/// two of them, where one ball touches all their faces: an octahedron's corners, a square
/// pyramid's apex): the fillets end on the ball touching the faces. Each fillet stops at
/// its cross-section through the ball's centre; between those planes, on the vertex's side,
/// the solid keeps only the ball. The edge tools leave the region where the fillets overlap there (outside the ball,
/// which lies within each fillet); the tool cuts what remains between the planes outside
/// the ball, up to past the vertex.
struct CornerPatch {
    vertex: Point,
    center: Point,
    radius: f64,
    /// Through the centre, each normal towards the vertex.
    planes: Vec<Vector>,
    /// Whether the three faces are planes.
    planar: bool,
}

impl CornerPatch {
    /// `None` where the corner is not one such (concave edges, unequal radii, fewer than
    /// three faces, or more than three not all touched by one ball of the radius): the
    /// fillets are left meeting as they cut each other.
    fn of(corners: &[(Corner, f64)], at: &[usize], vertex: Point) -> Result<Option<CornerPatch>> {
        let radius = corners[at[0]].1;
        let mut faces: Vec<(NodeId, Surface, f64)> = Vec::new();
        for &i in at {
            let (corner, r) = &corners[i];
            if !corner.convex || (r - radius).abs() > tolerance::LINEAR {
                return Ok(None);
            }
            for face in &corner.faces {
                if !faces.iter().any(|f| f.0 == face.0) {
                    faces.push(face.clone());
                }
            }
        }
        // (More than three edges, each face between two of them: only where one ball
        // touches every face, found below.)
        if faces.len() < 3 || faces.len() != at.len() {
            return Ok(None);
        }
        if faces.iter().any(|f| f.1.parameters(vertex).is_none()) {
            return Ok(None);
        }
        // Outward distances from the three surfaces; the centre lies `radius` inside each.
        let distance = |(_, surface, sign): &(NodeId, Surface, f64), p: Point| -> f64 {
            let (u, v) = surface.parameters(p).unwrap_or_else(|| todo!("corner blends on faces of this kind"));
            let (foot, du, dv) = surface.d1(u, v);
            (p - foot).dot(du.cross(dv).normalized()) * sign
        };
        let normal_at = |face: &(NodeId, Surface, f64)| {
            let (u, v) = face.1.parameters(vertex).expect("an elementary surface");
            let (_, du, dv) = face.1.d1(u, v);
            du.cross(dv).normalized() * face.2
        };
        // (Of more than three faces, the centre found from the three whose normals are
        // furthest from lying on one plane; the others must then be touched too.)
        let [a, b, c] = if faces.len() == 3 {
            [&faces[0], &faces[1], &faces[2]]
        } else {
            let normals: Vec<Vector> = faces.iter().map(normal_at).collect();
            let mut best = (0.0, [0, 1, 2]);
            for i in 0..faces.len() {
                for j in i + 1..faces.len() {
                    for k in j + 1..faces.len() {
                        let volume = normals[i].cross(normals[j]).dot(normals[k]).abs();
                        if volume > best.0 {
                            best = (volume, [i, j, k]);
                        }
                    }
                }
            }
            if !(best.0 > 1e-6) {
                return Ok(None);
            }
            best.1.map(|i| &faces[i])
        };
        let residual = |p: Point| [distance(a, p) + radius, distance(b, p) + radius, distance(c, p) + radius];
        // Newton from the centre for three planes square to each other.
        let mut center = vertex - (normal_at(a) + normal_at(b) + normal_at(c)) * radius;
        let h = 1e-7 * radius.max(1.0);
        for _ in 0..50 {
            let f = residual(center);
            if f.iter().all(|x| x.abs() <= 1e-12 * radius.max(1.0)) {
                break;
            }
            let columns: Vec<[f64; 3]> = [Vector::new(h, 0.0, 0.0), Vector::new(0.0, h, 0.0), Vector::new(0.0, 0.0, h)]
                .iter()
                .map(|&d| {
                    let g = residual(center + d);
                    [(g[0] - f[0]) / h, (g[1] - f[1]) / h, (g[2] - f[2]) / h]
                })
                .collect();
            let Some(step) = solve3([columns[0], columns[1], columns[2]], f) else {
                if faces.len() > 3 {
                    return Ok(None);
                }
                return Err(Error::InvalidInput("no ball touches the three faces at a corner".into()));
            };
            center = center - Vector::new(step[0], step[1], step[2]);
        }
        if residual(center).iter().any(|x| x.abs() > 1e-9 * radius.max(1.0)) {
            if faces.len() > 3 {
                return Ok(None);
            }
            return Err(Error::InvalidInput("no ball touches the three faces at a corner".into()));
        }
        // (More than three: the ball touching all of them, else no patch; the fillets are
        // left meeting as they cut each other.)
        if faces.iter().any(|f| (distance(f, center) + radius).abs() > 1e-9 * radius.max(1.0)) {
            return Ok(None);
        }
        // Each fillet's cross-section through the centre: square to a straight edge, through
        // the axis of a circular one, its normal towards the ball's part the corner keeps:
        // where the ball's normals are among those of the three faces (on the side of the
        // faces' normals together; the vertex's side only where the faces are square to one
        // another, and on the far side of a fillet's section where a face slopes back over
        // its edge, as a chamfer's at the end of an edge).
        let inward = faces.iter().fold(Vector::new(0.0, 0.0, 0.0), |sum, f| sum + normal_at(f));
        let planes = at
            .iter()
            .map(|&i| {
                let n = match corners[i].0.path {
                    Path::Line { .. } => corners[i].0.tangent,
                    Path::Arc { axis, .. } => Vector::from(axis.direction).cross(center - foot(axis, center)).normalized(),
                };
                if inward.dot(n) < 0.0 { -n } else { n }
            })
            .collect();
        let planar = faces.iter().all(|f| matches!(f.1, Surface::Plane(_)));
        Ok(Some(CornerPatch { vertex, center, radius, planes, planar }))
    }

    /// The tool cutting the corner away. `made` keeps the box-shaped tools so far, with the
    /// sides, radius and frame of each: the corners of a box are the same tool, placed.
    fn tool(&self, model: &mut Model, made: &mut Vec<([f64; 3], f64, Frame, Shape)>) -> Result<Shape> {
        let reach = self.vertex.distance(self.center) * 1.05 + self.radius * 0.05;
        // The spheres' poles away from the corner.
        let away = Direction::from_vector(self.center - self.vertex);
        let frame = Frame::new(self.center, away, Direction::from_vector(perpendicular(Vector::from(away))));
        // Planes square to one another, at a corner of planar faces (square to them in turn):
        // the solid there is a box from the centre to the faces, the tool the box a little
        // beyond them less the ball.
        let square = |i: usize, j: usize| self.planes[i].dot(self.planes[j]).abs() <= 1e-9;
        if self.planar && self.planes.len() == 3 && square(0, 1) && square(0, 2) && square(1, 2) {
            let sides: Vec<f64> = self.planes.iter().map(|&n| n.dot(self.vertex - self.center) + 0.1 * self.radius).collect();
            if sides.iter().all(|&s| s > 1.05 * self.radius) {
                // (x, y and z along the planes' normals, right-handed.)
                let (a, b, c) = if self.planes[2].cross(self.planes[0]).dot(self.planes[1]) > 0.0 { (0, 1, 2) } else { (1, 0, 2) };
                let box_frame = Frame::new(self.center, Direction::from_vector(self.planes[c]), Direction::from_vector(self.planes[a]));
                let key = [sides[a], sides[b], sides[c]];
                let same = |p: f64, q: f64| (p - q).abs() <= 1e-12 * self.radius;
                if let Some((_, _, from, tool)) = made.iter().find(|m| same(m.1, self.radius) && (0..3).all(|i| same(m.0[i], key[i]))) {
                    return Ok(tool.moved(&Transform::frame_to_frame(from, &box_frame)));
                }
                let cube = crate::primitives::Cuboid::new(sides[a], sides[b], sides[c]).with_frame(box_frame).build(model)?;
                let ball = crate::primitives::Sphere::new(self.radius).with_frame(frame).build(model)?;
                let tool = boolean::difference(model, cube, ball)?;
                made.push((key, self.radius, box_frame, tool));
                return Ok(tool);
            }
        }
        let outer = crate::primitives::Sphere::new(reach).with_frame(frame).build(model)?;
        let ball = crate::primitives::Sphere::new(self.radius).with_frame(frame).build(model)?;
        let mut tool = boolean::difference(model, outer, ball)?;
        for &n in &self.planes {
            // The half-space on the vertex's side of the plane, bounded by a square larger
            // than the sphere.
            let x = perpendicular(n);
            let y = n.cross(x).normalized();
            let s = 2.0 * reach;
            let corners = [(-s, -s), (s, -s), (s, s), (-s, s)].map(|(i, j)| self.center + x * i + y * j);
            let sides: Vec<Shape> = (0..4).map(|k| make::edge_between(model, corners[k], corners[(k + 1) % 4])).collect::<Result<_>>()?;
            let wire = make::wire(model, &sides)?;
            let face = make::planar_face(model, wire)?;
            let half = crate::primitives::half_space(model, face, self.center + n * reach)?;
            tool = boolean::intersection(model, tool, half)?;
        }
        Ok(tool)
    }
}

/// A unit vector perpendicular to `v`.
fn perpendicular(v: Vector) -> Vector {
    let helper = if v.x.abs() < 0.6 { Vector::new(1.0, 0.0, 0.0) } else { Vector::new(0.0, 1.0, 0.0) };
    v.cross(helper).normalized()
}

/// The solution of the 3 x 3 system with the given columns and right-hand side, if the
/// matrix is not singular (Cramer's rule).
fn solve3(columns: [[f64; 3]; 3], rhs: [f64; 3]) -> Option<[f64; 3]> {
    let det = |c: [[f64; 3]; 3]| {
        c[0][0] * (c[1][1] * c[2][2] - c[2][1] * c[1][2]) - c[1][0] * (c[0][1] * c[2][2] - c[2][1] * c[0][2])
            + c[2][0] * (c[0][1] * c[1][2] - c[1][1] * c[0][2])
    };
    let d = det(columns);
    if d.abs() <= 1e-300 {
        return None;
    }
    Some(std::array::from_fn(|k| {
        let mut c = columns;
        c[k] = rhs;
        det(c) / d
    }))
}

/// How the cross-section sweeps along the edge.
#[derive(Clone)]
enum Path {
    Line { length: f64 },
    /// About the edge circle's axis, from the cross-section at the edge's start.
    Arc { axis: Axis, radius: f64, angle: f64 },
}

/// Where a face meets the edge's cross-section plane, near the edge.
#[derive(Clone, Copy)]
enum Trace {
    Line,
    Circle { center: Point, radius: f64 },
}

/// An edge where two faces meet, seen in its cross-section at `origin` (its start).
#[derive(Clone)]
struct Corner {
    origin: Point,
    /// The edge's direction at `origin`.
    tangent: Vector,
    path: Path,
    end: Point,
    /// From the edge into each face, perpendicular to the edge.
    into: [Vector; 2],
    traces: [Trace; 2],
    /// The two faces: their nodes and surfaces, with +1 where the surface's normal points
    /// out of the solid, -1 where it points in.
    faces: [(NodeId, Surface, f64); 2],
    /// True if the material lies between the faces (on the side of the smaller angle).
    convex: bool,
    /// The edges it rounds (one, or the arcs of one circle merged), for the history.
    edges: Vec<NodeId>,
}

impl Corner {
    /// `None` where the fillet is neither a cylinder nor a torus.
    fn of(model: &Model, shape: Shape, edge: Shape, unwrap_trimmed: bool) -> Result<Option<Corner>> {
        let id = EdgeId::try_from(edge.node).map_err(|n| Error::InvalidInput(format!("{n:?} is not an edge")))?;
        let (a, b) = model.edge_vertices(Shape { orientation: Orientation::Forward, ..edge });
        let (origin, end) = (model.point(a), model.point(b));
        // (A chamfer takes a trimmed curve as its basis, whose parameters are the trimmed
        // one's; fillets leave such edges to the rolling ball, which blends them where they
        // meet others as OCCT does.)
        let mut curve = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge });
        while let (true, Some((Curve::Trimmed(t), first, last))) = (unwrap_trimmed, &curve) {
            curve = Some((t.basis().clone(), *first, *last));
        }
        // (A B-spline of degree 1 whose poles run along the line between its ends, as a ruled
        // loft's edges across: that line.)
        let straight = |b: &crate::geometry::curve::BSplineCurve| {
            let length = origin.distance(end);
            if b.degree() != 1 || !(length > 0.0) {
                return false;
            }
            let axis = (end - origin).normalized();
            let along: Vec<f64> = b.poles().iter().map(|&p| (p - origin).dot(axis)).collect();
            b.poles().iter().all(|&p| ((p - origin) - axis * (p - origin).dot(axis)).length() <= 1e-9 * length)
                && (along.windows(2).all(|w| w[0] <= w[1]) || along.windows(2).all(|w| w[0] >= w[1]))
        };
        let (tangent, path) = match curve {
            Some((Curve::Line(_), _, _)) => ((end - origin).normalized(), Path::Line { length: origin.distance(end) }),
            Some((Curve::BSpline(b), _, _)) if straight(&b) => ((end - origin).normalized(), Path::Line { length: origin.distance(end) }),
            Some((Curve::Circle(c), first, last)) => {
                let axis = c.frame().z_axis();
                let tangent = Vector::from(axis.direction).cross(origin - c.center()).normalized();
                (tangent, Path::Arc { axis, radius: c.radius(), angle: (last - first).min(TAU) })
            }
            _ => return Ok(None),
        };
        // A point of the edge a fraction of its length from `origin`.
        let along_edge = |s: f64| match &path {
            Path::Line { length } => origin + tangent * (s * length),
            Path::Arc { axis, angle, .. } => origin.transformed(&Transform::rotation(*axis, s * angle)),
        };
        // Each face using the edge: its outward normal at `origin`, the edge's direction as
        // the face's boundary runs (counter-clockwise about that normal), and its trace.
        let mut sides: Vec<(Vector, Vector, Trace, (NodeId, Surface, f64))> = Vec::new();
        for face in model.explore(shape, NodeKind::Face) {
            for wire in model.children(face) {
                for coedge in model.children(wire) {
                    let c = CoEdgeId::try_from(coedge.node).expect("a wire holds coedges");
                    if model[c].edge != id {
                        continue;
                    }
                    let surface = model
                        .surface(face)
                        .map(|s| untrimmed(s).transformed(&face.placement))
                        .ok_or_else(|| Error::InvalidInput("a face without a surface".into()))?;
                    let sign = |o: Orientation| if o == Orientation::Reversed { -1.0 } else { 1.0 };
                    // At a singular point of the surface (a pole, an apex) the normal is its
                    // limit along the edge.
                    // (A surface with no closed-form inverse: not a cylinder or torus fillet.)
                    if surface.parameters(origin).is_none() {
                        return Ok(None);
                    }
                    let normal_at = |p: Point| {
                        let (u, v) = surface.parameters(p)?;
                        let (_, du, dv) = surface.d1(u, v);
                        let n = du.cross(dv);
                        (n.length() > 1e-9 * (du.length() + dv.length()).powi(2)).then(|| n.normalized())
                    };
                    let normal = normal_at(origin)
                        .or_else(|| normal_at(along_edge(1e-6)))
                        .ok_or_else(|| Error::InvalidInput("no normal at a fillet edge".into()))?
                        * sign(face.orientation);
                    let along = tangent * sign(model[c].orientation.compose(wire.orientation));
                    let Some(face_trace) = trace(&surface, &path, origin) else { return Ok(None) };
                    // (A circle through the edge's start itself, which may lie off the surface
                    // within its tolerance: the cross-section's legs then meet where the
                    // ball touches them.)
                    let face_trace = match face_trace {
                        Trace::Circle { center, radius } if (origin.distance(center) - radius).abs() <= 1e-3 * radius => Trace::Circle { center, radius: origin.distance(center) },
                        other => other,
                    };
                    sides.push((normal, along, face_trace, (face.node, surface, sign(face.orientation))));
                }
            }
        }
        let [(n1, t1, trace1, _), (n2, t2, trace2, _)] = sides.iter().map(|s| (s.0, s.1, s.2, ())).collect::<Vec<_>>()[..] else {
            return Err(Error::InvalidInput(format!("a fillet edge must bound two faces, it bounds {}", sides.len())));
        };
        // The face lies to the left of its boundary seen from outside.
        let into = [n1.cross(t1).normalized(), n2.cross(t2).normalized()];
        if into[0].cross(into[1]).length() <= tolerance::ANGULAR.sqrt() {
            return Err(Error::InvalidInput("the faces at a fillet edge are tangent".into()));
        }
        // The material is between the faces if each face's outward normal points away from
        // the other face.
        let convex = n1.dot(into[1]) < 0.0;
        let faces = [sides[0].3.clone(), sides[1].3.clone()];
        Ok(Some(Corner { origin, tangent, path, end, into, traces: [trace1, trace2], faces, convex, edges: vec![edge.node] }))
    }

    /// The ends of the edge (none for a closed one).
    fn ends(&self) -> Vec<Point> {
        match self.path {
            Path::Arc { angle, .. } if angle >= TAU - tolerance::ANGULAR => Vec::new(),
            _ => vec![self.origin, self.end],
        }
    }

    /// The edge's direction at one of its ends (up to its sign).
    fn direction_at(&self, p: Point) -> Vector {
        match &self.path {
            Path::Line { .. } => self.tangent,
            Path::Arc { axis, .. } => {
                let z = Vector::from(axis.direction);
                let d = p - axis.origin;
                z.cross(d - z * d.dot(z)).normalized()
            }
        }
    }

    /// The solid between the edge and the fillet, run past the edge's start and end by
    /// `run` for a cut.
    fn tool(&self, model: &mut Model, radius: f64, run: [f64; 2]) -> Result<Shape> {
        let section = self.section(model, radius)?;
        let section = self.clipped_at_axis(model, section, radius)?;
        self.sweep_section(model, section, run)
    }

    /// An arc's cross-section `section` less what lies past the circle's axis, where the
    /// ball of `radius` reaches past it (a ball larger than the arc: the fillet a spindle
    /// torus, whose part past the axis, swept, would fold over the solid's other side and
    /// pinch the tool at the axis). The fillets carrying on from the arc's ends cut there.
    fn clipped_at_axis(&self, model: &mut Model, section: Shape, radius: f64) -> Result<Shape> {
        let Path::Arc { axis, radius: arc_radius, .. } = self.path else { return Ok(section) };
        let z = Vector::from(axis.direction);
        let foot = axis.origin + z * (self.origin - axis.origin).dot(z);
        let outward = (self.origin - foot).normalized();
        let (_, t1, t2) = self.ball(radius)?;
        if [t1, t2].iter().all(|t| (*t - foot).dot(outward) > tolerance::LINEAR) {
            return Ok(section);
        }
        // The half of the section plane on the edge's side of the axis.
        let far = 4.0 * (arc_radius + radius);
        let corners = [foot - z * far, foot - z * far + outward * far, foot + z * far + outward * far, foot + z * far];
        let edges = (0..4).map(|i| make::edge_between(model, corners[i], corners[(i + 1) % 4])).collect::<Result<Vec<_>>>()?;
        let wire = make::wire(model, &edges)?;
        let half = make::planar_face(model, wire)?;
        let clipped = boolean::intersection(model, section, half)?;
        match model.explore(clipped, NodeKind::Face).collect::<Vec<_>>()[..] {
            [face] => Ok(face),
            _ => Err(Error::Failed("a fillet's cross-section clipped at its arc's axis is not one face".into())),
        }
    }

    /// The furthest a tool of `size` across may run past either end of the edge: a cut may
    /// run past (the faces there trim it), added material must stop at them; and an arc's
    /// not round to meet itself.
    fn run_cap(&self, size: f64) -> f64 {
        if !self.convex {
            return 0.0;
        }
        match self.path {
            Path::Line { length } => size + length,
            Path::Arc { radius, angle, .. } if angle < TAU - tolerance::ANGULAR => (size + radius * angle).min(0.5 * (TAU - angle) * radius),
            Path::Arc { .. } => 0.0,
        }
    }

    /// The point `s` along the edge's path past its start (or its end, `at_end`), and the
    /// directions into the faces there.
    fn past(&self, at_end: bool, s: f64) -> (Point, [Vector; 2]) {
        match self.path {
            Path::Line { .. } => {
                let p = if at_end { self.end + self.tangent * s } else { self.origin - self.tangent * s };
                (p, self.into)
            }
            Path::Arc { axis, radius, angle } => {
                let turn = Transform::rotation(axis, if at_end { angle + s / radius } else { -s / radius });
                (self.origin.transformed(&turn), self.into.map(|v| v.transformed(&turn)))
            }
        }
    }

    /// The motion taking the cross-section at `origin` to the one `s` along the edge's path
    /// past its start (or its end, `at_end`).
    fn carried(&self, at_end: bool, s: f64) -> Transform {
        match self.path {
            Path::Line { length } => Transform::translation(self.tangent * if at_end { length + s } else { -s }),
            Path::Arc { axis, radius, angle } => Transform::rotation(axis, if at_end { angle + s / radius } else { -s / radius }),
        }
    }

    /// Points round the outline of the fillet tool's cross-section at `origin` (see
    /// [`Corner::section`]), `n` along each of its three sides.
    fn section_outline(&self, radius: f64, n: usize) -> Result<Vec<Point>> {
        let o = self.origin;
        let (center, t1, t2) = self.ball(radius)?;
        // (Round `c` from `a` to `b`, the shorter way; straight where `c` is none.)
        let side = |a: Point, b: Point, c: Option<Point>| -> Vec<Point> {
            (0..n)
                .map(|j| {
                    let t = j as f64 / n as f64;
                    match c {
                        None => a + (b - a) * t,
                        Some(c) => {
                            let (u, v) = (a - c, b - c);
                            let angle = u.angle(v);
                            if angle <= 1e-12 {
                                return a;
                            }
                            c + (u * ((1.0 - t) * angle).sin() + v * (t * angle).sin()) * (1.0 / angle.sin())
                        }
                    }
                })
                .collect()
        };
        let leg = |i: usize, from: Point, to: Point| match self.traces[i] {
            Trace::Line => side(from, to, None),
            Trace::Circle { center, .. } => side(from, to, Some(center)),
        };
        let mut points = leg(0, o, t1);
        points.extend(side(t1, t2, Some(center)));
        points.extend(leg(1, t2, o));
        Ok(points)
    }

    /// The solid swept by a cross-section at `origin` along the edge, run past the edge's
    /// start and end by `run`.
    fn sweep_section(&self, model: &mut Model, section: Shape, run: [f64; 2]) -> Result<Shape> {
        match self.path {
            Path::Line { length } => {
                let [before, after] = run;
                let section = section.moved(&Transform::translation(self.tangent * -before));
                Ok(sweep::extrude(model, section, self.tangent * (length + before + after))?.shape)
            }
            Path::Arc { axis, radius: arc_radius, angle } => {
                let [before, after] = run.map(|r| r / arc_radius);
                let section = section.moved(&Transform::rotation(axis, -before));
                Ok(sweep::revolve(model, section, axis, (angle + before + after).min(TAU))?.shape)
            }
        }
    }

    /// The cross-section of the tool at `origin`: bounded by the faces' traces from the edge
    /// to where the ball touches them, and the ball's arc between those points.
    fn section(&self, model: &mut Model, radius: f64) -> Result<Shape> {
        let o = self.origin;
        let (center, t1, t2) = self.ball(radius)?;
        let leg = |model: &mut Model, i: usize, from: Point, to: Point| match self.traces[i] {
            Trace::Line => make::edge_between(model, from, to),
            Trace::Circle { center, .. } => arc(model, center, from, to),
        };
        let leg1 = leg(model, 0, o, t1)?;
        let ball = arc(model, center, t1, t2)?;
        let leg2 = leg(model, 1, t2, o)?;
        let wire = make::wire(model, &[leg1, ball, leg2])?;
        make::planar_face(model, wire)
    }

    /// The ball of `radius` in the cross-section at `origin`: its centre and where it
    /// touches the two faces (their surfaces).
    fn ball(&self, radius: f64) -> Result<(Point, Point, Point)> {
        let o = self.origin;
        let [w1, w2] = self.into;
        // In-plane coordinates: x along w1, y towards w2.
        let ex = w1;
        let ey = (w2 - w1 * w1.dot(w2)).normalized();
        let to2 = |p: Point| [(p - o).dot(ex), (p - o).dot(ey)];
        let to3 = |q: [f64; 2]| o + ex * q[0] + ey * q[1];
        // Each trace offset by `radius` towards the other face.
        let offsets: Vec<Offset> = (0..2)
            .map(|i| {
                let (w, other) = if i == 0 { (w1, w2) } else { (w2, w1) };
                let m = (other - w * w.dot(other)).normalized();
                match self.traces[i] {
                    Trace::Line => Ok(Offset::Line { point: to2(o + m * radius), direction: [w.dot(ex), w.dot(ey)] }),
                    Trace::Circle { center, radius: rho } => {
                        let outward = (o - center).dot(m) > 0.0;
                        let r = if outward { rho + radius } else { rho - radius };
                        if !(r > tolerance::LINEAR) {
                            return Err(Error::InvalidInput(format!("fillet radius {radius} too large for a face of radius {rho}")));
                        }
                        Ok(Offset::Circle { center: to2(center), radius: r })
                    }
                }
            })
            .collect::<Result<_>>()?;
        // The ball's centre: where the offsets meet, nearest to where it would be between
        // the faces' tangent planes.
        let half = 0.5 * w1.dot(w2).clamp(-1.0, 1.0).acos();
        let estimate = to2(o + (w1 + w2).normalized() * (radius / half.sin()));
        let center = intersections(&offsets[0], &offsets[1])
            .into_iter()
            .min_by(|a, b| dist2(*a, estimate).total_cmp(&dist2(*b, estimate)))
            .ok_or_else(|| Error::InvalidInput("no fillet of this radius fits the edge".into()))?;
        let center = to3(center);
        let touch = |i: usize| -> Point {
            match (self.traces[i], &offsets[i]) {
                (Trace::Line, Offset::Line { direction, .. }) => {
                    // The foot of the centre on the trace (a line through `o`).
                    let d = ex * direction[0] + ey * direction[1];
                    o + d * (center - o).dot(d)
                }
                (Trace::Circle { center: c, radius: rho }, _) => c + (center - c).normalized() * rho,
                _ => unreachable!(),
            }
        };
        Ok((center, touch(0), touch(1)))
    }
}

impl Corner {
    /// The cross-section of a chamfer's tool at `origin`: bounded by the faces' traces from
    /// the edge to the points `distances` along them, and the segment between those points.
    /// The point of face `i`'s trace in the cross-section a straight `d` from the edge, setting
    /// off into the face: a chamfer's distance is that chord, as OCCT measures it (on a face
    /// round in the cross-section, not the arc).
    fn chamfer_foot(&self, i: usize, d: f64) -> Result<Point> {
        let (o, w) = (self.origin, self.into[i].normalized());
        Ok(match self.traces[i] {
            Trace::Line => o + w * d,
            Trace::Circle { center, radius: rho } => {
                // (The chord `d` turns 2 asin(d / 2ρ) about the circle's centre from `o`.)
                if d >= 2.0 * rho {
                    return Err(Error::InvalidInput(format!("chamfer distance {d} too large for a face of radius {rho}")));
                }
                let (r, t) = (o - center, w * rho);
                let angle = 2.0 * (0.5 * d / rho).asin();
                center + r * angle.cos() + t * angle.sin()
            }
        })
    }

    /// For a chamfer `d` along face `first` at `angle` to it: where the chamfer, cut from
    /// that face's point at `angle` to the face there (back towards the edge), meets the other
    /// face's trace in the cross-section.
    fn angle_foot(&self, first: usize, d: f64, angle: f64) -> Result<Point> {
        let o = self.origin;
        let other = 1 - first;
        let from = self.chamfer_foot(first, d)?;
        let n = self.into[0].cross(self.into[1]);
        if !(n.length() > tolerance::ANGULAR) {
            return Err(Error::InvalidInput("the faces at a chamfered edge are tangent".into()));
        }
        let n = n.normalized();
        // The way the angle is taken from, back towards the edge: the face's tangent at the
        // point in the cross-section (OCCT's BlendFunc_ChAsym), but on a cylinder beside a
        // plane along its straight edge the cylinder's tangent at the edge carried to the
        // point (OCCT's ChFiKPart_ComputeData_ChAsymPlnCyl, the angle added to the chord's
        // from the cylinder there).
        let along_edge_tangent = matches!((&self.faces[first].1, &self.faces[other].1), (Surface::Cylinder(_), Surface::Plane(_)));
        let back = match self.traces[first] {
            Trace::Line => -self.into[first].normalized(),
            Trace::Circle { .. } if along_edge_tangent => -self.into[first].normalized(),
            Trace::Circle { center, .. } => n.cross(from - center).normalized(),
        };
        let back = if back.dot(o - from) >= 0.0 { back } else { -back };
        // Turned by the angle towards the other face.
        let turned = |a: f64| back * a.cos() + n.cross(back) * a.sin();
        let towards = self.into[other].normalized();
        let way = [turned(angle), turned(-angle)].into_iter().max_by(|x, y| x.dot(towards).total_cmp(&y.dot(towards))).expect("two ways");
        let w = self.into[other].normalized();
        let s = match self.traces[other] {
            Trace::Line => {
                // from + s way = o + u w, in the cross-section's plane.
                let denominator = way.cross(w).dot(n);
                if denominator.abs() <= tolerance::ANGULAR {
                    return Err(Error::InvalidInput(format!("a chamfer at {angle} rad does not meet the other face")));
                }
                Some((o - from).cross(w).dot(n) / denominator)
            }
            Trace::Circle { center, radius } => {
                // |from + s way − center| = radius: the first crossing ahead.
                let q = from - center;
                let (b, c) = (q.dot(way), q.dot(q) - radius * radius);
                let disc = b * b - c;
                (disc >= 0.0).then(|| [-b - disc.sqrt(), -b + disc.sqrt()]).and_then(|roots| roots.into_iter().filter(|&s| s > tolerance::LINEAR && (from + way * s - o).dot(w) > 0.0).reduce(f64::min))
            }
        };
        match s {
            Some(s) if s > 0.0 && (from + way * s - o).dot(w) > 0.0 => Ok(from + way * s),
            _ => Err(Error::InvalidInput(format!("a chamfer at {angle} rad does not meet the other face"))),
        }
    }

    fn bevel_section(&self, model: &mut Model, distances: [f64; 2]) -> Result<Shape> {
        let o = self.origin;
        let (t1, t2) = (self.chamfer_foot(0, distances[0])?, self.chamfer_foot(1, distances[1])?);
        let leg = |model: &mut Model, i: usize, from: Point, to: Point| match self.traces[i] {
            Trace::Line => make::edge_between(model, from, to),
            Trace::Circle { center, .. } => arc(model, center, from, to),
        };
        let leg1 = leg(model, 0, o, t1)?;
        let bevel = make::edge_between(model, t1, t2)?;
        let leg2 = leg(model, 1, t2, o)?;
        let wire = make::wire(model, &[leg1, bevel, leg2])?;
        make::planar_face(model, wire)
    }
}

/// Whether, at each end of `corner`'s arc where one other face meets it, a plane, the
/// circles the fillet's contacts (of `radius`) run on about the arc's axis each reach that
/// plane: where one does not, carried on as far as it goes, its contact never meets the
/// plane's edge on its face, and the fillet does not end on it. (Not a contact on a face
/// another of `edges` ending there runs along too: the two fillets meet there instead.) True
/// for straight edges and where no ball of the radius fits.
fn contacts_reach_end_planes(model: &Model, shape: Shape, corner: &Corner, radius: f64, edges: &[(Shape, f64)]) -> bool {
    let Path::Arc { axis, .. } = corner.path else { return true };
    let Ok((_, c0, c1)) = corner.ball(radius) else { return true };
    let a = Vector::from(axis.direction);
    let faces = model.unique_subshapes(shape, NodeKind::Face);
    for p in corner.ends() {
        let at = |v: Shape| model.point(v).distance(p) <= tolerance::LINEAR;
        let others: Vec<Shape> = edges
            .iter()
            .map(|&(e, _)| e)
            .filter(|e| !corner.edges.contains(&e.node) && {
                let (va, vb) = model.edge_vertices(*e);
                at(va) || at(vb)
            })
            .collect();
        let around: Vec<Shape> = faces.iter().copied().filter(|&f| !corner.faces.iter().any(|c| c.0 == f.node) && model.explore(f, NodeKind::Vertex).any(at)).collect();
        let [face] = around[..] else { continue };
        let Some(Surface::Plane(plane)) = model.surface(face).map(|s| untrimmed(s).transformed(&face.placement)) else { continue };
        let n = Vector::from(plane.normal());
        let across = (1.0 - n.dot(a).powi(2)).max(0.0).sqrt();
        for (i, c) in [c0, c1].into_iter().enumerate() {
            let shared = faces.iter().find(|f| f.node == corner.faces[i].0).is_some_and(|&f| model.explore(f, NodeKind::Edge).any(|e| others.iter().any(|o| o.node == e.node)));
            if shared {
                continue;
            }
            let f = foot(axis, c);
            let rho = c.distance(f);
            // (A contact on the axis, where the arc's radius is the round's, stays one point
            // all along: the round closes over it, a sphere at a rounded box's corner, and the
            // round of the edge beyond takes over at the end.)
            if rho <= tolerance::LINEAR {
                continue;
            }
            if n.dot(f - p).abs() > rho * across + 1e-6 * radius.max(rho) {
                return false;
            }
        }
    }
    true
}

/// A face's trace in the cross-section of the edge at `origin`, if the fillet along the
/// edge is a cylinder or a torus.
fn trace(surface: &Surface, path: &Path, origin: Point) -> Option<Trace> {
    Some(match (surface, path) {
        (Surface::Plane(_), _) => Trace::Line,
        (Surface::Cylinder(c), Path::Line { .. }) => {
            let axis = c.frame().z_axis();
            Trace::Circle { center: foot(axis, origin), radius: c.radius() }
        }
        (Surface::Cylinder(_) | Surface::Cone(_), Path::Arc { axis, .. }) if coaxial(surface_axis(surface), *axis) => Trace::Line,
        (Surface::Sphere(s), Path::Arc { axis, .. }) if foot(*axis, s.frame().origin()).distance(s.frame().origin()) <= tolerance::LINEAR => {
            Trace::Circle { center: s.frame().origin(), radius: s.radius() }
        }
        (Surface::Torus(t), Path::Arc { axis, .. }) if coaxial(t.frame().z_axis(), *axis) => {
            // The tube's circle in the meridian half-plane through `origin`.
            let f = t.frame();
            let radial = (origin - foot(f.z_axis(), origin)).normalized();
            Trace::Circle { center: f.origin() + radial * t.major_radius(), radius: t.minor_radius() }
        }
        _ => return None,
    })
}

fn surface_axis(surface: &Surface) -> Axis {
    match surface {
        Surface::Cylinder(c) => c.frame().z_axis(),
        Surface::Cone(c) => c.frame().z_axis(),
        _ => unreachable!(),
    }
}

/// True if two axes lie on the same line.
fn coaxial(a: Axis, b: Axis) -> bool {
    Vector::from(a.direction).cross(Vector::from(b.direction)).length() <= tolerance::ANGULAR
        && foot(a, b.origin).distance(b.origin) <= tolerance::LINEAR
}

/// The point of the axis's line nearest to `p`.
fn foot(axis: Axis, p: Point) -> Point {
    let d = Vector::from(axis.direction);
    axis.origin + d * (p - axis.origin).dot(d)
}

/// The shorter arc of the circle about `center` from `from` to `to` (in the plane of the
/// three points).
fn arc(model: &mut Model, center: Point, from: Point, to: Point) -> Result<Shape> {
    let (a, b) = (from - center, to - center);
    let normal = Direction::from_vector(a.cross(b));
    let angle = a.cross(b).length().atan2(a.dot(b));
    let circle = Circle::new(Frame::new(center, normal, Direction::from_vector(a)), a.length());
    make::edge_from_curve_range(model, Curve::Circle(circle), 0.0, angle)
}

/// A trace offset towards the fillet's centre, in the cross-section's 2D coordinates.
enum Offset {
    Line { point: [f64; 2], direction: [f64; 2] },
    Circle { center: [f64; 2], radius: f64 },
}

fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

/// Where two offsets meet.
fn intersections(a: &Offset, b: &Offset) -> Vec<[f64; 2]> {
    match (a, b) {
        (Offset::Line { point: p, direction: d }, Offset::Line { point: q, direction: e }) => {
            // p + s d = q + t e
            let det = d[0] * -e[1] + e[0] * d[1];
            if det.abs() <= 1e-15 {
                return Vec::new();
            }
            let r = [q[0] - p[0], q[1] - p[1]];
            let s = (r[0] * -e[1] + e[0] * r[1]) / det;
            vec![[p[0] + s * d[0], p[1] + s * d[1]]]
        }
        (Offset::Line { point: p, direction: d }, Offset::Circle { center: c, radius: r })
        | (Offset::Circle { center: c, radius: r }, Offset::Line { point: p, direction: d }) => {
            // |p + s d - c|² = r², with d a unit vector.
            let f = [p[0] - c[0], p[1] - c[1]];
            let b = f[0] * d[0] + f[1] * d[1];
            let disc = b * b - (f[0] * f[0] + f[1] * f[1] - r * r);
            if disc < 0.0 {
                return Vec::new();
            }
            let root = disc.sqrt();
            [-b - root, -b + root].iter().map(|s| [p[0] + s * d[0], p[1] + s * d[1]]).collect()
        }
        (Offset::Circle { center: c1, radius: r1 }, Offset::Circle { center: c2, radius: r2 }) => {
            let d = dist2(*c1, *c2);
            if d <= 1e-15 || d > r1 + r2 || d < (r1 - r2).abs() {
                return Vec::new();
            }
            let along = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
            let h = (r1 * r1 - along * along).max(0.0).sqrt();
            let u = [(c2[0] - c1[0]) / d, (c2[1] - c1[1]) / d];
            let m = [c1[0] + along * u[0], c1[1] + along * u[1]];
            vec![[m[0] - h * u[1], m[1] + h * u[0]], [m[0] + h * u[1], m[1] - h * u[0]]]
        }
    }
}


/// The volume of a shape: of solids, from their faces' terms the model keeps (most faces met
/// again from one edge's fillet to the next).
pub(super) fn volume_of(model: &Model, s: Shape) -> f64 {
    crate::properties::solid_volume(model, s).map_or_else(|| crate::properties::volume(model, s).mass, |(v, _)| v)
}
#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;
    use crate::primitives::{Cuboid, Cylinder};
    use crate::{properties, validity};

    /// A box's edge blended by a given quartic section, curvature-continuous with both faces
    /// (its first three poles on the top, its last three on the end): the corner between the
    /// quartic and the edge, 9/10 of area in each section by Green's theorem, taken off along
    /// the edge's 10. Volume 2000 − 10·9/10; area 1000 − 2·3·10 − 2·9/10 + 10 L, L the quartic's
    /// length.
    #[test]
    fn an_edge_blended_by_a_given_quartic_section() {
        use crate::geometry::curve2::{BSplineCurve2, Curve2};
        use crate::geometry::ParametricCurve;
        use crate::math::Point2;
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(20.0, 10.0, 10.0)).build(&mut model).unwrap();
        let faces = model.unique_subshapes(block, NodeKind::Face);
        let top = *faces.iter().find(|&&f| properties::bounding_box(&model, f).min.z > 9.999).unwrap();
        let end = *faces.iter().find(|&&f| properties::bounding_box(&model, f).min.x > 19.999).unwrap();
        let edge = model.unique_subshapes(top, NodeKind::Edge).into_iter().find(|&e| model.explore(end, NodeKind::Edge).any(|f| f.node == e.node)).unwrap();
        let poles = [(3.0, 0.0), (1.5, 0.0), (0.0, 0.0), (0.0, 1.5), (0.0, 3.0)].map(|(s, t)| Point2::new(s, t)).to_vec();
        let quartic = BSplineCurve2::try_new(poles, vec![0.0, 1.0], vec![5, 5], 4).unwrap();
        // The quartic's length, by Gauss–Legendre on many panels.
        let length: f64 = (0..400)
            .map(|k| {
                let (a, b) = (k as f64 / 400.0, (k + 1) as f64 / 400.0);
                [(-0.577_350_269_189_625_8, 1.0), (0.577_350_269_189_625_8, 1.0)].iter().map(|&(x, w)| w * 0.5 * (b - a) * quartic.d1(0.5 * (a + b) + 0.5 * (b - a) * x).1.length()).sum::<f64>()
            })
            .sum();
        let blended = fillet_section(&mut model, block, edge, top, &Curve2::BSpline(quartic)).unwrap();
        assert!(validity::check(&model, blended).is_valid());
        let volume = properties::volume(&model, blended).mass;
        let area = properties::area(&model, blended).mass;
        assert!((volume - 1991.0).abs() < 1e-9 * 1991.0, "{volume}");
        let expected = 1000.0 - 60.0 - 1.8 + 10.0 * length;
        assert!((area - expected).abs() < 1e-8 * expected, "{area} against {expected}");
        assert!((length - 5.134_319_439_68).abs() < 1e-9, "{length}");
    }

    /// A rib 1.567 wide with one top edge rounded by a radius 1.5e-7 short of half its width:
    /// the round touches the top along the line x = r, right beside the middle of the top's
    /// edges across it. Those edges, met by the round's cylinder at a touch, came within the
    /// tolerance of it at their middle sample, and the vertices were put there, 1.5e-7 off the
    /// line the edge between the round and the top runs along (its tolerance grown to 2.2e-7
    /// to cover them): the touching point is where the round's line meets them.
    #[test]
    fn a_round_touching_its_face_beside_the_middle_of_the_edges_across_it() {
        let (w, top, h) = (1.5673627036553257, 9.377949662697683, 2.3427862842234513);
        let r = 0.5 * w - 1.5e-7;
        let mut model = Model::new();
        let rib = Cuboid::new(w, top, h).build(&mut model).unwrap();
        let edge = model
            .unique_subshapes(rib, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (a, b) = (model.point(a), model.point(b));
                a.x == 0.0 && b.x == 0.0 && a.y == top && b.y == top
            })
            .unwrap();
        let rounded = fillet(&mut model, rib, &[edge], r).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        let mut found = 0;
        for e in model.unique_subshapes(rounded, NodeKind::Edge) {
            let (a, b) = model.edge_vertices(e);
            let (a, b) = (model.point(a), model.point(b));
            if (a.y - top).abs() > 1e-6 || (b.y - top).abs() > 1e-6 || (a.z - b.z).abs() < 1.0 || a.x.max(b.x) > 0.9 * w {
                continue;
            }
            found += 1;
            assert!((a.x - r).abs() <= tolerance::LINEAR && (b.x - r).abs() <= tolerance::LINEAR, "{a:?} {b:?} against x {r}");
            assert!(model.tolerance(e) <= tolerance::LINEAR, "{}", model.tolerance(e));
        }
        assert_eq!(found, 1);
    }

    /// An L-prism (its outline extruded), arms w × t and t × d, height h, every convex edge
    /// filleted by r, then its top's two edges at the concave edge alone, at r and at 0.8r.
    /// At one radius the ball, rolling along either top fillet to the concave edge, swings
    /// round it on to the other (a horn torus about it, a face of its own at each end): the
    /// solid is the union of the balls of radius r inside the prism, the L-shaped core shrunk
    /// by r swelled by r and what the ball sweeps round the concave edge's ends. With V_X and
    /// S_X the volume and area of box X inset by r and rounded by r all round (A, B the arms,
    /// C the corner column), H' = h − 2r and k = 1 − π/4: `V = V_A + V_B − V_C − k(H'r² +
    /// 4r³/3) + 2k(5/3 − π/2)r³` (each end keeps, slice by slice, the square of side
    /// r − √(r² − s²) less its quarter disk) and `S = S_A + S_B − S_C − k(2H'r + 4r²) −
    /// 2((2 − π/2)(π/2 − 1) − k)r²` (the torus, (π/2)(π/2 − 1)r², for two mitred cylinder
    /// pieces of (π/2 − 1)r², and kr² more of the top). At two radii the fillets meet in a
    /// mitre, as before: no torus.
    #[test]
    fn fillets_over_an_l_prisms_concave_edge_swing_round_it() {
        let (w, t, d, h, r) = (6.355, 3.347, 9.662, 2.348, 0.8);
        let outline = [[0.0, 0.0], [w, 0.0], [w, t], [t, t], [t, d], [0.0, d]];
        let prism = |model: &mut Model| -> Shape {
            let edges: Vec<Shape> = (0..6).map(|i| {
                let (p, q) = (outline[i], outline[(i + 1) % 6]);
                make::edge_between(model, Point::new(p[0], p[1], 0.0), Point::new(q[0], q[1], 0.0)).unwrap()
            }).collect();
            let wire = make::wire(model, &edges).unwrap();
            let face = make::planar_face(model, wire).unwrap();
            sweep::extrude(model, face, Vector::new(0.0, 0.0, h)).unwrap().shape
        };
        let edge_at = |model: &mut Model, shape: Shape, p: Point| -> Shape {
            let v = make::vertex(model, p);
            let near: Vec<Shape> = model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|&e| crate::distance::distance(model, v, e).unwrap().value < 1e-9).collect();
            assert_eq!(near.len(), 1, "one edge at {p:?}");
            near[0]
        };
        let tori = |model: &Model, shape: Shape| model.unique_subshapes(shape, NodeKind::Face).iter().filter(|&&f| matches!(model.surface(f).map(untrimmed), Some(Surface::Torus(_)))).count();
        // Every convex edge at r.
        let mut model = Model::new();
        let l = prism(&mut model);
        let mut edges = Vec::new();
        for i in 0..6 {
            let (p, q) = (outline[i], outline[(i + 1) % 6]);
            let mid = [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0];
            edges.push(edge_at(&mut model, l, Point::new(mid[0], mid[1], h)));
            edges.push(edge_at(&mut model, l, Point::new(mid[0], mid[1], 0.0)));
            // (Not the concave edge at (t, t).)
            if i != 3 {
                edges.push(edge_at(&mut model, l, Point::new(p[0], p[1], h / 2.0)));
            }
        }
        let rounded = fillet(&mut model, l, &edges, r).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        assert_eq!(tori(&model, rounded), 2);
        let block = |a: f64, b: f64, c: f64| {
            let (a, b, c) = (a - 2.0 * r, b - 2.0 * r, c - 2.0 * r);
            (a * b * c + 2.0 * r * (a * b + b * c + c * a) + PI * r * r * (a + b + c) + 4.0 / 3.0 * PI * r.powi(3), 2.0 * (a * b + b * c + c * a) + 2.0 * PI * r * (a + b + c) + 4.0 * PI * r * r)
        };
        let ((va, sa), (vb, sb), (vc, sc)) = (block(w, t, h), block(t, d, h), block(t, t, h));
        let (k, core) = (1.0 - PI / 4.0, h - 2.0 * r);
        let want_volume = va + vb - vc - k * (core * r * r + 4.0 / 3.0 * r.powi(3)) + 2.0 * k * (5.0 / 3.0 - PI / 2.0) * r.powi(3);
        let want_area = sa + sb - sc - k * (2.0 * core * r + 4.0 * r * r) - 2.0 * ((2.0 - PI / 2.0) * (PI / 2.0 - 1.0) - k) * r * r;
        let volume = properties::volume(&model, rounded).mass;
        assert!((volume - want_volume).abs() < 1e-9 * want_volume, "{volume} against {want_volume}");
        let area = properties::area(&model, rounded).mass;
        assert!((area - want_area).abs() < 1e-7 * want_area, "{area} against {want_area}");
        // The two top edges at the concave edge alone: at r, the corner a torus; at r and
        // 0.8r, none.
        for (second, torus) in [(r, true), (0.8 * r, false)] {
            let mut model = Model::new();
            let l = prism(&mut model);
            let a = edge_at(&mut model, l, Point::new((w + t) / 2.0, t, h));
            let b = edge_at(&mut model, l, Point::new(t, (t + d) / 2.0, h));
            let rounded = fillet_edges(&mut model, l, &[(a, r), (b, second)]).unwrap();
            assert!(validity::check(&model, rounded).is_valid());
            assert_eq!(tori(&model, rounded), usize::from(torus));
            if torus {
                // (Each fillet takes `k r²` along its edge, square at the far end, and the
                // corner its section turned a right angle about the concave edge: by Pappus,
                // `k r²` times its centroid's `(5/6 − π/4)r / k` from the edge times π/2.)
                let full = (w * t + (d - t) * t) * h;
                let want = full - k * r * r * ((w - t) + (d - t)) - PI / 2.0 * (5.0 / 6.0 - PI / 4.0) * r.powi(3);
                let volume = properties::volume(&model, rounded).mass;
                assert!((volume - want).abs() < 1e-9 * full, "{volume} against {want}");
            }
        }
    }

    /// An L-prism, its arms w × t and t × d and its height h, as the union of its two arm
    /// boxes (its top, bottom and outer sides split along the seam the union leaves), every
    /// convex edge filleted by r: the fillets along the seam's split edges run on as one, and
    /// the two over the concave edge's ends meet as on the prism itself, the ball swinging
    /// round the concave edge in a horn torus. The solid is then the L-shaped core shrunk by
    /// r swelled by r, `V_A + V_B − V_C − (1 − π/4)(H'r² + 4r³/3)` (the swelled core's corner
    /// over the concave edge is a mitre), and the `(1 − π/4)(5/3 − π/2)r³` the torus keeps
    /// at each end of the concave edge over the mitre,
    /// with H' = h − 2r, each arm and the corner column a box rounded by r all round,
    /// `abc + 2r(ab + bc + ca) + πr²(a + b + c) + 4πr³/3` on the box a × b × c inset by r.
    #[test]
    fn an_l_of_two_boxes_rounds_as_the_l_prism() {
        let (w, t, d, h, r) = (6.75, 2.9, 7.75, 3.2, 1.2);
        let mut model = Model::new();
        let a = Cuboid::new(w, t, h).build(&mut model).unwrap();
        let b = Cuboid::new(t, d, h).build(&mut model).unwrap();
        let l = crate::boolean::union(&mut model, a, b).unwrap();
        let outline = [[0.0, 0.0], [w, 0.0], [w, t], [t, t], [t, d], [0.0, d]];
        let mut points = Vec::new();
        for i in 0..6 {
            let (p, q) = (outline[i], outline[(i + 1) % 6]);
            let mid = [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0];
            points.push(Point::new(mid[0], mid[1], h));
            points.push(Point::new(mid[0], mid[1], 0.0));
            // (Not the concave edge at (t, t).)
            if i != 3 {
                points.push(Point::new(p[0], p[1], h / 2.0));
            }
        }
        let mut edges = Vec::new();
        for p in points {
            let v = make::vertex(&mut model, p);
            let near: Vec<Shape> = model
                .unique_subshapes(l, NodeKind::Edge)
                .into_iter()
                .filter(|&e| crate::distance::distance(&mut model, v, e).unwrap().value < 1e-9)
                .collect();
            assert_eq!(near.len(), 1, "one edge at {p:?}");
            edges.push(near[0]);
        }
        let rounded = fillet(&mut model, l, &edges, r).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        let rounded_block = |a: f64, b: f64, c: f64| a * b * c + 2.0 * r * (a * b + b * c + c * a) + PI * r * r * (a + b + c) + 4.0 / 3.0 * PI * r.powi(3);
        let (va, vb, vc) = (rounded_block(w - 2.0 * r, t - 2.0 * r, h - 2.0 * r), rounded_block(t - 2.0 * r, d - 2.0 * r, h - 2.0 * r), rounded_block(t - 2.0 * r, t - 2.0 * r, h - 2.0 * r));
        let want = va + vb - vc - (1.0 - PI / 4.0) * ((h - 2.0 * r) * r * r + 4.0 / 3.0 * r.powi(3)) + 2.0 * (1.0 - PI / 4.0) * (5.0 / 3.0 - PI / 2.0) * r.powi(3);
        let got = properties::volume(&model, rounded).mass;
        assert!((got - want).abs() < 1e-7 * want, "{got} against {want}");
    }

    /// A socket (cylinder of radius 18.86, leaning 5 degrees) with a handle (radius 10, along
    /// y) and a floor cut across them, leaning with the socket, 2 below the handle's axis:
    /// the edge where handle and socket meet, in two pieces (split where it crosses the
    /// handle's seam, one piece short), rounded with R 6 ends on the floor (each piece's
    /// crossing with the floor sought from the middle of the piece itself, not of its
    /// sections run on past its ends), OCCT's volume; and the floor's edges rounded after
    /// (feet on the R 6 fillet's surface, carried on round the handle past its face, sought
    /// on the face first).
    #[test]
    fn a_fillet_between_cylinders_ends_on_a_leaning_floor() {
        use crate::geometry::ParametricCurve;
        use crate::primitives::Cylinder;
        let mut model = Model::new();
        let lean = 5f64.to_radians();
        let axis = Vector::new(0.0, -lean.sin(), lean.cos());
        let socket = Cylinder::new(18.86, 30.0).with_frame(Frame::new(Point::ORIGIN - axis * 15.0, Direction::from_vector(axis), Direction::X)).build(&mut model).unwrap();
        let handle = Cylinder::new(10.0, 70.0).with_frame(Frame::new(Point::ORIGIN, Direction::Y, Direction::X)).build(&mut model).unwrap();
        let body = boolean::union(&mut model, socket, handle).unwrap();
        let up = Vector::new(0.0, lean.sin(), lean.cos());
        let on_floor = Point::new(0.0, 0.0, -2.0);
        let side = Vector::new(0.0, lean.cos(), -lean.sin());
        let above = Cuboid::new(400.0, 400.0, 200.0).with_frame(Frame::new(on_floor - Vector::new(200.0, 0.0, 0.0) - side * 200.0, Direction::from_vector(up), Direction::X)).build(&mut model).unwrap();
        let body = boolean::intersection(&mut model, body, above).unwrap();
        // (The edges on both cylinders.)
        let off_axis = |p: Point, origin: Point, d: Vector| ((p - origin) - d * (p - origin).dot(d)).length();
        let join: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (c, a, b) = model.edge_curve(e).unwrap();
                let p = c.point(0.5 * (a + b));
                (off_axis(p, Point::ORIGIN, axis) - 18.86).abs() < 1e-5 && (off_axis(p, Point::ORIGIN, Vector::new(0.0, 1.0, 0.0)) - 10.0).abs() < 1e-5
            })
            .collect();
        assert_eq!(join.len(), 2);
        let rounded = fillet(&mut model, body, &join, 6.0).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 32971.8938).abs() < 1e-4 * v, "{v}");
        for vertex in model.unique_subshapes(rounded, NodeKind::Vertex) {
            assert!((model.point(vertex) - on_floor).dot(up) > -1e-6, "{:?} under the floor", model.point(vertex));
        }
        let floor: Vec<Shape> = model
            .unique_subshapes(rounded, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (c, a, b) = model.edge_curve(e).unwrap();
                (0..=4).all(|k| (c.point(a + (b - a) * k as f64 / 4.0) - on_floor).dot(up).abs() < 1e-6)
            })
            .collect();
        let edged = fillet(&mut model, rounded, &floor, 0.5).unwrap();
        let report = validity::check(&model, edged);
        assert!(report.problems.is_empty(), "{report:?}");
    }

    /// A 20 x 20 x 20 box with a boss (a cylinder of radius 3 and height 5) standing on its
    /// top face 3.5 from its front edge: rounding that edge (R 4) runs under the boss, which
    /// stands on the fillet, carried on down to it.
    #[test]
    fn rounding_runs_under_a_boss() {
        use crate::primitives::Cylinder;
        let mut model = Model::new();
        let block = Cuboid::new(20.0, 20.0, 20.0).build(&mut model).unwrap();
        let frame = Frame::from_z(Point::new(10.0, 3.5, 20.0), Direction::Z);
        let boss = Cylinder::new(3.0, 5.0).with_frame(frame).build(&mut model).unwrap();
        let shape = boolean::union(&mut model, block, boss).unwrap();
        let front = model.unique_subshapes(shape, NodeKind::Edge).into_iter().find(|&e| {
            let (a, b) = model.edge_vertices(e);
            let (p, q) = (model.point(a), model.point(b));
            p.y.abs() < 1e-9 && q.y.abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9 && (q.z - 20.0).abs() < 1e-9
        }).unwrap();
        let rounded = fillet_evolving(&mut model, shape, &[(front, vec![(0.0, 4.0)])]).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.is_valid(), "{report:?}");
        // The box less the fillet's corner, the boss, and the boss's footprint carried down
        // between the top and the fillet (less than its area times the radius).
        let volume = properties::volume(&model, rounded).mass;
        let without = 8000.0 - 20.0 * 16.0 * (1.0 - PI / 4.0) + PI * 9.0 * 5.0;
        assert!(volume > without + 1.0 && volume < without + PI * 9.0 * 4.0, "{volume} {without}");
    }

    /// A 50 x 15 x 15 box with its upright edges rounded (R 2.5), its top outline then rounded
    /// with a larger ball (R 3.7), which no ball of that radius rolls round (see `tight`): over
    /// the rounded corners the ball is as wide as they are, growing back to 3.7 along the
    /// straight edges; the result is sound, with a face for each fillet. Its volume lies between
    /// the union of the balls of radius 3.7 inside the box (Steiner's formula over the top slab:
    /// the outline moved in by 3.7, sharp, and swelled again) and the box less the ordinary
    /// fillet along the straight edges outside the stretches the ball grows in (2 × 1.2 from
    /// each corner). (OCCT's, 10812.07, takes away a spindle torus's piece at each corner and
    /// leaves the fillets on either side meeting in a crease there.)
    #[test]
    fn a_rounded_outline_rounded_again_with_a_larger_ball() {
        let mut model = Model::new();
        let block = Cuboid::new(50.0, 15.0, 15.0).build(&mut model).unwrap();
        let edges_where = |model: &Model, shape: Shape, keep: &dyn Fn(Point, Point) -> bool| -> Vec<Shape> {
            model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                keep(model.point(a), model.point(b))
            }).collect()
        };
        let upright = edges_where(&model, block, &|p, q| (p.x - q.x).abs() < 1e-9 && (p.y - q.y).abs() < 1e-9);
        assert_eq!(upright.len(), 4);
        let rounded = fillet(&mut model, block, &upright, 2.5).unwrap();
        let top = edges_where(&model, rounded, &|p, q| (p.z - 15.0).abs() < 1e-9 && (q.z - 15.0).abs() < 1e-9);
        let result = fillet(&mut model, rounded, &top[..1], 3.7).unwrap();
        let report = validity::check(&model, result);
        assert!(report.is_valid(), "{report:?}");
        assert_eq!(model.unique_subshapes(result, NodeKind::Face).len(), 18);
        let volume = properties::volume(&model, result).mass;
        let (rho, r, k) = (2.5f64, 3.7f64, 1.0 - PI / 4.0);
        let outline = 750.0 - 4.0 * k * rho * rho;
        let (w, d) = (50.0 - 2.0 * r, 15.0 - 2.0 * r);
        let least = outline * (15.0 - r) + w * d * r + PI * r * r / 4.0 * 2.0 * (w + d) + 2.0 * PI / 3.0 * r.powi(3);
        let straight = 2.0 * (50.0 - 2.0 * rho - 4.0 * (r - rho)) + 2.0 * (15.0 - 2.0 * rho - 4.0 * (r - rho));
        let most = outline * 15.0 - k * r * r * straight;
        assert!(volume > least && volume < most, "{volume} not within [{least}, {most}]");
    }

    /// A spout (a loft through four ellipses along a rising curve, cut off at a height of
    /// 20.5) hollowed to walls of 0.5, open at both ends, and the rims of its top opening
    /// rounded by 0.1. Each wall is two faces, each on its own copy of the loft's surface cut
    /// down to that face: both rims' fillets roll on past their edges onto those surfaces (an
    /// offset's carried on as its basis is) no farther than they reach, round the narrow
    /// opening (OCCT's fillets' areas: 0.3572, 0.4503, 1.0357, 1.4542).
    #[test]
    fn rims_of_a_hollowed_loft_round_where_its_walls_change_faces() {
        use crate::geometry::curve::Ellipse;
        use crate::math::{Direction, Frame};
        let mut model = Model::new();
        // (Centre, the curve's direction there, and the radii across and up.)
        let profiles = [
            ((-14.0, 0.0, 8.0), (-1.0, 0.0, 0.0), 4.0, 3.0),
            ((-22.107645564074964, 0.0, 8.64182057913873), (-0.9175406224622819, 0.0, 0.39764205780013806), 3.0941333421411774, 2.5470666710705885),
            ((-26.850968015718305, 0.0, 15.050167034567085), (-0.34078344559468, 0.0, 0.9401418207954679), 2.25, 2.125),
            ((-31.0, 0.0, 22.0), (-0.7071067811865476, 0.0, 0.7071067811865474), 1.525126265847084, 1.762563132923542),
        ];
        let sections: Vec<Shape> = profiles
            .iter()
            .map(|&((x, y, z), (a, b, c), across, up)| {
                let normal = Direction::new(a, b, c);
                let x_dir = Direction::new(0.0, -1.0, 0.0);
                // (The major axis first: turned a quarter about the normal where it is up.)
                let (major, minor, x_dir) = if up > across { (up, across, Direction::from_vector(Vector::from(normal).cross(Vector::from(x_dir)))) } else { (across, up, x_dir) };
                let edge = crate::make::edge_from_curve(&mut model, Curve::Ellipse(Ellipse::new(Frame::new(Point::new(x, y, z), normal, x_dir), major, minor))).unwrap();
                crate::make::wire(&mut model, &[edge]).unwrap()
            })
            .collect();
        let options = crate::loft::LoftOptions { solid: true, ruled: false, matching: crate::loft::Matching::ByRays, spacing: crate::loft::Spacing::ByDistance, exact_splines: false };
        let loft = crate::loft::loft(&mut model, &sections, &options).unwrap().shape;
        let block = Cuboid::from_corners(Point::new(-50.0, -50.0, 0.0), Point::new(50.0, 50.0, 20.5)).build(&mut model).unwrap();
        let spout = crate::boolean::intersection(&mut model, loft, block).unwrap();
        let ends: Vec<Shape> = model.unique_subshapes(spout, NodeKind::Face).into_iter().filter(|&f| matches!(model.surface(f), Some(Surface::Plane(_)))).collect();
        assert_eq!(ends.len(), 2);
        let hollow = crate::offset::thick_solid(&mut model, spout, &ends, -0.5, crate::offset::Join::Arc).unwrap();
        // (The walls' faces meet all but tangentially: offset, they meet without slivers between.)
        assert_eq!(model.unique_subshapes(hollow, NodeKind::Face).len(), 6);
        let rims: Vec<Shape> = model
            .unique_subshapes(hollow, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                (model.point(a).z - 20.5).abs() < 1e-6 && (model.point(b).z - 20.5).abs() < 1e-6
            })
            .collect();
        assert_eq!(rims.len(), 4);
        let rounded = fillet(&mut model, hollow, &rims, 0.1).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.is_valid(), "{report:?}");
        let faces = model.unique_subshapes(rounded, NodeKind::Face);
        assert_eq!(faces.len(), 10);
        let mut fillets: Vec<f64> = faces.iter().map(|&f| properties::area(&model, f).mass).filter(|&a| a < 2.0).collect();
        fillets.sort_by(f64::total_cmp);
        for (area, occt) in fillets.iter().zip([0.3572, 0.4503, 1.0357, 1.4542]) {
            assert!((area - occt).abs() < 0.02 * occt, "{fillets:?}");
        }
    }

    /// A 10 x 10 block tapered by 5 degrees over its height of 5 (ruled between its outline
    /// and the outline drawn in: its edges up B-splines along straight lines), its four
    /// slanted edges rounded by 0.5: cylinders along them, as along lines (OCCT's volume,
    /// 456.4692).
    #[test]
    fn edges_along_straight_b_splines_round_into_cylinders() {
        let mut model = Model::new();
        let square = |model: &mut Model, half: f64, z: f64| {
            let corners = [(-half, -half), (half, -half), (half, half), (-half, half)];
            let edges: Vec<Shape> = (0..4)
                .map(|i| {
                    let ((x0, y0), (x1, y1)) = (corners[i], corners[(i + 1) % 4]);
                    crate::make::edge_between(model, Point::new(x0, y0, z), Point::new(x1, y1, z)).unwrap()
                })
                .collect();
            crate::make::wire(model, &edges).unwrap()
        };
        let (low, high) = (square(&mut model, 5.0, 0.0), square(&mut model, 5.0 - 5.0 * 5f64.to_radians().tan(), 5.0));
        let options = crate::loft::LoftOptions { solid: true, ruled: true, ..Default::default() };
        let block = crate::loft::loft(&mut model, &[low, high], &options).unwrap().shape;
        let slanted: Vec<Shape> = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                (model.point(a).z - model.point(b).z).abs() > 1.0
            })
            .collect();
        assert!(slanted.iter().all(|&e| matches!(model.edge_curve(e), Some((Curve::BSpline(_), _, _)))));
        let rounded = fillet(&mut model, block, &slanted, 0.5).unwrap();
        assert!(validity::check(&model, rounded).errors().next().is_none());
        let cylinders = model.unique_subshapes(rounded, NodeKind::Face).into_iter().filter(|&f| matches!(model.surface(f), Some(Surface::Cylinder(_)))).count();
        assert_eq!(cylinders, 4);
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 456.4692).abs() < 1e-3, "{v}");
    }

    /// A frustum of a square pyramid (10 square to 6 over 5): along an edge of its base, the
    /// side narrows upwards, and the ball's contact on it (r 1) runs off it near the edge's
    /// ends, across the side's slanted edges from the ends: the fillet's ends meet the faces
    /// there as at any end, not rolling on (tried before the corners' tools, that failed
    /// slowly, edge after edge).
    #[test]
    fn a_face_narrowing_to_the_edge_ends_is_not_rolled_off() {
        let mut model = Model::new();
        let square = |model: &mut Model, half: f64, z: f64| {
            let corners = [(-half, -half), (half, -half), (half, half), (-half, half)];
            let edges: Vec<Shape> = (0..4)
                .map(|i| {
                    let ((x0, y0), (x1, y1)) = (corners[i], corners[(i + 1) % 4]);
                    crate::make::edge_between(model, Point::new(x0, y0, z), Point::new(x1, y1, z)).unwrap()
                })
                .collect();
            crate::make::wire(model, &edges).unwrap()
        };
        let (low, high) = (square(&mut model, 5.0, 0.0), square(&mut model, 3.0, 5.0));
        let options = crate::loft::LoftOptions { solid: true, ruled: true, ..Default::default() };
        let block = crate::loft::loft(&mut model, &[low, high], &options).unwrap().shape;
        let base: Vec<Shape> = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                model.point(a).z.abs() < 1e-9 && model.point(b).z.abs() < 1e-9
            })
            .collect();
        assert_eq!(base.len(), 4);
        for &edge in &base {
            let corner = Corner::of(&model, block, edge, false).unwrap().expect("an elementary corner");
            assert!(!rolls_off(&model, block, &corner, 1.0));
        }
        let rounded = fillet(&mut model, block, &base, 1.0).unwrap();
        assert!(validity::check(&model, rounded).errors().next().is_none());
    }

    /// A sector of a ring (a torus's tube, hollowed by a coaxial torus, bored across and
    /// grooved by a coaxial cone): the arc where the groove meets the ring's outside, whose
    /// ends booleans left within the tolerance off the torus, is rounded by a torus tool
    /// whose cross-section closes there.
    #[test]
    fn an_arc_ending_off_its_torus_within_the_tolerance() {
        let mut model = Model::new();
        let ring = crate::io::brep::read(&mut model, &mut include_str!("tests/grooved_ring_sector.brep").as_bytes()).unwrap();
        let arc = model.unique_subshapes(ring, NodeKind::Edge).into_iter().find(|&e| {
            let (a, b) = model.edge_vertices(e);
            let (p, q) = (model.point(a), model.point(b));
            matches!(model.edge_curve(e), Some((Curve::Circle(_), _, _))) && p.y < -42.0 && q.y < -42.0 && p.z > 42.0 && q.z > 42.0
        }).unwrap();
        let before = properties::volume(&model, ring).mass;
        let result = fillet(&mut model, ring, &[arc], 1.5).unwrap();
        let report = validity::check(&model, result);
        assert!(report.is_valid(), "{report:?}");
        let volume = properties::volume(&model, result).mass;
        assert!(volume < before && volume > before - 10.0, "{volume} {before}");
    }

    /// A drawer pocket cut into a block's side, its top chamfered and the chamfer's inner edge
    /// rounded: its 18 edges rounded R 1.5 at once. The pocket's concave edges go first, the
    /// rim's convex ones then going round their ends (tori at the opening's corners); the
    /// pocket's inner corners, three concave fillets of planes square to one another, are
    /// spheres. OCCT's result encloses 1790797.9349.
    #[test]
    fn a_drawer_pockets_rim_goes_round_its_concave_fillets_ends() {
        let mut model = Model::new();
        let body = crate::io::brep::read(&mut model, &mut include_str!("tests/drawer_pocket.brep").as_bytes()).unwrap();
        let within = |p: Point| p.x >= -107.0 - 1e-6 && p.x <= -45.0 + 1e-6 && p.y.abs() <= 47.0 + 1e-6 && p.z >= -33.5 - 1e-6 && p.z <= 13.5 + 1e-6;
        let edges: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                let mid = model.edge_curve(e).map(|(c, a, b)| crate::geometry::ParametricCurve::point(&c, 0.5 * (a + b)));
                within(model.point(a)) && within(model.point(b)) && mid.is_some_and(within)
            })
            .collect();
        assert_eq!(edges.len(), 18);
        let result = fillet(&mut model, body, &edges, 1.5).unwrap();
        let report = validity::check(&model, result);
        assert!(report.is_valid(), "{report:?}");
        let volume = properties::volume(&model, result).mass;
        assert!((volume - 1790797.9349).abs() < 0.2, "{volume}");
        let near = |f: Shape, p: Point| properties::area(&model, f).center_of_mass.distance(p) < 1.5;
        let faces = model.unique_subshapes(result, NodeKind::Face);
        for (y, z) in [(-46.25, -32.75), (46.25, -32.75), (-46.25, 2.75), (46.25, 2.75)] {
            assert!(faces.iter().any(|&f| matches!(model.surface(f), Some(Surface::Sphere(_))) && near(f, Point::new(-45.75, y, z))), "no sphere at {y}, {z}");
        }
        for y in [-46.868, 46.868] {
            assert!(faces.iter().any(|&f| matches!(model.surface(f), Some(Surface::Torus(_))) && near(f, Point::new(-106.551, y, -33.368))), "no torus at {y}");
        }
    }

    /// The top of a 77.25 hole through a gridfinity block (a slab of it, z 12 to 20): the flat
    /// rim round the hole is narrower than the fillet (R 1) about the points facing the
    /// block's sides (0.279 wide there, at r 38.625 to 38.904), where the ball rolls over the
    /// rim's edge onto the lip's 45° slope and back. The switches onto and off that edge are
    /// found by secants, a little off it: the edge split there all the same. OCCT's result
    /// encloses 11988.3423; a torus all round (the ball held on the rim's plane) about 5.4
    /// less. Both kentron's and OCCT's agree with a brute-force rolling ball (voxels of 0.03).
    #[test]
    fn a_fillet_round_a_hole_rolls_onto_a_slope_where_the_rim_narrows() {
        use crate::geometry::curve::Curve;
        let mut model = Model::new();
        let body = crate::io::brep::read(&mut model, &mut include_str!("tests/narrowing_rim_round_a_hole.brep").as_bytes()).unwrap();
        let edges: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| matches!(model.edge_curve(e), Some((Curve::Circle(c), _, _)) if (c.radius() - 38.625).abs() < 1e-6 && (c.frame().origin().z - 16.25).abs() < 1e-6))
            .collect();
        assert_eq!(edges.len(), 1);
        let result = fillet(&mut model, body, &edges, 1.0).unwrap();
        let report = validity::check(&model, result);
        assert!(report.is_valid(), "{report:?}");
        let volume = properties::volume(&model, result).mass;
        assert!((volume - 11988.3423).abs() < 1e-5 * 11988.3423, "{volume}");
    }

    /// A ring's top rim (a circle, rounded R 1) going on round the end of a tab's top fillet
    /// (R 2.2) into the edge where that fillet meets the ring (a short B-spline), then up the
    /// fillet's end (an ellipse): the edges go on into one another tangent, but the fillets'
    /// far faces (the top plane, the tab fillet's cylinder) meet along a tangent seam away
    /// from the fillets' ends, their sections there apart. Patches close the gaps between
    /// them; OCCT's result encloses 2200396.6066.
    #[test]
    fn fillets_going_on_round_a_tangent_seam_meet_across_a_patch() {
        let mut model = Model::new();
        let body = crate::io::brep::read(&mut model, &mut include_str!("tests/tab_on_a_rim.brep").as_bytes()).unwrap();
        let near = Point::new(14.6, -54.4, 41.3);
        let lengths = [159.241, 3.337, 0.914, 42.639];
        let edges: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                let length = properties::length(&model, e).mass;
                model.point(a).distance(near).min(model.point(b).distance(near)) < 2.5 && lengths.iter().any(|l| (length - l).abs() < 0.01)
            })
            .collect();
        assert_eq!(edges.len(), 4);
        let result = fillet(&mut model, body, &edges, 1.0).unwrap();
        let report = validity::check(&model, result);
        assert!(report.is_valid(), "{report:?}");
        let volume = properties::volume(&model, result).mass;
        assert!((volume - 2200396.6066).abs() < 0.01, "{volume}");
        // (No flat slivers where the fillets meet: the tools' end caps left showing.)
        let slivers = model.unique_subshapes(result, NodeKind::Face).into_iter().filter(|&f| {
            let a = properties::area(&model, f);
            matches!(model.surface(f), Some(Surface::Plane(_))) && a.mass < 1.0 && a.center_of_mass.distance(near) < 3.0
        }).count();
        assert_eq!(slivers, 0);
    }

    /// A plate (100 x 76.2, 10 thick) whose back edge bulges into an arc (25.4 high, of a
    /// circle 61.9 across that comes back into the plate near its front corners): the arc's
    /// top edge bevelled (3) or rounded (R 3) is cut only along the arc, run past its ends
    /// clear of the plate but not round the circle into it (OCCT gives these values).
    #[test]
    fn tools_along_an_arc_stop_short_of_its_circle_coming_back() {
        use crate::geometry::curve::{Circle, Curve};
        let plate = |model: &mut Model| {
            let radius = (50.0f64.powi(2) + 25.4f64.powi(2)) / (2.0 * 25.4);
            let centre = Point::new(50.0, 76.2 + 25.4 - radius, 0.0);
            let start = (76.2 - centre.y).atan2(50.0);
            let arc = make::edge_from_curve_range(model, Curve::Circle(Circle::new(Frame::from_z(centre, Direction::Z), radius)), start, PI - start).unwrap();
            let corners = [Point::new(0.0, 76.2, 0.0), Point::new(0.0, 0.0, 0.0), Point::new(100.0, 0.0, 0.0), Point::new(100.0, 76.2, 0.0)];
            let mut edges = vec![arc];
            for w in corners.windows(2) {
                edges.push(make::edge_between(model, w[0], w[1]).unwrap());
            }
            let wire = make::wire(model, &edges).unwrap();
            let face = make::planar_face(model, wire).unwrap();
            crate::sweep::extrude(model, face, Vector::new(0.0, 0.0, 10.0)).unwrap().shape
        };
        let top_arc = |model: &Model, shape: Shape| {
            model.unique_subshapes(shape, NodeKind::Edge).into_iter().find(|&e| {
                matches!(model.edge_curve(e), Some((Curve::Circle(_), _, _))) && (model.point(model.edge_vertices(e).0).z - 10.0).abs() < 1e-9
            }).unwrap()
        };
        for (round, expected) in [(false, 93449.591), (true, 93751.569)] {
            let mut model = Model::new();
            let shape = plate(&mut model);
            let edge = top_arc(&model, shape);
            let result = if round { fillet(&mut model, shape, &[edge], 3.0) } else { chamfer(&mut model, shape, &[edge], 3.0) }.unwrap();
            assert!(validity::check(&model, result).is_valid());
            assert_eq!(model.unique_subshapes(result, NodeKind::Face).len(), 7);
            let volume = properties::volume(&model, result).mass;
            assert!((volume - expected).abs() < 1e-2, "{volume} not {expected}");
        }
    }

    /// A box with a hole: the hole's vertical edges (where its cylinder meets itself) left out
    /// of the edges rounded, as OCCT leaves them; only those, an error.
    #[test]
    fn seams_are_left_out_of_fillets() {
        use crate::primitives::Cylinder;
        let mut model = Model::new();
        let block = Cuboid::new(20.0, 20.0, 10.0).build(&mut model).unwrap();
        let bore = Cylinder::new(4.0, 30.0).with_frame(Frame::from_z(Point::new(10.0, 10.0, -10.0), Direction::Z)).build(&mut model).unwrap();
        let shape = boolean::difference(&mut model, block, bore).unwrap();
        let vertical = |model: &Model, cylindrical: bool| -> Vec<Shape> {
            model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                (p.x - q.x).abs() < 1e-9 && (p.y - q.y).abs() < 1e-9 && (p.z - q.z).abs() > 1.0 && ((p.x - 10.0).hypot(p.y - 10.0) < 5.0) == cylindrical
            }).collect()
        };
        let (corners, seams) = (vertical(&model, false), vertical(&model, true));
        // (The bore's vertical edges: its seam, and any edges between pieces of its cylinder.)
        assert!(corners.len() == 4 && !seams.is_empty());
        let alone = fillet(&mut model, shape, &corners, 2.0).unwrap();
        let all: Vec<Shape> = corners.iter().chain(&seams).copied().collect();
        let with_seams = fillet(&mut model, shape, &all, 2.0).unwrap();
        let (a, b) = (properties::volume(&model, alone).mass, properties::volume(&model, with_seams).mass);
        assert!((a - b).abs() < 1e-9, "{a} {b}");
        assert!(fillet(&mut model, shape, &seams, 2.0).is_err());
    }

    /// Two copies of one box (one node placed twice): each copy's edges bevelled on that copy
    /// alone, though the copies share their edges' nodes.
    #[test]
    fn copies_of_one_solid_are_bevelled_each_on_its_own() {
        let mut model = Model::new();
        let block = Cuboid::new(2.0, 2.0, 5.0).build(&mut model).unwrap();
        let pair = model.new_empty(NodeKind::Compound);
        for dy in [0.0, 4.0] {
            model.add(pair, block.moved(&Transform::translation(Vector::new(0.0, dy, 0.0)))).unwrap();
        }
        let mut vertical: Vec<Shape> = Vec::new();
        for e in model.explore(pair, NodeKind::Edge) {
            let (a, b) = model.edge_vertices(e);
            if (model.point(a).z - model.point(b).z).abs() > 1.0 && !vertical.iter().any(|v| v.is_same(&e)) {
                vertical.push(e);
            }
        }
        assert_eq!(vertical.len(), 8);
        let bevelled = chamfer(&mut model, pair, &vertical, 0.5).unwrap();
        assert_eq!(model.unique_subshapes(bevelled, NodeKind::Solid).len(), 2);
        let volume = properties::volume(&model, bevelled).mass;
        let expected = 2.0 * (20.0 - 4.0 * 0.125 * 5.0);
        assert!((volume - expected).abs() < 1e-9, "{volume} not {expected}");
    }

    /// A block (20 x 20 x 6) with a pocket (10 x 8, 3 deep) in its top: the pocket's rim
    /// bevelled (1) or rounded (R 1), at its corners, which are concave on the top face.
    /// The chamfers meet in mitres (OCCT's value). The fillets' ball swings round each of the
    /// pocket's upright edges from one fillet on to the next, in a horn torus (a face each):
    /// the moulding, `(1 − π/4)r²` across, mitred all round would take `(1 − π/4)·36 + 8(5/6 −
    /// π/4)` (its section's centroid `(5/6 − π/4)/(1 − π/4)` from the rim), and each corner
    /// keeps `(1 − π/4)(5/3 − π/2)` of what the mitre takes (OCCT mitres them: 2151.8909).
    #[test]
    fn blends_round_a_pocket_rim_meet_in_mitres_or_swing_round_its_corners() {
        let k = 1.0 - PI / 4.0;
        let rounded = 2160.0 - (36.0 * k + 8.0 * (5.0 / 6.0 - PI / 4.0)) + 4.0 * k * (5.0 / 3.0 - PI / 2.0);
        for (round, expected) in [(false, 2140.6667), (true, rounded)] {
            let mut model = Model::new();
            let block = Cuboid::new(20.0, 20.0, 6.0).build(&mut model).unwrap();
            let pocket = Cuboid::new(10.0, 8.0, 4.0).with_frame(Frame::from_z(Point::new(5.0, 6.0, 3.0), Direction::Z)).build(&mut model).unwrap();
            let shape = boolean::difference(&mut model, block, pocket).unwrap();
            let rim: Vec<Shape> = model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                (p.z - 6.0).abs() < 1e-9 && (q.z - 6.0).abs() < 1e-9 && p.x > 1.0 && p.x < 19.0 && p.y > 1.0 && p.y < 19.0
            }).collect();
            assert_eq!(rim.len(), 4);
            let result = if round { fillet(&mut model, shape, &rim, 1.0) } else { chamfer(&mut model, shape, &rim, 1.0) }.unwrap();
            assert!(validity::check(&model, result).is_valid());
            assert_eq!(model.unique_subshapes(result, NodeKind::Face).len(), if round { 19 } else { 15 });
            let volume = properties::volume(&model, result).mass;
            assert!((volume - expected).abs() < if round { 1e-7 * expected } else { 1e-3 }, "{volume} not {expected}");
        }
    }

    /// The same block and pocket, its rim's short edges rounded first (R 1), then one long
    /// edge: past its end the edge goes on into the round's arc on the pocket's wall, tangent
    /// but turning back (and on down the pocket's corner): the fillet stays on its own edge,
    /// as OCCT's: no torus, the pocket's corners not rounded.
    #[test]
    fn a_fillet_does_not_carry_on_where_the_next_edge_turns_back() {
        let mut model = Model::new();
        let block = Cuboid::new(20.0, 20.0, 6.0).build(&mut model).unwrap();
        let pocket = Cuboid::new(10.0, 8.0, 4.0).with_frame(Frame::from_z(Point::new(5.0, 6.0, 3.0), Direction::Z)).build(&mut model).unwrap();
        let mut shape = boolean::difference(&mut model, block, pocket).unwrap();
        // Rim edges at the top, by where they run: along y at x = 5 and 15, then along x at y = 6.
        let rim = |model: &Model, shape: Shape, along_x: bool, at: f64| -> Shape {
            model.unique_subshapes(shape, NodeKind::Edge).into_iter().find(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                let line = matches!(model.edge_curve(e), Some((Curve::Line(_), ..)));
                line && (p.z - 6.0).abs() < 1e-9 && (q.z - 6.0).abs() < 1e-9 && if along_x { (p.y - at).abs() < 1e-9 && (q.y - at).abs() < 1e-9 } else { (p.x - at).abs() < 1e-9 && (q.x - at).abs() < 1e-9 }
            }).unwrap()
        };
        for x in [5.0, 15.0] {
            let edge = rim(&model, shape, false, x);
            shape = fillet(&mut model, shape, &[edge], 1.0).unwrap();
        }
        // (No torus, and no cylinder round an upright axis: the pocket's corners not rounded.)
        let carried_on = |model: &Model, shape: Shape| {
            model.unique_subshapes(shape, NodeKind::Face).iter().any(|&f| match model.surface(f) {
                Some(Surface::Torus(_)) => true,
                Some(Surface::Cylinder(c)) => Vector::from(c.frame().z()).cross(Vector::new(0.0, 0.0, 1.0)).length() < 1e-9,
                _ => false,
            })
        };
        assert!(!carried_on(&model, shape));
        let edge = rim(&model, shape, true, 6.0);
        let result = fillet(&mut model, shape, &[edge], 1.0).unwrap();
        assert!(validity::check(&model, result).is_valid());
        assert!(!carried_on(&model, result));
    }

    /// A 10 x 10 x 10 box with two of its top edges rounded (R 3): the mitre where those
    /// fillets meet goes on smoothly from the box's edge between the two sides, and the
    /// faces are tangent where it reaches the top. Rounding it rounds that edge too, the
    /// fillet narrowing to nothing at the top (OCCT gives these values; with R 2 the balls'
    /// centres lie beyond the mitre's centre of curvature near the box's edge).
    #[test]
    fn rounding_a_mitre_narrows_to_nothing_where_its_faces_turn_tangent() {
        for (radius, expected, within) in [(0.5, 963.4820, 1e-4), (1.0, 962.0407, 1e-4), (2.0, 956.1815, 1e-3)] {
            let mut model = Model::new();
            let block = Cuboid::new(10.0, 10.0, 10.0).build(&mut model).unwrap();
            let top: Vec<Shape> = model.unique_subshapes(block, NodeKind::Edge).into_iter().filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                p.z == 10.0 && q.z == 10.0 && ((p.x == 10.0 && q.x == 10.0) || (p.y == 10.0 && q.y == 10.0))
            }).collect();
            let block = fillet(&mut model, block, &top, 3.0).unwrap();
            let mitre: Vec<Shape> = model.unique_subshapes(block, NodeKind::Edge).into_iter().filter(|&e| matches!(model.edge_curve(e), Some((Curve::Ellipse(_), ..)))).collect();
            assert_eq!(mitre.len(), 1);
            let rounded = fillet(&mut model, block, &mitre, radius).unwrap();
            assert!(validity::check(&model, rounded).is_valid());
            assert_eq!(model.unique_subshapes(rounded, NodeKind::Face).len(), 10);
            let volume = properties::volume(&model, rounded).mass;
            assert!((volume - expected).abs() < within * expected, "R {radius}: {volume} not {expected}");
        }
    }

    #[test]
    fn rounding_runs_along_tangent_edges() {
        // A 40 x 20 x 10 box with its vertical edges rounded (R 5): rounding one straight top
        // edge (R 2) rounds the whole top outline, lines and arcs (OCCT gives these values).
        let mut model = Model::new();
        let block = Cuboid::new(40.0, 20.0, 10.0).build(&mut model).unwrap();
        let vertical: Vec<Shape> = model
            .explore(block, NodeKind::Edge)
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                (model.point(a).z - model.point(b).z).abs() > 1.0
            })
            .collect();
        let rounded = fillet(&mut model, block, &vertical, 5.0).unwrap();
        let top_line = model
            .explore(rounded, NodeKind::Edge)
            .find(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                p.z > 9.99 && q.z > 9.99 && (p.y - q.y).abs() < 1e-9 && p.distance(q) > 1.0
            })
            .unwrap();
        let result = fillet(&mut model, rounded, &[top_line], 2.0).unwrap();
        let report = validity::check(&model, result);
        assert!(report.problems.is_empty(), "{report:?}");
        assert!((properties::volume(&model, result).mass - 7692.167397995441).abs() < 1e-6);
        assert!((properties::area(&model, result).mass - 2573.8193424316737).abs() < 1e-6);
        assert_eq!(model.explore(result, NodeKind::Face).count(), 18);
    }

    /// A lofted frustum (radius 10 to 8 over 10, a B-spline side, rounded by a rolling ball)
    /// with a spherical dish in its top, the sphere's seam a quarter turn from the side's: the
    /// rim, in two edges meeting where each seam reaches it, rounded as one (R 0.5), each seam
    /// shortened to the fillet (OCCT gives the volume).
    #[test]
    fn rounding_a_rim_across_seams() {
        use crate::geometry::curve::Circle;
        use crate::primitives::Sphere;
        let mut model = Model::new();
        let circle = |model: &mut Model, z: f64, radius: f64| {
            let edge = crate::make::edge_from_curve(model, Curve::Circle(Circle::new(Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X), radius))).unwrap();
            crate::make::wire(model, &[edge]).unwrap()
        };
        let (bottom, top) = (circle(&mut model, 0.0, 10.0), circle(&mut model, 10.0, 8.0));
        let options = crate::loft::LoftOptions { solid: true, ..Default::default() };
        let frustum = crate::loft::loft(&mut model, &[bottom, top], &options).unwrap().shape;
        let dish = Sphere::new(20.0).with_frame(Frame::new(Point::new(0.0, 0.0, 28.0), Direction::Z, Direction::Y)).build(&mut model).unwrap();
        let shape = boolean::difference(&mut model, frustum, dish).unwrap();
        let rim: Vec<Shape> = model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|&e| {
            let (a, b) = model.edge_vertices(e);
            let (p, q) = (model.point(a), model.point(b));
            p.z > 8.5 && p.z < 9.99 && q.z > 8.5 && q.z < 9.99 && !matches!(model.edge_curve(e), Some((Curve::Line(_), ..)))
        }).collect();
        assert_eq!(rim.len(), 2);
        let result = fillet(&mut model, shape, &rim, 0.5).unwrap();
        let report = validity::check(&model, result);
        assert!(report.is_valid(), "{report:?}");
        let volume = properties::volume(&model, result).mass;
        assert!((volume - 2313.7561).abs() < 1e-3, "{volume}");
        // (By the rolling balls themselves, not the tools tried where they fail.)
        let radius = |_: f64| 0.5;
        let edges: Vec<(Shape, &dyn Fn(f64) -> f64)> = rim.iter().map(|&e| (e, &radius as &dyn Fn(f64) -> f64)).collect();
        let rolled = ball::fillet_network(&mut model, shape, &edges).unwrap();
        let report = validity::check(&model, rolled);
        assert!(report.is_valid(), "{report:?}");
    }

    /// A loft through ellipses (a tooth's blade, leaning over to its tip), its top rim
    /// rounded: a closed edge, the side's own seam through its vertex, the side closing on
    /// itself there without a period. The ball rolls all round from the vertex on the right
    /// side of the tip, the side's contact curve running on across its seam and the fillet
    /// closing where it started (as OCCT rounds this loft).
    #[test]
    fn rounding_the_tip_of_a_loft_through_ellipses() {
        use crate::geometry::curve::{Curve, Ellipse};
        let mut model = Model::new();
        let (w, h) = (0.97, 27.0 * 0.85);
        let sections: Vec<Shape> = [(0.0, 6.0, 4.8, 0.0), (0.2, 5.62, 4.38, 0.35), (0.45, 4.69, 3.54, 1.4), (0.7, 3.38, 2.46, 3.1), (0.88, 2.35, 1.62, 5.1), (1.0, 1.85, 1.35, 6.6)]
            .iter()
            .map(|&(f, a, b, x)| {
                let frame = Frame::new(Point::new(x * 0.85, 0.0, f * h), Direction::Z, Direction::X);
                let edge = crate::make::edge_from_curve(&mut model, Curve::Ellipse(Ellipse::new(frame, a * w, b * w))).unwrap();
                crate::make::wire(&mut model, &[edge]).unwrap()
            })
            .collect();
        let options = crate::loft::LoftOptions { solid: true, spacing: crate::loft::Spacing::Even, ..Default::default() };
        let blade = crate::loft::loft(&mut model, &sections, &options).unwrap().shape;
        let before = properties::volume(&model, blade).mass;
        assert!((before - 1022.6989).abs() < 1e-3, "{before}");
        let tip = model.unique_subshapes(blade, NodeKind::Edge).into_iter().find(|&e| {
            let (a, b) = model.edge_vertices(e);
            a.node == b.node && (model.point(a).z - h).abs() < 1e-9
        }).unwrap();
        let rounded = fillet(&mut model, blade, &[tip], 0.45 * w).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.is_valid(), "{report:?}");
        assert_eq!(model.unique_subshapes(rounded, NodeKind::Face).len(), 4);
        let after = properties::volume(&model, rounded).mass;
        assert!((after - 1022.3408).abs() < 3e-3, "{after}");
    }

    /// A loft through rounded squares, placed in a compound: its top rim (between the plane
    /// and the loft's free-form sides, rolled) is rounded on the loft as placed, as on the
    /// loft placed after rounding.
    #[test]
    fn rounding_a_loft_placed_in_a_compound() {
        use crate::math::Transform;
        let mut model = Model::new();
        let square = |model: &mut Model, side: f64, radius: f64, z: f64| {
            let h = side / 2.0;
            let corners: Vec<Shape> = [(-h, -h), (h, -h), (h, h), (-h, h)].iter().map(|&(x, y)| crate::make::vertex(model, Point::new(x, y, z))).collect();
            let edges: Vec<Shape> = (0..4).map(|i| crate::make::edge(model, corners[i], corners[(i + 1) % 4]).unwrap()).collect();
            let wire = crate::make::wire(model, &edges).unwrap();
            corner2d::fillet_wire_2d(model, wire, radius, None).unwrap()
        };
        let (bottom, top) = (square(&mut model, 20.0, 2.0, 0.0), square(&mut model, 14.0, 3.0, 8.0));
        let options = crate::loft::LoftOptions { solid: true, ..Default::default() };
        let cap = crate::loft::loft(&mut model, &[bottom, top], &options).unwrap().shape;
        let rim = |model: &Model, shape: Shape| -> Vec<Shape> {
            let top = model.unique_subshapes(shape, NodeKind::Vertex).into_iter().map(|v| model.point(v).z).fold(f64::MIN, f64::max);
            model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                [a, b].iter().all(|&v| (model.point(v).z - top).abs() < 1e-9)
            }).collect()
        };
        let lift = Transform::translation(Vector::new(5.0, -3.0, 2.0));
        let placed = model.new_empty(NodeKind::Compound);
        model.add(placed, cap.moved(&lift)).unwrap();
        let edges = rim(&model, placed);
        assert_eq!(edges.len(), 8);
        assert!(edges.iter().all(|e| e.placement != placed.placement));
        let rounded = fillet(&mut model, placed, &edges, 1.0).unwrap();
        let own = rim(&model, cap);
        let alone = fillet(&mut model, cap, &own, 1.0).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        let (v, w) = (properties::volume(&model, rounded).mass, properties::volume(&model, alone).mass);
        assert!((v - w).abs() < 1e-7 * w, "{v} != {w}");
        let (b, c) = (properties::volume(&model, rounded).center_of_mass, properties::volume(&model, alone).center_of_mass);
        assert!((b - (c + Vector::new(5.0, -3.0, 2.0))).length() < 1e-6, "{b:?} {c:?}");
    }

    /// A keycap: a loft from a square of 18.3 rounded by 1.5 to one of 13.5 rounded by 2.5,
    /// 5.5 up and tilted by 6°, dished by a sphere through a point 1.5 below the top's
    /// centre. Its lofted faces meet at a slight kink (a tenth of a degree) between the
    /// sections: rounding the dish's front edge (R 0.5) carries on over the kinks round the
    /// whole rim, across the sphere's seam, as OCCT's does (volume 1187.799).
    #[test]
    fn rounding_a_dish_over_slight_kinks() {
        use crate::geometry::ParametricCurve;
        use crate::math::{Axis, Transform};
        use crate::primitives::Sphere;
        let mut model = Model::new();
        let square = |model: &mut Model, side: f64, radius: f64| {
            let h = side / 2.0;
            let corners: Vec<Shape> = [(-h, -h), (h, -h), (h, h), (-h, h)].iter().map(|&(x, y)| crate::make::vertex(model, Point::new(x, y, 0.0))).collect();
            let edges: Vec<Shape> = (0..4).map(|i| crate::make::edge(model, corners[i], corners[(i + 1) % 4]).unwrap()).collect();
            let wire = crate::make::wire(model, &edges).unwrap();
            corner2d::fillet_wire_2d(model, wire, radius, None).unwrap()
        };
        let angle = -6f64.to_radians();
        let tilt = Transform::rotation(Axis::new(Point::ORIGIN, Direction::X), angle);
        let bottom = square(&mut model, 18.3, 1.5);
        let top = square(&mut model, 13.5, 2.5).moved(&(tilt * Transform::translation(Vector::new(0.0, 0.0, 5.5))));
        let options = crate::loft::LoftOptions { solid: true, ..Default::default() };
        let cap = crate::loft::loft(&mut model, &[bottom, top], &options).unwrap().shape;
        let r = 0.75 + 19.3f64.powi(2) / 12.0;
        let up = Direction::new(0.0, -angle.sin(), angle.cos());
        let centre = Point::ORIGIN + Vector::from(up) * (5.5 - 1.5 + r);
        let dish = Sphere::new(r).with_frame(Frame::new(centre, up, Direction::X)).build(&mut model).unwrap();
        let shape = boolean::difference(&mut model, cap, dish).unwrap();
        assert!((properties::volume(&model, shape).mass - 1189.4064).abs() < 1e-3);
        let sphere = model.unique_subshapes(shape, NodeKind::Face).into_iter().find(|&f| model.surface(f).is_some_and(|s| matches!(untrimmed(s), crate::geometry::surface::Surface::Sphere(_)))).unwrap();
        // (The edge whose middle is furthest forward; not the sphere's pole, which has no curve.)
        let front = model.unique_subshapes(sphere, NodeKind::Edge).into_iter().filter_map(|e| {
            let (c, t0, t1) = model.edge_curve(e)?;
            Some((e, c.point(0.5 * (t0 + t1)).y))
        }).min_by(|a, b| a.1.total_cmp(&b.1)).unwrap().0;
        let result = fillet(&mut model, shape, &[front], 0.5).unwrap();
        let report = validity::check(&model, result);
        assert!(report.is_valid(), "{report:?}");
        assert_eq!(model.unique_subshapes(result, NodeKind::Face).len(), 19);
        let volume = properties::volume(&model, result).mass;
        assert!((volume - 1187.799).abs() < 0.2, "{volume}");
        // The contacts on the dish, joined where they cross the sphere's seam: there, in its
        // parameters, not a little past it.
        let dish = model.unique_subshapes(result, NodeKind::Face).into_iter().find(|&f| model.surface(f).is_some_and(|s| matches!(untrimmed(s), crate::geometry::surface::Surface::Sphere(_)))).unwrap();
        for w in model.children(dish) {
            for c in model.children(w) {
                let id = crate::topology::CoEdgeId::try_from(c.node).unwrap();
                let (pcurve, t0, t1) = model.effective_pcurve(id).unwrap();
                for t in [t0, t1] {
                    let u = pcurve.point(t).x;
                    assert!((-1e-9..=2.0 * PI + 1e-9).contains(&u), "a pcurve end at u = {u}");
                }
            }
        }
    }

    #[test]
    fn rounded_box_edge() {
        // The vertical edge of a 300 x 300 x 100 box at the origin, radius 100: the side
        // faces lose 100 x 100 each, top and bottom a corner of 100² - π 100² / 4, and a
        // quarter cylinder is added.
        let mut model = Model::new();
        let block = Cuboid::new(300.0, 300.0, 100.0).build(&mut model).unwrap();
        let edge = model.explore(block, NodeKind::Edge).next().unwrap();
        let (a, b) = model.edge_vertices(edge);
        assert_eq!((model.point(a).x, model.point(a).y, model.point(b).x, model.point(b).y), (0.0, 0.0, 0.0, 0.0));
        let rounded = fillet(&mut model, block, &[edge], 100.0).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let corner = 1e4 - PI * 1e4 / 4.0;
        let area = 300_000.0 - 2.0 * 1e4 - 2.0 * corner + PI / 2.0 * 1e4;
        let volume = 300.0 * 300.0 * 100.0 - corner * 100.0;
        assert!((properties::area(&model, rounded).mass - area).abs() < 1e-6 * area);
        assert!((properties::volume(&model, rounded).mass - volume).abs() < 1e-6 * volume);
    }

    /// The edges of `shape` with both ends at height `z`.
    fn edges_at(model: &Model, shape: Shape, z: f64) -> Vec<Shape> {
        model
            .unique_subshapes(shape, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = model.edge_vertices(e);
                (model.point(p).z - z).abs() < 1e-12 && (model.point(q).z - z).abs() < 1e-12
            })
            .collect()
    }

    fn check_volume(model: &Model, shape: Shape, volume: f64) {
        let report = validity::check(model, shape);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(model, shape).mass;
        assert!((v - volume).abs() < 1e-9 * volume.max(1.0), "{v} != {volume}");
    }

    #[test]
    fn chamfered_box_edges() {
        // One edge of a unit cube: a prism of d²/2 cut away.
        let mut model = Model::new();
        let cube = Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
        let top = edges_at(&model, cube, 1.0);
        assert_eq!(top.len(), 4);
        let d = 0.1;
        let one = chamfer(&mut model, cube, &top[..1], d).unwrap();
        check_volume(&model, one, 1.0 - d * d / 2.0);
        // The top's four edges, meeting in mitres: the top slab less a frustum is cut away.
        let four = chamfer(&mut model, cube, &top, d).unwrap();
        let frustum = d / 3.0 * (1.0 + (1.0 - 2.0 * d).powi(2) + (1.0 - 2.0 * d));
        check_volume(&model, four, 1.0 - d + frustum);
        assert_eq!(model.unique_subshapes(four, NodeKind::Face).len(), 10);
        // Asymmetric, 0.2 along the top: the top face 0.6 across.
        let top_face = model
            .unique_subshapes(cube, NodeKind::Face)
            .into_iter()
            .find(|&f| model.unique_subshapes(f, NodeKind::Vertex).iter().all(|&v| model.point(v).z == 1.0))
            .unwrap();
        let edges: Vec<ChamferedEdge> = top.iter().map(|&edge| ChamferedEdge { edge, size: ChamferSize::Distances(0.2, 0.1), face: Some(top_face) }).collect();
        let lopsided = chamfer_edges(&mut model, cube, &edges).unwrap();
        let frustum = 0.1 / 3.0 * (1.0 + 0.36 + 0.6);
        check_volume(&model, lopsided, 1.0 - 0.1 + frustum);
    }

    /// A hemisphere's rim chamfered, its distances straight from the edge (the chord on the
    /// ball, as OCCT measures them, not the arc): 2 on the flat face and 1 on the ball, and 1
    /// on the flat face at 45 degrees to it, to where that line meets the ball (brep-bench's
    /// chamfer/hemisphere-rim-two-distances and -distance-1-angle-45, OCCT's volumes).
    #[test]
    fn hemisphere_rim_chamfered_by_chords_and_at_an_angle() {
        let mut model = Model::new();
        let hemisphere = crate::primitives::Sphere::new(5.0).with_latitudes(0.0, PI / 2.0).build(&mut model).unwrap();
        let rim = edges_at(&model, hemisphere, 0.0);
        let flat = model.unique_subshapes(hemisphere, NodeKind::Face).into_iter().find(|&f| matches!(model.surface(f), Some(Surface::Plane(_)))).unwrap();
        let two = chamfer_edges(&mut model, hemisphere, &[ChamferedEdge { edge: rim[0], size: ChamferSize::Distances(2.0, 1.0), face: Some(flat) }]).unwrap();
        check_volume(&model, two, 234.39614467902140);
        let angled = chamfer_edges(&mut model, hemisphere, &[ChamferedEdge { edge: rim[0], size: ChamferSize::DistanceAngle(1.0, PI / 4.0), face: Some(flat) }]).unwrap();
        check_volume(&model, angled, 248.05368192979512);
    }

    #[test]
    fn chamfered_edge_between_bspline_faces() {
        // A unit cube made of B-spline faces: chamfered section by section, the same prisms
        // cut away as from the cube of planes.
        let mut model = Model::new();
        let planes = Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
        let cube = crate::convert::to_nurbs(&mut model, planes).unwrap();
        let top = edges_at(&model, cube, 1.0);
        let d = 0.1;
        let one = chamfer(&mut model, cube, &top[..1], d).unwrap();
        check_volume(&model, one, 1.0 - d * d / 2.0);
        assert_eq!(model.unique_subshapes(one, NodeKind::Face).len(), 7);
        // 0.2 along the top face, 0.1 down the side; and 0.1 along the top at 45 degrees.
        let top_face = model
            .unique_subshapes(cube, NodeKind::Face)
            .into_iter()
            .find(|&f| model.unique_subshapes(f, NodeKind::Vertex).iter().all(|&v| (model.point(v).z - 1.0).abs() < 1e-9))
            .unwrap();
        let lopsided = chamfer_edges(&mut model, cube, &[ChamferedEdge { edge: top[0], size: ChamferSize::Distances(0.2, 0.1), face: Some(top_face) }]).unwrap();
        check_volume(&model, lopsided, 1.0 - 0.2 * 0.1 / 2.0);
        let angled = chamfer_edges(&mut model, cube, &[ChamferedEdge { edge: top[0], size: ChamferSize::DistanceAngle(0.1, PI / 4.0), face: Some(top_face) }]).unwrap();
        check_volume(&model, angled, 1.0 - d * d / 2.0);
    }

    #[test]
    fn chamfer_joined_across_a_split_face() {
        // A cube of B-spline faces whose top is split in two across the edge along y = 0:
        // that edge in two halves between the front and each half of the top, chamfered as
        // one (the halves' chamfers joined where the top's halves meet).
        let mut model = Model::new();
        let planes = Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
        let cube = crate::convert::to_nurbs(&mut model, planes).unwrap();
        let top = model
            .unique_subshapes(cube, NodeKind::Face)
            .into_iter()
            .find(|&f| model.unique_subshapes(f, NodeKind::Vertex).iter().all(|&v| (model.point(v).z - 1.0).abs() < 1e-9))
            .unwrap();
        let surface = model.surface(top).unwrap().clone();
        let (u0, u1, v0, v1) = model.face_uv_bounds(top);
        // (Across x = 0.5, whichever parameter runs along x.)
        let along_u = (surface.point(u1, v0).x - surface.point(u0, v0).x).abs() > 0.5;
        let cut = if along_u { crate::divide::Cut::iso(&surface, true, 0.5 * (u0 + u1), v0, v1) } else { crate::divide::Cut::iso(&surface, false, 0.5 * (v0 + v1), u0, u1) };
        assert_eq!(crate::divide::divide_face(&mut model, top, &[cut]).unwrap().len(), 2);
        let front: Vec<Shape> = edges_at(&model, cube, 1.0)
            .into_iter()
            .filter(|&e| {
                let (p, q) = model.edge_vertices(e);
                model.point(p).y.abs() < 1e-9 && model.point(q).y.abs() < 1e-9
            })
            .collect();
        assert_eq!(front.len(), 2);
        let d = 0.1;
        let chamfered = chamfer(&mut model, cube, &front[..1], d).unwrap();
        check_volume(&model, chamfered, 1.0 - d * d / 2.0);
    }

    /// A block 60 x 40 x 10 with a column 10 x 40 x 30 standing on it (at its end, in its
    /// middle) or a post 10 x 10 x 30, every edge chamfered 3: where the column's convex
    /// edges meet the concave one at its foot, each chamfer ends 3 along its edge and one
    /// plane through the four ends closes the corner (OCCT's volumes and faces).
    #[test]
    fn chamfers_meeting_convex_and_concave_are_capped() {
        for ((c0, c1), occt, faces) in [
            (((0.0, 0.0, 0.0), (10.0, 40.0, 30.0)), 29858.0, 38),
            (((25.0, 0.0, 0.0), (35.0, 40.0, 30.0)), 29912.0, 50),
            (((25.0, 15.0, 0.0), (35.0, 25.0, 30.0)), 23840.0, 51),
        ] {
            let mut model = Model::new();
            let block = Cuboid::from_corners(Point::ORIGIN, Point::new(60.0, 40.0, 10.0)).build(&mut model).unwrap();
            let column = Cuboid::from_corners(Point::new(c0.0, c0.1, c0.2), Point::new(c1.0, c1.1, c1.2)).build(&mut model).unwrap();
            let body = boolean::union(&mut model, block, column).unwrap();
            let edges = model.unique_subshapes(body, NodeKind::Edge);
            let bevelled = chamfer(&mut model, body, &edges, 3.0).unwrap();
            let report = validity::check(&model, bevelled);
            assert!(report.problems.is_empty(), "{report:?}");
            let v = properties::volume(&model, bevelled).mass;
            assert!((v - occt).abs() < 1e-6 * occt, "{v} vs {occt}");
            assert_eq!(model.unique_subshapes(bevelled, NodeKind::Face).len(), faces);
        }
    }

    /// The bar across the disc and across the ring below, their tops' edges chamfered 1:
    /// where the bar's straight chamfers meet the circular ones at corners turning inward, the
    /// chamfers run on until their faces cross (OCCT's volumes and areas), not each square at
    /// the corner with a triangle of the wall left standing between them; OCCT's faces too.
    #[test]
    fn straight_and_circular_chamfers_meet_where_they_cross() {
        use crate::primitives::Cylinder;
        for (ring, occt_volume, occt_area, occt_faces) in [(false, 1592.84695, 1943.63203, 18), (true, 1242.00974, 2183.20399, 26)] {
            let mut model = Model::new();
            let bar = Cuboid::from_corners(Point::new(-37.5, -1.5, 0.0), Point::new(37.5, 1.5, 2.0)).build(&mut model).unwrap();
            let round = if ring {
                let outer = Cylinder::new(30.0, 2.0).build(&mut model).unwrap();
                let inner = Cylinder::new(27.0, 2.0).build(&mut model).unwrap();
                boolean::difference(&mut model, outer, inner).unwrap()
            } else {
                Cylinder::new(15.0, 2.0).build(&mut model).unwrap()
            };
            let body = boolean::union(&mut model, bar, round).unwrap();
            // (The tops one face, as CadQuery's union leaves them, cleaned.)
            let body = crate::unify::unify_same_domain(&mut model, body).unwrap();
            let top: Vec<Shape> = model
                .unique_subshapes(body, NodeKind::Edge)
                .into_iter()
                .filter(|&e| {
                    let (a, b) = model.edge_vertices(e);
                    model.point(a).z > 1.9 && model.point(b).z > 1.9
                })
                .collect();
            let bevelled = chamfer(&mut model, body, &top, 1.0).unwrap();
            let report = validity::check(&model, bevelled);
            assert!(report.problems.is_empty(), "{report:?}");
            let (v, a) = (properties::volume(&model, bevelled).mass, properties::area(&model, bevelled).mass);
            assert!((v - occt_volume).abs() < 1e-4, "{v} vs {occt_volume}");
            assert!((a - occt_area).abs() < 1e-4, "{a} vs {occt_area}");
            // (The chamfer faces one each, the pieces the tools cut them in merged.)
            assert_eq!(model.unique_subshapes(bevelled, NodeKind::Face).len(), occt_faces);
        }
    }

    /// A bar 75 x 3 x 2 across a disc of radius 15, then across a ring 27 to 30, both 2
    /// thick: their tops' edges rounded (R 1). Where the bar's straight fillets meet the
    /// disc's and the ring's circular ones, at corners turning inward, the fillets run on
    /// until they cross (OCCT's values), not each square at the corner.
    #[test]
    fn straight_and_circular_fillets_meet_where_they_cross() {
        use crate::primitives::Cylinder;
        for (ring, occt_volume, occt_area) in [(false, 1644.73194, 1973.42143), (true, 1382.84280, 2258.85459)] {
            let mut model = Model::new();
            let bar = Cuboid::from_corners(Point::new(-37.5, -1.5, 0.0), Point::new(37.5, 1.5, 2.0)).build(&mut model).unwrap();
            let round = if ring {
                let outer = Cylinder::new(30.0, 2.0).build(&mut model).unwrap();
                let inner = Cylinder::new(27.0, 2.0).build(&mut model).unwrap();
                boolean::difference(&mut model, outer, inner).unwrap()
            } else {
                Cylinder::new(15.0, 2.0).build(&mut model).unwrap()
            };
            let body = boolean::union(&mut model, bar, round).unwrap();
            let body = crate::unify::unify_same_domain(&mut model, body).unwrap();
            let top: Vec<Shape> = model
                .unique_subshapes(body, NodeKind::Edge)
                .into_iter()
                .filter(|&e| {
                    let (a, b) = model.edge_vertices(e);
                    (model.point(a).z - 2.0).abs() < 1e-9 && (model.point(b).z - 2.0).abs() < 1e-9 && !smooth(&model, body, e)
                })
                .collect();
            let rounded = fillet(&mut model, body, &top, 1.0).unwrap();
            let report = validity::check(&model, rounded);
            assert!(report.problems.is_empty(), "{report:?}");
            let v = properties::volume(&model, rounded).mass;
            assert!((v - occt_volume).abs() < 1e-6 * v, "{v} vs {occt_volume}");
            let a = properties::area(&model, rounded).mass;
            assert!((a - occt_area).abs() < 1e-6 * a, "{a} vs {occt_area}");
        }
    }

    /// A 100 x 60 x 10 plate with two holes of radius 10 through it, side by side, touching
    /// along a line: its vertical edges rounded (R 5), that line among them, where the
    /// holes' walls pinch the plate to nothing, is left as it is (OCCT's values), not refused
    /// as an edge of four faces.
    #[test]
    fn a_pinch_between_holes_is_left_unrounded() {
        use crate::primitives::Cylinder;
        let mut model = Model::new();
        let mut body = Cuboid::from_corners(Point::new(-50.0, -30.0, -5.0), Point::new(50.0, 30.0, 5.0)).build(&mut model).unwrap();
        for y in [10.0, -10.0] {
            let hole = Cylinder::new(10.0, 20.0).with_frame(Frame::from_z(Point::new(20.0, y, -10.0), Direction::Z)).build(&mut model).unwrap();
            body = boolean::difference(&mut model, body, hole).unwrap();
        }
        let vertical: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| matches!(model.edge_curve(e), Some((Curve::Line(l), ..)) if Vector::from(l.direction).cross(Vector::new(0.0, 0.0, 1.0)).length() < 1e-9))
            .collect();
        let rounded = fillet(&mut model, body, &vertical, 5.0).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 53502.21286).abs() < 1e-7 * v, "{v}");
        let a = properties::area(&model, rounded).mass;
        assert!((a - 15071.23890).abs() < 1e-7 * a, "{a}");
    }

    /// A 30 x 30 x 10 block with a 10 x 16 pocket 6 deep: its floor's edges and its
    /// sides' corners rounded (R 2, added material): at each floor corner three fillets meet
    /// in an eighth of a sphere (OCCT's values).
    #[test]
    fn a_pockets_floor_corners_rounded_in_eighths_of_a_sphere() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-15.0, -15.0, -5.0), Point::new(15.0, 15.0, 5.0)).build(&mut model).unwrap();
        let pocket = Cuboid::from_corners(Point::new(-5.0, -8.0, -1.0), Point::new(5.0, 8.0, 6.0)).build(&mut model).unwrap();
        let body = boolean::difference(&mut model, block, pocket).unwrap();
        let inner: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                [model.point(a), model.point(b)].iter().all(|p| p.x.abs() <= 5.0 + 1e-9 && p.y.abs() <= 8.0 + 1e-9) && model.point(a).z.min(model.point(b).z) < 4.9
            })
            .collect();
        assert_eq!(inner.len(), 8);
        let rounded = fillet(&mut model, body, &inner, 2.0).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 8099.88202).abs() < 1e-7 * v, "{v}");
        let a = properties::area(&model, rounded).mass;
        assert!((a - 3247.92919).abs() < 1e-7 * a, "{a}");
    }

    /// The same pocket's three edges at the 135 degree corner (the floor's two and the
    /// walls' upright one) rounded R 2 at once: the corner filled where no ball reaches,
    /// but not past the ball's centre along the edges set aslant, where the ball rolling
    /// away along each edge passes.
    #[test]
    fn a_slanting_corner_is_filled_only_where_no_ball_reaches() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-20.0, -20.0, 0.0), Point::new(20.0, 20.0, 10.0)).build(&mut model).unwrap();
        let outline = [(-10.0, -10.0), (5.0, -10.0), (5.0, 2.0), (-1.0, 8.0), (-10.0, 8.0)].map(|(x, y)| Point::new(x, y, 4.0));
        let sides: Vec<Shape> = (0..5).map(|i| make::edge_between(&mut model, outline[i], outline[(i + 1) % 5]).unwrap()).collect();
        let wire = make::wire(&mut model, &sides).unwrap();
        let face = make::planar_face(&mut model, wire).unwrap();
        let pocket = sweep::extrude(&mut model, face, Vector::new(0.0, 0.0, 10.0)).unwrap().shape;
        let body = boolean::difference(&mut model, block, pocket).unwrap();
        let corner = Point::new(5.0, 2.0, 4.0);
        let edges: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                model.point(a).distance(corner) < 1e-9 || model.point(b).distance(corner) < 1e-9
            })
            .collect();
        assert_eq!(edges.len(), 3);
        let rounded = fillet(&mut model, body, &edges, 2.0).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        // The ball in the corner (2 from the wall x = 5, the floor and the wall x + y = 7),
        // rolled on along each edge: nothing of the solid within it.
        let center = Point::new(3.0, 7.0 - 3.0 - 2.0 * 2f64.sqrt(), 6.0);
        let along = [Vector::new(0.0, -1.0, 0.0), Vector::new(-1.0, 1.0, 0.0).normalized(), Vector::new(0.0, 0.0, 1.0)];
        for d in along {
            for s in [0.25, 0.5, 1.0, 2.0] {
                for k in 0..26 {
                    let (i, j, l) = (k % 3, (k / 3) % 3, k / 9);
                    let offset = Vector::new(i as f64 - 1.0, j as f64 - 1.0, l as f64 - 1.0);
                    if offset.length() == 0.0 {
                        continue;
                    }
                    let p = center + d * s + offset.normalized() * 1.95;
                    let at = boolean::classify_point(&model, rounded, p).unwrap();
                    assert!(matches!(at, boolean::PointLocation::Outside), "{p:?} along {d:?} is {at:?}");
                }
            }
        }
    }

    /// A 40 x 40 x 10 block with a pocket 6 deep, one wall of which turns 135 degrees
    /// inward into the next: the floor's edge along the first rounded (R 2, added
    /// material), the fillet runs on past the wall's end under the leaning one until it
    /// meets it (OCCT's values), not square at the end.
    #[test]
    fn a_floor_fillet_runs_on_to_a_wall_leaning_over_its_end() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-20.0, -20.0, 0.0), Point::new(20.0, 20.0, 10.0)).build(&mut model).unwrap();
        let outline = [(-10.0, -10.0), (5.0, -10.0), (5.0, 2.0), (-1.0, 8.0), (-10.0, 8.0)].map(|(x, y)| Point::new(x, y, 4.0));
        let sides: Vec<Shape> = (0..5).map(|i| make::edge_between(&mut model, outline[i], outline[(i + 1) % 5]).unwrap()).collect();
        let wire = make::wire(&mut model, &sides).unwrap();
        let face = make::planar_face(&mut model, wire).unwrap();
        let pocket = sweep::extrude(&mut model, face, Vector::new(0.0, 0.0, 10.0)).unwrap().shape;
        let body = boolean::difference(&mut model, block, pocket).unwrap();
        let floor = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                (p.x - 5.0).abs() < 1e-9 && (q.x - 5.0).abs() < 1e-9 && (p.z - 4.0).abs() < 1e-9 && (q.z - 4.0).abs() < 1e-9
            })
            .unwrap();
        let rounded = fillet(&mut model, body, &[floor], 2.0).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 14498.68439).abs() < 1e-7 * v, "{v}");
        let a = properties::area(&model, rounded).mass;
        assert!((a - 5162.82159).abs() < 1e-7 * a, "{a}");
        assert_eq!(model.unique_subshapes(rounded, NodeKind::Face).len(), 13);
    }

    /// A 30 x 30 x 10 block with a 10 x 16 pocket 4 deep in its top: the rim's long edge
    /// rounded (R 1), then a short edge meeting it at the pocket's corner, on its own. The
    /// two fillets meet as when both are rounded at once, not the later running square into
    /// the earlier's cylinder. Of radius 1 the ball swings round the pocket's upright edge
    /// in a horn torus: OCCT's values (its fillet of one then the other meets them in a
    /// mitre) with the corner's `(1 − π/4)(5/3 − π/2)` of volume the torus keeps, and its
    /// area, `(π/2)(π/2 − 1)`, for the mitre's two cylinder pieces, `π/2 − 1` each, and the
    /// `1 − π/4` the top keeps. Of radius 0.99 the later meets it in a mitre (OCCT's values).
    #[test]
    fn a_fillet_meets_one_made_before_at_a_pockets_corner() {
        let k = 1.0 - PI / 4.0;
        let (swing, swing_area) = (k * (5.0 / 3.0 - PI / 2.0), (2.0 - PI / 2.0) * (PI / 2.0 - 1.0) - k);
        for (radius, want_volume, want_area, faces) in [(1.0, 8354.32448 + swing, 3197.41150 - swing_area, Some(14)), (0.99, 8354.39425, 3197.47451, None)] {
            let mut model = Model::new();
            let block = Cuboid::from_corners(Point::new(-15.0, -15.0, -5.0), Point::new(15.0, 15.0, 5.0)).build(&mut model).unwrap();
            let pocket = Cuboid::from_corners(Point::new(-5.0, -8.0, 1.0), Point::new(5.0, 8.0, 6.0)).build(&mut model).unwrap();
            let body = boolean::difference(&mut model, block, pocket).unwrap();
            let rim = |model: &Model, shape: Shape, at: Point| {
                model.unique_subshapes(shape, NodeKind::Edge).into_iter().find(|&e| {
                    let (a, b) = model.edge_vertices(e);
                    (model.point(a) + (model.point(b) - model.point(a)) * 0.5).distance(at) < 1e-9
                })
            };
            let long = rim(&model, body, Point::new(0.0, 8.0, 5.0)).unwrap();
            // (Cleaned, as CadQuery's fillet cleans what it makes.)
            let rounded = fillet(&mut model, body, &[long], 1.0).unwrap();
            let rounded = crate::unify::unify_same_domain(&mut model, rounded).unwrap();
            assert!((properties::volume(&model, rounded).mass - 8357.85398).abs() < 1e-5);
            // (The short edge now runs on under the first fillet's end, to its far side.)
            let short = rim(&model, rounded, Point::new(5.0, 0.5, 5.0)).unwrap();
            let both = fillet(&mut model, rounded, &[short], radius).unwrap();
            let report = validity::check(&model, both);
            assert!(report.problems.is_empty(), "{report:?}");
            let v = properties::volume(&model, both).mass;
            assert!((v - want_volume).abs() < 1e-7 * v, "{v}");
            let a = properties::area(&model, both).mass;
            assert!((a - want_area).abs() < 1e-5 * a, "{a}");
            if let Some(faces) = faces {
                assert_eq!(model.unique_subshapes(both, NodeKind::Face).len(), faces);
            }
        }
    }

    /// A 28 x 70 x 24 block with a slab 4 wider each side along its top, the slab's
    /// underside edges chamfered 3: a side edge of the block, rounded R 2, runs up into the
    /// chamfer's face above it and ends on it (OCCT's values), not square under it. The
    /// chamfer's end, square to its edge and flush with the block's side, is one face with
    /// that side.
    #[test]
    fn a_fillet_ends_on_the_chamfer_overhanging_it() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-14.0, -35.0, -12.0), Point::new(14.0, 35.0, 12.0)).build(&mut model).unwrap();
        let slab = Cuboid::from_corners(Point::new(-18.0, -35.0, 6.0), Point::new(18.0, 35.0, 12.0)).build(&mut model).unwrap();
        let body = boolean::union(&mut model, block, slab).unwrap();
        let ends = |model: &Model, e: Shape| {
            let (a, b) = model.edge_vertices(e);
            (model.point(a), model.point(b))
        };
        let under: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = ends(&model, e);
                (p.z - 6.0).abs() < 1e-9 && (q.z - 6.0).abs() < 1e-9 && (p.x.abs().max(q.x.abs()) - 18.0).abs() < 1e-9
            })
            .collect();
        assert_eq!(under.len(), 6);
        let bevelled = chamfer(&mut model, body, &under, 3.0).unwrap();
        assert!((properties::volume(&model, bevelled).mass - 49734.0).abs() < 1e-6);
        assert_eq!(model.unique_subshapes(bevelled, NodeKind::Face).len(), 16);
        let side: Vec<Shape> = model
            .unique_subshapes(bevelled, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = ends(&model, e);
                [p, q].iter().all(|r| (r.x - 14.0).abs() < 1e-9 && (r.y - 35.0).abs() < 1e-9)
            })
            .collect();
        assert_eq!(side.len(), 1);
        let rounded = fillet(&mut model, bevelled, &side, 2.0).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 49716.35703).abs() < 1e-6 * v, "{v}");
        let a = properties::area(&model, rounded).mass;
        assert!((a - 9550.98610).abs() < 1e-6 * a, "{a}");
        // (The chamfer's plane carried on over the fillet's end a face of its own, as OCCT
        // leaves it.)
        assert_eq!(model.unique_subshapes(rounded, NodeKind::Face).len(), 18);
    }

    #[test]
    fn chamfered_box_corner() {
        // Three edges at a corner of a unit cube: three chamfer faces, and the corner closed
        // by a triangle on x + y + z = 2d (as OCCT closes it).
        let mut model = Model::new();
        let cube = Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
        let at_origin: Vec<Shape> = model
            .unique_subshapes(cube, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = model.edge_vertices(e);
                model.point(p).distance(Point::ORIGIN) < 1e-12 || model.point(q).distance(Point::ORIGIN) < 1e-12
            })
            .collect();
        assert_eq!(at_origin.len(), 3);
        let d = 0.1;
        let bevelled = chamfer(&mut model, cube, &at_origin, d).unwrap();
        assert_eq!(model.unique_subshapes(bevelled, NodeKind::Face).len(), 6 + 3 + 1);
        let report = validity::check(&model, bevelled);
        assert!(report.problems.is_empty(), "{report:?}");
        let corner_face = model
            .unique_subshapes(bevelled, NodeKind::Face)
            .into_iter()
            .find(|&f| model.unique_subshapes(f, NodeKind::Vertex).iter().all(|&v| {
                let p = model.point(v);
                (p.x + p.y + p.z - 2.0 * d).abs() < 1e-9
            }))
            .expect("the corner triangle");
        let area = properties::area(&model, corner_face).mass;
        // An equilateral triangle of side d√2.
        assert!((area - 3f64.sqrt() / 4.0 * 2.0 * d * d).abs() < 1e-12, "{area}");
    }

    #[test]
    fn chamfered_octahedron_corners_are_closed_by_squares() {
        // The octahedron |x| + |y| + |z| <= 10, all twelve edges chamfered at once by √6 (the
        // planes |x| + |y| <= 8 and the like): four chamfers meet at each corner, their
        // meeting points on one plane, and a square closes it (|x| <= 6 and the like), not a
        // mitre to a point.
        let mut model = Model::new();
        let a = 10.0;
        let tips = [Point::new(a, 0.0, 0.0), Point::new(-a, 0.0, 0.0), Point::new(0.0, a, 0.0), Point::new(0.0, -a, 0.0), Point::new(0.0, 0.0, a), Point::new(0.0, 0.0, -a)];
        let octahedron = convex_solid(&mut model, &tips).unwrap().unwrap();
        let edges = model.unique_subshapes(octahedron, NodeKind::Edge);
        assert_eq!(edges.len(), 12);
        let bevelled = chamfer(&mut model, octahedron, &edges, 6f64.sqrt()).unwrap();
        let report = validity::check(&model, bevelled);
        assert!(report.problems.is_empty(), "{report:?}");
        assert_eq!(model.unique_subshapes(bevelled, NodeKind::Face).len(), 8 + 12 + 6);
        let volume = properties::volume(&model, bevelled).mass;
        assert!((volume - 2752.0 / 3.0).abs() < 1e-9, "{volume}");
        let area = properties::area(&model, bevelled).mass;
        let expected = 64.0 * 3f64.sqrt() + 192.0 * 2f64.sqrt() + 96.0;
        assert!((area - expected).abs() < 1e-9, "{area}");
    }

    /// `points`' convex hull with every edge rounded by `radius`: the result, checked sound,
    /// with its volume, area and the centres of its spherical faces.
    fn hull_rounded(points: &[Point], radius: f64) -> (f64, f64, Vec<Point>) {
        let mut model = Model::new();
        let solid = convex_solid(&mut model, points).unwrap().unwrap();
        let edges = model.unique_subshapes(solid, NodeKind::Edge);
        let rounded = fillet(&mut model, solid, &edges, radius).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let spheres = model
            .unique_subshapes(rounded, NodeKind::Face)
            .into_iter()
            .filter_map(|f| match model.face_surface(crate::topology::FaceId::try_from(f.node).unwrap()) {
                Some(Surface::Sphere(s)) => Some(s.frame().origin()),
                _ => None,
            })
            .collect();
        (properties::volume(&model, rounded).mass, properties::area(&model, rounded).mass, spheres)
    }

    #[test]
    fn rounded_octahedron_corners_are_patches_of_the_ball_touching_four_faces() {
        // The octahedron |x| + |y| + |z| <= 10, all twelve edges rounded by 2: four rounds
        // meet at each corner, and the octahedron having an inscribed sphere, the planes 2
        // inside the four faces there meet in one point (at (10, 0, 0), (10 - 2√3, 0, 0)).
        // The ball about it closes the corner, the rounds running into it: the solid is the
        // octahedron shrunk by 2 grown by 2, its volume and area Steiner's.
        let a = 10.0;
        let tips = [Point::new(a, 0.0, 0.0), Point::new(-a, 0.0, 0.0), Point::new(0.0, a, 0.0), Point::new(0.0, -a, 0.0), Point::new(0.0, 0.0, a), Point::new(0.0, 0.0, -a)];
        let (volume, area, spheres) = hull_rounded(&tips, 2.0);
        let s = a - 2.0 * 3f64.sqrt();
        let turn = 2f64.sqrt() * (1.0f64 / 3.0).acos();
        let expected_volume = 4.0 / 3.0 * s.powi(3) + 8.0 * 3f64.sqrt() * s * s + 24.0 * turn * s + 32.0 * PI / 3.0;
        let expected_area = 4.0 * 3f64.sqrt() * s * s + 24.0 * turn * s + 16.0 * PI;
        assert!((volume - expected_volume).abs() < 1e-6, "{volume} {expected_volume}");
        assert!((area - expected_area).abs() < 1e-6, "{area} {expected_area}");
        assert_eq!(spheres.len(), 6);
        for tip in tips {
            let centre = Point::ORIGIN + (tip - Point::ORIGIN) * (s / a);
            assert!(spheres.iter().any(|c| c.distance(centre) < 1e-9), "{spheres:?}");
        }
    }

    #[test]
    fn rounded_square_pyramid_apex_is_a_patch_of_the_ball_touching_four_faces() {
        // The pyramid on the square (±10, ±10, 0) with its apex at (0, 0, 12), all eight edges
        // rounded by 1.5. Its five faces touch one sphere, about (0, 0, ρ), ρ = 120/(10 +
        // √244), so the solid is the pyramid shrunk towards that centre by (ρ - 1.5)/ρ grown
        // by 1.5: at the apex as at the base's corners a patch of the ball touching the faces
        // there, the four at the apex too. Steiner's volume and area: from the shrunk
        // pyramid's volume, area, and its edges' lengths times half the angles they turn by.
        let (h, r) = (12.0, 1.5);
        let rho = 10.0 * h / (10.0 + (h * h + 100.0f64).sqrt());
        let k = (rho - r) / rho;
        // The shrunk pyramid: half its base's side, its height, its sides' slant height.
        let (b, top) = (10.0 * k, h * k);
        let slant = (b * b + top * top).sqrt();
        let (side_x, side_y) = (Vector::new(top, 0.0, b) * (1.0 / slant), Vector::new(0.0, top, b) * (1.0 / slant));
        let base_turn = PI - (top / b).atan();
        let mean = 4.0 * 2.0 * b * base_turn / 2.0 + 4.0 * (2.0 * b * b + top * top).sqrt() * side_x.angle(side_y) / 2.0;
        let shrunk_volume = 4.0 * b * b * top / 3.0;
        let shrunk_area = 4.0 * b * b + 4.0 * b * slant;
        let expected_volume = shrunk_volume + shrunk_area * r + mean * r * r + 4.0 / 3.0 * PI * r.powi(3);
        let expected_area = shrunk_area + 2.0 * mean * r + 4.0 * PI * r * r;
        let base = [(10.0, 10.0), (-10.0, 10.0), (-10.0, -10.0), (10.0, -10.0)].map(|(x, y)| Point::new(x, y, 0.0));
        let (volume, area, spheres) = hull_rounded(&[base[0], base[1], base[2], base[3], Point::new(0.0, 0.0, h)], r);
        assert!((volume - expected_volume).abs() < 1e-6, "{volume} {expected_volume}");
        assert!((area - expected_area).abs() < 1e-6, "{area} {expected_area}");
        assert_eq!(spheres.len(), 5);
        let centre = Point::new(0.0, 0.0, rho + (h - rho) * k);
        assert!(spheres.iter().any(|c| c.distance(centre) < 1e-9), "{spheres:?}");
    }

    #[test]
    fn rounded_rectangular_pyramid_apex_has_no_ball_touching_its_four_faces() {
        // The pyramid on the rectangle (±10, ±6, 0) with its apex at (0, 0, 12), all edges
        // rounded by 1.5: no ball touches all four faces at the apex (the planes 1.5 inside
        // them are not concurrent), so its rounds are left meeting as they cut each other
        // there, as before; only the base's corners are patches of a ball.
        let base = [(10.0, 6.0), (-10.0, 6.0), (-10.0, -6.0), (10.0, -6.0)].map(|(x, y)| Point::new(x, y, 0.0));
        let (volume, _, spheres) = hull_rounded(&[base[0], base[1], base[2], base[3], Point::new(0.0, 0.0, 12.0)], 1.5);
        assert_eq!(spheres.len(), 4);
        assert!(spheres.iter().all(|c| c.z < 6.0), "{spheres:?}");
        assert!((volume - 851.4455480353461).abs() < 1e-6, "{volume}");
    }

    #[test]
    fn chamfered_cylinder_rim() {
        // The top rim of a unit cylinder: a cone; the revolved triangle (Pappus) cut away.
        let mut model = Model::new();
        let cylinder = crate::primitives::Cylinder::new(1.0, 1.0).build(&mut model).unwrap();
        let rim = edges_at(&model, cylinder, 1.0);
        let d = 0.1;
        let bevelled = chamfer(&mut model, cylinder, &rim, d).unwrap();
        check_volume(&model, bevelled, PI - TAU * (d * d / 2.0) * (1.0 - d / 3.0));
        assert_eq!(model.unique_subshapes(bevelled, NodeKind::Face).len(), 4);
    }

    /// A drafted block, its leaning side edges rounded, a hole through it: the top face's
    /// edges chamfered all at once (the rim's arcs between the top and the leaning
    /// cylinders, the hole's circle no part of a network) as the rim alone, less the hole's
    /// chamfer (Pappus: the triangle d²/2 round the axis at its centroid).
    #[test]
    fn chamfered_rim_and_hole_together() {
        let block = |model: &mut Model| -> Shape {
            let corners = [(-2.0, -1.5), (2.0, -1.5), (2.0, 1.5), (-2.0, 1.5)].map(|(x, y)| Point::new(x, y, 0.0));
            let edges: Vec<Shape> = (0..4).map(|i| make::edge_between(model, corners[i], corners[(i + 1) % 4]).unwrap()).collect();
            let wire = make::wire(model, &edges).unwrap();
            let face = make::planar_face(model, wire).unwrap();
            let drafted = sweep::extrude_drafted(model, face, Vector::new(0.0, 0.0, 2.0), 5f64.to_radians()).unwrap();
            let leaning: Vec<Shape> = model.unique_subshapes(drafted, NodeKind::Edge).into_iter().filter(|&e| {
                let (p, q) = model.edge_vertices(e);
                (model.point(p).z - model.point(q).z).abs() > 1.0
            }).collect();
            assert_eq!(leaning.len(), 4);
            let rounded = fillet(model, drafted, &leaning, 0.5).unwrap();
            let pin = crate::primitives::Cylinder::new(0.5, 4.0).build(model).unwrap().moved(&Transform::translation(Vector::new(0.0, 0.0, -1.0)));
            boolean::difference(model, rounded, pin).unwrap()
        };
        let d = 0.1;
        let mut model = Model::new();
        let holed = block(&mut model);
        let top = edges_at(&model, holed, 2.0);
        assert_eq!(top.len(), 9);
        let both = chamfer(&mut model, holed, &top, d).unwrap();
        assert!(validity::check(&model, both).is_valid());
        let rim: Vec<Shape> = top.iter().copied().filter(|&e| { let (a, b) = model.edge_vertices(e); a.node != b.node }).collect();
        let rim_only = chamfer(&mut model, holed, &rim, d).unwrap();
        let hole = std::f64::consts::TAU * (0.5 + d / 3.0) * d * d / 2.0;
        let (v, expected) = (properties::volume(&model, both).mass, properties::volume(&model, rim_only).mass - hole);
        assert!((v - expected).abs() <= 1e-6 * expected, "{v} against {expected}");
    }

    /// A drafted block, its leaning side edges rounded with radius 0.5, then its top rim with
    /// 0.5 too: along the corners' arcs the ball's centre stands on the leaning cylinders'
    /// axes, touching the top at one point (the fillet there a piece of a sphere, its contact
    /// with the top collapsed to a vertex), and the result is the limit of slightly smaller
    /// radii.
    #[test]
    fn drafted_rims_round_with_balls_as_wide_as_their_corners() {
        let rounded = |radius: f64| -> f64 {
            let mut model = Model::new();
            let corners = [(-2.0, -1.5), (2.0, -1.5), (2.0, 1.5), (-2.0, 1.5)].map(|(x, y)| Point::new(x, y, 0.0));
            let edges: Vec<Shape> = (0..4).map(|i| make::edge_between(&mut model, corners[i], corners[(i + 1) % 4]).unwrap()).collect();
            let wire = make::wire(&mut model, &edges).unwrap();
            let face = make::planar_face(&mut model, wire).unwrap();
            let drafted = sweep::extrude_drafted(&mut model, face, Vector::new(0.0, 0.0, 2.0), 5f64.to_radians()).unwrap();
            let leaning: Vec<Shape> = model.unique_subshapes(drafted, NodeKind::Edge).into_iter().filter(|&e| {
                let (p, q) = model.edge_vertices(e);
                (model.point(p).z - model.point(q).z).abs() > 1.0
            }).collect();
            let sides = fillet(&mut model, drafted, &leaning, 0.5).unwrap();
            let rim = edges_at(&model, sides, 2.0);
            assert_eq!(rim.len(), 8);
            let result = fillet(&mut model, sides, &rim, radius).unwrap();
            let report = validity::check(&model, result);
            assert!(report.is_valid(), "{report:?}");
            properties::volume(&model, result).mass
        };
        let (wide, a, b) = (rounded(0.5), rounded(0.499), rounded(0.498));
        // (On the line through the two smaller radii: each step of 0.001 takes about 0.0019.)
        let line = 2.0 * a - b;
        assert!((wide - line).abs() <= 1e-5, "{wide} against {line} ({a}, {b})");
    }

    /// A unit cube's top rim filleted while recording: each rim edge makes a fillet face,
    /// and the top face the face left of it (0.8 x 0.8 for a radius of 0.1).
    #[test]
    fn fillets_record_their_faces() {
        let mut model = Model::new();
        let cube = Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
        let rim = edges_at(&model, cube, 1.0);
        let top = model.explore(cube, NodeKind::Face).find(|&f| (properties::area(&model, f).center_of_mass.z - 1.0).abs() < 1e-9).unwrap();
        boolean::record_begin(&model);
        let rounded = fillet(&mut model, cube, &rim, 0.1).unwrap();
        let history = boolean::record_end(&model, rounded);
        for e in &rim {
            let made: Vec<_> = history.iter().filter(|(from, to)| *from == e.node && to.kind == NodeKind::Face).collect();
            assert!(!made.is_empty(), "nothing recorded from a rim edge");
        }
        let tops: Vec<_> = history.iter().filter(|(from, _)| *from == top.node).map(|&(_, to)| to).collect();
        assert_eq!(tops.len(), 1);
        let area = properties::area(&model, Shape::from(tops[0])).mass;
        assert!((area - 0.64).abs() < 1e-9, "{area}");
    }

    #[test]
    fn chamfered_concave_edge() {
        // The inner edge of an L-shaped solid: a prism of d²/2 added.
        let mut model = Model::new();
        let a = Cuboid::new(2.0, 1.0, 1.0).build(&mut model).unwrap();
        let b = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(1.0, 1.0, 2.0)).build(&mut model).unwrap();
        let l = boolean::union(&mut model, a, b).unwrap();
        let edge = edges_at(&model, l, 1.0)
            .into_iter()
            .find(|&e| {
                let (p, q) = model.edge_vertices(e);
                model.point(p).x == 1.0 && model.point(q).x == 1.0
            })
            .unwrap();
        let bevelled = chamfer(&mut model, l, &[edge], 0.25).unwrap();
        check_volume(&model, bevelled, 3.0 + 0.25 * 0.25 / 2.0);
    }

    /// The inner edge of an L-shaped block standing on a torus (R 216, r 60, its axis
    /// across the block) runs down into it: the fillet runs on into the torus and ends on it,
    /// as OCCT's, not square across at the edge's end. (The torus's seam passes through that
    /// end, two faces of one surface meeting there.) Volume from OCCT.
    #[test]
    fn a_concave_fillet_ends_on_the_torus_its_edge_runs_into() {
        use crate::math::{Direction, Frame};
        let mut model = Model::new();
        let a = Cuboid::from_corners(Point::new(-20.0, -20.0, 0.0), Point::new(0.0, 20.0, 40.0)).build(&mut model).unwrap();
        let b = Cuboid::from_corners(Point::new(0.0, -20.0, 0.0), Point::new(20.0, 0.0, 40.0)).build(&mut model).unwrap();
        let l = boolean::union(&mut model, a, b).unwrap();
        let torus = crate::primitives::Torus::new(216.0, 60.0).with_frame(Frame::new(Point::new(0.0, 0.0, 306.0), Direction::Y, Direction::X)).build(&mut model).unwrap();
        let block = boolean::intersection(&mut model, l, torus).unwrap();
        let edge = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (p, q) = model.edge_vertices(e);
                let (p, q) = (model.point(p), model.point(q));
                [p, q].iter().all(|p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9)
            })
            .unwrap();
        let rounded = fillet(&mut model, block, &[edge], 1.5).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 10357.056661).abs() < 1e-3, "{v}");
        // (The tool's piece of the torus one face with it again, framed otherwise as it is:
        // one torus face, the two either side of its seam one too.)
        let unified = crate::unify::unify_same_domain(&mut model, rounded).unwrap();
        let tori = model.unique_subshapes(unified, NodeKind::Face).into_iter().filter(|&f| matches!(model.surface(f), Some(Surface::Torus(_)))).count();
        assert_eq!(tori, 1);
        // (No face across the fillet where the edge ended, but the top's.)
        for face in model.unique_subshapes(rounded, NodeKind::Face) {
            if let Some(Surface::Plane(plane)) = model.surface(face) {
                let z = properties::area(&model, face).center_of_mass.z;
                assert!(Vector::from(plane.normal()).z.abs() < 1e-9 || (z - 40.0).abs() < 1e-9, "a plane across at {z}");
            }
        }
    }

    /// A rib's top rounded where it meets a wall, the corner of a beer mat holder: the
    /// concave edge between rib and wall, and the convex ones along the rib's top (a circle)
    /// and the wall's (a B-spline, between the wall and the torus over both). The concave
    /// fillet is made first and the convex ones run on round its end, as OCCT's: made at once,
    /// they left a piece of the rib's corner apart. Volume from OCCT (2861.94; staged so,
    /// the corner's patch differs by about 3).
    #[test]
    fn three_fillets_at_a_rib_top_meet_round_the_concave_ones_end() {
        let mut model = Model::new();
        let block = crate::io::brep::read(&mut model, &mut include_str!("tests/three_fillets_at_a_rib_top.brep").as_bytes()).unwrap();
        let corner = Point::new(-11.0, -54.0, 26.472339912237153);
        let edges: Vec<Shape> = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = model.edge_vertices(e);
                model.point(p).distance(corner) < 1e-6 || model.point(q).distance(corner) < 1e-6
            })
            .collect();
        assert_eq!(edges.len(), 3);
        let rounded = fillet(&mut model, block, &edges, 1.5).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        assert_eq!(model.explore(rounded, NodeKind::Solid).count(), 1);
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 2861.94).abs() < 5.0, "{v}");
    }

    /// A pocket's rim rounded along one wall up to the pocket's end walls: where the fillet
    /// ends, the end wall goes on up to it as one face (OCCT's 12 faces), not with the
    /// fillet's end beside it as a face of its own.
    #[test]
    fn a_pocket_rim_fillet_ends_on_its_end_walls_extended() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-30.0, -20.0, -10.0), Point::new(30.0, 20.0, 10.0)).build(&mut model).unwrap();
        let pocket = Cuboid::from_corners(Point::new(-15.0, -10.0, 0.0), Point::new(15.0, 10.0, 11.0)).build(&mut model).unwrap();
        let cut = boolean::difference(&mut model, block, pocket).unwrap();
        let rim = model
            .unique_subshapes(cut, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (p, q) = model.edge_vertices(e);
                let (p, q) = (model.point(p), model.point(q));
                p.y == 10.0 && q.y == 10.0 && p.z == 10.0 && q.z == 10.0
            })
            .unwrap();
        let rounded = fillet(&mut model, cut, &[rim], 1.0).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        assert_eq!(model.explore(rounded, NodeKind::Face).count(), 12);
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 41993.56194).abs() < 1e-4, "{v}");
    }

    /// An L bracket's inner corner rounded R 51.9 (its legs' inner depth 52), leaving a strip
    /// 0.1 wide of the horizontal leg's top: its front top edge rounded R 1.5 rolls across
    /// the strip onto the R 51.9 fillet beyond, the strip gone (OCCT's values and faces),
    /// not left with a flat beside a cylinder.
    #[test]
    fn a_fillet_rolls_across_a_strip_narrower_than_it_onto_the_fillet_beyond() {
        let mut model = Model::new();
        let horizontal = Cuboid::from_corners(Point::new(-7.5, -60.0, 0.0), Point::new(7.5, 0.0, 8.0)).build(&mut model).unwrap();
        let vertical = Cuboid::from_corners(Point::new(-7.5, -8.0, 0.0), Point::new(7.5, 0.0, 60.0)).build(&mut model).unwrap();
        let bracket = boolean::union(&mut model, horizontal, vertical).unwrap();
        let along = |model: &Model, s: Shape, y: f64, z: f64| {
            model
                .unique_subshapes(s, NodeKind::Edge)
                .into_iter()
                .find(|&e| {
                    let (p, q) = model.edge_vertices(e);
                    let (p, q) = (model.point(p), model.point(q));
                    (p.y - y).abs() < 1e-9 && (q.y - y).abs() < 1e-9 && (p.z - z).abs() < 1e-9 && (q.z - z).abs() < 1e-9
                })
                .unwrap()
        };
        let inner = along(&model, bracket, -8.0, 8.0);
        let filleted = fillet(&mut model, bracket, &[inner], 51.9).unwrap();
        let front = along(&model, filleted, -60.0, 8.0);
        let rounded = fillet(&mut model, filleted, &[front], 1.5).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        assert_eq!(model.explore(rounded, NodeKind::Face).count(), 9);
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 22103.84289).abs() < 1e-4, "{v}");
        let a = properties::area(&model, rounded).mass;
        assert!((a - 6203.65983).abs() < 1e-4, "{a}");
    }

    /// [`a_fillet_rolls_across_a_strip_narrower_than_it_onto_the_fillet_beyond`] with the
    /// horizontal leg's front corners rounded R 5 first: the front edge goes on into the
    /// corners' arcs, and on up the sides along the R 51.9 fillet, one chain whose ball
    /// rolls across the strip where it is there. OCCT's faces; its volume and area within
    /// 1e-5 (the fillet lofted through the ball's sections, OCCT's fitted).
    #[test]
    fn a_chain_rolls_across_a_strip_narrower_than_it_onto_the_fillet_beyond() {
        let mut model = Model::new();
        let horizontal = Cuboid::from_corners(Point::new(-7.5, -60.0, 0.0), Point::new(7.5, 0.0, 8.0)).build(&mut model).unwrap();
        let vertical = Cuboid::from_corners(Point::new(-7.5, -8.0, 0.0), Point::new(7.5, 0.0, 60.0)).build(&mut model).unwrap();
        let bracket = boolean::union(&mut model, horizontal, vertical).unwrap();
        let ends = |model: &Model, e: Shape| {
            let (p, q) = model.edge_vertices(e);
            (model.point(p), model.point(q))
        };
        let along = |model: &Model, s: Shape, y: f64, z: f64| {
            model
                .unique_subshapes(s, NodeKind::Edge)
                .into_iter()
                .find(|&e| {
                    let (p, q) = ends(model, e);
                    (p.y - y).abs() < 1e-9 && (q.y - y).abs() < 1e-9 && (p.z - z).abs() < 1e-9 && (q.z - z).abs() < 1e-9
                })
                .unwrap()
        };
        let inner = along(&model, bracket, -8.0, 8.0);
        let filleted = fillet(&mut model, bracket, &[inner], 51.9).unwrap();
        let corners: Vec<Shape> = model
            .unique_subshapes(filleted, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = ends(&model, e);
                [p, q].iter().all(|r| (r.x.abs() - 7.5).abs() < 1e-9 && (r.y + 60.0).abs() < 1e-9) && (p.z - q.z).abs() > 7.0
            })
            .collect();
        assert_eq!(corners.len(), 2);
        let cornered = fillet(&mut model, filleted, &corners, 5.0).unwrap();
        let front = along(&model, cornered, -60.0, 8.0);
        let rounded = fillet(&mut model, cornered, &[front], 1.5).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        assert_eq!(model.explore(rounded, NodeKind::Face).count(), 17);
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 21941.14570).abs() < 1e-5 * v, "{v}");
        let a = properties::area(&model, rounded).mass;
        assert!((a - 6045.64487).abs() < 1e-5 * a, "{a}");
    }

    /// A pocket's rim rounded R 1 along one wall, then R 0.99 along the next: that edge goes
    /// on past the first fillet's end along the short edge left there, whose wall narrows to
    /// nothing under the first fillet, the ball rolling over its rim. The chain rolls on as
    /// one, ending where its contacts meet, and not carried past its start into the pocket's
    /// other wall. OCCT's volume; its area within 1e-4 (OCCT clips a cylinder by the first
    /// fillet there, a little more area; kentron's before this left flats, 1.5e-4 over).
    #[test]
    fn a_rim_chain_rolls_over_where_its_wall_narrows_to_nothing() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-30.0, -20.0, -10.0), Point::new(30.0, 20.0, 10.0)).build(&mut model).unwrap();
        let pocket = Cuboid::from_corners(Point::new(-15.0, -10.0, 0.0), Point::new(15.0, 10.0, 11.0)).build(&mut model).unwrap();
        let cut = boolean::difference(&mut model, block, pocket).unwrap();
        let ends = |model: &Model, e: Shape| {
            let (p, q) = model.edge_vertices(e);
            (model.point(p), model.point(q))
        };
        let rim: Vec<Shape> = model
            .unique_subshapes(cut, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = ends(&model, e);
                p.y == 10.0 && q.y == 10.0 && p.z == 10.0 && q.z == 10.0
            })
            .collect();
        let first = fillet(&mut model, cut, &rim, 1.0).unwrap();
        let side: Vec<Shape> = model
            .unique_subshapes(first, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = ends(&model, e);
                [p, q].iter().all(|r| (r.x + 15.0).abs() < 1e-9 && (r.z - 10.0).abs() < 1e-9)
            })
            .collect();
        assert_eq!(side.len(), 2);
        let rounded = fillet(&mut model, first, &side, 0.99).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 41989.26089).abs() < 1e-6 * v, "{v}");
        let a = properties::area(&model, rounded).mass;
        assert!((a - 9779.19079).abs() < 1e-4 * a, "{a}");
    }

    /// As above, the next wall's rim alone given (its edge only, not the short one past the
    /// first fillet's end): the first fillet is made again with it, the two meeting at the
    /// pocket's corner. With radii unequal (1 and 0.99) their surfaces cross off the corner's
    /// bisector plane; cut back to that plane, the tools left a sliver of it between them
    /// (area 0.006). They meet where their surfaces cross, as OCCT's do: its volume and area.
    #[test]
    fn rim_fillets_of_unequal_radii_meet_where_their_surfaces_cross() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-30.0, -20.0, -10.0), Point::new(30.0, 20.0, 10.0)).build(&mut model).unwrap();
        let pocket = Cuboid::from_corners(Point::new(-15.0, -10.0, 0.0), Point::new(15.0, 10.0, 11.0)).build(&mut model).unwrap();
        let cut = boolean::difference(&mut model, block, pocket).unwrap();
        let ends = |model: &Model, e: Shape| {
            let (p, q) = model.edge_vertices(e);
            (model.point(p), model.point(q))
        };
        let rim: Vec<Shape> = model
            .unique_subshapes(cut, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = ends(&model, e);
                p.y == 10.0 && q.y == 10.0 && p.z == 10.0 && q.z == 10.0
            })
            .collect();
        let first = fillet(&mut model, cut, &rim, 1.0).unwrap();
        let side: Vec<Shape> = model
            .unique_subshapes(first, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (p, q) = ends(&model, e);
                [p, q].iter().all(|r| (r.x + 15.0).abs() < 1e-9 && (r.z - 10.0).abs() < 1e-9) && p.distance(q) > 5.0
            })
            .collect();
        assert_eq!(side.len(), 1);
        let rounded = fillet(&mut model, first, &side, 0.99).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 41989.26089).abs() < 1e-6 * v, "{v}");
        let a = properties::area(&model, rounded).mass;
        assert!((a - 9779.19079).abs() < 1e-8 * a, "{a}");
        let least = model.unique_subshapes(rounded, NodeKind::Face).iter().map(|&f| properties::area(&model, f).mass).fold(f64::INFINITY, f64::min);
        assert!(least > 0.01, "a face of {least}");
    }

    /// A 30 x 20 pocket 10 deep, its rim rounded R 1, its floor's two short edges R 2, then a
    /// long one R 2: the rounding runs on round the short ones' ends and up the corners. Its
    /// tool's sections there, closed far out along the rays, came back on one another (the
    /// tool folding through itself and its union left open, the fillet run on over the
    /// solid); closed at the edge they run on. The rim's ball swings round the pocket's
    /// upright edges (a horn torus at each corner, `(1 − π/4)(5/3 − π/2)` more than a mitre
    /// keeps: the rim alone is exact), and the run up a corner goes on past the torus's apex,
    /// where the upright edge ends, between the rim's two cylinders up to the ball sitting in
    /// the torus: [`ROLLED_PAST_A_SQUARE_APEX`] more at each corner than stopping at the apex
    /// (the volume a voxel closing of the solid before the last fillet finds kentron's result
    /// differs from by no voxel near the corner at h 0.03). (On OCCT's mitred rim, whose
    /// fillets meet in a valley the rounding runs on along, OCCT gives 42052.09372.)
    #[test]
    fn a_floor_fillet_runs_up_the_corners_of_a_rounded_rim() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-30.0, -20.0, -10.0), Point::new(30.0, 20.0, 10.0)).build(&mut model).unwrap();
        let pocket = Cuboid::from_corners(Point::new(-15.0, -10.0, 0.0), Point::new(15.0, 10.0, 11.0)).build(&mut model).unwrap();
        let mut body = boolean::difference(&mut model, block, pocket).unwrap();
        let along = |model: &Model, body: Shape, keep: &dyn Fn(Point, Point) -> bool| -> Vec<Shape> {
            model
                .unique_subshapes(body, NodeKind::Edge)
                .into_iter()
                .filter(|&e| {
                    let (a, b) = model.edge_vertices(e);
                    keep(model.point(a), model.point(b))
                })
                .collect()
        };
        let rim = along(&model, body, &|p, q| p.z == 10.0 && q.z == 10.0 && p.x.abs() <= 15.0 && q.x.abs() <= 15.0 && p.y.abs() <= 10.0 && q.y.abs() <= 10.0);
        assert_eq!(rim.len(), 4);
        body = fillet(&mut model, body, &rim, 1.0).unwrap();
        // (The pocket less the rim's moulding mitred all round, `(1 − π/4)·100 + 8(5/6 − π/4)`,
        // and what the four tori keep.)
        let k = 1.0 - PI / 4.0;
        let rimmed = 42000.0 - (100.0 * k + 8.0 * (5.0 / 6.0 - PI / 4.0)) + 4.0 * k * (5.0 / 3.0 - PI / 2.0);
        let v = properties::volume(&model, body).mass;
        assert!((v - rimmed).abs() < 1e-9 * v, "{v} against {rimmed}");
        for x in [-15.0, 15.0] {
            let floor = along(&model, body, &|p, q| (p.x - x).abs() < 1e-9 && (q.x - x).abs() < 1e-9 && p.z.abs() < 1e-9 && q.z.abs() < 1e-9);
            assert_eq!(floor.len(), 1);
            body = fillet(&mut model, body, &floor, 2.0).unwrap();
        }
        let long = along(&model, body, &|p, q| (p.y - 10.0).abs() < 1e-9 && (q.y - 10.0).abs() < 1e-9 && p.z.abs() < 1e-9 && q.z.abs() < 1e-9);
        assert_eq!(long.len(), 1);
        let rounded = fillet(&mut model, body, &long, 2.0).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        // (The fillet stopping square at the apexes was 42051.10001; to within the lofted
        // fillets' error.)
        let v = properties::volume(&model, rounded).mass;
        let expected = 42051.10001 + 2.0 * ROLLED_PAST_A_SQUARE_APEX;
        assert!((v - expected).abs() < 1e-4, "{v} against {expected}");
    }

    /// What a round of radius 2 up a square pocket corner adds past the apex of the rim's
    /// horn torus (radius 1), rolling on between the rim's cylinders (see
    /// `runover::roll_past`). No closed form: the volume of kentron's result, which a voxel
    /// closing of the solid before it (tools/brute.py `round close`, R 2) finds no voxel
    /// apart from near the corner, at h 0.03 and at h 0.02; with 16 to 128 sections along the
    /// ball's path it is the same to 1e-6, and with the sections of its faces fitted ten times
    /// closer. (0.463813 while a traced section's first fit stood within a ten-thousandth.)
    const ROLLED_PAST_A_SQUARE_APEX: f64 = 0.463797;

    /// A block 20 x 20 x 6 with a polygonal pocket 4 deep (`sides` corners on a circle of
    /// radius 5, one at (5, 0)), its rim rounded by 1; and that corner's upright edge, from
    /// the floor to the apex of the rim's torus there.
    fn rimmed_polygon_pocket(model: &mut Model, sides: usize) -> (Shape, Shape) {
        let block = Cuboid::from_corners(Point::new(-10.0, -10.0, -3.0), Point::new(10.0, 10.0, 3.0)).build(model).unwrap();
        let corners: Vec<Point> = (0..sides).map(|i| { let a = TAU * i as f64 / sides as f64; Point::new(5.0 * a.cos(), 5.0 * a.sin(), -1.0) }).collect();
        let edges: Vec<Shape> = (0..sides).map(|i| make::edge_between(model, corners[i], corners[(i + 1) % sides]).unwrap()).collect();
        let outline = make::wire(model, &edges).unwrap();
        let face = make::planar_face(model, outline).unwrap();
        let pocket = sweep::extrude(model, face, Vector::new(0.0, 0.0, 5.0)).unwrap().shape;
        let body = boolean::difference(model, block, pocket).unwrap();
        let rim: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                [a, b].iter().all(|&v| { let p = model.point(v); p.z == 3.0 && p.x.abs() <= 5.5 && p.y.abs() <= 5.5 })
            })
            .collect();
        assert_eq!(rim.len(), sides);
        let body = fillet(model, body, &rim, 1.0).unwrap();
        let upright: Vec<Shape> = model
            .unique_subshapes(body, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                [p, q].iter().all(|r| (r.x - 5.0).abs() < 1e-9 && r.y.abs() < 1e-9) && p.distance(q) > 1.0
            })
            .collect();
        assert_eq!(upright.len(), 1);
        (body, upright[0])
    }

    /// A round up a pocket's corner whose rim is rounded by a smaller ball, swinging round the
    /// corner in a horn torus: it rolls on past the torus's apex, where the edge ends, between
    /// the rim's two cylinders, until its ball sits in the torus, ending in that ball's
    /// sphere. Square corners (the pocket a square turned 45°) and corners of a hexagon (the
    /// torus there made by turning the rim's section, its radii equal but for rounding): the
    /// round along the edge, `3R²(cot(β/2) − (π − β)/2)` for a corner of angle β, and what it
    /// adds past the apex, by a voxel closing of the rimmed block (tools/brute.py `round
    /// close`, R 2): no voxel apart near the corner at h 0.03 (nor at h 0.02 for the square).
    #[test]
    fn a_round_up_a_pocket_corner_rolls_on_past_the_rims_torus() {
        for (sides, past) in [(4, ROLLED_PAST_A_SQUARE_APEX), (6, 0.129692)] {
            let mut model = Model::new();
            let (body, upright) = rimmed_polygon_pocket(&mut model, sides);
            let before = properties::volume(&model, body).mass;
            let rounded = fillet(&mut model, body, &[upright], 2.0).unwrap();
            assert!(validity::check(&model, rounded).is_valid());
            let beta = PI - TAU / sides as f64;
            let along = 3.0 * 4.0 * (1.0 / (0.5 * beta).tan() - 0.5 * (PI - beta));
            let added = properties::volume(&model, rounded).mass - before;
            assert!((added - (along + past)).abs() < 1e-5, "{sides} sides: {added} against {}", along + past);
            let spheres = model.unique_subshapes(rounded, NodeKind::Face).into_iter().filter(|&f| matches!(model.surface(f), Some(Surface::Sphere(_)))).count();
            assert_eq!(spheres, 1, "{sides} sides");
        }
    }


    #[test]
    fn concave_edge() {
        // The inner edge of an L-shaped solid gets material added.
        let mut model = Model::new();
        let a = Cuboid::new(2.0, 1.0, 1.0).build(&mut model).unwrap();
        let b = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(1.0, 1.0, 2.0)).build(&mut model).unwrap();
        let l = boolean::union(&mut model, a, b).unwrap();
        // The inner edge runs along y at x = 1, z = 1.
        let edge = model
            .unique_subshapes(l, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (p, q) = model.edge_vertices(e);
                let (p, q) = (model.point(p), model.point(q));
                p.x == 1.0 && q.x == 1.0 && p.z == 1.0 && q.z == 1.0
            })
            .unwrap();
        let rounded = fillet(&mut model, l, &[edge], 0.25).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let added = 0.25 * 0.25 * (1.0 - PI / 4.0);
        let v = properties::volume(&model, rounded).mass;
        assert!((v - (3.0 + added)).abs() < 1e-9, "{v} != {}", 3.0 + added);
    }

    /// The volume a convex fillet of radius `r` removes along a circular edge of radius `big`
    /// between a plane and a cylinder, over `angle` (Pappus: the corner's area times the
    /// path of its centroid).
    fn torus_corner_volume(big: f64, r: f64, angle: f64) -> f64 {
        let area = r * r * (1.0 - PI / 4.0);
        let centroid = r * (5.0 / 6.0 - PI / 4.0) / (1.0 - PI / 4.0);
        area * (big - centroid) * angle
    }

    fn circular_edges_at(model: &Model, shape: Shape, z: f64) -> Vec<Shape> {
        model
            .unique_subshapes(shape, NodeKind::Edge)
            .into_iter()
            .filter(|&e| matches!(model.edge_curve(e), Some((Curve::Circle(_), _, _))))
            .filter(|&e| (model.point(model.edge_vertices(e).0).z - z).abs() < 1e-9)
            .collect()
    }

    #[test]
    fn rounded_cylinder_rims() {
        // Each rim of a cylinder (R 50, h 100), and of a quarter of one, radius 10.
        for angle in [2.0 * PI, PI / 2.0] {
            for z in [0.0, 100.0] {
                let mut model = Model::new();
                let cylinder = crate::primitives::Cylinder::new(50.0, 100.0).with_angle(angle).build(&mut model).unwrap();
                let rim = circular_edges_at(&model, cylinder, z);
                assert_eq!(rim.len(), 1);
                let rounded = fillet(&mut model, cylinder, &rim, 10.0).unwrap();
                let report = validity::check(&model, rounded);
                assert!(report.problems.is_empty(), "angle {angle}, z {z}: {report:?}");
                let volume = angle / 2.0 * 2500.0 * 100.0 - torus_corner_volume(50.0, 10.0, angle);
                let v = properties::volume(&model, rounded).mass;
                assert!((v - volume).abs() < 1e-6 * volume, "angle {angle}, z {z}: {v} != {volume}");
            }
        }
    }

    #[test]
    fn box_corner() {
        // The three edges at a corner of a cube (side 10), radius 2: each edge's fillet
        // removes a corner prism along its length less 2r, and the corner keeps the ball's
        // octant out of the cube [0, r]³.
        let mut model = Model::new();
        let block = Cuboid::new(10.0, 10.0, 10.0).build(&mut model).unwrap();
        let at_origin: Vec<Shape> = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                model.point(a) == Point::ORIGIN || model.point(b) == Point::ORIGIN
            })
            .collect();
        assert_eq!(at_origin.len(), 3);
        let rounded = fillet(&mut model, block, &at_origin, 2.0).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let r: f64 = 2.0;
        let prism = r * r * (1.0 - PI / 4.0) * (10.0 - r);
        let corner = r * r * r - PI / 6.0 * r * r * r;
        let volume = 1000.0 - 3.0 * prism - corner;
        let v = properties::volume(&model, rounded).mass;
        assert!((v - volume).abs() < 1e-6 * volume, "{v} != {volume}");
    }

    /// The three edges at the corner (w0, w1, w2) of a box from the origin, along x, y and z.
    fn far_corner_edges(model: &Model, block: Shape, w: [f64; 3]) -> [Shape; 3] {
        let corner = Point::new(w[0], w[1], w[2]);
        let at: Vec<Shape> = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                model.point(a) == corner || model.point(b) == corner
            })
            .collect();
        let along = |k: usize| {
            *at.iter()
                .find(|&&e| {
                    let (a, b) = model.edge_vertices(e);
                    let d = model.point(b) - model.point(a);
                    [d.x, d.y, d.z][k].abs() > 0.0
                })
                .unwrap()
        };
        [along(0), along(1), along(2)]
    }

    /// The largest angle between the normals of neighbours in a grid of rays cast at the
    /// corner (w0, w1, w2) along (-1, -1, -1), `n` across a square of side `size`.
    fn largest_turn_at_corner(model: &mut Model, shape: Shape, w: [f64; 3], size: f64, n: usize) -> f64 {
        let d = Vector::new(-1.0, -1.0, -1.0).normalized();
        let e1 = Vector::new(1.0, -1.0, 0.0).normalized();
        let e2 = d.cross(e1).normalized();
        let corner = Point::new(w[0], w[1], w[2]);
        let caster = crate::raycast::Raycaster::new(model, shape).unwrap();
        let mut hits = Vec::new();
        for i in 0..=n {
            for j in 0..=n {
                let (a, b) = (size * (i as f64 / n as f64 - 0.5), size * (j as f64 / n as f64 - 0.5));
                let o = corner - d * 5.0 + e1 * a + e2 * b;
                hits.push(caster.cast(o, d).unwrap().first().map(|&t| o + d * t));
            }
        }
        drop(caster);
        let normals: Vec<Option<Vector>> = hits
            .iter()
            .map(|p| p.and_then(|p| properties::normals(model, shape, &[p]).unwrap()[0]).map(|n| Vector::new(n.x(), n.y(), n.z())))
            .collect();
        let at = |i: usize, j: usize| normals[i * (n + 1) + j];
        let mut largest: f64 = 0.0;
        for i in 0..=n {
            for j in 0..=n {
                for (a, b) in [(i + 1, j), (i, j + 1)] {
                    if a <= n && b <= n {
                        if let (Some(p), Some(q)) = (at(i, j), at(a, b)) {
                            largest = largest.max(p.angle(q));
                        }
                    }
                }
            }
        }
        largest
    }

    /// Three edges at a box's corner, the one along x at radius 2 and the two others at 1:
    /// OCCT's corner of fillets of two radii, the torus round the end of the x fillet
    /// (`ChFiKPart`'s toric corner). The x fillet takes its prism along the whole edge; the
    /// two others theirs up to where the x fillet's contacts cross them, 2 from the corner;
    /// the torus, its section the radius-1 fillet's, swept a quarter turn round the x
    /// fillet's axis at 2 (Pappus). No crease anywhere at the corner.
    #[test]
    fn three_fillets_of_two_radii_meet_in_a_torus() {
        let mut model = Model::new();
        let w = [10.0, 8.0, 9.0];
        let block = Cuboid::new(w[0], w[1], w[2]).build(&mut model).unwrap();
        let [x, y, z] = far_corner_edges(&model, block, w);
        let (big, small) = (2.0, 1.0);
        let rounded = fillet_edges(&mut model, block, &[(x, big), (y, small), (z, small)]).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let k = 1.0 - PI / 4.0;
        let volume = w[0] * w[1] * w[2] - k * big * big * w[0] - k * small * small * (w[1] - big + w[2] - big) - torus_corner_volume(big, small, PI / 2.0);
        let v = properties::volume(&model, rounded).mass;
        assert!((v - volume).abs() < 1e-6 * volume, "{v} != {volume}");
        // (Rays 1/60 apart: on a surface no more curved than the radius-1 fillet, neighbours'
        // normals within a few hundredths of a radian; a crease turns them by tenths.)
        let turn = largest_turn_at_corner(&mut model, rounded, w, 5.0, 300);
        assert!(turn < 0.08, "a crease of {turn} rad at the corner");
    }

    /// Three edges at a box's corner at radii 1.3, 1.1 and 0.8: OCCT's corner of three
    /// radii, the ball rolling round the end of the largest's fillet from the one's radius to
    /// the other's. The result lies between the box with the three edges rounded at the
    /// largest radius and at the smallest, each closed by its ball's octant (each edge's
    /// prism, less the corner's cube and the octant there), and has no crease at the corner.
    #[test]
    fn three_fillets_of_three_radii_meet_smoothly() {
        let mut model = Model::new();
        let w = [10.0, 8.0, 9.0];
        let block = Cuboid::new(w[0], w[1], w[2]).build(&mut model).unwrap();
        let [x, y, z] = far_corner_edges(&model, block, w);
        let rounded = fillet_edges(&mut model, block, &[(x, 1.1), (y, 1.3), (z, 0.8)]).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let k = 1.0 - PI / 4.0;
        let at = |r: f64| w[0] * w[1] * w[2] - w.iter().map(|l| k * r * r * (l - r)).sum::<f64>() - r * r * r * (1.0 - PI / 6.0);
        let v = properties::volume(&model, rounded).mass;
        assert!(v > at(1.3) && v < at(0.8), "{v} not between {} and {}", at(1.3), at(0.8));
        // (Away from the corner, each edge's own prism: the y fillet's at its middle.)
        let p = Point::new(w[0] - 1.3 + 1.3 / 2f64.sqrt(), 4.0, w[2] - 1.3 + 1.3 / 2f64.sqrt());
        let n = properties::normals(&mut model, rounded, &[p]).unwrap()[0].expect("a point of the y fillet");
        assert!((n.x() - 0.5f64.sqrt()).abs() < 1e-6 && (n.z() - 0.5f64.sqrt()).abs() < 1e-6, "{n:?}");
        let turn = largest_turn_at_corner(&mut model, rounded, w, 5.0, 300);
        assert!(turn < 0.08, "a crease of {turn} rad at the corner");
    }

    /// Rounds `edge` of `shape` with the rolling ball and checks the result against the
    /// expected volume.
    fn check_ball(model: &mut Model, shape: Shape, edge: Shape, radius: f64, volume: f64) {
        let rounded = ball::rolling_ball(model, shape, edge, &|_| radius).unwrap();
        let report = validity::check(model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(model, rounded).mass;
        assert!((v - volume).abs() < 1e-6 * volume, "{v} != {volume}");
    }

    #[test]
    fn rolling_ball_on_a_box_edge() {
        // As rounded_box_edge, with the general construction.
        let mut model = Model::new();
        let block = Cuboid::new(300.0, 300.0, 100.0).build(&mut model).unwrap();
        let edge = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                p.x == 0.0 && p.y == 0.0 && q.x == 0.0 && q.y == 0.0
            })
            .unwrap();
        let corner = 1e4 - PI * 1e4 / 4.0;
        check_ball(&mut model, block, edge, 100.0, 300.0 * 300.0 * 100.0 - corner * 100.0);
    }

    #[test]
    fn rolling_ball_on_a_cylinder_rim() {
        // As rounded_cylinder_rims (full cylinder, top rim), with the general construction.
        let mut model = Model::new();
        let cylinder = crate::primitives::Cylinder::new(50.0, 100.0).build(&mut model).unwrap();
        let rim = circular_edges_at(&model, cylinder, 100.0);
        let volume = PI * 2500.0 * 100.0 - torus_corner_volume(50.0, 10.0, 2.0 * PI);
        check_ball(&mut model, cylinder, rim[0], 10.0, volume);
    }

    #[test]
    fn rolling_ball_on_a_concave_edge() {
        // An L-shaped prism (one face per side), its inner edge along y.
        let mut model = Model::new();
        let corners = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 2.0), (0.0, 2.0)];
        let points: Vec<Point> = corners.iter().map(|&(x, z)| Point::new(x, 0.0, z)).collect();
        let sides: Vec<Shape> = (0..6).map(|i| make::edge_between(&mut model, points[i], points[(i + 1) % 6]).unwrap()).collect();
        let wire = make::wire(&mut model, &sides).unwrap();
        let face = make::planar_face(&mut model, wire).unwrap();
        let l = sweep::extrude(&mut model, face, Vector::new(0.0, 1.0, 0.0)).unwrap().shape;
        assert!((properties::volume(&model, l).mass - 3.0).abs() < 1e-12);
        let edge = model
            .unique_subshapes(l, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (p, q) = model.edge_vertices(e);
                let (p, q) = (model.point(p), model.point(q));
                p.x == 1.0 && q.x == 1.0 && p.z == 1.0 && q.z == 1.0
            })
            .unwrap();
        check_ball(&mut model, l, edge, 0.25, 3.0 + 0.25 * 0.25 * (1.0 - PI / 4.0));
    }

    /// An octagonal prism 8 high, its top edges rounded with radius 1 and then its vertical
    /// edges with radius 1 too: each vertical fillet goes on up the edge where the two top
    /// fillets of its corner meet, between cylinders as wide as its ball, whose centre stands
    /// still where their axes meet (the corner a sphere): OCCT's volume.
    #[test]
    fn corners_rounded_with_balls_as_wide_as_the_top_fillets() {
        let mut model = Model::new();
        let corners = [(-1.5, 0.0), (-4.5, 3.0), (-4.5, 35.0), (-1.5, 39.0), (1.5, 39.0), (4.5, 35.0), (4.5, 3.0), (1.5, 0.0)];
        let edges: Vec<Shape> = (0..8)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 8]);
                make::edge_between(&mut model, Point::new(a.0, a.1, 0.0), Point::new(b.0, b.1, 0.0)).unwrap()
            })
            .collect();
        let wire = make::wire(&mut model, &edges).unwrap();
        let face = make::planar_face(&mut model, wire).unwrap();
        let prism = sweep::extrude(&mut model, face, Vector::new(0.0, 0.0, 8.0)).unwrap().shape;
        let top: Vec<Shape> = model.unique_subshapes(prism, NodeKind::Edge).into_iter().filter(|&e| {
            let (a, b) = model.edge_vertices(e);
            model.point(a).z > 7.9 && model.point(b).z > 7.9
        }).collect();
        let rounded = fillet(&mut model, prism, &top, 1.0).unwrap();
        let vertical: Vec<Shape> = model.unique_subshapes(rounded, NodeKind::Edge).into_iter().filter(|&e| {
            let (a, b) = model.edge_vertices(e);
            let (p, q) = (model.point(a), model.point(b));
            (p.x - q.x).abs() < 1e-9 && (p.y - q.y).abs() < 1e-9 && (p.z - q.z).abs() > 1.0
        }).collect();
        assert_eq!(vertical.len(), 8);
        let result = fillet(&mut model, rounded, &vertical, 1.0).unwrap();
        assert!(validity::check(&model, result).is_valid());
        let v = properties::volume(&model, result).mass;
        assert!((v - 2619.9342).abs() <= 1e-4 * 2619.9342, "{v}");
    }

    /// A block with a blind round hole, and a slot from its front face into the hole above
    /// the hole's bottom, the slot's floor and upright edges rounded: the floor's concave
    /// fillets first, the convex ones then going on round their ends (on the front face and
    /// on the hole's wall), as OCCT rounds them (58370.6698), as cylinders and tori where
    /// they are.
    #[test]
    fn slot_into_a_hole_rounded_round_its_floors_fillets() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-30.0, -20.0, 0.0), Point::new(30.0, 20.0, 30.0)).build(&mut model).unwrap();
        let hole = crate::primitives::Cylinder::new(12.0, 30.0).with_frame(Frame::from_z(Point::new(0.0, 10.0, 5.0), Direction::Z)).build(&mut model).unwrap();
        let slot = Cuboid::from_corners(Point::new(-5.0, -20.0, 15.0), Point::new(5.0, 10.0, 35.0)).build(&mut model).unwrap();
        let holed = boolean::difference(&mut model, block, hole).unwrap();
        let shape = boolean::difference(&mut model, holed, slot).unwrap();
        let edges: Vec<Shape> = model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|&e| {
            let (a, b) = model.edge_vertices(e);
            let (p, q) = (model.point(a), model.point(b));
            let floor = (p.z - 15.0).abs() < 1e-9 && (q.z - 15.0).abs() < 1e-9;
            let upright = (p.x - q.x).abs() < 1e-9 && (p.y - q.y).abs() < 1e-9 && (p.x.abs() - 5.0).abs() < 1e-9 && p.z.min(q.z) > 14.9;
            floor || upright
        }).collect();
        assert_eq!(edges.len(), 8);
        let rounded = fillet(&mut model, shape, &edges, 2.0).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 58370.6698).abs() <= 1e-5 * 58370.6698, "{v}");
        assert!(model.explore(rounded, NodeKind::Face).count() <= 25);
        // (The fillets cylinders and tori where they are, as OCCT's: B-splines only round the
        // hole's corners, where the fillet runs along the curve the floor's fillet meets the
        // hole in.)
        let free = model.unique_subshapes(rounded, NodeKind::Face).iter().filter(|&&f| matches!(model.surface(f), Some(crate::geometry::surface::Surface::BSpline(_)))).count();
        assert_eq!(free, 2);
    }

    /// A plate 90 x 6 x 132 with its four short vertical edges rounded: up to radius 3 the
    /// two fillets across each 6 wide end leave it (at 3 meeting, the end rounded right
    /// across); beyond, they would pass each other there, and no fillet is made (as OCCT
    /// makes none).
    #[test]
    fn fillets_passing_each_other_across_a_narrow_face() {
        for (radius, rounds) in [(2.9, true), (3.0, true), (3.1, false), (6.0, false)] {
            let mut model = Model::new();
            let plate = Cuboid::from_corners(Point::new(-45.0, -3.0, 0.0), Point::new(45.0, 3.0, 132.0)).build(&mut model).unwrap();
            let vertical: Vec<Shape> = model.unique_subshapes(plate, NodeKind::Edge).into_iter().filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                (model.point(a).z - model.point(b).z).abs() > 1.0
            }).collect();
            let result = fillet(&mut model, plate, &vertical, radius);
            assert_eq!(result.is_ok(), rounds, "radius {radius}: {result:?}");
            if let Ok(r) = result {
                assert!(validity::check(&model, r).is_valid());
            }
        }
    }

    /// A block 12 x 10 x 2 with a hole of radius 3.44 breaking through its side, its axis
    /// 0.15 outside it, 3.56 from the block's corner: the hole's wall meets the side nearly
    /// square (92.5 degrees), but curves away from it, so that a fillet of radius 2 there
    /// reaches only 1.56 across the side, and with the corner's (2) they leave 0.003 of it
    /// between them (as OCCT makes them: 202.359895), not passing each other as the walls'
    /// tangent planes at the edges would have it.
    #[test]
    fn fillets_beside_a_hole_breaking_through_a_narrow_face() {
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(-12.0, -20.0, 0.0), Point::new(0.0, -10.0, 2.0)).build(&mut model).unwrap();
        let hole = crate::primitives::Cylinder::new(3.44, 2.0).with_frame(Frame::from_z(Point::new(-7.0, -20.15, 0.0), Direction::Z)).build(&mut model).unwrap();
        let shape = boolean::difference(&mut model, block, hole).unwrap();
        let x = -7.0 + (3.44f64.powi(2) - 0.15f64.powi(2)).sqrt();
        let edges: Vec<Shape> = model
            .unique_subshapes(shape, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                (p.z - q.z).abs() > 1.0 && (p.y + 20.0).abs() < 1e-9 && ((p.x).abs() < 1e-9 || (p.x - x).abs() < 1e-6)
            })
            .collect();
        assert_eq!(edges.len(), 2);
        let rounded = fillet(&mut model, shape, &edges, 2.0).unwrap();
        assert!(validity::check(&model, rounded).is_valid(), "{:?}", validity::check(&model, rounded));
        let volume = properties::volume(&model, rounded).mass;
        assert!((volume - 202.35989487916382).abs() < 1e-6 * volume, "{volume}");
    }

    /// A slot whose ends are half circles of radius 0.75 between bulging B-spline sides,
    /// its top rim rounded with radius 0.75: along the ends the ball's centre stands on the
    /// half circles' axes, the cylinders all round it as near, and its contacts with them
    /// are where its section is (the fillet there a piece of a sphere), as for a radius a
    /// hair smaller.
    #[test]
    fn rims_round_with_balls_as_wide_as_their_arcs() {
        use crate::geometry::curve::{BSplineCurve, Circle, Curve};
        let slot = |model: &mut Model| -> Shape {
            let r = 0.75;
            let side = |y: f64| {
                let poles = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.75), (3.0, 0.0), (4.0, 0.0)].map(|(x, b)| Point::new(x, y.signum() * (r + b), 0.0)).to_vec();
                Curve::BSpline(BSplineCurve::new(poles, vec![0.0, 0.5, 1.0], vec![4, 1, 4], 3))
            };
            let end = |model: &mut Model, x: f64, from: f64| {
                let circle = Circle::new(Frame::from_z(Point::new(x, 0.0, 0.0), Direction::Z), r);
                crate::make::edge_from_curve_range(model, Curve::Circle(circle), from, from + PI).unwrap()
            };
            let edges = [
                crate::make::edge_from_curve(model, side(-1.0)).unwrap(),
                end(model, 4.0, -0.5 * PI),
                crate::make::edge_from_curve(model, side(1.0)).unwrap().reversed(),
                end(model, 0.0, 0.5 * PI),
            ];
            let wire = crate::make::wire(model, &edges).unwrap();
            let face = crate::make::planar_face(model, wire).unwrap();
            crate::sweep::extrude(model, face, Vector::new(0.0, 0.0, 2.0)).unwrap().shape
        };
        let rounded = |radius: f64| {
            let mut model = Model::new();
            let solid = slot(&mut model);
            let rim: Vec<Shape> = model.unique_subshapes(solid, NodeKind::Edge).into_iter().filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                model.point(a).z > 1.99 && model.point(b).z > 1.99
            }).collect();
            assert_eq!(rim.len(), 4);
            let result = fillet(&mut model, solid, &rim, radius).unwrap();
            assert!(validity::check(&model, result).is_valid());
            properties::volume(&model, result).mass
        };
        let (wide, narrower) = (rounded(0.75), rounded(0.7499));
        assert!((wide - narrower).abs() <= 1e-3, "{wide} against {narrower}");
    }

    /// An L bracket (a leg 52 high on a foot 60 deep, both 15 wide, 8 thick), its leg's top
    /// edges rounded (R 5): the inside edge between foot and leg rounded R 51.9, its contact
    /// up the leg at 59.9, past where the leg's front ends at its rounded corners. The fillet's
    /// material there is bounded by those corners carried on forward (the corner cylinders
    /// grow), not by the fillet's end planes standing up past them (OCCT's volume, area and
    /// 11 faces).
    #[test]
    fn a_fillet_running_up_past_a_legs_rounded_corners_is_bounded_by_them() {
        let mut model = Model::new();
        let bracket = crate::io::brep::read(&mut model, &mut include_str!("tests/bracket_with_rounded_leg.brep").as_bytes()).unwrap();
        let inside: Vec<Shape> = model
            .unique_subshapes(bracket, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (a, b) = (model.point(a), model.point(b));
                (a.y + 8.0).abs() < 1e-6 && (b.y + 8.0).abs() < 1e-6 && (a.z - 8.0).abs() < 1e-6 && (b.z - 8.0).abs() < 1e-6
            })
            .collect();
        assert_eq!(inside.len(), 1);
        let rounded = fillet(&mut model, bracket, &inside, 51.9).unwrap();
        // (Cleaned, as CadQuery's fillet leaves it: the corner cylinders and their carried
        // on pieces one face each.)
        let rounded = crate::unify::unify_same_domain(&mut model, rounded).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let (v, a) = (properties::volume(&model, rounded).mass, properties::area(&model, rounded).mass);
        assert!((v - 22024.7682).abs() < 1e-2, "{v}");
        assert!((a - 6158.2201).abs() < 1e-2, "{a}");
        assert_eq!(model.unique_subshapes(rounded, NodeKind::Face).len(), 11);
    }

    /// A rectangular frame on a plate, its edges rounded but for the long edges along the
    /// floor of its middle (the plate's top, inside it): the corners inside are rounded
    /// first (where they meet the rim, convex, and the floor's short edges, concave), and the
    /// floor's short fillets are not carried on round their feet onto the long floor edges,
    /// which stay sharp (OCCT's volume, to its digits but the last).
    #[test]
    fn a_frames_floor_edges_left_sharp_stay_sharp() {
        let mut model = Model::new();
        let frame = crate::io::brep::read(&mut model, &mut include_str!("tests/frame_on_a_plate.brep").as_bytes()).unwrap();
        let middles = [
            (-45.0000, 0.0000, 3.0000),
            (0.0000, -12.0000, 3.0000),
            (22.7000, 1.7000, 4.5000),
            (-25.7000, 0.0000, 6.0000),
            (0.0000, 1.7000, 6.0000),
            (22.7000, 0.0000, 6.0000),
            (-45.0000, 12.0000, 1.5000),
            (-25.7000, 4.7000, 4.5000),
            (0.0000, 12.0000, 3.0000),
            (25.7000, -4.7000, 4.5000),
            (0.0000, -1.7000, 6.0000),
            (-22.7000, -1.7000, 4.5000),
            (45.0000, -12.0000, 1.5000),
            (-25.7000, 0.0000, 3.0000),
            (25.7000, 4.7000, 4.5000),
            (-25.7000, -4.7000, 4.5000),
            (-22.7000, 0.0000, 6.0000),
            (22.7000, 0.0000, 3.0000),
            (45.0000, 0.0000, 3.0000),
            (0.0000, 4.7000, 3.0000),
            (25.7000, 0.0000, 6.0000),
            (-22.7000, 1.7000, 4.5000),
            (45.0000, 12.0000, 1.5000),
            (25.7000, 0.0000, 3.0000),
            (0.0000, -4.7000, 6.0000),
            (-22.7000, 0.0000, 3.0000),
            (0.0000, -4.7000, 3.0000),
            (0.0000, 4.7000, 6.0000),
            (22.7000, -1.7000, 4.5000),
            (-45.0000, -12.0000, 1.5000)
        ];
        use crate::geometry::ParametricCurve;
        let chosen: Vec<Shape> = model
            .unique_subshapes(frame, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (c, a, b) = model.edge_curve(e).unwrap();
                let m = c.point(0.5 * (a + b));
                middles.iter().any(|&(x, y, z)| m.distance(Point::new(x, y, z)) < 1e-3)
            })
            .collect();
        assert_eq!(chosen.len(), 30);
        let rounded = fillet(&mut model, frame, &chosen, 0.5).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(&model, rounded).mass;
        assert!((v - 7448.7719).abs() < 0.1, "{v}");
    }

    /// A 10 × 10 × 5 block's vertical corner chamfered by a hair (0.01 back along each
    /// side), both edges of the chamfer filleted by 1: the ball cannot touch the chamfer and
    /// bridges over it, giving the sharp corner filleted, `500 − 5(1 − π/4)`, nothing of the
    /// chamfer left. A ball small enough to roll on the chamfer gives two fillets instead.
    #[test]
    fn a_fillet_swallows_a_face_too_narrow_for_its_ball() {
        let block = |model: &mut Model| {
            let pts = [(0.0, 0.0), (10.0, 0.0), (10.0, 9.99), (9.99, 10.0), (0.0, 10.0)].map(|(x, y)| Point::new(x, y, 0.0));
            let edges: Vec<Shape> = (0..5).map(|i| make::edge_between(model, pts[i], pts[(i + 1) % 5]).unwrap()).collect();
            let wire = make::wire(model, &edges).unwrap();
            let face = make::planar_face(model, wire).unwrap();
            sweep::extrude(model, face, Vector::new(0.0, 0.0, 5.0)).unwrap().shape
        };
        let chamfer_edges = |model: &Model, s: Shape| -> Vec<Shape> {
            model
                .unique_subshapes(s, NodeKind::Edge)
                .into_iter()
                .filter(|&e| {
                    let b = properties::bounding_box(model, e);
                    b.min.x > 9.98 && b.min.y > 9.98 && b.max.z - b.min.z > 4.0
                })
                .collect()
        };
        let mut model = Model::new();
        let s = block(&mut model);
        let pair = chamfer_edges(&model, s);
        assert_eq!(pair.len(), 2);
        let rounded = fillet(&mut model, s, &pair, 1.0).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        let v = properties::volume(&model, rounded).mass;
        let want = 500.0 - 5.0 * (1.0 - PI / 4.0);
        assert!((v - want).abs() < 1e-6 * want, "{v}, not {want}");
        // (None of the chamfer's plane left on the result.)
        let chamfer = |p: Point| (p.x + p.y - 19.99).abs() < 1e-9;
        assert!(model.unique_subshapes(rounded, NodeKind::Vertex).into_iter().all(|v| !chamfer(model.point(v))));
        // A ball of 0.001 fits on the chamfer (about 0.0141 wide): two fillets, each taking
        // off `5·r²·(tan(θ/2) − θ/2)` at its edge, turning by θ = π/4.
        let s = block(&mut model);
        let pair = chamfer_edges(&model, s);
        let rounded = fillet(&mut model, s, &pair, 1e-3).unwrap();
        let v = properties::volume(&model, rounded).mass;
        let theta = PI / 4.0;
        let want = 500.0 - 0.5 * 0.01 * 0.01 * 5.0 - 2.0 * 5.0 * 1e-6 * ((theta / 2.0).tan() - theta / 2.0);
        assert!((v - want).abs() < 1e-9, "{v}, not {want}");
    }

    /// A square hole cut down into a ball (radius 8.32) to its middle, its wall x = 3.23
    /// rounded 2.3 where it meets the ball: the ball's contact on the wall runs on a circle of
    /// radius 2.38 about the x axis, short of the hole's end walls at y = -3.09 and 2.96, so
    /// carried on as far as it goes it never reaches either: the round has no end, and is
    /// refused. A smaller ball reaches them and rounds the rim.
    #[test]
    fn a_rim_round_whose_contact_never_reaches_its_end_faces_is_refused() {
        let mut model = Model::new();
        let ball = crate::primitives::Sphere::new(8.324390914093328).build(&mut model).unwrap();
        let hole = Cuboid::from_corners(Point::new(1.6152104611386522, -3.0937178739569173, 0.0), Point::new(3.2304209222773044, 2.963321355313029, 10.324390914093328)).build(&mut model).unwrap();
        let s = boolean::difference(&mut model, ball, hole).unwrap();
        let at = crate::make::vertex(&mut model, Point::new(3.2304209222773044, -0.06519825932194445, 7.671741258836485));
        let rim = model.unique_subshapes(s, NodeKind::Edge).into_iter().find(|&e| crate::distance::distance(&mut model, at, e).unwrap().value < 1e-7).unwrap();
        assert!(matches!(fillet(&mut model, s, &[rim], 2.3028506064664613), Err(Error::InvalidInput(_))));
        let rounded = fillet(&mut model, s, &[rim], 0.5).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
    }

    /// A square hole (1.969 across, from 1.74 up) cut into a ball (radius 5.802 about the
    /// origin), the rim of its wall x = x0 rounded 0.304: the round is the turned section of
    /// a ball rolling round the rim inside the ball, run on past the rim's ends and cut by the
    /// planes of the hole's side walls, which stand slanting across its cross-section there
    /// (the planes through the turning axis at the rim's ends would leave slivers of the ball
    /// under the round's ends). The volume and area are the conformance suite's, worked
    /// independently by quadrature over the turned section between the side walls' planes.
    #[test]
    fn a_hole_rim_rounded_in_a_ball_ends_on_the_holes_side_walls() {
        let (x0, y0, z0, side) = (-0.984528260604637, -1.217769085805466, 1.7404853447901918, 1.969056521209274);
        let mut model = Model::new();
        let ball = crate::primitives::Sphere::new(5.801617815967306).build(&mut model).unwrap();
        let hole = Cuboid::from_corners(Point::new(x0, y0, z0), Point::new(x0 + side, y0 + side, z0 + 5.915073664279191)).build(&mut model).unwrap();
        let s = boolean::difference(&mut model, ball, hole).unwrap();
        let at = crate::make::vertex(&mut model, Point::new(x0, -0.2201327996605782, 5.713231566909717));
        let rim = model.unique_subshapes(s, NodeKind::Edge).into_iter().find(|&e| crate::distance::distance(&mut model, at, e).unwrap().value < 1e-7).unwrap();
        let rounded = fillet(&mut model, s, &[rim], 0.30389789614481755).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        let v = properties::volume(&model, rounded).mass;
        let a = properties::area(&model, rounded).mass;
        assert!((v - 802.393780241).abs() < 1e-7 * v, "{v}");
        assert!((a - 453.644966411).abs() < 1e-7 * a, "{a}");
    }

    /// A cylinder (radius 5) whose top rim is rounded 5 takes the whole end, a hemisphere; a
    /// ball 2·10⁻⁵ larger fits nowhere: its centre would lie past the axis. Refused.
    #[test]
    fn a_cylinders_rim_rounded_past_its_radius_is_refused() {
        let mut model = Model::new();
        let c = Cylinder::new(5.0, 12.0).build(&mut model).unwrap();
        let at = crate::make::vertex(&mut model, Point::new(5.0, 0.0, 12.0));
        let rim = model.unique_subshapes(c, NodeKind::Edge).into_iter().find(|&e| crate::distance::distance(&mut model, at, e).unwrap().value < 1e-7).unwrap();
        assert!(matches!(fillet(&mut model, c, &[rim], 5.0 + 2e-5), Err(Error::InvalidInput(_))));
    }

    /// A rod of radius 3 widening by a cone to 10 and back, turned about the x axis, its four
    /// circles where the cone meets the rods rounded 18 (a casting pocket): the round is
    /// shallow (the cone leans 35°), so the ball's centre passes the axis, but its contacts
    /// stay clear of it and the round is made. The volume is `π ∫ r(x)² dx` over the rounded
    /// meridian, each corner's arc tangent to its two lines, by the midpoint rule.
    #[test]
    fn a_shallow_round_whose_centre_passes_the_axis_is_made() {
        let profile = [(-60.0, 3.0), (-35.0, 3.0), (-25.0, 10.0), (25.0, 10.0), (35.0, 3.0), (60.0, 3.0)];
        let radius = 18.0;
        let mut model = Model::new();
        let mut outline = vec![(-60.0, 0.0)];
        outline.extend(profile);
        outline.push((60.0, 0.0));
        let edges: Vec<Shape> = (0..outline.len())
            .map(|i| {
                let (a, b) = (outline[i], outline[(i + 1) % outline.len()]);
                crate::make::edge_between(&mut model, Point::new(a.0, a.1, 0.0), Point::new(b.0, b.1, 0.0)).unwrap()
            })
            .collect();
        let wire = crate::make::wire(&mut model, &edges).unwrap();
        let face = crate::make::planar_face(&mut model, wire).unwrap();
        let axis = crate::math::Axis::new(Point::ORIGIN, crate::math::Direction::X);
        let rod = crate::sweep::revolve(&mut model, face, axis, std::f64::consts::TAU).unwrap().shape;
        let circles: Vec<Shape> = profile[1..5]
            .iter()
            .map(|&(x, r)| {
                let at = crate::make::vertex(&mut model, Point::new(x, 0.0, r));
                model.unique_subshapes(rod, NodeKind::Edge).into_iter().find(|&e| crate::distance::distance(&mut model, at, e).unwrap().value < 1e-7).unwrap()
            })
            .collect();
        let rounded = fillet(&mut model, rod, &circles, radius).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        // Each corner's arc: its centre `radius` from both lines, on the inside of the turn,
        // and the x range between its tangent points.
        let arcs: Vec<(f64, f64, f64, f64, f64)> = (1..5)
            .map(|i| {
                let (p, q, n) = (profile[i - 1], profile[i], profile[i + 1]);
                let unit = |a: (f64, f64), b: (f64, f64)| {
                    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
                    let l = dx.hypot(dy);
                    (dx / l, dy / l)
                };
                let (u, w) = (unit(p, q), unit(q, n));
                // (Left of the way along where the profile turns left, else right.)
                let turn = (u.0 * w.1 - u.1 * w.0).signum();
                let nu = (-u.1 * turn, u.0 * turn);
                // The tangent points `t` either side of the corner, the centre `radius` in from
                // the first.
                let half = 0.5 * (u.0 * w.0 + u.1 * w.1).clamp(-1.0, 1.0).acos();
                let t = radius * half.tan();
                let (a, b) = ((q.0 - u.0 * t, q.1 - u.1 * t), (q.0 + w.0 * t, q.1 + w.1 * t));
                let c = (a.0 + nu.0 * radius, a.1 + nu.1 * radius);
                (c.0, c.1, a.0, b.0, turn)
            })
            .collect();
        let r_at = |x: f64| {
            for &(cx, cy, a, b, turn) in &arcs {
                if x >= a && x <= b {
                    let h = (radius * radius - (x - cx) * (x - cx)).max(0.0).sqrt();
                    // (A left turn's centre above the profile, its arc below the centre.)
                    return if turn > 0.0 { cy - h } else { cy + h };
                }
            }
            let i = (1..profile.len()).find(|&i| x <= profile[i].0).unwrap();
            let (p, q) = (profile[i - 1], profile[i]);
            p.1 + (q.1 - p.1) * (x - p.0) / (q.0 - p.0)
        };
        let n = 2_000_000;
        let h = 120.0 / n as f64;
        let want: f64 = (0..n).map(|k| { let r = r_at(-60.0 + h * (k as f64 + 0.5)); PI * r * r * h }).sum();
        let v = properties::volume(&model, rounded).mass;
        assert!((v - want).abs() < 1e-7 * want, "{v} against {want}");
    }

    /// A square post standing on a ball (radius 9.079 about the origin, the post 3.178 square
    /// from 2.724 up), the foot of its wall x = x0 chamfered 0.649: the edge a circle about the
    /// x axis, the chamfer the cone between its contacts, and at each end, where the post's
    /// side face stands, the chamfer runs on as if the wall did and that face's plane cuts it
    /// off: no cap of its own. The volume and area are worked independently by quadrature over
    /// the turned section, cut by the side faces' planes.
    #[test]
    fn a_post_foot_chamfered_on_a_ball_ends_on_the_posts_side_faces() {
        let r = 9.079352005895856;
        let (x0, y0, z0, side, h) = (-1.5888975243069825, -1.7947811628028312, 2.7238056017687566, 3.177795048613965, 8.990257757414293);
        let mut model = Model::new();
        let ball = crate::primitives::Sphere::new(r).build(&mut model).unwrap();
        let post = Cuboid::from_corners(Point::new(x0, y0, z0), Point::new(x0 + side, y0 + side, z0 + h)).build(&mut model).unwrap();
        let s = boolean::union(&mut model, ball, post).unwrap();
        let (y, z) = (-0.6421142256107695, 8.916149775855303);
        let at = crate::make::vertex(&mut model, Point::new(x0, y, z));
        let foot = model.unique_subshapes(s, NodeKind::Edge).into_iter().find(|&e| crate::distance::distance(&mut model, at, e).unwrap().value < 1e-7).unwrap();
        let cut = chamfer(&mut model, s, &[foot], 0.6487229191367895).unwrap();
        assert!(validity::check(&model, cut).is_valid());
        let v = properties::volume(&model, cut).mass;
        let a = properties::area(&model, cut).mass;
        assert!((v - 3163.335262654).abs() < 1e-7 * v, "{v}");
        assert!((a - 1071.190375685).abs() < 1e-7 * a, "{a}");
    }

    /// Two cubes of side 6 sharing only the upright edge x = y = 6, as one prism whose outline
    /// passes through (6, 6) twice: the solid touches itself along that edge, stored once for
    /// each cube, and neither a fillet nor a chamfer runs along it. A free edge of either cube
    /// still rounds.
    #[test]
    fn blends_along_an_edge_where_the_solid_touches_itself_are_refused() {
        use crate::geometry::ParametricCurve;
        let s = 6.0;
        let outline = [(0.0, 0.0), (s, 0.0), (s, s), (2.0 * s, s), (2.0 * s, 2.0 * s), (s, 2.0 * s), (s, s), (0.0, s)];
        let mut model = Model::new();
        let sides: Vec<Shape> = (0..outline.len())
            .map(|i| {
                let (a, b) = (outline[i], outline[(i + 1) % outline.len()]);
                crate::make::edge_between(&mut model, Point::new(a.0, a.1, 0.0), Point::new(b.0, b.1, 0.0)).unwrap()
            })
            .collect();
        let wire = crate::make::wire(&mut model, &sides).unwrap();
        let face = crate::make::planar_face(&mut model, wire).unwrap();
        let cubes = crate::sweep::extrude(&mut model, face, Vector::new(0.0, 0.0, s)).unwrap().shape;
        let shared: Vec<Shape> = model
            .unique_subshapes(cubes, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (curve, first, last) = model.edge_curve(e).unwrap();
                curve.point(0.5 * (first + last)).distance(Point::new(s, s, 0.5 * s)) < 1e-9
            })
            .collect();
        assert_eq!(shared.len(), 2);
        assert!(matches!(fillet(&mut model, cubes, &shared[..1], 1.0), Err(Error::InvalidInput(_))));
        assert!(matches!(chamfer(&mut model, cubes, &shared[..1], 1.0), Err(Error::InvalidInput(_))));
        let at = crate::make::vertex(&mut model, Point::new(0.0, 0.0, 0.5 * s));
        let free = model.unique_subshapes(cubes, NodeKind::Edge).into_iter().find(|&e| crate::distance::distance(&mut model, at, e).unwrap().value < 1e-7).unwrap();
        let rounded = fillet(&mut model, cubes, &[free], 1.0).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
    }

    /// A box 10 × 8 × 3 with its upright edges rounded 0.5, then its top outline (lines and
    /// the corner arcs) rounded 0.5 too: at the arcs the ball's contact on the top is one
    /// point on each arc's axis, and the corners close as eighths of a sphere (no refusal for a
    /// contact that never reaches the face at the arc's end: it is on the axis). Each straight
    /// run takes r²(1 − π/4) of section; each corner, turned through a quarter about its axis,
    /// that section at its centroid's r/6 from the axis (Pappus): πr³/12.
    #[test]
    fn a_rounded_boxs_top_outline_rounded_at_the_corner_radius_closes_in_spheres() {
        use crate::geometry::curve::Curve;
        use crate::geometry::ParametricCurve;
        let (a, b, h, r) = (10.0, 8.0, 3.0, 0.5);
        let mut model = Model::new();
        let block = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(a, b, h)).build(&mut model).unwrap();
        let upright: Vec<Shape> = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .filter(|&e| matches!(model.edge_curve(e), Some((Curve::Line(l), _, _)) if l.direction.z().abs() > 0.5))
            .collect();
        let rounded = fillet(&mut model, block, &upright, r).unwrap();
        let top: Vec<Shape> = model
            .unique_subshapes(rounded, NodeKind::Edge)
            .into_iter()
            .filter(|&e| {
                let (curve, first, last) = model.edge_curve(e).unwrap();
                let (p, q) = (curve.point(first), curve.point(last));
                (p.z - h).abs() < 1e-9 && (q.z - h).abs() < 1e-9
            })
            .collect();
        assert_eq!(top.len(), 8);
        // (The corner arcs alone, as a fillet built in stages meets them: the elementary
        // construction takes them, its contact on the top at a point of each arc's axis.)
        let arcs: Vec<(Shape, f64)> = top.iter().filter(|&&e| matches!(model.edge_curve(e), Some((Curve::Circle(_), _, _)))).map(|&e| (e, r)).collect();
        assert_eq!(arcs.len(), 4);
        assert!(fillet_solid_edges_as(&mut model, rounded, &arcs, true, false, &[]).is_ok());
        let capped = fillet(&mut model, rounded, &top, r).unwrap();
        assert!(validity::check(&model, capped).is_valid());
        let section = r * r * (1.0 - PI / 4.0);
        let want = h * (a * b - (4.0 - PI) * r * r) - section * 2.0 * ((a - 2.0 * r) + (b - 2.0 * r)) - PI * r.powi(3) / 3.0;
        let v = properties::volume(&model, capped).mass;
        assert!((v - want).abs() < 1e-7 * want, "{v} against {want}");
    }

    /// A plate 17.85 × 30.5 × 3.25 with its upright edges rounded 2.25, its top and bottom
    /// outlines' straight edges named for a chamfer of 0.5: each outline is one tangent chain,
    /// its arcs carried in (the faces either side meet edge to edge, outward alike), so the
    /// chamfer is as of the whole outlines, wherever the plate is placed.
    #[test]
    fn a_rounded_plates_straight_edges_chamfered_carry_the_chamfer_round_its_arcs() {
        use crate::geometry::curve::Curve;
        let build = |lines_only: bool| {
            let mut model = Model::new();
            let plate = Cuboid::from_corners(Point::new(-8.925, -15.25, 0.0), Point::new(8.925, 15.25, 3.25)).build(&mut model).unwrap();
            let upright: Vec<Shape> = model
                .unique_subshapes(plate, NodeKind::Edge)
                .into_iter()
                .filter(|&e| matches!(model.edge_curve(e), Some((Curve::Line(l), _, _)) if l.direction.z().abs() > 0.5))
                .collect();
            let rounded = fillet(&mut model, plate, &upright, 2.25).unwrap();
            // (Moved further than the rounds' radius, as a script places the plate before
            // chamfering it: the faces' normals are taken where the shape is placed.)
            let rounded = Shape { placement: crate::math::Transform::translation(Vector::new(3.9, 0.0, 0.0)), ..rounded };
            let named: Vec<Shape> = model
                .unique_subshapes(rounded, NodeKind::Edge)
                .into_iter()
                .filter(|&e| match model.edge_curve(e) {
                    Some((Curve::Line(l), _, _)) => l.direction.z().abs() < 0.5,
                    Some((Curve::Circle(_), _, _)) => !lines_only,
                    _ => false,
                })
                .collect();
            let cut = chamfer(&mut model, rounded, &named, 0.5).unwrap();
            assert!(validity::check(&model, cut).is_valid());
            (properties::volume(&model, cut).mass, model.unique_subshapes(cut, NodeKind::Face).len())
        };
        let (lines, whole) = (build(true), build(false));
        assert_eq!(lines.1, whole.1, "faces: {lines:?} against {whole:?}");
        assert!((lines.0 - whole.0).abs() < 1e-9 * whole.0, "{lines:?} against {whole:?}");
    }

    /// A block [−10, 10]² × [0, 10] with a boss [5, 15] × [−5, 5] × [10, 15] on top overhanging
    /// its +x side: the lines y = ±5 and x = 10 at z = 10 each turn from concave to convex at
    /// the saddles (10, ±5, 10), where the faces on one side meet back to back (the block's top
    /// and the boss's underside). The tangent chain stops there, so each round of radius r
    /// stays on its own edges, ending square, and takes (at the four convex edges, 5 long) or
    /// fills (at the three concave ones, 20 in all) its square section less the quarter disc,
    /// r²(1 − π/4), along 20 of edge: V = 4500 ∓ 20·r²(1 − π/4). The area loses 2r and gains
    /// πr/2 across along those 20, and a concave round's fill ends on nothing at its six ends,
    /// each a new face r²(1 − π/4); a convex round's ends cancel.
    #[test]
    fn rounds_stop_where_an_edge_line_turns_from_convex_to_concave() {
        let edge_through = |model: &Model, shape: Shape, p: Point| {
            use crate::geometry::ParametricCurve;
            model
                .unique_subshapes(shape, NodeKind::Edge)
                .into_iter()
                .find(|&e| {
                    let (curve, first, last) = model.edge_curve(e).unwrap();
                    (0..=64).any(|k| curve.point(first + (last - first) * k as f64 / 64.0).distance(p) < 1e-9)
                })
                .unwrap()
        };
        for (r, convex) in [(1.0, true), (1.0, false), (1.7, true), (0.6, false)] {
            let mut model = Model::new();
            let block = Cuboid::from_corners(Point::new(-10.0, -10.0, 0.0), Point::new(10.0, 10.0, 10.0)).build(&mut model).unwrap();
            let boss = Cuboid::from_corners(Point::new(5.0, -5.0, 10.0), Point::new(15.0, 5.0, 15.0)).build(&mut model).unwrap();
            let base = boolean::union(&mut model, block, boss).unwrap();
            let base = crate::unify::unify_same_domain(&mut model, base).unwrap();
            let points: Vec<Point> = if convex {
                vec![Point::new(12.5, 5.0, 10.0), Point::new(12.5, -5.0, 10.0), Point::new(10.0, 7.5, 10.0), Point::new(10.0, -7.5, 10.0)]
            } else {
                vec![Point::new(7.5, 5.0, 10.0), Point::new(7.5, -5.0, 10.0), Point::new(10.0, 0.0, 10.0)]
            };
            let edges: Vec<Shape> = points.iter().map(|&p| edge_through(&model, base, p)).collect();
            let rounded = fillet(&mut model, base, &edges, r).unwrap();
            assert!(validity::check(&model, rounded).is_valid(), "{r} {convex}");
            let section = r * r * (1.0 - PI / 4.0);
            let (volume, area) = if convex {
                (4500.0 - 20.0 * section, 1900.0 + 20.0 * r * (PI / 2.0 - 2.0))
            } else {
                (4500.0 + 20.0 * section, 1900.0 + 20.0 * r * (PI / 2.0 - 2.0) + 6.0 * section)
            };
            let (v, a) = (properties::volume(&model, rounded).mass, properties::area(&model, rounded).mass);
            assert!((v - volume).abs() < 1e-9 * volume, "{r} {convex}: volume {v} against {volume}");
            assert!((a - area).abs() < 1e-9 * area, "{r} {convex}: area {a} against {area}");
        }
    }
}

#[cfg(test)]
mod radius_law_tests {
    use super::RadiusLaw;

    #[test]
    fn periodic_law_on_a_closed_edge_closes_smoothly_with_the_first_radius() {
        let law = RadiusLaw::new(&[(0.0, 1.0), (1.0, 4.0), (2.0, 3.0)], true).unwrap();
        // Through the pairs, the last one taking the first's radius (OCCT).
        assert!((law.at(0.0) - 1.0).abs() < 1e-12 && (law.at(0.5) - 4.0).abs() < 1e-12 && (law.at(1.0) - 1.0).abs() < 1e-12);
        // Smooth across the seam: the slope just before 1 is the slope just after 0.
        let h = 1e-6;
        let (before, after) = ((law.at(1.0) - law.at(1.0 - h)) / h, (law.at(h) - law.at(0.0)) / h);
        assert!((before - after).abs() < 1e-3, "slopes {before} and {after}");
        // Symmetric here (two equal spans): r(x) = r(1 - x).
        assert!((law.at(0.2) - law.at(0.8)).abs() < 1e-12);
        // A constant law stays constant.
        let flat = RadiusLaw::new(&[(0.0, 2.0)], true).unwrap();
        assert_eq!(flat.at(0.3), 2.0);
    }

    /// An open law passes through its pairs, as OCCT's: through three, the parabola
    /// through them (r = 1 + 10 s - 8 s² for these); through more, a cubic B-spline.
    #[test]
    fn open_law_interpolates_its_pairs() {
        let law = RadiusLaw::new(&[(0.0, 1.0), (1.0, 4.0), (2.0, 3.0)], false).unwrap();
        for (s, r) in [(0.0, 1.0), (0.5, 4.0), (1.0, 3.0), (0.25, 3.0), (0.75, 4.0)] {
            assert!((law.at(s) - r).abs() < 1e-12, "{s}: {}", law.at(s));
        }
        let pairs = [(0.0, 2.0), (1.0, 3.0), (2.0, 5.0), (3.0, 4.0), (4.0, 6.0), (5.0, 2.5)];
        let law = RadiusLaw::new(&pairs, false).unwrap();
        for (u, r) in pairs {
            assert!((law.at(u / 5.0) - r).abs() < 1e-12, "{u}: {}", law.at(u / 5.0));
        }
    }
}

#[cfg(test)]
mod linear_fillet_tests {
    use super::*;
    use crate::primitives::Cuboid;
    use crate::{properties, validity};
    use std::f64::consts::PI;

    /// A 10 x 20 x 30 box and its upright edge where x = 10 and y = 20, running up from
    /// z = 0 or down from z = 30.
    fn box_and_edge(model: &mut Model) -> (Shape, Shape, bool) {
        let block = Cuboid::new(10.0, 20.0, 30.0).build(model).unwrap();
        let edge = model
            .unique_subshapes(block, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (a, b) = model.edge_vertices(e);
                let (p, q) = (model.point(a), model.point(b));
                [p, q].iter().all(|v| (v.x - 10.0).abs() < 1e-9 && (v.y - 20.0).abs() < 1e-9) && (p.z - q.z).abs() > 1.0
            })
            .unwrap();
        let (a, _) = model.edge_vertices(edge);
        let up = model.point(a).z < 1e-9;
        (block, edge, up)
    }

    /// The radius 1 at z = 0 to 2 at z = 30: between planes square to each other each
    /// section across the edge loses (1 − π/4) r², so the box loses
    /// (1 − π/4) ∫ r² dz = (1 − π/4) · 30 · (1 + 1·2 + 4)/3 = 70 (1 − π/4).
    #[test]
    fn a_box_edge_rounded_by_a_radius_growing_evenly() {
        let mut model = Model::new();
        let (block, edge, up) = box_and_edge(&mut model);
        let (first, last) = if up { (1.0, 2.0) } else { (2.0, 1.0) };
        let rounded = fillet_linear(&mut model, block, &[(edge, first, last)]).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.is_valid(), "{report:?}");
        let volume = properties::volume(&model, rounded).mass;
        let expected = 6000.0 - 70.0 * (1.0 - PI / 4.0);
        assert!((volume - expected).abs() < 1e-3, "{volume} {expected}");
    }

    /// The top arc of a half cylinder (radius 10, height 12) rounded from radius 1 at the angle
    /// 0 to 2 at π, named from its first vertex as `Model::edge_vertices` gives it, the edge as
    /// the solid uses it and turned the other way: each section's circle touches the top on the
    /// spiral ρ = 10 − r(θ) and the side on the helix z = 12 − r(θ), r(θ) = 1 + θ/π, the
    /// boundary smooth there with the top's normal and the side's.
    #[test]
    fn a_half_cylinders_arc_rounded_from_the_named_end() {
        let (big, h) = (10.0, 12.0);
        let radius = |t: f64| 1.0 + t / PI;
        for turned in [false, true] {
            let mut model = Model::new();
            let solid = crate::primitives::Cylinder::new(big, h).with_angle(PI).build(&mut model).unwrap();
            let arc = model
                .unique_subshapes(solid, NodeKind::Edge)
                .into_iter()
                .find(|&e| {
                    let (a, b) = model.edge_vertices(e);
                    model.point(a).z > h - 1e-9 && model.point(b).z > h - 1e-9 && matches!(model.edge_curve(e), Some((Curve::Circle(_), _, _)))
                })
                .unwrap();
            let arc = if turned { arc.reversed() } else { arc };
            let (first, _) = model.edge_vertices(arc);
            let at_zero = model.point(first).x > 0.0;
            let (r_first, r_last) = if at_zero { (radius(0.0), radius(PI)) } else { (radius(PI), radius(0.0)) };
            let rounded = fillet_linear(&mut model, solid, &[(arc, r_first, r_last)]).unwrap();
            assert!(validity::check(&model, rounded).is_valid());
            for i in 1..8 {
                let t = PI * i as f64 / 8.0;
                let (sin, cos) = t.sin_cos();
                let r = radius(t);
                let top = Point::new((big - r) * cos, (big - r) * sin, h);
                let side = Point::new(big * cos, big * sin, h - r);
                let found = properties::normals(&mut model, rounded, &[top, side]).unwrap();
                let (n_top, n_side) = (found[0].expect("a normal on the top's contact"), found[1].expect("a normal on the side's contact"));
                assert!((n_top.z() - 1.0).abs() < 1e-6, "{turned} {i} {n_top:?}");
                assert!((n_side.x() - cos).abs() < 1e-6 && (n_side.y() - sin).abs() < 1e-6, "{turned} {i} {n_side:?}");
            }
        }
    }

    /// The same radius at both ends: the fillet `fillet` makes.
    #[test]
    fn equal_radii_round_as_fillet_does() {
        let mut model = Model::new();
        let (block, edge, _) = box_and_edge(&mut model);
        let linear = fillet_linear(&mut model, block, &[(edge, 1.5, 1.5)]).unwrap();
        let constant = fillet(&mut model, block, &[edge], 1.5).unwrap();
        let (v, w) = (properties::volume(&model, linear).mass, properties::volume(&model, constant).mass);
        assert!((v - w).abs() < 1e-6, "{v} {w}");
        assert!((v - (6000.0 - 30.0 * 2.25 * (1.0 - PI / 4.0))).abs() < 1e-6, "{v}");
    }

    /// A ball past the width of one of the edge's faces (10): `fillet_linear` does there
    /// what `fillet` does (rolling on over the face beyond), its radius growing into it the
    /// same at both ends; radii that are not positive, or that change round a closed edge,
    /// are refused.
    #[test]
    fn a_ball_too_big_for_a_face_as_fillet_takes_it_and_bad_radii_refused() {
        let mut model = Model::new();
        let (block, edge, _) = box_and_edge(&mut model);
        let volume = |model: &Model, r: Result<Shape>| r.map(|s| properties::volume(model, s).mass).map_err(|e| e.to_string());
        let linear = fillet_linear(&mut model, block, &[(edge, 12.0, 12.0)]);
        let linear = volume(&model, linear);
        let constant = fillet(&mut model, block, &[edge], 12.0);
        let constant = volume(&model, constant);
        match (&linear, &constant) {
            (Ok(v), Ok(w)) => assert!((v - w).abs() < 1e-6, "{v} {w}"),
            (Err(_), Err(_)) => {}
            _ => panic!("{linear:?} {constant:?}"),
        }
        assert!(fillet_linear(&mut model, block, &[(edge, 0.0, 1.0)]).is_err());
        assert!(fillet_linear(&mut model, block, &[(edge, 1.0, -1.0)]).is_err());
        let cylinder = crate::primitives::Cylinder::new(3.0, 10.0).build(&mut model).unwrap();
        let rim = model.unique_subshapes(cylinder, NodeKind::Edge).into_iter().find(|&e| matches!(model.edge_curve(e), Some((Curve::Circle(_), _, _)))).unwrap();
        assert!(matches!(fillet_linear(&mut model, cylinder, &[(rim, 1.0, 2.0)]), Err(Error::InvalidInput(_))));
        assert!(fillet_linear(&mut model, cylinder, &[(rim, 1.0, 1.0)]).is_ok());
    }

    /// The cube [0, 10]³ with its edge x = y = 10 rounded by `fillet_evolving` from radius
    /// `bottom` at z = 0 to `top` at z = 10 (linear: a law through two pairs).
    fn cube_rounded_between(bottom: f64, top: f64) -> (Model, Shape) {
        let mut model = Model::new();
        let cube = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(10.0, 10.0, 10.0)).build(&mut model).unwrap();
        let edge = model
            .unique_subshapes(cube, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (a, b) = model.edge_vertices(e);
                [model.point(a), model.point(b)].iter().all(|v| (v.x - 10.0).abs() < 1e-9 && (v.y - 10.0).abs() < 1e-9)
            })
            .unwrap();
        let (a, _) = model.edge_vertices(edge);
        let law = if model.point(a).z < 5.0 { vec![(0.0, bottom), (1.0, top)] } else { vec![(0.0, top), (1.0, bottom)] };
        let rounded = fillet_evolving(&mut model, cube, &[(edge, law)]).unwrap();
        let report = validity::check(&model, rounded);
        assert!(report.is_valid(), "{report:?}");
        (model, rounded)
    }

    /// The cube's volume and area with its edge rounded from `bottom` to `top`: each section
    /// across loses (1 − π/4) r²; each side face ∫ r dz, the end faces (1 − π/4) r² at their
    /// ends; the round, whose sections are quarter circles growing evenly, has the area
    /// ∫ r dz · ∫₀^{π/2} √(1 + r′² (1 − sin θ − cos θ)²) dθ.
    fn cube_rounded_exactly(bottom: f64, top: f64) -> (f64, f64) {
        let corner = 1.0 - PI / 4.0;
        let squares = 10.0 * (bottom * bottom + bottom * top + top * top) / 3.0;
        let along = 10.0 * (bottom + top) / 2.0;
        let slope = (top - bottom) / 10.0;
        let n = 4000;
        let f = |theta: f64| (1.0 + slope * slope * (1.0 - theta.sin() - theta.cos()).powi(2)).sqrt();
        let h = (PI / 2.0) / n as f64;
        let across = (0..=n).map(|k| f(k as f64 * h) * if k == 0 || k == n { 1.0 } else if k % 2 == 1 { 4.0 } else { 2.0 }).sum::<f64>() * h / 3.0;
        (1000.0 - corner * squares, 600.0 - 2.0 * along - corner * (bottom * bottom + top * top) + along * across)
    }

    /// A radius falling evenly to nothing at an end, 2 at z = 0 to 0 at z = 10: the round
    /// comes to a point at the cube's corner, part of an oblique circular cone with its apex
    /// there; the side faces each lose a triangle, the top face nothing. Exact to the last
    /// digits (the contact curves straight, the arcs' weights the same throughout), at either
    /// end of the edge; the radius growing from 1 to 2 as exactly.
    #[test]
    fn a_radius_falling_to_nothing_rounds_to_a_point() {
        for (bottom, top) in [(2.0, 0.0), (0.0, 2.0), (1.0, 2.0)] {
            let (model, rounded) = cube_rounded_between(bottom, top);
            let (volume, area) = (properties::volume(&model, rounded).mass, properties::area(&model, rounded).mass);
            let (exact_volume, exact_area) = cube_rounded_exactly(bottom, top);
            assert!((volume - exact_volume).abs() <= 1e-9 * exact_volume, "{bottom} to {top}: volume {volume} against {exact_volume}");
            assert!((area - exact_area).abs() <= 1e-9 * exact_area, "{bottom} to {top}: area {area} against {exact_area}");
            if bottom == 0.0 || top == 0.0 {
                // (The faces: the cube's six and the round.)
                assert_eq!(model.unique_subshapes(rounded, NodeKind::Face).len(), 7);
            }
        }
        // (The bench's figures for the vanishing round.)
        let (volume, area) = cube_rounded_exactly(2.0, 0.0);
        assert!((volume - 997.1386421786326).abs() < 1e-10 && (area - 594.8778376869467).abs() < 1e-10, "{volume} {area}");
    }
}

#[cfg(test)]
mod evolving_chamfer_tests {
    use super::*;
    use crate::geometry::ParametricCurve;
    use crate::primitives::{Cuboid, Cylinder};
    use crate::{properties, validity};
    use std::f64::consts::PI;

    /// The edge of `shape` through `p`.
    fn edge_through(model: &Model, shape: Shape, p: Point) -> Shape {
        model
            .unique_subshapes(shape, NodeKind::Edge)
            .into_iter()
            .find(|&e| {
                let (curve, first, last) = model.edge_curve(e).unwrap();
                (0..=64).any(|k| curve.point(first + (last - first) * k as f64 / 64.0).distance(p) < 1e-9)
            })
            .unwrap()
    }

    /// The face of `shape` whose surface passes through `p` with normal along `normal`.
    fn plane_face(model: &Model, shape: Shape, p: Point, normal: Vector) -> Shape {
        model
            .unique_subshapes(shape, NodeKind::Face)
            .into_iter()
            .find(|&f| matches!(model.surface(f), Some(Surface::Plane(plane)) if plane.distance(p) < 1e-9 && Vector::from(plane.normal()).cross(normal).length() < 1e-9))
            .unwrap()
    }

    /// A cube of side 10, its edge where x = 10 and y = 10 meet chamfered by d₁ = 1 + z/5 on
    /// the face x = 10 and 2 on the face y = 10: a hyperbolic paraboloid, the volume
    /// 1000 − ∫ d₁d₂/2 dz = 980, the area 556 plus the chamfer's
    /// ∫∫√(d₁² + d₂² + d₂²d₁′²(1 − s)²) ds dz = 28.681813375305474.
    #[test]
    fn a_cube_edge_chamfered_by_a_distance_growing_along_it() {
        let mut model = Model::new();
        let cube = Cuboid::from_corners(Point::ORIGIN, Point::new(10.0, 10.0, 10.0)).build(&mut model).unwrap();
        let edge = edge_through(&model, cube, Point::new(10.0, 10.0, 5.0));
        let face = plane_face(&model, cube, Point::new(10.0, 0.0, 0.0), Vector::new(1.0, 0.0, 0.0));
        // (The law from the edge's start as its curve runs.)
        let (curve, first, _) = model.edge_curve(edge).unwrap();
        let law = if curve.point(first).z < 5.0 { vec![(0.0, 1.0), (1.0, 3.0)] } else { vec![(0.0, 3.0), (1.0, 1.0)] };
        let chamfered = chamfer_evolving(&mut model, cube, &[EvolvingChamfer { edge, face: Some(face), first: law, second: vec![(0.0, 2.0)] }]).unwrap();
        let report = validity::check(&model, chamfered);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(&model, chamfered).mass;
        assert!((v - 980.0).abs() < 1e-8 * v, "{v}");
        let a = properties::area(&model, chamfered).mass;
        let exact = 556.0 + 28.681813375305474;
        assert!((a - exact).abs() < 1e-7 * a, "{a} against {exact}");
    }

    /// The half of the cylinder of radius 5 and height 6 on the side x ≥ 0, its curved rim
    /// chamfered by d = 3/2 + φ/π on both faces (1 to 2 round it): each section's area d²/2,
    /// its moment about the side d³/6, so by Pappus the volume
    /// 75π − ∫(5d²/2 − d³/6) dφ = 75π − 35π/6 + 5π/8; the area the flat faces' and the
    /// side's, 60 − 5/2 + ½∫(5 − d)² dφ + ∫5(6 − d) dφ + 25π/2, and the chamfer's, ruled
    /// between a spiral of Archimedes and a helix, 28.178752964207046 (by quadrature).
    #[test]
    fn a_semicircular_rim_chamfered_by_a_distance_growing_round_it() {
        let mut model = Model::new();
        let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::from_vector(Vector::new(0.0, -1.0, 0.0)));
        let half = Cylinder::new(5.0, 6.0).with_frame(frame).with_angle(PI).build(&mut model).unwrap();
        let rim = edge_through(&model, half, Point::new(5.0, 0.0, 6.0));
        let (curve, first, _) = model.edge_curve(rim).unwrap();
        let law = if curve.point(first).y < 0.0 { vec![(0.0, 1.0), (1.0, 2.0)] } else { vec![(0.0, 2.0), (1.0, 1.0)] };
        let chamfered = chamfer_evolving(&mut model, half, &[EvolvingChamfer { edge: rim, face: None, first: law.clone(), second: law }]).unwrap();
        let report = validity::check(&model, chamfered);
        assert!(report.problems.is_empty(), "{report:?}");
        let v = properties::volume(&model, chamfered).mass;
        let exact = 75.0 * PI - 35.0 * PI / 6.0 + 5.0 * PI / 8.0;
        assert!((v - exact).abs() < 1e-7 * exact, "{v} against {exact}");
        // (d runs linearly with φ, dφ = π dd: each integral by its antiderivative in d.)
        let d = |phi: f64| 1.5 + phi / PI;
        let integral = |f: &dyn Fn(f64) -> f64| PI * (f(d(PI / 2.0)) - f(d(-PI / 2.0)));
        let flat_top = 0.5 * integral(&|x: f64| -(5.0 - x).powi(3) / 3.0);
        let side = 5.0 * integral(&|x: f64| -(6.0 - x).powi(2) / 2.0);
        let exact = 60.0 - 2.5 + flat_top + side + 12.5 * PI + 28.178752964207046;
        let a = properties::area(&model, chamfered).mass;
        assert!((a - exact).abs() < 1e-7 * exact, "{a} against {exact}");
    }

    #[test]
    fn distance_laws_are_linear_between_their_pairs_and_beyond() {
        let law = DistanceLaw::new(&[(2.0, 1.0), (4.0, 2.0), (6.0, 4.0)]).unwrap();
        for (s, d) in [(0.0, 1.0), (0.25, 1.5), (0.5, 2.0), (0.75, 3.0), (1.0, 4.0), (-0.5, 0.0), (1.25, 5.0)] {
            assert!((law.at(s) - d).abs() < 1e-15, "{s}: {}", law.at(s));
        }
        assert!(DistanceLaw::new(&[(0.0, 1.0), (1.0, -1.0)]).is_err());
    }

    /// The box 5 x 4 x 6 and its edges: the one along z at (5, 4), and those along x and y
    /// at the top corner (5, 4, 6).
    fn box_and_corner_edges(model: &mut Model) -> (Shape, [Shape; 3]) {
        let b = Cuboid::new(5.0, 4.0, 6.0).build(model).unwrap();
        let along = |model: &Model, axis: usize| {
            model.unique_subshapes(b, NodeKind::Edge).into_iter().find(|&e| {
                let (p, q) = model.edge_vertices(e);
                let (p, q) = (model.point(p), model.point(q));
                let c = [5.0, 4.0, 6.0];
                let at = |p: Point, k: usize| [p.x, p.y, p.z][k];
                (0..3).all(|k| k == axis || (at(p, k) - c[k]).abs() < 1e-9 && (at(q, k) - c[k]).abs() < 1e-9)
            }).unwrap()
        };
        let edges = [along(model, 0), along(model, 1), along(model, 2)];
        (b, edges)
    }

    /// Round the edge of a box between faces 4 and 5 wide, a ball of radius `r` touches each
    /// face `r` from the edge: up to 4 it fits (the box less the corner's square less its
    /// quarter disc, along the edge's 6), past it the ball's contact leaves the face 4 wide
    /// with its centre outside the box, and no fillet is made (as OCCT makes none); also
    /// radius 100 (which once rounded the box away to nothing).
    #[test]
    fn a_fillet_wider_than_a_face_at_its_edge_is_refused() {
        for (radius, fits) in [(2.0, true), (3.99, true), (4.01, false), (4.5, false), (100.0, false)] {
            let mut model = Model::new();
            let (b, [_, _, edge]) = box_and_corner_edges(&mut model);
            let result = fillet(&mut model, b, &[edge], radius);
            assert_eq!(result.is_ok(), fits, "radius {radius}: {result:?}");
            if let Ok(r) = result {
                let expected = 120.0 - (radius * radius - PI * radius * radius / 4.0) * 6.0;
                let v = properties::volume(&model, r).mass;
                assert!((v - expected).abs() <= 1e-6 * expected, "radius {radius}: {v} against {expected}");
            }
        }
    }

    /// A ball growing evenly along the edge from 0.5 to `r`: refused where it outgrows the
    /// face 4 wide before the edge's end.
    #[test]
    fn a_variable_fillet_outgrowing_a_face_is_refused() {
        for (r, fits) in [(3.5, true), (4.5, false)] {
            let mut model = Model::new();
            let (b, [_, _, edge]) = box_and_corner_edges(&mut model);
            let result = fillet_linear(&mut model, b, &[(edge, 0.5, r)]);
            assert_eq!(result.is_ok(), fits, "{r}: {result:?}");
        }
    }

    /// Three edges meeting at a corner rounded at once, one of them by a ball too wide for the
    /// faces 4 and 6 wide at it: refused.
    #[test]
    fn one_radius_too_big_of_several_is_refused() {
        let mut model = Model::new();
        let (b, [x, y, z]) = box_and_corner_edges(&mut model);
        assert!(fillet_edges(&mut model, b, &[(x, 0.5), (y, 0.5), (z, 0.5)]).is_ok());
        let (b, [x, y, z]) = box_and_corner_edges(&mut model);
        // (The edge along x lies between the faces 4 and 6 wide.)
        assert!(fillet_edges(&mut model, b, &[(x, 4.2), (y, 0.5), (z, 0.5)]).is_err());
    }

    /// A chamfer cutting back `d` along both faces of the edge between faces 4 and 5 wide: up
    /// to 4 the box less the triangle d²/2 along the edge's 6; past it, the cut runs off the
    /// face 4 wide and is refused. So with two distances, the one along the face 4 wide past
    /// it.
    #[test]
    fn a_chamfer_deeper_than_its_face_is_refused() {
        for (d, fits) in [(2.0, true), (3.99, true), (4.01, false), (9.0, false)] {
            let mut model = Model::new();
            let (b, [_, _, edge]) = box_and_corner_edges(&mut model);
            let result = chamfer(&mut model, b, &[edge], d);
            assert_eq!(result.is_ok(), fits, "{d}: {result:?}");
            if let Ok(r) = result {
                let expected = 120.0 - d * d / 2.0 * 6.0;
                let v = properties::volume(&model, r).mass;
                assert!((v - expected).abs() <= 1e-6 * expected, "{d}: {v} against {expected}");
            }
        }
        // (The face x = 5 is 4 wide, the face y = 4 is 5 wide.)
        for (d1, d2, fits) in [(3.0, 4.5, true), (4.5, 3.0, false)] {
            let mut model = Model::new();
            let (b, [_, _, edge]) = box_and_corner_edges(&mut model);
            let face = model.unique_subshapes(b, NodeKind::Face).into_iter().find(|&f| matches!(model.surface(f), Some(Surface::Plane(p)) if Vector::from(p.normal()).x.abs() > 0.5 && (Point::new(5.0, 0.0, 0.0) - p.origin()).dot(Vector::from(p.normal())).abs() < 1e-9)).unwrap();
            let result = chamfer_edges(&mut model, b, &[ChamferedEdge { edge, size: ChamferSize::Distances(d1, d2), face: Some(face) }]);
            assert_eq!(result.is_ok(), fits, "{d1} {d2}: {result:?}");
            if let Ok(r) = result {
                let expected = 120.0 - d1 * d2 / 2.0 * 6.0;
                let v = properties::volume(&model, r).mass;
                assert!((v - expected).abs() <= 1e-6 * expected, "{d1} {d2}: {v} against {expected}");
            }
        }
    }
}

