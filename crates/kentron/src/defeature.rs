//! Removing features of a solid: faces (a hole's, a boss's, a step's) taken away, the faces
//! around them carried on over where they were to close the solid again.
//!
//! The faces next to the removed ones are extended on their surfaces (a plane far across
//! the features, a cylinder or cone all round and along, a sphere or torus whole), and
//! with the removed faces they split space into cells. The gaps are the cells against the
//! removed faces (reaching as far as the faces carried on close them: a sloping face
//! carried on up to the wall across, where a top is removed): one outside the solid is a
//! hole or pocket, filled; one inside is a boss, cut away. The faces lying on one surface are merged after, so that each face
//! around a feature is carried on over it as one face.

use crate::error::{Error, Result};
use crate::geometry::surface::Surface;
use crate::geometry::ParametricSurface;
use crate::math::{BoundingBox, Point, Transformable};
use crate::topo::{AnyId, EdgeId, FaceId, History, Kind, Model, Record, Ref, SolidId, TypedId};

/// A solid with features removed: the result, and what became of the solid's faces, edges
/// and vertices (those of the features deleted, faces around them modified).
pub struct Removed {
    pub shape: Ref,
    pub history: History,
}

/// `shape` (a solid, or a compound or compsolid of solids) without the faces `faces`, the
/// faces around them carried on over where they were; several solids sharing faces where
/// they meet still.
pub fn remove_faces(model: &mut Model, shape: Ref, faces: &[Ref]) -> Result<Removed> {
    let solids = subs(model, shape, Kind::Solid);
    if solids.is_empty() {
        return Err(Error::InvalidInput("features are removed from solids".into()));
    }
    let faces_of: Vec<Vec<Ref>> = solids.iter().map(|&s| subs(model, s, Kind::Face)).collect();
    let all: Vec<Ref> = subs(model, shape, Kind::Face);
    let removed: Vec<Ref> = all.iter().copied().filter(|f| faces.iter().any(|g| g.id == f.id)).collect();
    if removed.is_empty() {
        return Err(Error::InvalidInput("no faces of the solid to remove".into()));
    }
    let classifiers: Vec<crate::boolean::PointClassifier> = solids.iter().map(|&s| crate::boolean::PointClassifier::new(model, s)).collect::<Result<_>>()?;
    let mut fill: Vec<Vec<Ref>> = vec![Vec::new(); solids.len()];
    let mut cut: Vec<Vec<Ref>> = vec![Vec::new(); solids.len()];
    let mut around: Vec<Ref> = Vec::new();
    // Each feature with the faces around it, carried on over it as far as their box: the
    // sheets whose cells close the gap it leaves.
    let mut ids: crate::hashing::FastMap<crate::topo::AnyId, u64> = Default::default();
    let mut id = |a: crate::topo::AnyId| {
        let n = ids.len() as u64;
        *ids.entry(a).or_insert(n)
    };
    let infos: Vec<crate::pieces::set29::FaceInfo> = all
        .iter()
        .map(|&f| {
            let b = crate::properties::bounding_box(model, f);
            crate::pieces::set29::FaceInfo {
                edges: subs(model, f, Kind::Edge).iter().map(|e| id(e.id)).collect(),
                bounds: ([b.min.x, b.min.y, b.min.z], [b.max.x, b.max.y, b.max.z]),
                removed: removed.iter().any(|g| g.id == f.id),
            }
        })
        .collect();
    let groups: Vec<Vec<Ref>> = features(model, &removed);
    let indices: Vec<Vec<usize>> = groups.iter().map(|g| g.iter().filter_map(|f| all.iter().position(|a| a.id == f.id)).collect()).collect();
    let mut every: Vec<(Vec<Ref>, Vec<Ref>, Vec<Ref>)> = Vec::new();
    for (feature, hood) in groups.into_iter().zip(crate::pieces::set29::neighbourhoods(&infos, &indices)) {
        let next: Vec<Ref> = hood.around.iter().map(|&i| all[i]).collect();
        let (lo, hi) = hood.bounds;
        let near = BoundingBox::new(Point::new(lo[0], lo[1], lo[2]), Point::new(hi[0], hi[1], hi[2]));
        let mut sheets: Vec<Ref> = feature.clone();
        for &f in &next {
            sheets.push(extended(model, f, &near)?);
        }
        every.push((feature, next, sheets));
    }
    for (feature, next, sheets) in every {
        let cells = crate::boolean::enclosed_solids(model, &sheets)?;
        let cells = subs(model, cells, Kind::Solid);
        let mut found = false;
        for &cell in &cells {
            if !touches(model, cell, &feature) {
                continue;
            }
            let Some(p) = crate::boolean::point_inside(model, cell)? else { continue };
            let locations: Vec<crate::boolean::PointLocation> = classifiers.iter().map(|c| c.locate(p)).collect();
            if let Some(k) = locations.iter().position(|&l| l == crate::boolean::PointLocation::Inside) {
                // (A gap inside the solid is part of it, never the whole of it: a cell holding
                // as much is the solid's own body, which faces carried on all round (a sphere
                // or a torus whole, a cylinder round its axis) enclose too.)
                let whole = crate::properties::volume(model, solids[k]).mass;
                if crate::properties::volume(model, cell).mass >= whole * (1.0 - 1e-9) {
                    continue;
                }
                cut[k].push(cell);
                found = true;
            } else if locations.iter().all(|&l| l == crate::boolean::PointLocation::Outside) {
                // (A gap lies outside the solids altogether: a cell reaching into one, as
                // the space a sphere carried on whole encloses below the base it stood on,
                // is none, wherever its point came to lie.)
                if overlaps(model, cell, &solids)? {
                    continue;
                }
                let mine = |k: usize| feature.iter().copied().filter(|f| faces_of[k].iter().any(|g| g.id == f.id)).collect::<Vec<_>>();
                let k = (0..solids.len()).find(|&k| touches(model, cell, &mine(k))).unwrap_or(0);
                fill[k].push(cell);
                found = true;
            }
        }
        if !found {
            return Err(Error::Failed("removing features: the faces around them do not close over them".into()));
        }
        for f in next {
            if !around.iter().any(|a| a.id == f.id) {
                around.push(f);
            }
        }
    }
    let mut results = Vec::with_capacity(solids.len());
    for (k, &solid) in solids.iter().enumerate() {
        if fill[k].is_empty() && cut[k].is_empty() {
            results.push(solid);
            continue;
        }
        results.push(closed_over(model, solid, &fill[k], &cut[k], &around)?);
    }
    // Several solids: made to share their faces again where they meet (split where one
    // meets part of another's), in a shape of the input's kind.
    let (result, solid_images) = if let [one] = results[..] {
        (one, vec![one])
    } else {
        let cells = crate::boolean::cells(model, &results)?;
        let mut images = Vec::with_capacity(results.len());
        for k in 0..results.len() {
            let mine: Vec<Ref> = cells.iter().filter(|c| c.inside[k] && c.inside.iter().filter(|&&i| i).count() == 1).map(|c| c.shape).collect();
            let [solid] = mine[..] else {
                return Err(Error::Failed("removing features: the solids overlap after".into()));
            };
            images.push(subs(model, solid, Kind::Solid).first().copied().unwrap_or(solid));
        }
        let out = if shape.kind() == Kind::SolidGroup {
            let members = images.iter().map(crate::topo::kernel::child_of::<SolidId>).collect::<std::result::Result<Vec<_>, _>>()?;
            Ref::to(model.add_solid_group(&members)?)
        } else {
            Ref::to(model.add_compound(&images)?)
        };
        (out, images)
    };
    let mut records = history(model, shape, &removed, result);
    if solids.len() > 1 {
        for (&solid, &image) in solids.iter().zip(&solid_images) {
            if image.id != solid.id {
                records.push(Record::changed_into(solid.id, image.id));
            }
        }
    }
    let mut history = History::new();
    history.push_step("removefeatures", records);
    Ok(Removed { shape: result, history })
}

/// `solid` with the gaps `fill` filled and `cut` cut away, the faces on one surface merged.
fn closed_over(model: &mut Model, solid: Ref, fill: &[Ref], cut: &[Ref], around: &[Ref]) -> Result<Ref> {
    let mut result = solid;
    for &cell in fill {
        result = crate::boolean::union(model, result, cell)?;
    }
    for &cell in cut {
        result = crate::boolean::difference(model, result, cell)?;
    }
    let options = crate::unify::UnifyOptions { same_surface_only: true, ..Default::default() };
    let result = crate::unify::unify_same_domain_with(model, result, options)?;
    // (Then the faces it made or changed merged where their surfaces are alike (a face
    // carried on and the piece of another on the same sphere); the solid's other faces kept
    // as they are.)
    let untouched: crate::hashing::FastSet<AnyId> = subs(model, solid, Kind::Face)
        .into_iter()
        .map(|f| f.id)
        .collect::<crate::hashing::FastSet<AnyId>>()
        .intersection(&subs(model, result, Kind::Face).into_iter().map(|f| f.id).collect())
        .copied()
        .filter(|n| !around.iter().any(|a| a.id == *n))
        .collect();
    let options = crate::unify::UnifyOptions { faces: true, edges: false, same_surface_only: false };
    let result = crate::unify::unify_same_domain_keeping(model, result, options, &untouched)?;
    // (Then edges running on one curve merged, wherever they came from: an edge of a face
    // carried on meets the one it continues end to end.)
    let options = crate::unify::UnifyOptions { faces: false, edges: true, same_surface_only: false };
    crate::unify::unify_same_domain_with(model, result, options)
}

/// `face` carried on over the neighbourhood `near` on its surface (a plane across it, a
/// cylinder or cone round its axis and along it, a sphere or torus whole); the face itself
/// on other surfaces.
fn extended(model: &mut Model, face: Ref, near: &BoundingBox) -> Result<Ref> {
    let Some(surface) = surface_of(model, face).cloned() else { return Ok(face) };
    let corners: Vec<Point> = [near.min.x, near.max.x]
        .into_iter()
        .flat_map(|x| [near.min.y, near.max.y].into_iter().flat_map(move |y| [near.min.z, near.max.z].into_iter().map(move |z| Point::new(x, y, z))))
        .collect();
    let size = (near.max - near.min).length().max(1e-9);
    let range = |values: &mut dyn Iterator<Item = f64>| {
        let (lo, hi) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(v), b.max(v)));
        (lo - size, hi + size)
    };
    let tau = std::f64::consts::TAU;
    let (u0, u1, v0, v1) = match &surface {
        Surface::Plane(_) => {
            let uvs: Vec<(f64, f64)> = corners.iter().filter_map(|&p| surface.parameters(p)).collect();
            let (u0, u1) = range(&mut uvs.iter().map(|uv| uv.0));
            let (v0, v1) = range(&mut uvs.iter().map(|uv| uv.1));
            (u0, u1, v0, v1)
        }
        Surface::Cylinder(_) => {
            let (v0, v1) = range(&mut corners.iter().filter_map(|&p| surface.parameters(p)).map(|uv| uv.1));
            (0.0, tau, v0, v1)
        }
        Surface::Cone(c) => {
            // (Along the generators on the face's side of the apex.)
            let (v0, v1) = range(&mut corners.iter().filter_map(|&p| surface.parameters(p)).map(|uv| uv.1));
            let (_, _, fv0, fv1) = FaceId::from_any(face.id).map_or((0.0, 0.0, 0.0, 0.0), |f| model.face_uv_bounds(f));
            let apex = -c.radius() / c.semi_angle_sin_cos().0;
            let (v0, v1) = if 0.5 * (fv0 + fv1) > apex { (v0.max(apex + 1e-6 * size), v1) } else { (v0, v1.min(apex - 1e-6 * size)) };
            (0.0, tau, v0, v1)
        }
        Surface::Sphere(_) => (0.0, tau, -std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2),
        Surface::Torus(_) => (0.0, tau, 0.0, tau),
        _ => return Ok(face),
    };
    let big = crate::make::face_on_domain(model, surface, u0, u1, v0, v1)?;
    Ok(Ref { reversed: face.reversed, ..big })
}

/// Whether `cell` shares some volume with one of `solids`.
fn overlaps(model: &mut Model, cell: Ref, solids: &[Ref]) -> Result<bool> {
    let negligible = 1e-6 * crate::properties::volume(model, cell).mass;
    for &solid in solids {
        let common = crate::boolean::intersection(model, cell, solid)?;
        if !subs(model, common, Kind::Solid).is_empty() && crate::properties::volume(model, common).mass > negligible {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `cell` lies against one of `faces`: a point inside one of its faces is on one
/// of them.
fn touches(model: &Model, cell: Ref, faces: &[Ref]) -> bool {
    subs(model, cell, Kind::Face).iter().any(|&f| {
        let Some(p) = face_point(model, f) else { return false };
        faces.iter().any(|&g| on_face(model, g, p))
    })
}

/// `faces` in features: those joined by edges together.
fn features(model: &Model, faces: &[Ref]) -> Vec<Vec<Ref>> {
    let edges: Vec<std::collections::HashSet<AnyId>> = faces.iter().map(|&f| subs(model, f, Kind::Edge).into_iter().map(|e| e.id).collect()).collect();
    let mut feature_of: Vec<Option<usize>> = vec![None; faces.len()];
    let mut out: Vec<Vec<Ref>> = Vec::new();
    for start in 0..faces.len() {
        if feature_of[start].is_some() {
            continue;
        }
        let id = out.len();
        feature_of[start] = Some(id);
        let mut stack = vec![start];
        let mut members = Vec::new();
        while let Some(i) = stack.pop() {
            members.push(faces[i]);
            for j in 0..faces.len() {
                if feature_of[j].is_none() && !edges[i].is_disjoint(&edges[j]) {
                    feature_of[j] = Some(id);
                    stack.push(j);
                }
            }
        }
        out.push(members);
    }
    out
}

/// Whether `p` lies on `face`.
fn on_face(model: &Model, face: Ref, p: Point) -> bool {
    crate::boolean::PointClassifier::new(model, face).is_ok_and(|c| c.locate(p) == crate::boolean::PointLocation::Boundary)
}

/// A point inside `face`.
fn face_point(model: &Model, face: Ref) -> Option<Point> {
    let surface = surface_of(model, face)?;
    let loops = crate::heal::face_loops(model, Ref { reversed: false, ..face })?;
    let u = loops.first()?.first()?;
    let ahead = u.at(0.5 + 1e-3) - u.at(0.5 - 1e-3);
    let uv = u.at(0.5);
    Some(surface.point(uv.x - 0.5 * ahead.y, uv.y + 0.5 * ahead.x))
}

/// What became of `solid`'s faces, edges and vertices in `result` (the records of one
/// step): kept where they are in it, modified into its faces on their surfaces (faces around
/// the features), else deleted.
fn history(model: &Model, solid: Ref, removed: &[Ref], result: Ref) -> Vec<Record> {
    let mut records: Vec<Record> = Vec::new();
    // (What each original was changed into, as recorded.)
    let mut modified: std::collections::HashMap<AnyId, Vec<AnyId>> = Default::default();
    let record = |records: &mut Vec<Record>, modified: &mut std::collections::HashMap<AnyId, Vec<AnyId>>, original: AnyId, images: &[AnyId]| {
        if images.is_empty() {
            records.push(Record::deleted(original));
            return;
        }
        for &i in images {
            records.push(Record::changed_into(original, i));
        }
        modified.entry(original).or_default().extend_from_slice(images);
    };
    let in_result: std::collections::HashSet<AnyId> = [Kind::Face, Kind::Edge, Kind::Vertex]
        .iter()
        .flat_map(|&k| subs(model, result, k))
        .map(|s| s.id)
        .collect();
    let result_faces = subs(model, result, Kind::Face);
    let original_faces = subs(model, solid, Kind::Face);
    // (Edges below.)
    for kind in [Kind::Face, Kind::Vertex] {
        for s in subs(model, solid, kind) {
            if in_result.contains(&s.id) {
                continue;
            }
            let images: Vec<AnyId> = if kind == Kind::Face && !removed.iter().any(|r| r.id == s.id) {
                let surface = surface_of(model, s);
                let alike: Vec<Ref> = result_faces.iter().copied().filter(|f| surface.is_some() && surface_of(model, *f) == surface).collect();
                let mut images: Vec<Ref> = alike.iter().copied().filter(|&f| face_point(model, s).is_some_and(|p| on_face(model, f, p))).collect();
                // (And the pieces of it carried on that another solid split off, where it
                // meets that one in part: new faces on its surface holding none of the
                // originals, next to its images.)
                let fresh: Vec<Ref> = alike
                    .iter()
                    .copied()
                    .filter(|&f| !images.iter().any(|i| i.id == f.id) && !in_result_before(model, solid, f.id))
                    .filter(|&f| !original_faces.iter().any(|&o| surface_of(model, o) == surface && face_point(model, o).is_some_and(|p| on_face(model, f, p))))
                    .collect();
                if !images.is_empty() {
                    let mut grown = true;
                    while grown {
                        grown = false;
                        for &f in &fresh {
                            if images.iter().any(|i| i.id == f.id) {
                                continue;
                            }
                            let edges: Vec<AnyId> = subs(model, f, Kind::Edge).into_iter().map(|e| e.id).collect();
                            if images.iter().any(|&i| subs(model, i, Kind::Edge).iter().any(|e| edges.contains(&e.id))) {
                                images.push(f);
                                grown = true;
                            }
                        }
                    }
                }
                images.into_iter().map(|f| f.id).collect()
            } else {
                Vec::new()
            };
            record(&mut records, &mut modified, s.id, &images);
        }
    }
    // Edges: an edge of the solid's that is gone, modified into the result's edges along it
    // (the parts of it left, carried on); and the edges of a modified face reaching off the
    // solid's edges (made where features were, or carried on past them) generated from that
    // face.
    let originals: Vec<Ref> = subs(model, solid, Kind::Edge);
    let boxes: Vec<BoundingBox> = originals.iter().map(|&o| crate::properties::bounding_box(model, o).enlarged(1e-6)).collect();
    let result_edges: Vec<Ref> = subs(model, result, Kind::Edge).into_iter().filter(|e| !degenerate(model, *e)).collect();
    let samples = |model: &Model, e: Ref| -> Vec<Point> {
        let Ok(Some((curve, (first, last)))) = model.placed_curve(&e) else { return Vec::new() };
        (1..8).map(|k| crate::geometry::ParametricCurve::point(&curve, first + (last - first) * k as f64 / 8.0)).collect()
    };
    for &o in &originals {
        if in_result.contains(&o.id) {
            continue;
        }
        let along = samples(model, o);
        let near = BoundingBox::from_points(along.iter().copied()).enlarged(1e-6);
        let images: Vec<AnyId> = result_edges
            .iter()
            .filter(|e| !in_result_before(model, solid, e.id))
            .filter(|&&e| crate::properties::bounding_box(model, e).enlarged(1e-6).overlaps(&near))
            .filter(|&&e| along.iter().any(|&p| on_edge(model, p, e)) || samples(model, e).iter().any(|&p| on_edge(model, p, o)))
            .filter(|&&e| samples(model, e).iter().all(|&p| on_carrier(model, p, o)))
            .map(|e| e.id)
            .collect();
        record(&mut records, &mut modified, o.id, &images);
    }
    // (Each result face's original, where it is a modified face's image.)
    let modified_from: Vec<(AnyId, AnyId)> = subs(model, solid, Kind::Face)
        .into_iter()
        .filter_map(|f| modified.get(&f.id).map(|images| images.iter().map(|&i| (i, f.id)).collect::<Vec<_>>()))
        .flatten()
        .collect();
    for f in subs(model, solid, Kind::Face) {
        let Some(images) = modified.get(&f.id).cloned() else { continue };
        let mut made: Vec<AnyId> = Vec::new();
        for image in result_faces.iter().filter(|g| images.contains(&g.id)) {
            for e in subs(model, *image, Kind::Edge) {
                if in_result_before(model, solid, e.id) || degenerate(model, e) || made.contains(&e.id) {
                    continue;
                }
                // (Between this face and another modified one: not a seam of its own.)
                let others = result_faces
                    .iter()
                    .filter(|g| !images.contains(&g.id) && subs(model, **g, Kind::Edge).iter().any(|x| x.id == e.id))
                    .filter(|g| modified_from.iter().any(|(i, o)| *i == g.id && *o != f.id))
                    .count();
                if others == 0 {
                    continue;
                }
                if samples(model, e).iter().any(|&p| !originals.iter().zip(&boxes).any(|(&o, b)| b.contains(p) && on_edge(model, p, o))) {
                    made.push(e.id);
                }
            }
        }
        // (Generated from the face: made from it, the face itself changed into its images.)
        records.extend(made.into_iter().map(|e| Record::made_from(f.id, e)));
    }
    records
}

/// Whether `p` lies on `edge`.
fn on_edge(model: &Model, p: Point, edge: Ref) -> bool {
    let Ok(Some((curve, (first, last)))) = model.placed_curve(&Ref { placement: None, ..edge }) else { return false };
    let local = p.transformed(&edge.transform().inverse());
    crate::geometry::extrema::nearest_on_curve(local, &curve, first.min(last), first.max(last)).distance <= 1e-6
}

/// Whether `p` lies on the curve `edge` runs along (anywhere along it).
fn on_carrier(model: &Model, p: Point, edge: Ref) -> bool {
    use crate::geometry::ParametricCurve;
    let Ok(Some((curve, (first, last)))) = model.placed_curve(&Ref { placement: None, ..edge }) else { return false };
    // (A trimmed curve as the curve it trims.)
    let curve = match curve {
        crate::geometry::curve::Curve::Trimmed(t) => t.basis().clone(),
        c => c,
    };
    let local = p.transformed(&edge.transform().inverse());
    let span = (last - first).abs().max(1.0);
    let (lo, hi) = match (curve.is_periodic(), &curve) {
        (true, _) => (curve.first_parameter(), curve.last_parameter()),
        (false, crate::geometry::curve::Curve::Line(_)) => (first.min(last) - 1e6 * span, first.max(last) + 1e6 * span),
        _ => (curve.first_parameter().max(first.min(last) - span), curve.last_parameter().min(first.max(last) + span)),
    };
    crate::geometry::extrema::nearest_on_curve(local, &curve, lo, hi).distance <= 1e-6
}

/// Whether `node` is one of `solid`'s own (kept as it was).
fn in_result_before(model: &Model, solid: Ref, node: AnyId) -> bool {
    subs(model, solid, node.kind()).iter().any(|s| s.id == node)
}

/// The distinct occurrences of `kind` at or below `r`.
fn subs(model: &Model, r: Ref, kind: Kind) -> Vec<Ref> {
    model.occurrences(&r, kind).unwrap_or_default()
}

/// The surface of the face `r` refers to (unplaced).
fn surface_of(model: &Model, r: Ref) -> Option<&Surface> {
    model.face(FaceId::from_any(r.id)?).ok().map(|f| f.surface())
}

/// Whether the edge `r` refers to is degenerate (has no curve).
fn degenerate(model: &Model, r: Ref) -> bool {
    EdgeId::from_any(r.id).and_then(|e| model.edge(e).ok()).is_some_and(|e| e.is_degenerate())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::{Direction, Frame, Vector};
    use crate::primitives::{Cuboid, Cylinder, Sphere};
    use std::f64::consts::PI;

    /// The faces of `shape` on planes.
    fn flats(model: &Model, shape: Ref) -> Vec<Ref> {
        subs(&model, shape, Kind::Face).into_iter().filter(|&f| matches!(surface_of(&model, f), Some(Surface::Plane(_)))).collect()
    }

    fn check(model: &Model, shape: Ref, volume: f64) {
        let report = crate::validity::check(model, shape);
        assert!(report.is_valid(), "{report:?}");
        let v = crate::properties::volume(model, shape).mass;
        assert!((v - volume).abs() <= 1e-9 * volume, "volume {v}, expected {volume}");
    }

    /// A plate's three holes removed, in models with more and more made in them before: each
    /// time the same faces in the same order, whatever ids the nodes on the way took.
    #[test]
    fn the_faces_left_come_in_one_order() {
        let mut orders = Vec::new();
        for earlier in 0..24 {
            let mut model = Model::new();
            for _ in 0..earlier {
                Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
            }
            let corners = [(0.0, 0.0), (6.35, 0.0), (6.35, 7.29), (0.0, 7.29)].map(|(x, y)| Point::new(x, y, 0.0));
            let sides: Vec<Ref> = (0..4).map(|i| crate::make::edge_between(&mut model, corners[i], corners[(i + 1) % 4]).unwrap()).collect();
            let mut wires = vec![crate::make::wire(&mut model, &sides).unwrap()];
            for (x, r) in [(1.59, 0.58), (3.175, 0.35), (4.76, 0.6)] {
                let circle = crate::geometry::curve::Circle::new(Frame::new(Point::new(x, 3.65, 0.0), -Direction::Z, Direction::X), r);
                let round = crate::make::edge_from_curve(&mut model, crate::geometry::curve::Curve::Circle(circle)).unwrap();
                wires.push(crate::make::wire(&mut model, &[round]).unwrap());
            }
            let plane = Surface::Plane(crate::geometry::surface::Plane::from_frame(Frame::WORLD));
            let face = crate::make::face_bounded_on(&mut model, plane, &wires).unwrap();
            let plate = crate::sweep::extrude(&mut model, face, Vector::new(0.0, 0.0, 3.15)).unwrap().shape;
            let holes: Vec<Ref> = subs(&model, plate, Kind::Face).into_iter().filter(|&f| matches!(surface_of(&model, f), Some(Surface::Cylinder(_)))).collect();
            assert_eq!(holes.len(), 3);
            let whole = remove_faces(&mut model, plate, &holes).unwrap().shape;
            let middles: Vec<[i64; 3]> = subs(&model, whole, Kind::Face)
                .into_iter()
                .map(|f| {
                    let b = crate::properties::bounding_box(&model, f);
                    let middle = |a: f64, b: f64| (50.0 * (a + b)).round() as i64;
                    [middle(b.min.x, b.max.x), middle(b.min.y, b.max.y), middle(b.min.z, b.max.z)]
                })
                .collect();
            assert_eq!(middles.len(), 6);
            orders.push(middles);
        }
        assert!(orders.iter().all(|o| *o == orders[0]), "{orders:?}");
    }

    /// A ball with a flat milled on it, the flat deleted: the sphere carried on over it is the
    /// ball again (not the cut-off cap, the sphere whole bounding the ball's own body too).
    #[test]
    fn a_balls_flat_deleted() {
        let mut model = Model::new();
        let ball = Sphere::new(5.0).build(&mut model).unwrap();
        let above = Cuboid::from_corners(Point::new(-10.0, -10.0, 3.0), Point::new(10.0, 10.0, 10.0)).build(&mut model).unwrap();
        let milled = crate::boolean::difference(&mut model, ball, above).unwrap();
        let flat = flats(&model, milled);
        let removed = remove_faces(&mut model, milled, &flat).unwrap();
        check(&model, removed.shape, 4.0 / 3.0 * PI * 125.0);
    }

    /// A shaft with two flats milled on opposite sides, both deleted: the shaft again.
    #[test]
    fn a_shafts_two_flats_deleted() {
        let mut model = Model::new();
        let shaft = Cylinder::new(5.0, 20.0).build(&mut model).unwrap();
        let a = Cuboid::from_corners(Point::new(4.0, -10.0, 5.0), Point::new(10.0, 10.0, 15.0)).build(&mut model).unwrap();
        let b = Cuboid::from_corners(Point::new(-10.0, -10.0, 5.0), Point::new(-4.0, 10.0, 15.0)).build(&mut model).unwrap();
        let milled = crate::boolean::difference(&mut model, shaft, a).unwrap();
        let milled = crate::boolean::difference(&mut model, milled, b).unwrap();
        let sides: Vec<Ref> = flats(&model, milled)
            .into_iter()
            .filter(|&f| matches!(surface_of(&model, f), Some(Surface::Plane(p)) if p.normal().z().abs() < 0.5))
            .collect();
        let ledges: Vec<Ref> = flats(&model, milled)
            .into_iter()
            .filter(|&f| {
                let c = crate::properties::area(&model, f).center_of_mass;
                (c.z - 5.0).abs() < 1e-9 || (c.z - 15.0).abs() < 1e-9
            })
            .collect();
        let feature: Vec<Ref> = sides.into_iter().chain(ledges).collect();
        let removed = remove_faces(&mut model, milled, &feature).unwrap();
        check(&model, removed.shape, PI * 25.0 * 20.0);
    }

    /// The round under a dome removed: the cylinder and the sphere carried on to meet. (The
    /// sphere, whole, reaches below the base, a cell there that is no gap of the solid's.)
    #[test]
    fn the_round_under_a_dome_removed() {
        use crate::math::{Direction, Frame};
        let mut model = Model::new();
        // (A cylinder of radius 3 to a sphere of radius 5 centred on its axis at the base,
        // the rim between rounded by 0.5.)
        let up = Frame::new(Point::ORIGIN, Direction::Z, Direction::X);
        let shaft = crate::primitives::Cylinder::new(3.0, 10.0).with_frame(up).build(&mut model).unwrap();
        let ball = crate::primitives::Sphere::new(5.0).with_frame(up).build(&mut model).unwrap();
        let part = crate::boolean::intersection(&mut model, shaft, ball).unwrap();
        let rim = subs(&model, part, Kind::Edge)
            .into_iter()
            .find(|&e| subs(&model, e, Kind::Vertex).iter().all(|&v| (model.placed_point(&v).unwrap().z - 4.0).abs() < 1e-6))
            .unwrap();
        let rounded = crate::blend::fillet_all(&mut model, part, &[rim], 0.5).unwrap();
        let round: Vec<Ref> = subs(&model, rounded, Kind::Face).into_iter().filter(|&f| matches!(surface_of(&model, f), Some(Surface::Torus(_)))).collect();
        assert_eq!(round.len(), 1);
        let removed = remove_faces(&mut model, rounded, &round).unwrap();
        check(&model, removed.shape, PI * 9.0 * 4.0 + PI * 1.0 * 1.0 * (15.0 - 1.0) / 3.0);
    }
}
