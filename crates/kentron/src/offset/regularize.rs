//! Offsets whose faces pass through one another: an offset closing a notch narrower than
//! twice it moves the notch's faces through each other, and the faces around it (moved
//! and trimmed by their neighbours as if nothing closed) bound the space twice there, or
//! not at all. The offset is the space they wind round at least once.
//!
//! A face whose loops cross themselves is cut into simple pieces (a face of its plane
//! divided along its own edges), each covering the face as many times as its loops wind
//! round it; a face whose loops run the other way round (moved past its neighbours) covers
//! its plane the other way. All the pieces are split by one another into the cells they bound, and the
//! cells they wind round (along a ray from inside, the pieces left less those entered,
//! each counted as often as it covers) are joined.

use crate::error::Result;
use crate::geometry::surface::Surface;
use crate::heal::face_loops;
use crate::math::Point2;
use crate::topo::kernel::child_of;
use crate::topo::{FaceId, Kind, Model, Ref, ShellId, TypedId};

/// `solid`, an offset, where its faces pass through one another: the space they wind round
/// at least once; `solid` itself where no face's loops cross themselves.
pub(super) fn regularized(model: &mut Model, solid: Ref) -> Result<Ref> {
    if solid.kind() != Kind::Solid {
        // (A compound of one solid: that solid, regularized.)
        return match model.occurrences(&solid, Kind::Solid)?[..] {
            [one] if solid.kind() == Kind::Compound => {
                let done = regularized(model, one)?;
                if done == one {
                    return Ok(solid);
                }
                Ok(Ref::to(model.add_compound(&[done])?))
            }
            _ => Ok(solid),
        };
    }
    let faces: Vec<Ref> = face_uses(model, &solid)?;
    let mut found: Vec<Vec<(Ref, i32)>> = Vec::with_capacity(faces.len());
    for &face in &faces {
        found.push(simple_pieces(model, face)?);
    }
    let mut pieces: Vec<(Ref, i32)> = Vec::new();
    let mut split = false;
    for (f, &face) in found.into_iter().zip(&faces) {
        // (A face cut into pieces, or into one piece other than itself: its loops touching,
        // as a rim's outline and the hole cut out of it do where they run along one another.)
        split |= f.len() != 1 || f[0].1 != 1 || f[0].0.id != face.id;
        pieces.extend(f);
    }
    if !split {
        return Ok(solid);
    }
    // (Faces only reshaped, each one piece covering its surface once, as rims whose outline
    // and hole run along one another: the pieces sewn, where they make one sound solid.)
    if pieces.len() == faces.len() && pieces.iter().all(|&(_, t)| t == 1) {
        if let Some(sewn) = sewn_solid(model, solid, &pieces)? {
            return Ok(sewn);
        }
    }
    // The cells the pieces bound.
    let cell_faces: Vec<Ref> = pieces.iter().map(|&(f, _)| f).collect();
    let cells = crate::boolean::enclosed_solids(model, &cell_faces)?;
    let cells = model.occurrences(&cells, Kind::Solid)?;
    // The pieces as often as they cover (a copy for each time more), turned where they
    // cover the other way.
    let mut members = Vec::new();
    for &(face, times) in &pieces {
        let face = if times < 0 { face.flipped() } else { face };
        members.push(face);
        for _ in 1..times.unsigned_abs() {
            let copy = crate::modify::copy(model, face, false)?;
            members.push(copy);
        }
    }
    let counted = Ref::to(model.add_compound(&members)?);
    let classifier = crate::boolean::PointClassifier::new(model, counted)?;
    let mut kept = Vec::new();
    for &cell in &cells {
        let Some(p) = crate::boolean::point_inside(model, cell)? else { return Ok(solid) };
        match classifier.winding(p) {
            Some(w) if w >= 1 => kept.push(cell),
            Some(_) => {}
            None => return Ok(solid),
        }
    }
    if kept.is_empty() {
        return Err(crate::error::Error::InvalidInput("an offset leaving nothing (the offset is too large)".into()));
    }
    joined(model, &kept, true)
}

/// The cells joined: the faces two of them share are inside. Faces left in pieces are
/// merged where they lie on one surface (`same_surface_only`), or on the same geometry.
pub(super) fn joined(model: &mut Model, cells: &[Ref], same_surface_only: bool) -> Result<Ref> {
    let mut uses: std::collections::HashMap<crate::topo::AnyId, (Ref, usize)> = std::collections::HashMap::new();
    let mut order = Vec::new();
    for &cell in cells {
        for face in face_uses(model, &cell)? {
            let entry = uses.entry(face.id).or_insert_with(|| {
                order.push(face.id);
                (face, 0)
            });
            entry.1 += 1;
        }
    }
    let mut faces = Vec::new();
    for node in order {
        let (face, count) = uses[&node];
        if count == 1 {
            faces.push(child_of::<FaceId>(&face)?);
        }
    }
    let shell = model.add_shell(&faces)?;
    let joined = Ref::to(model.add_solid(&[crate::topo::Child::forward(shell)])?);
    let options = crate::unify::UnifyOptions { same_surface_only, ..Default::default() };
    crate::unify::unify_same_domain_with(model, joined, options)
}

/// `face` in simple pieces where its loops cross themselves (on a plane), each with how many
/// times the loops wind round it (pieces they do not cover left out); the face once
/// otherwise.
fn simple_pieces(model: &mut Model, face: Ref) -> Result<Vec<(Ref, i32)>> {
    let once = Ok(vec![(face, 1)]);
    let face_id = FaceId::from_any(face.id).expect("a face");
    let surface @ Surface::Plane(_) = model.face(face_id)?.surface().clone() else { return once };
    let Some(loops) = face_loops(model, face) else { return once };
    let polygons: Vec<Vec<Point2>> = loops.iter().map(|l| l.iter().flat_map(|u| (0..32).map(move |i| u.at(i as f64 / 32.0))).collect()).collect();
    // A face shrunk to nothing (its loops' area no wider than the tolerance along them, as
    // a slot's floor whose walls the offset brings together): it winds round nothing, and
    // drops out.
    if shrunk_to_nothing(&polygons) {
        return Ok(Vec::new());
    }
    if !crosses_itself(&polygons) {
        // (Its loops turned round, as where an offset moved the face past its neighbours:
        // it covers its surface the other way.)
        let area: f64 = polygons.iter().map(|p| signed_area(p)).sum();
        return Ok(vec![(face, if area < 0.0 { -1 } else { 1 })]);
    }
    // A face of the plane covering the loops, divided along their edges.
    let (mut lo, mut hi) = (Point2::new(f64::INFINITY, f64::INFINITY), Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
    for p in polygons.iter().flatten() {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    let margin = 0.1 * (hi - lo).length().max(1e-9);
    let cover = crate::make::face_on_domain(model, surface, lo.x - margin, hi.x + margin, lo.y - margin, hi.y + margin)?;
    let mut cuts = Vec::new();
    for u in loops.iter().flatten() {
        let Some((curve, (a, b))) = model.placed_curve(&Ref::to(u.edge))? else { continue };
        let (first, last) = (u.first.min(u.last), u.first.max(u.last));
        if (first - a.min(b)).abs() > 1e-9 * (1.0 + first.abs()) || (last - a.max(b)).abs() > 1e-9 * (1.0 + last.abs()) {
            // (A pcurve over another range than its edge's curve: not cut along.)
            return once;
        }
        cuts.push(crate::divide::Cut { pcurve: u.pcurve.clone(), curve, first, last });
    }
    let divided = crate::divide::divide_face(model, cover, &cuts)?;
    // (The pieces lie on the face's plane, and are used facing out as the face does.)
    let against = model.outward_against_normal(&face)?;
    let mut out = Vec::new();
    for piece in divided {
        let Some(q) = interior_point(model, piece) else { return once };
        let times = winding(&polygons, q);
        if times != 0 {
            let flipped = model.face(FaceId::from_any(piece.id).expect("a face"))?.flipped();
            out.push((Ref { reversed: against != flipped, ..piece }, times));
        }
    }
    Ok(out)
}

/// Whether the closed polygons' sides cross or touch (other than where neighbours meet):
/// loops running along one another (as a rim's outline and the hole cut out of it do where
/// the face's neighbours were not moved) bound pieces they wind round no times.
pub(super) fn crosses_itself(polygons: &[Vec<Point2>]) -> bool {
    let sides: Vec<(usize, usize, Point2, Point2)> = polygons
        .iter()
        .enumerate()
        .flat_map(|(k, p)| (0..p.len()).map(move |i| (k, i, p[i], p[(i + 1) % p.len()])))
        .collect();
    let cross = |a: Point2, b: Point2, c: Point2| (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    let (mut lo, mut hi) = (Point2::new(f64::INFINITY, f64::INFINITY), Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
    for p in polygons.iter().flatten() {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    let near = 1e-7 * (hi - lo).length();
    // (How far `p` is from the side `a`-`b`.)
    let off = |p: Point2, a: Point2, b: Point2| {
        let ab = b - a;
        let l = ab.x * ab.x + ab.y * ab.y;
        let t = if l > 0.0 { (((p.x - a.x) * ab.x + (p.y - a.y) * ab.y) / l).clamp(0.0, 1.0) } else { 0.0 };
        (Point2::new(a.x + t * ab.x, a.y + t * ab.y) - p).length()
    };
    // (Sides whose spans along x lie apart by more than they may be told apart by neither
    // cross nor touch: each side met only with those after it in the order of their left
    // ends that start before its right end, the rest left alone. Each pair's verdict is
    // the same whichever side comes first.)
    let left = |s: &(usize, usize, Point2, Point2)| s.2.x.min(s.3.x);
    let right = |s: &(usize, usize, Point2, Point2)| s.2.x.max(s.3.x);
    let mut order: Vec<usize> = (0..sides.len()).collect();
    order.sort_by(|&i, &j| left(&sides[i]).total_cmp(&left(&sides[j])));
    let apart = 2.0 * near + 1e-12 * (1.0 + lo.x.abs().max(hi.x.abs()));
    for (o, &i) in order.iter().enumerate() {
        let (k1, j1, a, b) = sides[i];
        let reach = right(&sides[i]) + apart;
        for &(k2, j2, c, d) in order[o + 1..].iter().map(|&j| &sides[j]) {
            if c.x.min(d.x) > reach {
                break;
            }
            let n = polygons[k1].len();
            if k1 == k2 && (j1 + 1) % n == j2 || k1 == k2 && (j2 + 1) % n == j1 {
                continue;
            }
            let (d1, d2, d3, d4) = (cross(c, d, a), cross(c, d, b), cross(a, b, c), cross(a, b, d));
            if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
                return true;
            }
            // (Touching: an end of one on the other. Sides of one loop two apart meet only
            // where the one between them is degenerate.)
            if off(a, c, d) <= near || off(b, c, d) <= near || off(c, a, b) <= near || off(d, a, b) <= near {
                let n = polygons[k1].len();
                let two_apart = k1 == k2 && ((j1 + 2) % n == j2 || (j2 + 2) % n == j1);
                if !two_apart {
                    return true;
                }
            }
        }
    }
    false
}

/// Whether the closed polygons enclose no area wider than the tolerance [`crosses_itself`]
/// takes (`1e-7` of their extent): twice their area over the length round them, the width
/// of a strip, below it.
fn shrunk_to_nothing(polygons: &[Vec<Point2>]) -> bool {
    let (mut lo, mut hi) = (Point2::new(f64::INFINITY, f64::INFINITY), Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
    for p in polygons.iter().flatten() {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    let near = 1e-7 * (hi - lo).length();
    let area: f64 = polygons.iter().map(|p| signed_area(p)).sum();
    let round: f64 = polygons.iter().map(|p| (0..p.len()).map(|i| (p[(i + 1) % p.len()] - p[i]).length()).sum::<f64>()).sum();
    round > 0.0 && 2.0 * area.abs() <= near * round
}

/// The polygon's area, positive where it runs anticlockwise.
pub(super) fn signed_area(p: &[Point2]) -> f64 {
    0.5 * (0..p.len()).map(|i| {
        let (a, b) = (p[i], p[(i + 1) % p.len()]);
        a.x * b.y - b.x * a.y
    }).sum::<f64>()
}

/// How many times the closed polygons wind round `q`.
pub(super) fn winding(polygons: &[Vec<Point2>], q: Point2) -> i32 {
    let ring = |polygon: &Vec<Point2>| polygon.iter().map(|p| [p.x, p.y]).collect::<Vec<_>>();
    polygons.iter().map(|polygon| crate::pieces::set3::winding(&ring(polygon), [q.x, q.y])).sum::<i64>() as i32
}

/// A point inside `face` in its parameters, well clear of its loops (as far from them as
/// the face's polygons sampled along them may stray from the curves).
fn interior_point(model: &Model, face: Ref) -> Option<Point2> {
    let loops = face_loops(model, Ref { reversed: false, ..face })?;
    let polygons: Vec<Vec<Point2>> = loops.iter().map(|l| l.iter().flat_map(|u| (0..32).map(move |i| u.at(i as f64 / 32.0))).collect()).collect();
    let closed: Vec<Vec<[f64; 2]>> = polygons.iter().filter(|p| !p.is_empty()).map(|p| p.iter().chain(&p[..1]).map(|q| [q.x, q.y]).collect()).collect();
    if closed.is_empty() {
        return None;
    }
    let [x, y] = crate::boolean::interior_uv(&closed);
    let q = Point2::new(x, y);
    (q.x.is_finite() && q.y.is_finite() && winding(&polygons, q) != 0).then_some(q)
}

/// The solid the `pieces` (faces of `solid` reshaped, one each) bound, sewn into as many
/// shells as `solid` has: the outermost facing out, the others in; `None` if they do not
/// sew so, or the solid is not sound.
fn sewn_solid(model: &mut Model, solid: Ref, pieces: &[(Ref, i32)]) -> Result<Option<Ref>> {
    let faces: Vec<Ref> = pieces.iter().map(|&(f, _)| f).collect();
    let size = crate::properties::bounding_box(model, solid).size().length().max(1.0);
    let Ok(sewn) = crate::sew::sew(model, &faces, &crate::sew::SewOptions { tolerance: 1e-7 * size, ..Default::default() }) else { return Ok(None) };
    let shells = model.occurrences(&sewn, Kind::Shell)?;
    if shells.len() != model.occurrences(&solid, Kind::Shell)?.len() || !shells.iter().all(|&s| crate::boolean::closed_shells(model, s)) {
        return Ok(None);
    }
    let mut volumes = Vec::with_capacity(shells.len());
    for &s in &shells {
        let one = Ref::to(model.add_solid(&[child_of::<ShellId>(&s)?])?);
        volumes.push(crate::properties::volume(model, one).mass);
    }
    let outer = (0..shells.len()).max_by(|&a, &b| volumes[a].abs().total_cmp(&volumes[b].abs())).expect("a shell");
    let mut children = Vec::with_capacity(shells.len());
    for (i, &s) in shells.iter().enumerate() {
        children.push(child_of::<ShellId>(&if (volumes[i] > 0.0) == (i == outer) { s } else { s.flipped() })?);
    }
    let out = Ref::to(model.add_solid(&children)?);
    Ok(crate::validity::check(model, out).is_valid().then_some(out))
}

/// Every use of a face at or below `root` (through compounds, solid groups, solids and
/// shells; embedded parts left out), each as often as it is used, with orientation and
/// placement composed along the way.
fn face_uses(model: &Model, root: &Ref) -> Result<Vec<Ref>> {
    let mut out = Vec::new();
    let mut stack = vec![*root];
    while let Some(r) = stack.pop() {
        if r.kind() == Kind::Face {
            out.push(r);
            continue;
        }
        if !r.kind().can_contain(Kind::Face) {
            continue;
        }
        let children = model.children(r.id)?;
        for c in children.into_iter().rev().filter(|c| !c.embedded) {
            let c = Ref { reversed: c.reversed ^ r.reversed, ..c };
            stack.push(match &r.placement {
                Some(t) => c.placed(t),
                None => c,
            });
        }
    }
    Ok(out)
}
