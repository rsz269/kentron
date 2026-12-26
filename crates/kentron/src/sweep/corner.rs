//! Pipes along spines with corners (where the tangent jumps), the profile turned at each
//! corner with the spine: by the least rotation taking the tangent before the corner onto
//! the tangent after it, about their common normal.
//!
//! Each edge of the spine is swept on its own, the profile carried from each to the next. At
//! a mitred corner ([`Corner::Mitred`]) the two sweeps are carried on past it and trimmed
//! where they cross. At a round one ([`Corner::Rounded`]) the part of the profile outside the
//! corner is turned about the axis through it, filling where the sweeps part, and inside it
//! the sweeps are trimmed where they cross (those of a face united).

use crate::error::{Error, Result};
use crate::geometry::curve::Curve;
use crate::geometry::ParametricCurve;
use crate::math::{Axis, Direction, Point, Transform, Transformable, Vector};
use crate::topo::{AnyId, Kind, Model, Ref};
use crate::{boolean, make, properties, tolerance};

use super::pipe::SpinePiece;
use super::shapes;
use super::Corner;

/// The profile swept along `pieces`, going round their corners as `corner` says.
pub(super) fn pipe_cornered(model: &mut Model, profile: Ref, pieces: &[SpinePiece], corner: Corner) -> Result<Ref> {
    // Edges of the spine too short to matter (a millionth of it, where files leave a step
    // back and forth) are left out: they would make corners turning right back.
    let length = |p: &SpinePiece| {
        let middle = p.curve.point(0.5 * (p.first + p.last));
        p.curve.point(p.first).distance(middle) + middle.distance(p.curve.point(p.last))
    };
    let total: f64 = pieces.iter().map(length).sum();
    let pieces: Vec<SpinePiece> = pieces
        .iter()
        .filter(|p| length(p) > 1e-6 * total)
        .map(|p| SpinePiece { curve: p.curve.clone(), first: p.first, last: p.last, gap: p.gap })
        .collect();
    let pieces = &pieces[..];
    let n = pieces.len();
    // Each piece's start and end, with the tangent there.
    let ends: Vec<(Point, Vector, Point, Vector)> = pieces
        .iter()
        .map(|p| {
            let (a, ta) = p.point_tangent(0.0)?;
            let (b, tb) = p.point_tangent(1.0)?;
            Ok((a, ta, b, tb))
        })
        .collect::<Result<_>>()?;
    // A spine closed on itself goes round a corner (or on smoothly) where it closes too.
    // (Within the vertex it closes on: its tolerance is the first piece's gap.)
    let closed = n > 1 && ends[n - 1].2.distance(ends[0].0) <= tolerance::LINEAR.max(2.0 * pieces[0].gap);
    let wanted_shell = profile.kind() == Kind::Wire;
    let face = match profile.kind() {
        Kind::Face => profile,
        // (An open wire is swept as it is: its shell's pieces cut at mitres and sewn.)
        Kind::Wire => make::planar_face(model, profile).unwrap_or(profile),
        kind => return Err(Error::InvalidInput(format!("a pipe round corners sweeps a wire or a face, not a {kind:?}"))),
    };
    // Where the profile stands at the start of each piece.
    let (k0, s0) = super::pipe::section_placement(model, face, pieces)?;
    let mut starts = vec![Transform::IDENTITY; n];
    starts[k0] = carried(&pieces[k0], s0, 0.0)?;
    for k in k0 + 1..n {
        starts[k] = turn(ends[k - 1].2, ends[k - 1].3, ends[k].1) * carried(&pieces[k - 1], 0.0, 1.0)? * starts[k - 1];
    }
    for k in (0..k0).rev() {
        let end = turn(ends[k].2, ends[k].3, ends[k + 1].1).inverse() * starts[k + 1];
        starts[k] = carried(&pieces[k], 1.0, 0.0)? * end;
    }
    // The profile's points, and how far turning the section at the junction after piece k
    // moves it: its angle times how far the section there lies from the axis it turns about.
    let profile_samples: Vec<Point> = shapes::distinct(model, &face, Kind::Edge).unwrap_or_default().into_iter().filter_map(|e| shapes::curve_of(model, &e).ok().flatten())
        .flat_map(|(c, a, b)| (0..=16).map(move |i| c.point(a + (b - a) * i as f64 / 16.0)).collect::<Vec<_>>())
        .collect();
    let turn_shift = |k: usize| -> Result<f64> {
        let (p, t1, t2) = (ends[k].2, ends[k].3, ends[(k + 1) % n].1);
        let angle = t1.dot(t2).clamp(-1.0, 1.0).acos();
        let axis = t1.cross(t2);
        let at_end = carried(&pieces[k], 0.0, 1.0)? * starts[k];
        let off_axis = |q: Point| match Direction::try_from_vector(axis) {
            Some(d) => (q - p).cross(Vector::from(d)).length(),
            None => q.distance(p),
        };
        Ok(angle * profile_samples.iter().map(|&q| off_axis(q.transformed(&at_end))).fold(0.0, f64::max))
    };
    // The corners: after piece k (and before the next), where the spine turns, and turning
    // the section moves it beyond the tolerance (the junction's own, where the spine's edges
    // meet only within it); turned less, the pieces go on smoothly, meeting within it.
    let corners: Vec<usize> = (0..n)
        .filter(|&k| k + 1 < n || closed)
        .filter(|&k| ends[k].3.dot(ends[(k + 1) % n].1) < 1.0 - 1e-12)
        .map(|k| Ok((k, turn_shift(k)?)))
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .filter(|&(k, shift)| shift > tolerance::LINEAR.max(pieces[(k + 1) % n].gap))
        .map(|(k, _)| k)
        .collect();
    // (Where the spine's edges meet only within their vertices' tolerances, or turn too little
    // to be corners, the section carried from piece to piece shifts by as much at each: the
    // sweeps' ends, and round a closed spine the last's end and the first's start, meet only
    // within their sum.)
    let mut drift: f64 = pieces.iter().map(|p| p.gap).sum();
    for k in (0..n).filter(|&k| (k + 1 < n || closed) && !corners.contains(&k)) {
        drift += turn_shift(k)?;
    }
    // A corner turning nearly back (by more than 150°) between pieces not both straight has
    // no mitre to speak of: the plane bisecting it lies nearly along both pieces, and a curved
    // one crosses it again near the corner. There the pieces are joined as round a round
    // corner.
    let straight = |p: &SpinePiece| matches!(p.curve, Curve::Line(_));
    let turns_back = corners.iter().any(|&k| {
        ends[k].3.dot(ends[(k + 1) % n].1) < 150f64.to_radians().cos() && !(straight(&pieces[k]) && straight(&pieces[(k + 1) % n]))
    });
    // Round corners the profile lies all inside of (up to the axis at most) have no knee:
    // the pieces are trimmed against each other there, as at a mitre. Where all are so, the
    // pipe is mitred (an open profile's too: one leaning in from the spine).
    let all_inside = matches!(face.kind(), Kind::Face | Kind::Wire)
        && !corners.is_empty()
        && corners.iter().all(|&k| {
            let (p, t1, t2) = (ends[k].2, ends[k].3, ends[(k + 1) % n].1);
            carried(&pieces[k], 0.0, 1.0).is_ok_and(|t| section_beyond(model, face, &(t * starts[k]), p, t1, t2) <= 0.0)
        });
    // (An open profile: trimmed where the pieces cross, as round corners trim the part
    // inside, the corners all inside or not; there a piece
    // shorter than the section reaches inside its corners winds back, as offsets do.)
    let open_trimmed = face.kind() == Kind::Wire && (corner == Corner::Rounded || all_inside);
    if (corner == Corner::Rounded && !all_inside) || turns_back || open_trimmed {
        return rounded(model, face, pieces, &ends, &starts, &corners, closed, wanted_shell, drift);
    }
    for &k in &corners {
        let a = |v: Vector| {
            let u = v.normalized();
            [u.x, u.y, u.z]
        };
        let turns_back = crate::pieces::set24::turns_back(a(ends[k].3), a(ends[(k + 1) % n].1));
        if turns_back {
            return Err(Error::InvalidInput("a pipe's spine turns back on itself at a corner".into()));
        }
    }
    // How far the profile reaches from the spine (where it stands).
    let reach = {
        let b = properties::bounding_box(model, face);
        let p = pieces[k0].curve.point(pieces[k0].first + (pieces[k0].last - pieces[k0].first) * s0);
        let corners = [b.min.x, b.max.x].into_iter().flat_map(|x| [b.min.y, b.max.y].into_iter().flat_map(move |y| [b.min.z, b.max.z].into_iter().map(move |z| Point::new(x, y, z))));
        corners.map(|q| q.distance(p)).fold(0.0, f64::max)
    };
    let half_angle = |k: usize| 0.5 * ends[k].3.dot(ends[(k + 1) % n].1).clamp(-1.0, 1.0).acos();
    let bisector = |k: usize| {
        let normal = ends[k].3 + ends[(k + 1) % n].1;
        (ends[k].2, normal * (1.0 / normal.length()))
    };
    // How far past corner `c` the piece before it reaches the bisecting plane (and before
    // it, back along its tangent, the piece after: the profile oblique to the spine, they
    // are not each other's mirror images): the farthest of the profile's points there, along
    // the tangent, and half as far again (the piece may curve away).
    let profile_points: Vec<Point> = {
        let mut points = Vec::new();
        for e in shapes::distinct(model, &face, Kind::Edge)? {
            if let Some((curve, a, b)) = shapes::curve_of(model, &e)? {
                points.extend((0..=16).map(|i| curve.point(a + (b - a) * i as f64 / 16.0)));
            }
        }
        points
    };
    let extension = |c: usize| -> Result<f64> {
        let at_end = carried(&pieces[c], 0.0, 1.0)? * starts[c];
        let (p, normal) = bisector(c);
        let cos = ends[c].3.dot(normal);
        let farthest = profile_points.iter().map(|&q| -(q.transformed(&at_end) - p).dot(normal) / cos).fold(0.0, f64::max);
        Ok(1.5 * farthest + 1e-3 * reach)
    };
    let extension_back = |c: usize| -> Result<f64> {
        let next = (c + 1) % n;
        let (p, normal) = bisector(c);
        let cos = ends[next].1.dot(normal);
        let farthest = profile_points.iter().map(|&q| (q.transformed(&starts[next]) - p).dot(normal) / cos).fold(0.0, f64::max);
        Ok(1.5 * farthest + 1e-3 * reach)
    };
    // Each piece swept, carried on past its corners and cut there by the plane bisecting
    // the corner: the profile turned at the corner, its section there is the next piece's.
    // The pieces' faces are sewn (not fused: faces of two pieces lying in one plane stay
    // two faces, meeting at the corner), less the sections where the pieces meet.
    let spine_length: f64 = pieces.iter().map(length).sum();
    let plane_size = 4.0 * (reach + spine_length);
    let cut = |model: &mut Model, part: Ref, (p, normal): (Point, Vector), keep_before: bool| -> Result<Ref> {
        let plane = crate::geometry::surface::Plane::new(p, Direction::try_from_vector(normal).ok_or_else(|| Error::Failed("a corner of no direction".into()))?);
        let (u, v) = plane.parameters(p);
        let bound = make::face_on_domain(model, crate::geometry::surface::Surface::Plane(plane), u - plane_size, u + plane_size, v - plane_size, v + plane_size)?;
        // (The side dropped: past the plane for the piece before the corner.)
        let away = if keep_before { normal } else { -normal };
        let half = crate::primitives::half_space(model, bound, p + away * (1e-3 * plane_size))?;
        boolean::difference(model, part, half)
    };
    // Where consecutive pieces meet (after piece k): the plane bisecting a corner, else
    // the section of the profile carried there (the same for both).
    let profile_plane = super::pipe::profile_plane(model, face);
    let section_plane = |k: usize| -> Result<Option<(Point, Vector)>> {
        if corners.contains(&k) {
            return Ok(Some(bisector(k)));
        }
        let at_end = carried(&pieces[k], 0.0, 1.0)? * starts[k];
        Ok(profile_plane.map(|(c, n)| (c.transformed(&at_end), n.transformed(&at_end))))
    };
    let lies_in = |model: &Model, f: Ref, (p, normal): (Point, Vector)| {
        let unit = normal * (1.0 / normal.length());
        matches!(shapes::surface_of(model, &f), Ok(crate::geometry::surface::Surface::Plane(_)))
            && shapes::distinct(model, &f, Kind::Vertex)
                .unwrap_or_default()
                .iter()
                .all(|v| shapes::point_of(model, v).is_ok_and(|q| (q - p).dot(unit).abs() <= 1e3 * tolerance::LINEAR))
    };
    let mut faces: Vec<Ref> = Vec::new();
    // (Each piece also as swept, carried on past its corners, uncut: for the other way of
    // joining them, below.)
    let mut extended: Vec<(Ref, (f64, f64))> = Vec::new();
    for (k, piece) in pieces.iter().enumerate() {
        let previous = (k + n - 1) % n;
        let joined_before = k > 0 || closed;
        let joined_after = k + 1 < n || closed;
        let before = if joined_before && corners.contains(&previous) { extension_back(previous)? } else { 0.0 };
        let after = if corners.contains(&k) { extension(k)? } else { 0.0 };
        let spine = carried_on_edge(model, piece, before, after)?;
        let start = if before > 0.0 { carried_back(piece, before)? * starts[k] } else { starts[k] };
        let swept = super::pipe(model, face.placed(&start), spine)?.shape;
        extended.push((swept, (before, after)));
        let mut part = swept;
        if before > 0.0 {
            part = cut(model, part, bisector(previous), false)?;
        }
        if after > 0.0 {
            part = cut(model, part, bisector(k), true)?;
        }
        // Its faces, less those where it meets the pieces either side.
        let mut dropped: Vec<(Point, Vector)> = Vec::new();
        if joined_before {
            dropped.extend(section_plane(previous)?);
        }
        if joined_after {
            dropped.extend(section_plane(k)?);
        }
        for f in shapes::distinct(model, &part, Kind::Face)? {
            if !dropped.iter().any(|&plane| lies_in(model, f, plane)) {
                faces.push(f);
            }
        }
    }
    // (Within the cuts' edges' tolerances: on curved pieces the two cuts' curves of a joint,
    // each fitted on its own, agree only that closely.)
    let gap = faces
        .iter()
        .flat_map(|f| shapes::distinct(model, f, Kind::Edge).unwrap_or_default())
        .map(|e| shapes::tolerance_of(model, &e).unwrap_or(0.0))
        .fold(0.0, f64::max);
    let options = crate::sew::SewOptions { tolerance: (2.0 * gap).clamp(1e-6, 1e-3 * reach.max(1e-9)), ..Default::default() };
    let sewn = crate::sew::sew(model, &faces, &options)?;
    let shells = shapes::distinct(model, &sewn, Kind::Shell)?;
    if face.kind() == Kind::Wire {
        let [shell] = shells[..] else {
            return Err(Error::Failed("a pipe of an open profile round mitred corners whose pieces do not sew".into()));
        };
        return Ok(shell);
    }
    let closed_up = |model: &Model, shell: Ref| -> Result<bool> {
        let mut uses: std::collections::HashMap<AnyId, usize> = std::collections::HashMap::new();
        for f in model.refs_below(&shell, Kind::Face)? {
            for (_, e) in shapes::face_sides(model, &f)? {
                *uses.entry(e.id).or_default() += 1;
            }
        }
        Ok(uses.values().all(|&u| u == 2))
    };
    let solid = match shells[..] {
        [shell] if closed_up(model, shell)? => outward_solid(model, shell)?,
        // Where the pieces' sections at a corner differ (curved pieces, each cut by the
        // plane on its own): the pieces carried on past those corners fused, what is left of
        // either beyond a plane dropped (cut by the plane at corners between straight pieces,
        // whose sections there are one: their faces meeting along it).
        _ => {
            let joint = |k: usize, toward_next: bool| {
                let (p, normal) = bisector(k);
                let length = extended[k].1 .1.max(extended[(k + 1) % n].1 .0);
                (p, if toward_next { normal } else { -normal }, 2.0 * (reach + length))
            };
            let straight = |k: usize| matches!(pieces[k].curve, Curve::Line(_));
            let flat = |c: usize| straight(c) && straight((c + 1) % n);
            let mut carried_on = Vec::with_capacity(n);
            for (k, &(swept, (before, after))) in extended.iter().enumerate() {
                let previous = (k + n - 1) % n;
                let mut part = swept;
                if before > 0.0 && flat(previous) {
                    part = cut(model, part, bisector(previous), false)?;
                }
                if after > 0.0 && flat(k) {
                    part = cut(model, part, bisector(k), true)?;
                }
                carried_on.push(part);
            }
            let mut result = carried_on[0];
            for k in 1..n {
                let mut planes = vec![joint(k - 1, true)];
                if closed && k == n - 1 {
                    planes.push(joint(k, false));
                }
                result = joined(model, result, carried_on[k], &planes)?;
            }
            let options = crate::unify::UnifyOptions { same_surface_only: true, ..Default::default() };
            let result = crate::unify::unify_same_domain_with(model, result, options)?;
            let solids = shapes::distinct(model, &result, Kind::Solid)?;
            let [solid] = solids[..] else {
                return Err(Error::Failed("a pipe round corners whose pieces do not join".into()));
            };
            solid
        }
    };
    if !wanted_shell {
        return Ok(solid);
    }
    // The boundary less the ends (where the profile stands at the spine's ends).
    let caps: Vec<(Point, Vector)> = match (closed, profile_plane) {
        (false, Some((centre, normal))) => {
            let at_end = carried(&pieces[n - 1], 0.0, 1.0)? * starts[n - 1];
            vec![(centre.transformed(&starts[0]), normal.transformed(&starts[0])), (centre.transformed(&at_end), normal.transformed(&at_end))]
        }
        _ => Vec::new(),
    };
    let kept: Vec<Ref> = shapes::distinct(model, &solid, Kind::Face)?.into_iter().filter(|&f| !caps.iter().any(|&plane| lies_in(model, f, plane))).collect();
    shapes::add_shell(model, &kept)
}

/// The pipe round its corners (after the pieces `corners`): each piece swept on its own,
/// and at each corner the profile turned about the axis through it square to both
/// tangents; their faces sewn, with the ends closed for a
/// solid.
#[allow(clippy::too_many_arguments)]
fn rounded(
    model: &mut Model,
    face: Ref,
    pieces: &[SpinePiece],
    ends: &[(Point, Vector, Point, Vector)],
    starts: &[Transform],
    corners: &[usize],
    closed: bool,
    wanted_shell: bool,
    drift: f64,
) -> Result<Ref> {
    let n = pieces.len();
    // A face swept: the union of the pieces' solids (overlapping inside each corner) and
    // the knees (filling it outside), less the ends for a shell.
    if face.kind() == Kind::Face {
        // Each corner: its point, tangents, the direction out of it (square to the tangent
        // before, away from the one after) and how far the section at it reaches that way.
        let corner_at = |model: &Model, k: usize| -> Result<(Point, Vector, Vector, Vector, f64, f64)> {
            let (p, t1, t2) = (ends[k].2, ends[k].3, ends[(k + 1) % n].1);
            let away = t1 * t1.dot(t2) - t2;
            let outside = away * (1.0 / away.length().max(1e-300));
            let at_end = carried(&pieces[k], 0.0, 1.0)? * starts[k];
            let b = properties::bounding_box(model, face.placed(&at_end));
            let size = (b.max - b.min).length().max(1e-9);
            let beyond = section_beyond(model, face, &at_end, p, t1, t2);
            Ok((p, t1, t2, outside, size, beyond))
        };
        // (No knee at a corner the section lies all inside of, up to the axis at most.)
        let mut knee = vec![false; n];
        for &k in corners {
            knee[k] = corner_at(model, k)?.5 > 0.0;
        }
        let mut solid: Option<Ref> = None;
        for (k, piece) in pieces.iter().enumerate() {
            let spine = carried_on_edge(model, piece, 0.0, 0.0)?;
            let mut parts = vec![super::pipe(model, face.placed(&starts[k]), spine)?.shape];
            if corners.contains(&k) && knee[k] {
                // The part of the section outside the corner, past the axis, turned round it
                // (the rest turns inside the pieces, which overlap there).
                let (p, t1, t2, outside, size, _) = corner_at(model, k)?;
                let axis = t1.cross(t2);
                let angle = axis.length().atan2(t1.dot(t2));
                let section = face.placed(&(carried(piece, 0.0, 1.0)? * starts[k]));
                let plane = crate::geometry::surface::Plane::new(p, Direction::from_vector(outside));
                let (u, v) = plane.parameters(p);
                let bound = make::face_on_domain(model, crate::geometry::surface::Surface::Plane(plane), u - 4.0 * size, u + 4.0 * size, v - 4.0 * size, v + 4.0 * size)?;
                let inside = crate::primitives::half_space(model, bound, p - outside * (1e-3 * size))?;
                let outer = boolean::difference(model, section, inside)?;
                for f in shapes::distinct(model, &outer, Kind::Face)? {
                    parts.push(super::revolve(model, f, Axis::new(p, Direction::from_vector(axis)), angle)?.shape);
                }
            }
            for part in parts {
                solid = Some(match solid {
                    None => part,
                    Some(s) => boolean::union(model, s, part)?,
                });
            }
        }
        let solids = shapes::distinct(model, &solid.expect("a piece"), Kind::Solid)?;
        let [solid] = solids[..] else {
            return Err(Error::Failed("a pipe round corners whose pieces do not join".into()));
        };
        if !wanted_shell {
            return Ok(solid);
        }
        let caps: Vec<(Point, Vector)> = match (closed, super::pipe::profile_plane(model, face)) {
            (false, Some((centre, normal))) => {
                let at_end = carried(&pieces[n - 1], 0.0, 1.0)? * starts[n - 1];
                vec![(centre.transformed(&starts[0]), normal.transformed(&starts[0])), (centre.transformed(&at_end), normal.transformed(&at_end))]
            }
            _ => Vec::new(),
        };
        let in_cap = |model: &Model, f: Ref| {
            matches!(shapes::surface_of(model, &f), Ok(crate::geometry::surface::Surface::Plane(_)))
                && caps.iter().any(|&(p, t)| {
                    shapes::distinct(model, &f, Kind::Vertex)
                        .unwrap_or_default()
                        .iter()
                        .all(|v| shapes::point_of(model, v).is_ok_and(|q| (q - p).dot(t * (1.0 / t.length())).abs() <= 1e3 * tolerance::LINEAR))
                })
        };
        let kept: Vec<Ref> = shapes::distinct(model, &solid, Kind::Face)?.into_iter().filter(|&f| !in_cap(model, f)).collect();
        let shell = shapes::add_shell(model, &kept)?;
        return Ok(shell);
    }
    // (`face` an open wire swept as it is.)
    let wires: Vec<Ref> = if face.kind() == Kind::Wire {
        vec![face]
    } else {
        // (The face's loops as free-standing wires, run as the face runs them.)
        let mut wires = Vec::new();
        for l in shapes::loops_of(model, &face)? {
            wires.push(Ref { reversed: face.reversed, placement: face.placement, ..Ref::to(model.wire_from_loop(l)?) });
        }
        wires
    };
    let [wire] = wires[..] else {
        return Err(Error::InvalidInput("round corners of pipes with profiles with holes are not supported yet".into()));
    };
    use crate::pieces::set30;
    let straight = |p: &SpinePiece| matches!(p.curve, Curve::Line(_));
    let size = {
        let chords: Vec<f64> = pieces.iter().map(|p| p.curve.point(p.first).distance(p.curve.point(p.last))).collect();
        let b = properties::bounding_box(model, wire.placed(&starts[0]));
        set30::working_size((b.max - b.min).length(), &chords)
    };
    // Each corner: whether the section reaches inside it (the pieces' sweeps trimmed where
    // they cross there), and whether they cross in the plane bisecting it.
    let mut trimmed = vec![false; n];
    let mut in_plane = vec![false; n];
    for &k in corners {
        let (p, t1, t2) = (ends[k].2, ends[k].3, ends[(k + 1) % n].1);
        let at_end = carried(&pieces[k], 0.0, 1.0)? * starts[k];
        let reach = set30::CornerReach {
            inside: section_reach(model, wire, &at_end, p, -outside_of(t1, t2)),
            along: section_reach(model, wire, &at_end, p, t1),
            back: section_reach(model, wire, &at_end, p, -t1),
            straight: [straight(&pieces[k]), straight(&pieces[(k + 1) % n])],
        };
        (trimmed[k], in_plane[k]) = set30::corner_kind(reach);
    }
    // A half-space bounded by the plane through `p` square to `normal`, on the side it points to.
    let half = |model: &mut Model, p: Point, normal: Vector| -> Result<Ref> {
        let plane = crate::geometry::surface::Plane::new(p, Direction::from_vector(normal));
        let (u, v) = plane.parameters(p);
        let bound = make::face_on_domain(model, crate::geometry::surface::Surface::Plane(plane), u - size, u + size, v - size, v + size)?;
        crate::primitives::half_space(model, bound, p + normal * (1e-3 * size))
    };
    let bisector = |k: usize| {
        let normal = ends[k].3 + ends[(k + 1) % n].1;
        (ends[k].2, normal * (1.0 / normal.length()))
    };
    let mut swept = Vec::with_capacity(n);
    for (k, piece) in pieces.iter().enumerate() {
        let spine = carried_on_edge(model, piece, 0.0, 0.0)?;
        swept.push(super::pipe(model, wire.placed(&starts[k]), spine)?.shape);
    }
    // Whether face `f` has an edge on the section at `p` (square to `t`) on the side `inside`
    // points to: a piece of a sweep carried past where the next one crosses it.
    // (Near `p`: as far from it as the section reaches (the profile from where it stands),
    // not on another section in its plane.)
    let reach = {
        let points: Vec<Point> = shapes::distinct(model, &wire, Kind::Edge).unwrap_or_default().into_iter().filter_map(|e| shapes::curve_of(model, &e).ok().flatten())
            .flat_map(|(c, a, b)| (0..=16).map(move |i| c.point(a + (b - a) * i as f64 / 16.0)).collect::<Vec<_>>())
            .collect();
        let (k0, s0) = super::pipe::section_placement(model, wire, pieces)?;
        let spine_point = pieces[k0].curve.point(pieces[k0].first + (pieces[k0].last - pieces[k0].first) * s0);
        points.iter().map(|q| q.distance(spine_point)).fold(0.0, f64::max)
    };
    // (On the section's curves, not on the plane square to the spine there: a profile
    // leaning along the spine does not lie in it.)
    let section_curves = |model: &Model, at: &Transform| -> Vec<Curve> {
        shapes::distinct(model, &wire, Kind::Edge).unwrap_or_default().into_iter().filter_map(|e| shapes::curve_of(model, &e).ok().flatten()).map(|(c, _, _)| c.transformed(at)).collect()
    };
    let on_section = |section: &[Curve], q: Point| {
        section.iter().any(|c| crate::geometry::extrema::point_curve(q, c).first().is_some_and(|f| f.distance <= 1e-9 * size))
    };
    let past_crossing = |model: &Model, f: Ref, section: &[Curve], p: Point, inside: Vector| {
        shapes::distinct(model, &f, Kind::Edge).unwrap_or_default().into_iter().any(|e| {
            let Ok(Some((curve, a, b))) = shapes::curve_of(model, &e) else { return false };
            let ends = [curve.point(a), curve.point(0.5 * (a + b)), curve.point(b)];
            ends.iter().all(|&q| on_section(section, q) && q.distance(p) <= 1.01 * reach + 1e-9 * size) && (ends[1] - p).dot(inside) > 1e-9 * size
        })
    };
    // The section's curves at each piece's start and end, and the corners as the pieces see
    // them.
    let mut at_start: Vec<Vec<Curve>> = Vec::with_capacity(n);
    let mut at_end_curves: Vec<Vec<Curve>> = Vec::with_capacity(n);
    let mut at_end: Vec<Transform> = Vec::with_capacity(n);
    for (k, piece) in pieces.iter().enumerate() {
        let end = carried(piece, 0.0, 1.0)? * starts[k];
        at_start.push(section_curves(model, &starts[k]));
        at_end_curves.push(section_curves(model, &end));
        at_end.push(end);
    }
    let gap = 2.0 * pieces.iter().map(|p| p.gap).fold(0.0, f64::max);
    let parts = CornerParts { n, wire, swept: &swept, ends, at_start: &at_start, at_end_curves: &at_end_curves, at_end: &at_end, gap, past: &past_crossing, half: &half };
    for &k in corners {
        if trimmed[k] && !in_plane[k] && crate::pieces::set31::trimming_fails(&mut CornerKernel { model, parts: &parts }, k, n).map_err(Error::Failed)? {
            return Err(Error::Failed("a pipe whose pieces cross inside a corner without cutting each other apart".into()));
        }
    }
    let mut faces: Vec<Ref> = Vec::new();
    for (k, piece) in pieces.iter().enumerate() {
        let previous = (k + n - 1) % n;
        let next = (k + 1) % n;
        let trimmed_before = (k > 0 || closed) && corners.contains(&previous) && trimmed[previous];
        let trimmed_after = corners.contains(&k) && trimmed[k];
        // What is kept: from where the piece before crosses this one to where the one after
        // does. Where the two cross (the piece shorter than the section reaches inside its
        // corners, its offset turned round), between them the other way: the sweep winds
        // back on itself there, as offsets past where they collapse (the cells it closes
        // wound round no times).
        let kept = if (!trimmed_before || in_plane[previous]) && (!trimmed_after || in_plane[k]) {
            match (trimmed_before, trimmed_after) {
                (false, false) => vec![swept[k]],
                (true, false) => {
                    let (p, normal) = bisector(previous);
                    let before = half(model, p, -normal)?;
                    vec![boolean::difference(model, swept[k], before)?]
                }
                (false, true) => {
                    let (p, normal) = bisector(k);
                    let past = half(model, p, normal)?;
                    vec![boolean::difference(model, swept[k], past)?]
                }
                (true, true) => {
                    let (pa, na) = bisector(previous);
                    let (pb, nb) = bisector(k);
                    let after = half(model, pa, na)?;
                    let after_start = boolean::intersection(model, swept[k], after)?;
                    let before_start = boolean::difference(model, swept[k], after)?;
                    let past = half(model, pb, nb)?;
                    vec![boolean::difference(model, after_start, past)?, boolean::intersection(model, before_start, past)?]
                }
            }
        } else {
            crate::pieces::set31::trimmed_faces(&mut CornerKernel { model, parts: &parts }, k, n, trimmed_before, trimmed_after).map_err(Error::Failed)?
        };
        for shape in &kept {
            faces.extend(shapes::distinct(model, shape, Kind::Face)?);
        }
        if corners.contains(&k) {
            faces.extend(crate::pieces::set31::knee(&mut CornerKernel { model, parts: &parts }, k, trimmed[k]).map_err(Error::Failed)?);
        }
    }
    if !closed && !wanted_shell && face.kind() == Kind::Face {
        let at_end = carried(&pieces[n - 1], 0.0, 1.0)? * starts[n - 1];
        faces.push(face.placed(&starts[0]));
        faces.push(face.placed(&at_end));
    }
    let faces: Vec<Ref> = faces.into_iter().map(|f| if f.placement.is_none() { f } else { crate::modify::copy(model, f, false).unwrap_or(f) }).collect();
    let options = crate::sew::SewOptions { tolerance: (2.0 * drift).max(crate::sew::SewOptions::default().tolerance), ..Default::default() };
    let sewn = crate::sew::sew(model, &faces, &options)?;
    let shells = shapes::distinct(model, &sewn, Kind::Shell)?;
    let [shell] = shells[..] else {
        return Err(Error::Failed("a pipe round corners whose pieces do not sew".into()));
    };
    // (Where the spine's edges meet only within their shared vertices' tolerances, the
    // pieces' sweeps and the corners' meet as closely: the tolerances raised to cover that.)
    if pieces.iter().any(|p| p.gap > tolerance::LINEAR) {
        super::pipe::cover_gaps(model, shell)?;
    }
    if wanted_shell || face.kind() == Kind::Wire {
        return Ok(shell);
    }
    outward_solid(model, shell)
}

/// The solid `shell` bounds, the shell turned where it faces inwards (its volume negative).
fn outward_solid(model: &mut Model, shell: Ref) -> Result<Ref> {
    let solid = shapes::add_solid(model, &[shell])?;
    if properties::volume(model, solid).mass < 0.0 {
        return shapes::add_solid(model, &[shell.flipped()]);
    }
    Ok(solid)
}

/// What the pipe round corners keeps of its pieces' sweeps and its knees, for the clean-room
/// trimming and knee.
struct CornerParts<'a> {
    n: usize,
    wire: Ref,
    swept: &'a [Ref],
    ends: &'a [(Point, Vector, Point, Vector)],
    at_start: &'a [Vec<Curve>],
    at_end_curves: &'a [Vec<Curve>],
    at_end: &'a [Transform],
    gap: f64,
    past: &'a dyn Fn(&Model, Ref, &[Curve], Point, Vector) -> bool,
    half: &'a dyn Fn(&mut Model, Point, Vector) -> Result<Ref>,
}

impl CornerParts<'_> {
    /// Corner `k`: between piece `k` and the next.
    fn corner(&self, k: usize) -> crate::pieces::set32::Corner {
        let (p, t1, t2) = (self.ends[k].2, self.ends[k].3, self.ends[(k + 1) % self.n].1);
        let unit = |v: Vector| v * (1.0 / v.length());
        let (t1, t2) = (unit(t1), unit(t2));
        crate::pieces::set32::Corner { p: [p.x, p.y, p.z], t1: [t1.x, t1.y, t1.z], t2: [t2.x, t2.y, t2.z] }
    }
}

struct CornerKernel<'a, 'm> {
    model: &'m mut Model,
    parts: &'a CornerParts<'a>,
}

fn vector(v: [f64; 3]) -> Vector {
    Vector::new(v[0], v[1], v[2])
}

fn point(v: [f64; 3]) -> Point {
    Point::new(v[0], v[1], v[2])
}

impl crate::pieces::set31::CornerOps for CornerKernel<'_, '_> {
    type S = Ref;

    fn sweep(&self, k: usize) -> Ref {
        self.parts.swept[k]
    }

    fn cells(&mut self, shapes: &[Ref]) -> std::result::Result<Vec<(Vec<bool>, Ref)>, String> {
        Ok(boolean::cells(self.model, shapes).map_err(|e| e.to_string())?.into_iter().map(|c| (c.inside, c.shape)).collect())
    }

    fn faces(&self, s: Ref) -> Vec<Ref> {
        shapes::distinct(self.model, &s, Kind::Face).unwrap_or_default()
    }

    fn area(&self, face: Ref) -> f64 {
        properties::area(self.model, face).mass.abs()
    }

    fn past(&self, face: Ref, k: usize, corner: usize) -> bool {
        let parts = self.parts;
        let c = parts.corner(corner);
        if corner == k {
            (parts.past)(self.model, face, &parts.at_end_curves[k], parts.ends[k].2, vector(crate::pieces::set32::inside_before(c)))
        } else {
            (parts.past)(self.model, face, &parts.at_start[k], parts.ends[k].0, vector(crate::pieces::set32::inside_after(c)))
        }
    }

    fn knee(&mut self, k: usize, trimmed: bool) -> std::result::Result<Vec<Ref>, String> {
        let parts = self.parts;
        let mut knee = Knee { model: self.model, section: parts.wire.placed(&parts.at_end[k]), half: parts.half };
        crate::pieces::set32::knee(&mut knee, parts.corner(k), trimmed, parts.gap)
    }
}

/// The kernel as the knee sees it.
struct Knee<'a, 'm> {
    model: &'m mut Model,
    section: Ref,
    half: &'a dyn Fn(&mut Model, Point, Vector) -> Result<Ref>,
}

impl crate::pieces::set32::KneeOps for Knee<'_, '_> {
    type S = Ref;

    fn section(&mut self) -> std::result::Result<Ref, String> {
        Ok(self.section)
    }

    fn outside_part(&mut self, section: Ref, p: [f64; 3], inside: [f64; 3]) -> std::result::Result<Ref, String> {
        let half = (self.half)(self.model, point(p), vector(inside)).map_err(|e| e.to_string())?;
        boolean::difference(self.model, section, half).map_err(|e| e.to_string())
    }

    fn edges(&self, s: Ref) -> Vec<Ref> {
        shapes::distinct(self.model, &s, Kind::Edge).unwrap_or_default()
    }

    fn vertex_points(&self, s: Ref) -> Vec<[f64; 3]> {
        shapes::distinct(self.model, &s, Kind::Vertex).unwrap_or_default().iter().filter_map(|v| shapes::point_of(self.model, v).ok()).map(|q| [q.x, q.y, q.z]).collect()
    }

    fn revolve(&mut self, part: Ref, at: [f64; 3], axis: [f64; 3], angle: f64) -> std::result::Result<Vec<Ref>, String> {
        let knee = super::revolve(self.model, part, Axis::new(point(at), Direction::from_vector(vector(axis))), angle).map_err(|e| e.to_string())?.shape;
        shapes::distinct(self.model, &knee, Kind::Face).map_err(|e| e.to_string())
    }
}

/// How far the profile `face` placed by `at_end` reaches out of the corner at `p` (from the
/// tangent `t1` to `t2`), past the axis through it square to both (beyond the tolerance:
/// zero or less where it lies all inside, up to the axis at most).
fn section_beyond(model: &Model, face: Ref, at_end: &Transform, p: Point, t1: Vector, t2: Vector) -> f64 {
    section_reach(model, face, at_end, p, outside_of(t1, t2))
}

/// The unit direction out of the corner from the tangent `t1` to `t2`: square to `t1`, away
/// from `t2`.
fn outside_of(t1: Vector, t2: Vector) -> Vector {
    let away = t1 * t1.dot(t2) - t2;
    away * (1.0 / away.length().max(1e-300))
}

/// How far the profile `face` placed by `at_end` reaches from `p` along the unit `outside`
/// (beyond the tolerance).
fn section_reach(model: &Model, face: Ref, at_end: &Transform, p: Point, outside: Vector) -> f64 {
    let points: Vec<Point> = shapes::distinct(model, &face, Kind::Edge).unwrap_or_default().into_iter().filter_map(|e| shapes::curve_of(model, &e).ok().flatten().map(|(c, a, b)| (c.transformed(at_end), a, b)))
        .flat_map(|(c, a, b)| (0..=32).map(move |i| c.point(a + (b - a) * i as f64 / 32.0)).collect::<Vec<_>>())
        .collect();
    let size = points.iter().map(|q| q.distance(p)).fold(0.0, f64::max).max(1e-9);
    points.iter().map(|&q| (q - p).dot(outside)).fold(f64::NEG_INFINITY, f64::max) - tolerance::LINEAR.max(1e-9 * size)
}

/// The least rotation at a corner at `p` taking the tangent `t1` onto `t2`.
fn turn(p: Point, t1: Vector, t2: Vector) -> Transform {
    let axis = t1.cross(t2);
    if axis.length() <= 1e-12 {
        return Transform::IDENTITY;
    }
    Transform::rotation(Axis::new(p, Direction::from_vector(axis)), axis.length().atan2(t1.dot(t2)))
}

/// The motion carrying the profile along `piece` from fraction `from` to `to` (0 or 1), as
/// its pipe carries it.
fn carried(piece: &SpinePiece, from: f64, to: f64) -> Result<Transform> {
    let at = |s: f64| piece.first + (piece.last - piece.first) * s;
    match &piece.curve {
        Curve::Line(_) => Ok(Transform::translation(piece.curve.point(at(to)) - piece.curve.point(at(from)))),
        Curve::Circle(c) => Ok(Transform::rotation(c.frame().z_axis(), at(to) - at(from))),
        _ => {
            let single = [SpinePiece { curve: piece.curve.clone(), first: piece.first, last: piece.last, gap: 0.0 }];
            // (As the piece's pipe carries it: in the rotation-minimizing frame.)
            let framing = super::pipe::Framing::Corrected(vec![super::corrected::CorrectedFrenet::new(&piece.curve, piece.first, piece.last)?]);
            let (motions, _) = super::pipe::motions(&single, 16, (0, from), &framing)?;
            let transforms = &motions[0].transforms;
            Ok(if to <= 0.0 { transforms[0] } else { *transforms.last().expect("samples") })
        }
    }
}

/// How fast `piece`'s curve runs (a line or an arc, the curves pieces are carried on along).
fn speed(piece: &SpinePiece) -> Result<f64> {
    match &piece.curve {
        Curve::Line(_) => Ok(1.0),
        Curve::Circle(c) => Ok(c.radius()),
        _ => Err(Error::Failed("mitred corners of pipes along lines and arcs only".into())),
    }
}

/// The motion carrying the profile from the start of `piece` back along its curve carried on
/// before it, by `length`.
fn carried_back(piece: &SpinePiece, length: f64) -> Result<Transform> {
    let sign = if piece.last >= piece.first { 1.0 } else { -1.0 };
    match &piece.curve {
        Curve::Line(l) => Ok(Transform::translation(Vector::from(l.axis().direction) * (-sign * length))),
        Curve::Circle(c) => Ok(Transform::rotation(c.frame().z_axis(), -sign * length / c.radius())),
        _ => Err(Error::Failed("mitred corners of pipes along lines and arcs only".into())),
    }
}

/// An edge along `piece` carried on along its curve by `before` before its start and
/// `after` past its end, run the way the piece runs.
fn carried_on_edge(model: &mut Model, piece: &SpinePiece, before: f64, after: f64) -> Result<Ref> {
    let speed = if before == 0.0 && after == 0.0 { 1.0 } else { speed(piece)? };
    let forward = piece.last >= piece.first;
    let (lo, hi) = if forward { (piece.first - before / speed, piece.last + after / speed) } else { (piece.last - after / speed, piece.first + before / speed) };
    // (An arc's range shifted by whole turns to start in [0, 2π).)
    let (lo, hi) = match &piece.curve {
        Curve::Circle(_) => {
            let shift = lo.div_euclid(std::f64::consts::TAU) * std::f64::consts::TAU;
            (lo - shift, hi - shift)
        }
        _ => (lo, hi),
    };
    let edge = make::edge_from_curve_range(model, piece.curve.clone(), lo, hi)?;
    Ok(if forward { edge } else { edge.flipped() })
}

/// The union of `a` and `b` (overlapping where they are carried on past corners between
/// them) joined across `planes` (each a point, the normal pointing from `a` to `b`, and how
/// far from the point it divides them): split by one another, what is left of either beyond
/// a plane, near it, is that one carried on past the corner and is dropped. Their surfaces
/// then meet where they cross.
fn joined(model: &mut Model, a: Ref, b: Ref, planes: &[(Point, Vector, f64)]) -> Result<Ref> {
    // A piece's end beyond a corner: wholly near it, and beyond the plane.
    let beyond = |model: &Model, solid: Ref, from_a: bool| {
        let centre = properties::volume(model, solid).center_of_mass;
        let b = properties::bounding_box(model, solid);
        planes.iter().any(|&(o, normal, reach)| {
            let side = (centre - o).dot(normal);
            let near = [b.min.x, b.max.x].iter().all(|&x| [b.min.y, b.max.y].iter().all(|&y| [b.min.z, b.max.z].iter().all(|&z| Point::new(x, y, z).distance(o) <= reach)));
            near && if from_a { side > 0.0 } else { side < 0.0 }
        })
    };
    // Split together, the pieces share the faces where they meet: those of two pieces kept
    // are inside the result, the others bound it.
    let [both, only_a, only_b] = boolean::partition(model, a, b)?;
    let mut kept: Vec<Ref> = shapes::distinct(model, &both, Kind::Solid)?;
    for (from_a, pieces) in [(true, only_a), (false, only_b)] {
        for solid in shapes::distinct(model, &pieces, Kind::Solid)? {
            if !beyond(model, solid, from_a) {
                kept.push(solid);
            }
        }
    }
    let mut uses: std::collections::HashMap<AnyId, (Ref, usize)> = std::collections::HashMap::new();
    let mut order = Vec::new();
    for &solid in &kept {
        for face in model.refs_below(&solid, Kind::Face)? {
            let entry = uses.entry(face.id).or_insert_with(|| {
                order.push(face.id);
                (face, 0)
            });
            entry.1 += 1;
        }
    }
    let faces: Vec<Ref> = order.into_iter().map(|id| uses[&id]).filter(|&(_, count)| count == 1).map(|(face, _)| face).collect();
    let shell = shapes::add_shell(model, &faces)?;
    shapes::add_solid(model, &[shell])
}


#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::curve::Circle;
    use crate::math::Frame;
    use crate::sweep::{pipe_cornered, PipeOptions};

    /// A disc of radius `r` at `centre`, square to `normal` (its boundary wire, or the face).
    fn disc(model: &mut Model, centre: Point, normal: Direction, r: f64, face: bool) -> Ref {
        let circle = Circle::new(Frame::new(centre, normal, Direction::Z), r);
        let edge = make::edge_from_curve(model, Curve::Circle(circle)).unwrap();
        let wire = make::wire(model, &[edge]).unwrap();
        if face { make::planar_face(model, wire).unwrap() } else { wire }
    }

    /// The wire through `points` (closed if the last is the first).
    fn polyline(model: &mut Model, points: &[Point]) -> Ref {
        let vertices: Vec<Ref> = points.iter().map(|&p| make::vertex(model, p)).collect();
        let edges: Vec<Ref> = vertices.windows(2).map(|w| make::edge(model, w[0], w[1]).unwrap()).collect();
        make::wire(model, &edges).unwrap()
    }

    #[test]
    fn a_segment_crossing_the_spine_round_corners() {
        // A segment from 2 outside the spine to 2 inside it, round the two right-angled
        // corners of a U: inside each corner the pieces' sweeps trimmed where they cross,
        // outside the part of the segment there turned round the corner. Its area: the outer
        // half, √5 long, along 30; a quarter of a cone's side, π · 2 · √5 / 4, at each corner;
        // the inner half, d inside the spine along 30 − 4d, for d from 0 to 2: 26 √5.
        let mut model = Model::new();
        let spine = polyline(&mut model, &[Point::new(0.0, 0.0, 0.0), Point::new(10.0, 0.0, 0.0), Point::new(10.0, 10.0, 0.0), Point::new(0.0, 10.0, 0.0)]);
        let profile = polyline(&mut model, &[Point::new(0.0, -2.0, -1.0), Point::new(0.0, 2.0, 1.0)]);
        let shell = pipe_cornered(&mut model, profile, spine, &PipeOptions::default(), Corner::Rounded).unwrap();
        assert!(crate::validity::check(&model, shell).is_valid());
        let area = properties::area(&model, shell).mass;
        let expected = (56.0 + std::f64::consts::PI) * 5f64.sqrt();
        assert!((area - expected).abs() < 1e-6 * expected, "{area} not {expected}");
    }

    #[test]
    fn a_segment_crossing_the_spine_round_a_corner_into_an_arc() {
        // A line into a quarter circle of radius 5 at a right angle, a segment from 1 outside
        // the spine to 3 inside it: the pieces' sweeps cross, but along a curve leaving the
        // arc's sweep through its end, cutting the line's sweep in two nowhere: no shell without
        // the sweeps running through each other, so refused.
        let mut model = Model::new();
        let line = make::edge_between(&mut model, Point::new(0.0, 0.0, 0.0), Point::new(10.0, 0.0, 0.0)).unwrap();
        let circle = Circle::new(Frame::new(Point::new(5.0, 0.0, 0.0), Direction::Z, Direction::X), 5.0);
        let arc = make::edge_from_curve_range(&mut model, Curve::Circle(circle), 0.0, std::f64::consts::FRAC_PI_2).unwrap();
        let spine = make::wire(&mut model, &[line, arc]).unwrap();
        let profile = polyline(&mut model, &[Point::new(2.0, -1.0, 0.0), Point::new(2.0, 3.0, 2.0)]);
        let swept = pipe_cornered(&mut model, profile, spine, &PipeOptions::default(), Corner::Rounded);
        assert!(matches!(swept, Err(Error::Failed(_))), "{swept:?}");
    }

    #[test]
    fn a_tube_mitred_round_a_corner() {
        // A tube of radius 1 along an L of legs 10: mitred, it is as big as its spine is long
        // (what the joint gains outside the corner it loses inside), two cylinders and two
        // ends; swept from the circle, the cylinders alone.
        let mut model = Model::new();
        let spine = polyline(&mut model, &[Point::new(0.0, 0.0, 0.0), Point::new(10.0, 0.0, 0.0), Point::new(10.0, 10.0, 0.0)]);
        let face = disc(&mut model, Point::ORIGIN, Direction::X, 1.0, true);
        let solid = pipe_cornered(&mut model, face, spine, &PipeOptions::default(), Corner::Mitred).unwrap();
        assert!(crate::validity::check(&model, solid).is_valid());
        let volume = properties::volume(&model, solid).mass;
        assert!((volume - std::f64::consts::PI * 20.0).abs() < 1e-6, "{volume}");
        assert_eq!(shapes::distinct(&model, &solid, Kind::Face).unwrap().len(), 4);
        let wire = disc(&mut model, Point::ORIGIN, Direction::X, 1.0, false);
        let shell = pipe_cornered(&mut model, wire, spine, &PipeOptions::default(), Corner::Mitred).unwrap();
        assert_eq!(shell.kind(), Kind::Shell);
        assert_eq!(shapes::distinct(&model, &shell, Kind::Face).unwrap().len(), 2);
    }

    #[test]
    fn a_tube_mitred_round_a_corner_turning_nearly_back() {
        // Down an arc of a circle of radius 10 and back up one of radius 9.1 crossing it, a
        // corner turning by 177°: joined as round a round corner (a mitre's plane would cut
        // the curved pieces near it), a sound solid of a little less than the tube along the
        // spine (the pieces overlap near the corner).
        let mut model = Model::new();
        let (y, x) = (0.905, (100.0f64 - 9.095 * 9.095).sqrt());
        let down = Circle::new(Frame::new(Point::new(0.0, 10.0, 0.0), -Direction::Z, Direction::X), 10.0);
        let up = Circle::new(Frame::new(Point::new(0.0, 9.0, 0.0), Direction::Z, Direction::X), 9.1);
        let (a, b) = ((x / 10.0).acos(), -((9.0 - y) / 9.1f64).asin());
        let first = make::edge_from_curve_range(&mut model, Curve::Circle(down), 0.0, a).unwrap();
        let second = make::edge_from_curve_range(&mut model, Curve::Circle(up), b, 0.0).unwrap();
        let spine = make::wire(&mut model, &[first, second]).unwrap();
        let face = disc(&mut model, Point::new(10.0, 10.0, 0.0), -Direction::Y, 0.05, true);
        let solid = pipe_cornered(&mut model, face, spine, &PipeOptions::default(), Corner::Mitred).unwrap();
        assert!(crate::validity::check(&model, solid).is_valid());
        let tube = std::f64::consts::PI * 0.0025 * (10.0 * a - 9.1 * b);
        let volume = properties::volume(&model, solid).mass;
        assert!(volume < tube && volume > 0.95 * tube, "{volume} {tube}");
    }

    #[test]
    fn a_ring_mitred_round_a_square() {
        // Round a closed square of sides 10: four cylinders meeting at four mitres, no ends.
        let mut model = Model::new();
        let corners = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0), (0.0, 0.0)].map(|(x, y)| Point::new(x, y, 0.0));
        let spine = polyline(&mut model, &corners);
        let face = disc(&mut model, Point::new(5.0, 0.0, 0.0), Direction::X, 1.0, true);
        let solid = pipe_cornered(&mut model, face, spine, &PipeOptions::default(), Corner::Mitred).unwrap();
        assert!(crate::validity::check(&model, solid).is_valid());
        let volume = properties::volume(&model, solid).mass;
        assert!((volume - std::f64::consts::PI * 40.0).abs() < 1e-6, "{volume}");
        assert_eq!(shapes::distinct(&model, &solid, Kind::Face).unwrap().len(), 4);
    }
}
