//! Offsets inwards of prisms, by their profile's offset: a solid whose faces are two parallel
//! planar caps and sides ruled along the caps' normal (planes, cylinders, extrusions), as an
//! extruded sketch is. Moved inwards, its side faces' offsets can cross themselves (a spline
//! profile turning tighter than the distance) or pass one another (a narrow part closing),
//! and offset surfaces cannot be untangled; its profile's offset in its plane can (offsets of
//! planar wires trim their own crossings and split). The inside of the offset is that
//! profile's offset swept between the caps moved in, the joins at its concave corners the
//! profile's (arcs round them, as the arc join's rolling balls along the edges, or the sides
//! extended): exactly.

use crate::error::{Error, Result};
use crate::geometry::surface::Surface;
use crate::math::{Transform, Vector};
use crate::topo::{AnyId, FaceId, Kind, LoopRole, Model, Ref, TypedId};

use super::Join;

/// A prism: its caps (the one the sides start from, and the other) and the vector between
/// their planes.
struct Prism {
    bottom: Ref,
    top: Ref,
    height: Vector,
}

/// `solid` as a prism, if it is one with a side that is not planar (prisms of planar faces
/// alone are offset face by face, their crossings trimmed in their planes).
fn prism(model: &Model, solid: Ref) -> Option<Prism> {
    let faces = model.occurrences(&solid, Kind::Face).ok()?;
    // The direction of the sides' rulings.
    let along = faces.iter().find_map(|f| match model.placed_surface(f).ok()? {
        Surface::Cylinder(c) => Some(Vector::from(c.frame().z())),
        Surface::Extrusion(e) => Some(Vector::from(e.direction())),
        _ => None,
    })?;
    let parallel = |v: Vector| v.cross(along).length() <= 1e-9 * v.length().max(1e-300);
    let mut caps = Vec::new();
    for &f in &faces {
        match model.placed_surface(&f).ok()? {
            Surface::Plane(p) if parallel(Vector::from(p.normal())) => caps.push((f, Vector::from(p.frame().origin() - crate::math::Point::ORIGIN).dot(along))),
            Surface::Plane(p) if Vector::from(p.normal()).dot(along).abs() <= 1e-9 => {}
            Surface::Cylinder(c) if parallel(Vector::from(c.frame().z())) => {}
            Surface::Extrusion(e) if parallel(Vector::from(e.direction())) => {}
            _ => return None,
        }
    }
    let [(a, za), (b, zb)] = caps[..] else { return None };
    let length = along.length();
    if !((zb - za).abs() > 1e-9 * length) {
        return None;
    }
    let (bottom, top, rise) = if za < zb { (a, b, zb - za) } else { (b, a, za - zb) };
    Some(Prism { bottom, top, height: along * (rise / (length * length)) })
}

/// The inside of `solid` (a prism) at `distance` (positive) from its faces, but past the caps
/// in `open` (which the inside then runs out through): `None` where `solid` is not a prism or
/// nothing is left.
fn inside(model: &mut Model, solid: Ref, distance: f64, open: &[AnyId], join: Join) -> Result<Option<Ref>> {
    let Some(p) = prism(model, solid) else { return Ok(None) };
    let h = p.height.length();
    let up = p.height * (1.0 / h);
    let lo = if open.contains(&p.bottom.id) { -distance } else { distance };
    let hi = h + if open.contains(&p.top.id) { distance } else { -distance };
    if !(hi - lo > crate::tolerance::LINEAR) {
        return Ok(None);
    }
    // The profile: the bottom cap's outer boundary offset inwards, its holes outwards.
    // (Each of the cap's loops as a wire of its edges, placed as the cap is.)
    let face = FaceId::from_any(p.bottom.id).ok_or_else(|| Error::InvalidInput("a cap that is not a face".into()))?;
    let loops = model.face(face)?.loops().to_vec();
    let mut outer = None;
    let mut wires: Vec<Ref> = Vec::with_capacity(loops.len());
    for l in loops {
        if outer.is_none() && model.loop_(l)?.role() == LoopRole::Outer {
            outer = Some(wires.len());
        }
        let w = model.wire_from_loop(l)?;
        wires.push(Ref { placement: p.bottom.placement, ..Ref::to(w) });
    }
    let outer = outer.ok_or_else(|| Error::InvalidInput("a cap without a boundary".into()))?;
    let swept = |model: &mut Model, wire: Ref, by: f64, from: f64, to: f64| -> Result<Vec<Ref>> {
        let offset = super::planar_wire(model, wire, by, join)?;
        let loops = if offset.kind() == Kind::Wire { vec![offset] } else { model.occurrences(&offset, Kind::Wire)? };
        let mut out = Vec::new();
        for l in loops {
            let face = crate::make::planar_face(model, l)?;
            let placed = crate::modify::transform(model, face, &Transform::translation(up * from), Default::default())?;
            out.push(crate::sweep::extrude(model, placed, up * (to - from))?.shape);
        }
        Ok(out)
    };
    let mut pieces = swept(model, wires[outer], -distance, lo, hi)?;
    if pieces.is_empty() {
        return Ok(None);
    }
    let mut inner = pieces.remove(0);
    for piece in pieces {
        inner = crate::boolean::union(model, inner, piece)?;
    }
    for (i, &w) in wires.iter().enumerate() {
        if i == outer {
            continue;
        }
        for hole in swept(model, w, distance, lo - distance, hi + distance)? {
            inner = crate::boolean::difference(model, inner, hole)?;
        }
    }
    Ok(Some(inner))
}

/// `solid` (a prism) offset inwards by `distance` (negative): the inside at that distance.
pub(super) fn offset(model: &mut Model, solid: Ref, distance: f64, join: Join) -> Result<Option<Ref>> {
    if !(distance < 0.0) {
        return Ok(None);
    }
    let (copy, _) = crate::modify::copy_unplaced(model, solid, &[])?;
    inside(model, copy, -distance, &[], join)
}

/// `solid` (a prism) hollowed to walls `thickness` thick inwards (negative), open at the
/// caps in `removed`: the solid less its inside at that distance, run out through them.
pub(super) fn thick(model: &mut Model, solid: Ref, removed: &[AnyId], thickness: f64, join: Join) -> Result<Option<Ref>> {
    if !(thickness < 0.0) {
        return Ok(None);
    }
    let Some(p) = prism(model, solid) else { return Ok(None) };
    if removed.iter().any(|r| *r != p.bottom.id && *r != p.top.id) {
        return Ok(None);
    }
    // (On a copy: an offset tried face by face before may have taken the solid's faces into
    // its walls. Its caps, the copy's at the same ends.)
    let (copy, _) = crate::modify::copy_unplaced(model, solid, &[])?;
    let Some(q) = prism(model, copy) else { return Ok(None) };
    let open: Vec<AnyId> = [(p.bottom, q.bottom), (p.top, q.top)].into_iter().filter(|(c, _)| removed.contains(&c.id)).map(|(_, d)| d.id).collect();
    let Some(cavity) = inside(model, copy, -thickness, &open, join)? else { return Ok(None) };
    crate::boolean::difference(model, copy, cavity).map(Some)
}
