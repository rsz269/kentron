//! Task 3: a solid of revolution.
//!
//! The side face is the rectangle [0, α] × [v0, v1] of the surface's parameters, its
//! boundary run counter-clockwise in (u, v) when the end end is the higher one: the start
//! end's circle (or pole) with growing u, the profile at u = α towards growing v, the end
//! end's circle backwards, the profile at u = 0 back. For a full revolution the two
//! profiles are one seam edge. Everything else (caps, the two planar faces through the
//! axis) closes that boundary. When the start end is the higher one, the side is flipped
//! and every loop runs the other way. See NOTES.md.

use std::f64::consts::TAU;

use crate::geometry::curve::{Circle, Curve, Line};
use crate::geometry::curve2::{Curve2, Line2};
use crate::math::{Direction, Direction2, Frame, Point, Point2, Vector};
use crate::geometry::surface::{Surface};
use crate::geometry::ParametricSurface;
use crate::topo::{Model, Ref, VertexId};

use super::faces::{face_with_loop, finite, planar_face, solid_of, EdgeInfo};
use super::Revolved;
use crate::tolerance::{LINEAR, PARAMETRIC};
use crate::{Error, Result};

fn invalid<T>(msg: &str) -> Result<T> {
    Err(Error::InvalidInput(msg.to_string()))
}

/// The frame of a surface of revolution (its axis is the frame's Z).
fn surface_frame(s: &Surface) -> Result<Frame> {
    match s {
        Surface::Cylinder(k) => Ok(*k.frame()),
        Surface::Cone(k) => Ok(*k.frame()),
        Surface::Sphere(k) => Ok(*k.frame()),
        Surface::Torus(k) => Ok(*k.frame()),
        Surface::Plane(_) => invalid("the side surface of a revolved solid cannot be a plane"),
        _ => invalid("the side surface of a revolved solid must be a cylinder, cone, sphere or torus"),
    }
}

/// Distance from the axis and height along it (in the surface's frame) of the surface's
/// points at parameter `v`.
fn radius_height(s: &Surface, v: f64) -> (f64, f64) {
    match s {
        Surface::Cylinder(k) => (k.radius(), v),
        Surface::Cone(k) => (k.radius() + v * k.semi_angle().sin(), v * k.semi_angle().cos()),
        Surface::Sphere(k) => (k.radius() * v.cos(), k.radius() * v.sin()),
        Surface::Torus(k) => (k.major_radius() + k.minor_radius() * v.cos(), k.minor_radius() * v.sin()),
        _ => (f64::NAN, f64::NAN),
    }
}

/// The unit vectors (cos u X + sin u Y) and (−sin u X + cos u Y) of a frame.
fn radial(f: &Frame, u: f64) -> (Direction, Direction) {
    let (s, c) = u.sin_cos();
    let (x, y) = (Vector::from(f.x()), Vector::from(f.y()));
    (Direction::from_vector(x * c + y * s), Direction::from_vector(x * (-s) + y * c))
}

/// The u-iso curve of the surface at `u` (the profile), parametrised so that its
/// parameter equals v: lines by distance (v is a distance on cylinders and cones), circles
/// by angle (v is an angle on spheres and tori).
fn profile(s: &Surface, u: f64) -> Result<Curve> {
    let f = surface_frame(s)?;
    let (xu, yu) = radial(&f, u);
    let z = f.z();
    let o = f.origin();
    Ok(match s {
        Surface::Cylinder(k) => Curve::Line(Line::new(o + Vector::from(xu) * k.radius(), z)),
        Surface::Cone(k) => {
            let (sa, ca) = k.semi_angle().sin_cos();
            let dir = Direction::from_vector(Vector::from(xu) * sa + Vector::from(z) * ca);
            Curve::Line(Line::new(o + Vector::from(xu) * k.radius(), dir))
        }
        // Circle frame: X = xu, Z = −yu, so its Y = Z × X = xu × yu = the axis.
        Surface::Sphere(k) => Curve::Circle(Circle::new(Frame::new(o, -yu, xu), k.radius())),
        Surface::Torus(k) => {
            Curve::Circle(Circle::new(Frame::new(o + Vector::from(xu) * k.major_radius(), -yu, xu), k.minor_radius()))
        }
        _ => return invalid("not a surface of revolution"),
    })
}

fn line2(origin: (f64, f64), dir: (f64, f64)) -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(origin.0, origin.1), Direction2::new(dir.0, dir.1)))
}

/// One end of the profile.
struct End {
    /// Distance from the axis and height, in the surface's frame.
    rho: f64,
    z: f64,
    /// A point on the axis (radius 0) rather than a circle.
    pole: bool,
    /// Centre of the end circle (the pole itself for a pole).
    centre: Point,
}

pub(crate) fn build(r: &Revolved, model: &mut Model) -> Result<Ref> {
    // ---- validation -------------------------------------------------------------------
    let sf = surface_frame(&r.surface)?;
    let (v0, v1) = r.v_range;
    if !(v0.is_finite() && v1.is_finite() && v0 < v1) {
        return invalid("v_range must be finite with start < end");
    }
    if !(r.angle.is_finite() && r.angle > 0.0 && r.angle <= TAU + PARAMETRIC) {
        return invalid("angle must be in (0, 2π]");
    }
    let full = r.angle >= TAU - PARAMETRIC;
    let alpha = if full { TAU } else { r.angle };

    let fz = r.frame.z();
    if sf.z().dot(fz) < 1.0 - 1e-12 {
        return invalid("the surface's axis is not the frame's Z axis");
    }
    let offset = sf.origin() - r.frame.origin();
    let along = offset.dot(Vector::from(fz));
    if (offset - Vector::from(fz) * along).length() >= LINEAR {
        return invalid("the surface's axis is not the frame's Z axis");
    }

    let axis = Vector::from(sf.z());
    let mut ends: Vec<End> = Vec::with_capacity(2);
    for (k, v) in [v0, v1].into_iter().enumerate() {
        let (rho, z) = radius_height(&r.surface, v);
        let (given_r, given_h) = r.ends[k];
        if !(rho.is_finite() && z.is_finite() && given_r.is_finite() && given_h.is_finite()) {
            return invalid("ends must be finite");
        }
        let scale = rho.abs().max(z.abs()).max(along.abs()).max(given_r.abs()).max(given_h.abs());
        let tol = LINEAR.max(1e-12 * scale);
        if (rho - given_r).abs() > tol || (along + z - given_h).abs() > tol {
            return invalid("ends do not match the surface at the ends of v_range");
        }
        if given_r < -tol {
            return invalid("an end has a negative radius");
        }
        let pole = given_r < LINEAR;
        ends.push(End { rho, z, pole, centre: sf.origin() + axis * z });
    }
    // The ends' heights must differ; either may be the higher. With the axis the leftmost
    // line of the (radius, height) half-plane, a non-crossing outline turns
    // counter-clockwise exactly when the end end is the higher one (NOTES.md §3).
    if (ends[1].z - ends[0].z).abs() < LINEAR {
        return invalid("the two ends of the profile must be at different heights");
    }
    let falling = ends[1].z < ends[0].z;
    if !(finite(ends[0].centre) && finite(ends[1].centre)) {
        return invalid("ends must be finite");
    }

    // ---- vertices -----------------------------------------------------------------------
    // Per end (start end first): the pole; or the circle's point at u = 0, then (partial)
    // its point at u = α and the centre on the axis.
    // Positions first, so that nothing is added to the model if two of them coincide.
    let mut points: Vec<Point> = Vec::new();
    for (e, v) in ends.iter().zip([v0, v1]) {
        if e.pole {
            points.push(e.centre);
        } else {
            points.push(r.surface.point(0.0, v));
            if !full {
                points.push(r.surface.point(alpha, v));
                points.push(e.centre);
            }
        }
    }
    for (i, p) in points.iter().enumerate() {
        if points[..i].iter().any(|q| q.distance(*p) < LINEAR) {
            return invalid("two vertices of the revolved solid fall closer than LINEAR (angle or radius too small)");
        }
    }
    let mut vids = Vec::with_capacity(points.len());
    for &p in &points {
        vids.push(model.add_vertex(p, LINEAR)?);
    }
    // Per end: (at u = 0, at u = α, on the axis); all three are the pole for a pole, and
    // all three the one vertex of the circle for a full revolution (the axis is not used).
    let mut ev: Vec<(VertexId, VertexId, VertexId)> = Vec::with_capacity(2);
    let mut next = vids.into_iter();
    for e in &ends {
        let a = next.next().ok_or_else(|| Error::Failed("vertex count".into()))?;
        if e.pole || full {
            ev.push((a, a, a));
        } else {
            let b = next.next().ok_or_else(|| Error::Failed("vertex count".into()))?;
            let c = next.next().ok_or_else(|| Error::Failed("vertex count".into()))?;
            ev.push((a, b, c));
        }
    }

    // ---- edges --------------------------------------------------------------------------
    // End boundaries: circles parametrised by u (frame X = surface X, Z = axis), or
    // degenerate edges at the poles over the same range.
    let mut rims: Vec<EdgeInfo> = Vec::with_capacity(2);
    for (e, &(a, b, _)) in ends.iter().zip(&ev) {
        let curve = (!e.pole).then(|| Curve::Circle(Circle::new(Frame::new(e.centre, sf.z(), sf.x()), e.rho)));
        let id = model.add_edge(a, b, curve.clone(), (0.0, alpha), LINEAR)?;
        rims.push(EdgeInfo { id, curve });
    }
    // Profiles, from the start end up to the end end, parametrised by v.
    let add_profile =|model: &mut Model, u: f64, from: VertexId, to: VertexId| -> Result<EdgeInfo> {
        let curve = profile(&r.surface, u)?;
        let id = model.add_edge(from, to, Some(curve.clone()), (v0, v1), LINEAR)?;
        Ok(EdgeInfo { id, curve: Some(curve) })
    };
    let p_start = add_profile(model, 0.0, ev[0].0, ev[1].0)?;
    let p_end = if full { None } else { Some(add_profile(model, alpha, ev[0].1, ev[1].1)?) };

    // Partial revolution: radii of the end circles (from the centre outwards, at u = 0 and
    // at u = α) and the axis segment (from the start end's centre to the end end's).
    let mut radii: Vec<Option<(EdgeInfo, EdgeInfo)>> = Vec::with_capacity(2);
    let mut axis_edge: Option<EdgeInfo> = None;
    if !full {
        for (e, &(a, b, c)) in ends.iter().zip(&ev) {
            if e.pole {
                radii.push(None);
                continue;
            }
            let mut radius = |u: f64, to: VertexId| -> Result<EdgeInfo> {
                let curve = Curve::Line(Line::new(e.centre, radial(&sf, u).0));
                let id = model.add_edge(c, to, Some(curve.clone()), (0.0, e.rho), LINEAR)?;
                Ok(EdgeInfo { id, curve: Some(curve) })
            };
            let r0 = radius(0.0, a)?;
            let r1 = radius(alpha, b)?;
            radii.push(Some((r0, r1)));
        }
        let up = if falling { -sf.z() } else { sf.z() };
        let curve = Curve::Line(Line::new(ends[0].centre, up));
        let id = model.add_edge(ev[0].2, ev[1].2, Some(curve.clone()), (0.0, (ends[1].z - ends[0].z).abs()), LINEAR)?;
        axis_edge = Some(EdgeInfo { id, curve: Some(curve) });
    }

    // ---- faces --------------------------------------------------------------------------
    // The loops and normals below are written for a rising profile (end end higher): the
    // outline (profile, end-end radius, axis, start-end radius) then turns
    // counter-clockwise in the (radius, height) half-plane, the region lies to the left of
    // the profile, and the side's natural normal (always to the right of the profile) is
    // outward. For a falling profile the outline turns clockwise: every loop of the same
    // layout then runs the inward way round (they stay consistent with each other), the
    // side's natural normal and the caps' normals point inward, and the planes through the
    // axis still point outward (their outward side does not depend on the profile). So
    // `turn` reverses every loop (keeping its first edge first), flips the side, and
    // reverses the caps' normals. See NOTES.md §3.
    let turn = falling;
    let mut faces = Vec::with_capacity(5);

    // Side: counter-clockwise around [0, α] × [v0, v1]. Each 2D curve runs in its edge's
    // direction (convention (a) of the topology design), so turning a loop round leaves
    // the 2D curves as they are.
    {
        let right = p_end.as_ref().unwrap_or(&p_start);
        let layout = vec![
            ((rims[0].id, line2((0.0, v0), (1.0, 0.0))), false),
            ((right.id, line2((alpha, 0.0), (0.0, 1.0))), false),
            ((rims[1].id, line2((0.0, v1), (1.0, 0.0))), true),
            ((p_start.id, line2((0.0, 0.0), (0.0, 1.0))), true),
        ];
        let mut uses = Vec::with_capacity(4);
        for ((edge, c2), reversed) in oriented(layout, turn) {
            uses.push(model.add_edge_use(edge, reversed, Some(c2))?);
        }
        faces.push(face_with_loop(model, r.surface.clone(), turn, &uses)?);
    }

    // A planar face with the given rising-case normal and loop; the loop is reversed when
    // `turn`, the normal when `turn && turn_normal`.
    let plane_face = |model: &mut Model,
                      origin: Point,
                      normal: Direction,
                      x: Direction,
                      turn_normal: bool,
                      uses: Vec<(&EdgeInfo, bool)>| {
        let frame = Frame::new(origin, if turn && turn_normal { -normal } else { normal }, x);
        planar_face(model, frame, &oriented(uses, turn))
    };

    // Caps. Rising case: start cap normal −axis (X = surface X), end cap normal +axis; the
    // loops turn counter-clockwise about the outward normal. (Falling: the start end is
    // the higher one, and its cap faces up.)
    let (sx, sz) = (sf.x(), sf.z());
    if !ends[0].pole {
        let uses = match radii.first() {
            Some(Some((r0, r1))) => vec![(&rims[0], true), (r0, true), (r1, false)],
            _ => vec![(&rims[0], true)],
        };
        faces.push(plane_face(model, ends[0].centre, -sz, sx, true, uses)?);
    }
    if !ends[1].pole {
        let uses = match radii.get(1) {
            Some(Some((r0, r1))) => vec![(&rims[1], false), (r1, true), (r0, false)],
            _ => vec![(&rims[1], false)],
        };
        faces.push(plane_face(model, ends[1].centre, sz, sx, true, uses)?);
    }

    // Planar faces through the axis (partial revolution). Their outward sides are −Y₀ and
    // +Y_α whichever way the profile runs. Rising case: start face at u = 0: profile from
    // the start end to the end end, end-end radius inwards, axis back, start-end radius
    // outwards. End face at u = α: the mirror image, every edge run the other way. (In the
    // falling case only their loops are reversed.)
    if let (Some(p_end), Some(axis_edge)) = (&p_end, &axis_edge) {
        let at_start = radii[0].as_ref();
        let at_end = radii[1].as_ref();

        let (x0, y0) = radial(&sf, 0.0);
        let mut uses: Vec<(&EdgeInfo, bool)> = vec![(&p_start, false)];
        if let Some((r0, _)) = at_end {
            uses.push((r0, true));
        }
        uses.push((axis_edge, true));
        if let Some((r0, _)) = at_start {
            uses.push((r0, false));
        }
        faces.push(plane_face(model, ends[0].centre, -y0, x0, false, uses)?);

        let (xa, ya) = radial(&sf, alpha);
        let mut uses: Vec<(&EdgeInfo, bool)> = vec![(p_end, true)];
        if let Some((_, r1)) = at_start {
            uses.push((r1, true));
        }
        uses.push((axis_edge, false));
        if let Some((_, r1)) = at_end {
            uses.push((r1, false));
        }
        faces.push(plane_face(model, ends[0].centre, ya, xa, false, uses)?);
    }

    solid_of(model, &faces)
}

/// A loop given as (item, reversed) in travel order, or the same loop run the other way
/// (when `turn`): same first item, the others in opposite order, every direction flipped.
fn oriented<T>(uses: Vec<(T, bool)>, turn: bool) -> Vec<(T, bool)> {
    if !turn {
        return uses;
    }
    let mut it = uses.into_iter();
    let mut out = Vec::new();
    if let Some((first, r)) = it.next() {
        out.push((first, !r));
        let mut rest: Vec<(T, bool)> = it.map(|(x, r)| (x, !r)).collect();
        rest.reverse();
        out.extend(rest);
    }
    out
}
