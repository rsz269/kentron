//! Offset surfaces as ordinary surfaces, and the starting points of closed loft sections,
//! written in a clean room from behavioural requirements (2026-12-21).

use crate::geometry::curve::{Circle, Curve, Line, OffsetCurve};
use crate::geometry::surface::{Cone, ExtrusionSurface, Cylinder, Plane, RevolutionSurface, Sphere, Surface, Torus, TrimmedSurface};
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Axis, Frame, Point, Vector};
use std::f64::consts::{FRAC_PI_2, PI};

/// Linear tolerance of the kernel: points closer than this are the same point.
pub const LINEAR: f64 = 1e-7;

// ---------------------------------------------------------------------------------------
// K. Offset surfaces as ordinary surfaces
// ---------------------------------------------------------------------------------------

/// K1. A surface, not an offset one, that is the same as `basis` offset by `offset` (as
/// `geometry::OffsetSurface` defines it: each point moved by `offset` along the basis's
/// natural normal there), with the same parameters: for every (u, v) where the offset is
/// asked for, `result.point(u, v)` equals the offset point (to about 1e-9 relative), and
/// `result`'s natural normal points the same way as the basis's.
///
/// `bounds` = (u1, u2, v1, v2) limits where it must hold (`None`: wherever the basis is
/// defined); outside them the result may differ.
///
/// Required cases:
/// - a zero offset: the basis itself (also for bases not listed below);
/// - a plane: the parallel plane;
/// - a cylinder or sphere: the same axis or centre with the radius changed. Where the
///   offset would take the radius through zero (the offset surface lies on the other side
///   of the axis or centre), the surface of radius |r| that gives the same points and
///   normal direction as required above, if one of these kinds can (else `None`);
/// - a cone: a cone with the same axis and half-angle (its frame moved along the axis);
/// - a torus: a torus with the tube radius changed (as for cylinders when it goes through
///   zero);
/// - a surface of revolution: the revolution, about the same axis, of a curve (for example
///   a `geometry::OffsetCurve` of its meridian) giving the offset points — required only
///   within `bounds` when the meridian crosses the axis outside them (across the axis the
///   normal turns over, so one curve cannot serve both sides; with `bounds` = `None` and a
///   meridian crossing the axis, `None`);
/// - an extrusion whose basis curve lies in a plane perpendicular to its direction: the
///   extrusion, along the same direction, of a curve giving the offset points (`None` for
///   other extrusions);
/// - a trimmed basis: the result for its basis, trimmed to the same rectangle;
/// - an offset basis: the offsets add up.
///
/// `None` in every other case, and when the result would degenerate (a radius of zero, a
/// torus whose tube would cross its axis — a tube just reaching it, within `LINEAR`, gives
/// the horn torus whose tube radius equals its major radius — a cone shrunk to its apex
/// everywhere, an extruded curve shrinking to a point).
pub fn equivalent_surface(basis: &Surface, offset: f64, bounds: Option<(f64, f64, f64, f64)>) -> Option<Surface> {
    equivalent(basis, offset, bounds).map(|(surface, _)| surface)
}

/// `true` when `x > limit`; `false` for NaN.
fn exceeds(x: f64, limit: f64) -> bool {
    x > limit
}

/// The equivalent surface together with its "turn": the direction of its natural normal
/// relative to the basis's over the bounds (+1 the same, −1 reversed, 0 varying). The
/// result always has the offset map's own normal (it has the same points and parameters);
/// the turn records whether that map passed through the axis or centre, which decides how
/// further offsets of it add up.
fn equivalent(basis: &Surface, offset: f64, bounds: Option<(f64, f64, f64, f64)>) -> Option<(Surface, f64)> {
    if !offset.is_finite() {
        return None;
    }
    if let Some((a, b, c, d)) = bounds {
        if !(a.is_finite() && b.is_finite() && c.is_finite() && d.is_finite()) {
            return None;
        }
    }
    if offset == 0.0 {
        return Some((basis.clone(), 1.0));
    }
    // Every kind of revolution is symmetric in u, so only the v-extent of the bounds matters
    // there; an extrusion is the other way round (its curve runs in u).
    let v_range = bounds.map(|(_, _, v1, v2)| (v1.min(v2), v1.max(v2)));
    let u_range = bounds.map(|(u1, u2, _, _)| (u1.min(u2), u1.max(u2)));
    match basis {
        Surface::Plane(p) => Some((Surface::Plane(shifted_plane(p, offset)), 1.0)),
        Surface::Extrusion(e) => shifted_extrusion(e, offset, u_range),
        Surface::Cylinder(k) => shifted_cylinder(k, offset),
        Surface::Cone(k) => shifted_cone(k, offset, v_range),
        Surface::Sphere(k) => shifted_sphere(k, offset, v_range),
        Surface::Torus(k) => shifted_torus(k, offset),
        Surface::Revolution(r) => shifted_revolution(r, offset, v_range),
        Surface::Trimmed(t) => shifted_trimmed(t, offset, bounds),
        Surface::Offset(_) => shifted_offset_chain(basis, offset, bounds),
        _ => None,
    }
}

/// +1 when the values lie on the positive side (touching zero allowed, but not all zero),
/// −1 for the negative side, `None` when they straddle zero or all vanish.
fn side_of_range(lo: f64, hi: f64) -> Option<f64> {
    if lo >= -LINEAR && hi > LINEAR {
        Some(1.0)
    } else if hi <= LINEAR && lo < -LINEAR {
        Some(-1.0)
    } else {
        None
    }
}

fn frame_moved(f: &Frame, along_z: f64) -> Frame {
    Frame::new(f.origin() + Vector::from(f.z()) * along_z, f.z(), f.x())
}

/// Plane: ∂u × ∂v = X × Y = Z, so every point moves by `d` along Z.
fn shifted_plane(p: &Plane, d: f64) -> Plane {
    Plane::from_frame(frame_moved(&(*p.frame()), d))
}

/// Cylinder: ∂u × ∂v = r·(cos u X + sin u Y), so points move radially by d·sign(r).
fn shifted_cylinder(k: &Cylinder, d: f64) -> Option<(Surface, f64)> {
    let r = k.radius();
    if !exceeds(r.abs(), LINEAR) {
        return None;
    }
    let r2 = r + d * r.signum();
    if !exceeds(r2.abs(), LINEAR) {
        return None;
    }
    let turn = (r2 * r).signum();
    let f = *k.frame();
    // Results keep radius ≥ 0 (a kernel limit).
    let cylinder = if r2 < 0.0 {
        // The points r2·e(u) = |r2|·(−e(u)) are those of the cylinder of radius |r2|
        // whose frame is turned half a turn about Z (X' = −X, Y' = −Y).
        Cylinder::new(half_turned(&f), -r2)
    } else {
        Cylinder::new(f, r2)
    };
    Some((Surface::Cylinder(cylinder), turn))
}

/// The frame turned half a turn about its own Z axis: X' = −X, Y' = −Y, same Z.
fn half_turned(f: &Frame) -> Frame {
    Frame::new(f.origin(), f.z(), -f.x())
}

/// The revolution about the frame's Z axis of the circle traced as
/// centre + r·(cos v X + sin v Z), centre at `along_x` on the frame's X axis, r ≠ 0 of
/// either sign; the circle itself always gets the positive radius |r|.
fn meridian_circle_revolution(f: &Frame, along_x: f64, r: f64) -> Surface {
    let centre = f.at(along_x, 0.0, 0.0);
    let meridian_frame = if r < 0.0 {
        Frame::new(centre, -f.y(), -f.x()) // X' = −X, Y' = Z' × X' = −Z
    } else {
        Frame::new(centre, -f.y(), f.x()) // X' = X, Y' = Z' × X' = Z
    };
    let meridian = Curve::Circle(Circle::new(meridian_frame, r.abs()));
    Surface::Revolution(RevolutionSurface::new(meridian, Axis::new(f.origin(), f.z())))
}

/// Torus: ∂u × ∂v = (R + r cos v)·r·(cos v e(u) + sin v Z); for a ring or horn torus
/// (|r| ≤ |R|) the sign of that factor is sign(R)·sign(r) everywhere except, for a horn
/// torus, at the single circle v = π where the tube touches the axis.
fn shifted_torus(k: &Torus, d: f64) -> Option<(Surface, f64)> {
    let (big, small) = (k.major_radius(), k.minor_radius());
    // A tube may touch its axis (horn torus) but not cross it.
    let crosses_axis = |tube: f64| exceeds(tube.abs() - big.abs(), LINEAR);
    if !exceeds(small.abs(), LINEAR) || crosses_axis(small) {
        return None;
    }
    let mut small2 = small + d * big.signum() * small.signum();
    if !exceeds(small2.abs(), LINEAR) || crosses_axis(small2) {
        return None;
    }
    if small2.abs() > big.abs() {
        // Within LINEAR of touching: the horn torus itself (REQUIREMENTS-5, point 1).
        small2 = big.abs().copysign(small2);
    }
    let turn = (small2 * small).signum();
    if big >= 0.0 && small2 > 0.0 {
        return Some((Surface::Torus(Torus::new(*k.frame(), big, small2)), turn));
    }
    // Outside the kernel's torus limits (minor > 0, major ≥ 0). Through zero the points are
    // (R + r' cos v) e(u) + r' sin v Z with r' < 0; a torus frame cannot reproduce them
    // with a positive tube radius (it would need Z' = Z for e(u) and Z' = −Z for the
    // tube), so: the revolution of the tube circle, traced the same way.
    Some((meridian_circle_revolution(&(*k.frame()), big, small2), turn))
}

/// The sign of cos v over [v1, v2], if it keeps one (zeros allowed at the ends only).
fn cos_sign_on(v1: f64, v2: f64) -> Option<f64> {
    let mid = 0.5 * (v1 + v2);
    let k = ((mid - FRAC_PI_2) / PI).floor();
    let zero_below = FRAC_PI_2 + k * PI;
    let zero_above = zero_below + PI;
    let tol = 1e-9;
    if !(v1 >= zero_below - tol && v2 <= zero_above + tol) {
        return None;
    }
    Some(if (zero_below + FRAC_PI_2).cos() > 0.0 { 1.0 } else { -1.0 })
}

/// Sphere: ∂u × ∂v = r²·cos v·n(u, v) with n the unit vector from the centre, whatever
/// the sign of r; so points move along n by d·sign(cos v) and the radius becomes r + that.
fn shifted_sphere(k: &Sphere, d: f64, v_range: Option<(f64, f64)>) -> Option<(Surface, f64)> {
    let r = k.radius();
    if !exceeds(r.abs(), LINEAR) {
        return None;
    }
    let sign = match v_range {
        None => 1.0, // the documented latitude range [−π/2, π/2]
        Some((v1, v2)) => cos_sign_on(v1, v2)?,
    };
    let r2 = r + d * sign;
    if !exceeds(r2.abs(), LINEAR) {
        return None;
    }
    // The map's normal r2²·cos v·n keeps the basis's direction for either sign of r2.
    if r2 < 0.0 {
        // Through the centre: the points are the antipodes −|r2|·n(u, v), which no
        // right-handed sphere frame of radius ≥ 0 reaches (it would need a reflection),
        // but the revolution of a half-turned meridian circle does.
        return Some((meridian_circle_revolution(&(*k.frame()), 0.0, r2), 1.0));
    }
    Some((Surface::Sphere(Sphere::new(*k.frame(), r2)), 1.0))
}

/// Cone: with ρ(v) = R + v sin a, ∂u × ∂v = ρ(v)·(cos a e(u) − sin a Z). On a part where
/// ρ keeps the sign s, the offset point is (R + d s cos a + v sin a) e(u) + (v cos a −
/// d s sin a) Z: the same cone with radius R + d s cos a, its frame moved by −d s sin a.
///
/// The kernel's cones have radius ≥ 0 and 0 < |a| < π/2. When the new radius R' is
/// negative (the reference circle went through the axis), the frame is turned half a turn
/// about Z and both signs flip: (−R' − v sin a)(−e(u)) + v cos(−a) Z is the same point.
fn shifted_cone(k: &Cone, d: f64, v_range: Option<(f64, f64)>) -> Option<(Surface, f64)> {
    let (sa, ca) = k.semi_angle().sin_cos();
    if sa.abs() < 1e-12 {
        // A cone of zero half-angle is a cylinder (same points, same parameters, and the
        // same normal R·e(u)); the kernel's cones exclude it, so answer as a cylinder.
        return shifted_cylinder(&Cylinder::new(*k.frame(), k.radius()), d);
    }
    if !exceeds(FRAC_PI_2, k.semi_angle().abs()) {
        return None;
    }
    let rho = |r0: f64, v: f64| r0 + v * sa;
    let sign = match v_range {
        Some((v1, v2)) => {
            let (a, b) = (rho(k.radius(), v1), rho(k.radius(), v2));
            side_of_range(a.min(b), a.max(b))?
        }
        None => {
            if exceeds(k.radius().abs(), LINEAR) {
                k.radius().signum() // the nappe through the reference circle v = 0
            } else {
                sa.signum() // apex at v = 0: the nappe v > 0
            }
        }
    };
    let radius2 = k.radius() + d * sign * ca;
    let shift = -d * sign * sa;
    // ρ'(v) = ρ(v) + d·s·cos a; the result's normal is ρ'·(cos a e − sin a Z).
    let turn = match v_range {
        Some((v1, v2)) => {
            let (a, b) = (rho(radius2, v1), rho(radius2, v2));
            side_of_range(a.min(b), a.max(b)).map_or(0.0, |s2| s2 * sign)
        }
        // On the whole nappe an inward offset always crosses the axis near the apex.
        None => {
            if d * ca >= 0.0 {
                1.0
            } else {
                0.0
            }
        }
    };
    let moved = frame_moved(&(*k.frame()), shift);
    let cone = if radius2 >= 0.0 {
        Cone::new(moved, k.semi_angle(), radius2)
    } else {
        Cone::new(half_turned(&moved), -k.semi_angle(), -radius2)
    };
    Some((Surface::Cone(cone), turn))
}

// --- surfaces of revolution --------------------------------------------------------------

/// Where along the meridian the offset is wanted.
#[derive(Clone, Copy, Debug)]
enum Span {
    /// The whole real line (only for straight meridians, where everything is affine).
    All,
    Between(f64, f64),
}

const SAMPLES: usize = 512;

fn params(t1: f64, t2: f64) -> Vec<f64> {
    (0..=SAMPLES).map(|i| t1 + (t2 - t1) * (i as f64) / (SAMPLES as f64)).collect()
}

fn innermost(c: &Curve) -> &Curve {
    match c {
        Curve::Offset(o) => innermost(&o.basis()),
        _ => c,
    }
}

fn natural_span(c: &Curve) -> Span {
    match innermost(c) {
        Curve::Line(_) => Span::All,
        _ => Span::Between(0.0, 2.0 * PI),
    }
}

/// The unit normal of the plane holding the axis and the frame's XY plane, if they agree.
fn frame_plane_through_axis(f: &Frame, axis: &Axis, size: f64) -> Option<Vector> {
    let z = Vector::from(f.z());
    let a = Vector::from(axis.direction);
    let w = f.origin() - axis.origin;
    if z.dot(a).abs() > 1e-10 || w.dot(z).abs() > 1e-10 * (1.0 + w.length() + size) {
        return None;
    }
    Some(z)
}

/// The unit normal m of a plane containing both the axis and the whole curve (a true
/// meridian), or `None`.
fn meridian_normal(c: &Curve, axis: &Axis) -> Option<Vector> {
    let a = Vector::from(axis.direction);
    let m = match c {
        Curve::Line(l) => {
            let dir = Vector::from(l.direction);
            let w0 = l.origin - axis.origin;
            let w1 = w0 + dir * (1.0 + w0.length());
            let (n0, n1) = (a.cross(w0), a.cross(w1));
            let n = if n0.length() >= n1.length() { n0 } else { n1 };
            let len = n.length();
            if !exceeds(len, LINEAR) {
                return None; // the line is the axis
            }
            let n = n * (1.0 / len);
            if w0.dot(n).abs() > 1e-10 * (1.0 + w0.length()) || dir.dot(n).abs() > 1e-10 {
                return None;
            }
            n
        }
        Curve::Circle(k) => {
            if !exceeds(k.radius().abs(), LINEAR) {
                return None;
            }
            frame_plane_through_axis(&(*k.frame()), axis, k.radius().abs())?
        }
        Curve::Ellipse(e) => {
            if !(exceeds(e.major_radius().abs(), LINEAR) && exceeds(e.minor_radius().abs(), LINEAR)) {
                return None;
            }
            frame_plane_through_axis(&(*e.frame()), axis, e.major_radius().abs().max(e.minor_radius().abs()))?
        }
        Curve::Offset(o) => {
            let m = meridian_normal(&o.basis(), axis)?;
            if Vector::from(o.direction()).cross(m).length() > 1e-10 {
                return None; // the offset leaves the meridian plane
            }
            m
        }
        // (Meridians of other kinds: no closed form here.)
        _ => return None,
    };
    let m = m - a * a.dot(m);
    let len = m.length();
    if !exceeds(len, 0.5) {
        return None;
    }
    Some(m * (1.0 / len))
}

/// Range of c0 + p cos t + q sin t over [t1, t2].
fn sinusoid_range(c0: f64, p: f64, q: f64, t1: f64, t2: f64) -> (f64, f64) {
    let f = |t: f64| c0 + p * t.cos() + q * t.sin();
    let amp = p.hypot(q);
    if t2 - t1 >= 2.0 * PI {
        return (c0 - amp, c0 + amp);
    }
    let (a, b) = (f(t1), f(t2));
    let (mut lo, mut hi) = (a.min(b), a.max(b));
    if amp > 0.0 {
        // Stationary points at peak + jπ.
        let peak = q.atan2(p);
        let first = ((t1 - peak) / PI).ceil();
        for j in 0..4 {
            let t = peak + (first + j as f64) * PI;
            if t > t2 || t.is_nan() {
                break;
            }
            let val = f(t);
            lo = lo.min(val);
            hi = hi.max(val);
        }
    }
    (lo, hi)
}

/// Range over the span of ρ(t) = (c(t) − axis origin)·e0, the signed distance of the
/// meridian from the axis within its plane.
fn rho_range(c: &Curve, span: Span, axis: &Axis, e0: Vector) -> (f64, f64) {
    let rho = |t: f64| (c.point(t) - axis.origin).dot(e0);
    match span {
        Span::All => {
            // Straight meridian (possibly offset): ρ is affine in t.
            let r0 = rho(0.0);
            let slope = rho(1.0) - r0;
            if slope.abs() <= 1e-12 * (1.0 + r0.abs()) {
                (r0, r0)
            } else {
                (f64::NEG_INFINITY, f64::INFINITY)
            }
        }
        Span::Between(t1, t2) => match c {
            Curve::Line(_) => {
                let (a, b) = (rho(t1), rho(t2));
                (a.min(b), a.max(b))
            }
            Curve::Circle(k) => {
                let w = (*k.frame()).origin() - axis.origin;
                let p = k.radius() * Vector::from((*k.frame()).x()).dot(e0);
                let q = k.radius() * Vector::from((*k.frame()).y()).dot(e0);
                sinusoid_range(w.dot(e0), p, q, t1, t2)
            }
            Curve::Ellipse(e) => {
                let w = (*e.frame()).origin() - axis.origin;
                let p = e.major_radius() * Vector::from((*e.frame()).x()).dot(e0);
                let q = e.minor_radius() * Vector::from((*e.frame()).y()).dot(e0);
                sinusoid_range(w.dot(e0), p, q, t1, t2)
            }
            Curve::Offset(_) => {
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                for t in params(t1, t2) {
                    let r = rho(t);
                    lo = lo.min(r);
                    hi = hi.max(r);
                }
                (lo, hi)
            }
            // (Meridians of other kinds: not supported, treated as straddling the axis.)
            _ => (f64::NEG_INFINITY, f64::INFINITY),
        },
    }
}

/// +1 if `c` runs the same way as `b` all along the span, −1 if the opposite way all along,
/// `None` if the sense changes or a tangent vanishes.
fn common_sense(c: &Curve, b: &Curve, span: Span) -> Option<f64> {
    let ts = match span {
        Span::All => vec![-1.0, 0.0, 1.0],
        Span::Between(t1, t2) => params(t1, t2),
    };
    let mut sense = 0.0;
    for t in ts {
        let (dc, db) = (c.d1(t).1, b.d1(t).1);
        let dot = dc.dot(db);
        if !exceeds(dot.abs(), 1e-9 * dc.length() * db.length()) {
            return None;
        }
        let s = dot.signum();
        if sense == 0.0 {
            sense = s;
        } else if s != sense {
            return None;
        }
    }
    if sense == 0.0 { None } else { Some(sense) }
}

/// The curve c(t) + δ·ν(t), ν = m × c'(t) / |c'(t)|, for a meridian c lying in the plane
/// with unit normal m.
fn displaced_meridian(c: &Curve, m: Vector, delta: f64, span: Span) -> Option<Curve> {
    match c {
        Curve::Line(l) => {
            let nu = m.cross(Vector::from(l.direction));
            Some(Curve::Line(Line::new(l.origin + nu * delta, l.direction)))
        }
        Curve::Circle(k) => {
            // ν = −facing·sign(r)·(cos t X + sin t Y), facing = m·Z = ±1.
            let facing = Vector::from((*k.frame()).z()).dot(m).signum();
            let r2 = k.radius() - delta * facing * k.radius().signum();
            if !exceeds(r2.abs(), LINEAR) {
                return None; // the meridian shrinks to a point
            }
            if k.radius() > 0.0 && r2 < 0.0 {
                // Past the centre: the same points from the circle of radius |r2| whose
                // frame is turned half a turn about its Z.
                let f = *k.frame();
                return Some(Curve::Circle(Circle::new(Frame::new(f.origin(), f.z(), -f.x()), -r2)));
            }
            Some(Curve::Circle(Circle::new(*k.frame(), r2)))
        }
        Curve::Ellipse(e) => {
            // With direction Z the offset side c' × Z / |c'| is −facing·ν.
            let facing = Vector::from((*e.frame()).z()).dot(m).signum();
            Some(Curve::Offset(OffsetCurve::new(c.clone(), -facing * delta, (*e.frame()).z())))
        }
        Curve::Offset(o) => {
            // c's own side is −facing·ν; it is ±(its basis's side) as c runs with or
            // against its basis, so the two offsets merge into one.
            let facing = Vector::from(o.direction()).dot(m).signum();
            let sense = common_sense(c, &o.basis(), span)?;
            let total = o.offset() + sense * (-facing * delta);
            if total == 0.0 {
                Some((*o.basis()).clone())
            } else {
                Some(Curve::Offset(OffsetCurve::new((*o.basis()).clone(), total, o.direction())))
            }
        }
        // (Meridians of other kinds: no closed form here.)
        _ => None,
    }
}

/// Revolution: in the meridian plane (normal m, radial direction e0 = m × a) with
/// ρ = signed distance from the axis, ∂u × ∂v at u = 0 is |c'|·ρ·ν, ν = m × c' / |c'|.
/// The offset surface is the revolution of the meridian displaced by d·sign(ρ) along ν,
/// provided ρ keeps its sign over the span (one curve cannot serve both sides of the axis)
/// and the displaced meridian does not straddle the axis (the analogue of a torus tube
/// crossing its axis: a self-intersecting, degenerate result).
///
/// The result's normal at u = 0 is sign(ρ')·(m × γ')/|γ'|, so its turn relative to the
/// basis is sign(ρ)·sign(ρ')·(sense of γ against c): −1 where the displaced meridian lies
/// across the axis or runs backwards (an offset beyond the radius of curvature).
fn shifted_revolution(rs: &RevolutionSurface, d: f64, v_range: Option<(f64, f64)>) -> Option<(Surface, f64)> {
    let axis = rs.axis();
    let a = Vector::from(axis.direction);
    let m = meridian_normal(&rs.basis(), &axis)?;
    let e0 = m.cross(a);
    let span = match v_range {
        Some((v1, v2)) => Span::Between(v1, v2),
        None => natural_span(&rs.basis()),
    };
    let (lo, hi) = rho_range(&rs.basis(), span, &axis, e0);
    let side = side_of_range(lo, hi)?;
    let moved = displaced_meridian(&rs.basis(), m, d * side, span)?;
    let (lo2, hi2) = rho_range(&moved, span, &axis, e0);
    let side2 = side_of_range(lo2, hi2)?;
    let sense = common_sense(&moved, &rs.basis(), span).unwrap_or(0.0);
    Some((Surface::Revolution(RevolutionSurface::new(moved, axis)), side * side2 * sense))
}

// --- extrusions ----------------------------------------------------------------------------

/// Whether the curve lies in a plane perpendicular to `dir` (unit).
fn lies_across(c: &Curve, dir: Vector) -> bool {
    match c {
        Curve::Line(l) => Vector::from(l.direction).dot(dir).abs() <= 1e-10,
        Curve::Circle(k) => {
            exceeds(k.radius().abs(), LINEAR) && Vector::from(k.frame().z()).cross(dir).length() <= 1e-10
        }
        Curve::Ellipse(e) => {
            exceeds(e.major_radius().abs(), LINEAR)
                && exceeds(e.minor_radius().abs(), LINEAR)
                && Vector::from(e.frame().z()).cross(dir).length() <= 1e-10
        }
        Curve::Offset(o) => Vector::from(o.direction()).cross(dir).length() <= 1e-10 && lies_across(o.basis(), dir),
        _ => false,
    }
}

/// Extrusion: P(u, v) = c(u) + v·D, so ∂u × ∂v = c'(u) × D. For a curve in a plane
/// across D this has length |c'|, and its direction is exactly the side an `OffsetCurve`
/// with direction D moves to. So the offset is the extrusion along D of the curve
/// displaced by d along c' × D / |c'|.
///
/// Turn: the displaced curve's normal is (γ' × D)/|γ'|, so ±1 as γ runs with or against
/// c (an offset past a centre of curvature runs backwards), 0 if that changes in the span.
fn shifted_extrusion(es: &ExtrusionSurface, d: f64, u_range: Option<(f64, f64)>) -> Option<(Surface, f64)> {
    let dir = Vector::from(es.direction());
    if !lies_across(es.basis(), dir) {
        return None;
    }
    let span = match u_range {
        Some((u1, u2)) => Span::Between(u1, u2),
        None => natural_span(&es.basis()),
    };
    let c: &Curve = es.basis();
    let moved = match c {
        Curve::Line(l) => {
            let side = Vector::from(l.direction).cross(dir); // unit: the two are perpendicular
            Curve::Line(Line::new(l.origin + side * d, l.direction))
        }
        Curve::Circle(k) => {
            // c' × D = facing·sign(r)·|r|·(cos t X + sin t Y), facing = Z·D = ±1.
            let facing = Vector::from(k.frame().z()).dot(dir).signum();
            let r2 = k.radius() + d * facing * k.radius().signum();
            if !exceeds(r2.abs(), LINEAR) {
                return None; // the circle shrinks to a point: the extrusion to a line
            }
            if r2 < 0.0 {
                Curve::Circle(Circle::new(half_turned(&k.frame()), -r2))
            } else {
                Curve::Circle(Circle::new(*k.frame(), r2))
            }
        }
        Curve::Ellipse(_) => Curve::Offset(OffsetCurve::new(c.clone(), d, es.direction())),
        Curve::Offset(o) => {
            // c's own side (c' × E)/|c'| is facing·(the extrusion's normal), E = facing·D;
            // it is ±(its basis's side) as c runs with or against its basis.
            let facing = Vector::from(o.direction()).dot(dir).signum();
            let sense = common_sense(c, o.basis(), span)?;
            let total = o.offset() + sense * facing * d;
            if total == 0.0 {
                o.basis().clone()
            } else {
                Curve::Offset(OffsetCurve::new(o.basis().clone(), total, o.direction()))
            }
        }
        // (Not reached: `lies_across` is false for the other kinds.)
        _ => return None,
    };
    let turn = common_sense(&moved, c, span).unwrap_or(0.0);
    Some((Surface::Extrusion(ExtrusionSurface::new(moved, es.direction())), turn))
}

// --- trimmed and offset bases --------------------------------------------------------------

fn shifted_trimmed(t: &TrimmedSurface, d: f64, bounds: Option<(f64, f64, f64, f64)>) -> Option<(Surface, f64)> {
    let rect = (t.bounds().0.min(t.bounds().1), t.bounds().0.max(t.bounds().1), t.bounds().2.min(t.bounds().3), t.bounds().2.max(t.bounds().3));
    let wanted = match bounds {
        None => rect,
        Some(b) => {
            let b = (b.0.min(b.1), b.0.max(b.1), b.2.min(b.3), b.2.max(b.3));
            let common = (b.0.max(rect.0), b.1.min(rect.1), b.2.max(rect.2), b.3.min(rect.3));
            if common.0 <= common.1 && common.2 <= common.3 { common } else { b }
        }
    };
    let (inner, turn) = equivalent(&t.basis(), d, Some(wanted))?;
    let (tu1, tu2, tv1, tv2) = t.bounds();
    let trimmed = TrimmedSurface::new(inner, tu1, tu2, tv1, tv2);
    Some((Surface::Trimmed(trimmed), turn))
}

/// An offset of an offset: each layer moves along the normal of the layer below, which is
/// the core's normal times that layer's turn. So the distances, measured along the core's
/// normal, add up with those signs. If a layer's normal turns over part-way (turn 0), no
/// single sum describes the next layer, and the result is `None`.
fn shifted_offset_chain(basis: &Surface, d: f64, bounds: Option<(f64, f64, f64, f64)>) -> Option<(Surface, f64)> {
    let mut layers = Vec::new();
    let mut core = basis;
    while let Surface::Offset(o) = core {
        layers.push(o.offset());
        core = &o.basis();
    }
    let mut along_core = 0.0; // the offset so far, along the core's normal
    let mut turn = 1.0; // the current layer's normal relative to the core's
    for &step in layers.iter().rev() {
        if !step.is_finite() || turn == 0.0 {
            return None;
        }
        along_core += turn * step;
        turn = equivalent(core, along_core, bounds)?.1;
    }
    if turn == 0.0 {
        return None;
    }
    let (surface, final_turn) = equivalent(core, along_core + turn * d, bounds)?;
    // Relative to `basis` (the outermost layer), not to the core.
    Some((surface, final_turn * turn))
}

#[cfg(test)]
#[path = "set4a_tests.rs"]
mod tests;

/// A point given in a frame's own coordinates.
trait At {
    fn at(&self, a: f64, b: f64, c: f64) -> Point;
}

impl At for Frame {
    fn at(&self, a: f64, b: f64, c: f64) -> Point {
        self.origin() + Vector::from(self.x()) * a + Vector::from(self.y()) * b + Vector::from(self.z()) * c
    }
}
