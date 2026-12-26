//! Where a line meets a plane, cylinder, cone, sphere or torus, in closed form: the line,
//! written in the surface's own frame (so that a surface far from the world origin is solved
//! as accurately as one at it), substituted into the surface's implicit equation gives a
//! linear, quadratic or (for a torus, with the line re-based at its point nearest the
//! centre) quartic equation in the line parameter.

use crate::math::{Point, Vector};

use crate::pieces::{set36::quadratic_roots, set5};
use super::surface::Surface;

/// The surface a trimmed one stands on.
pub(crate) fn untrimmed(surface: &Surface) -> &Surface {
    match surface {
        Surface::Trimmed(t) => untrimmed(t.basis()),
        s => s,
    }
}

/// The line parameters where the line meets the elementary surface `basis` (all its
/// sheets, the whole surface).
pub(crate) fn closed_form_roots(basis: &Surface, origin: Point, d: Vector) -> Vec<f64> {
    let local = |frame: &crate::math::Frame, v: Vector| (v.dot(Vector::from(frame.x())), v.dot(Vector::from(frame.y())), v.dot(Vector::from(frame.z())));
    let quadratic = |a: f64, b: f64, c: f64| -> Vec<f64> {
        let scale = a.abs().max(b.abs()).max(c.abs());
        // (Identically zero: a line lying in the surface.)
        if !(scale > 0.0) || (a.abs() <= 1e-24 * scale.max(1.0) && b.abs() <= 1e-12 * scale.max(1.0)) {
            return Vec::new();
        }
        quadratic_roots(a, b, c)
    };
    match basis {
        Surface::Plane(plane) => {
            let n = Vector::from(plane.normal());
            let denom = d.dot(n);
            if denom.abs() < 1e-12 * d.length() {
                return Vec::new();
            }
            vec![-(origin - plane.origin()).dot(n) / denom]
        }
        Surface::Cylinder(c) => {
            let f = c.frame();
            let (qx, qy, _) = local(f, origin - f.origin());
            let (dx, dy, _) = local(f, d);
            let a = dx * dx + dy * dy;
            if a <= 1e-24 * d.length_squared() {
                return Vec::new();
            }
            quadratic(a, 2.0 * (qx * dx + qy * dy), qx * qx + qy * qy - c.radius() * c.radius())
        }
        Surface::Sphere(s) => {
            let q = origin - s.frame().origin();
            quadratic(d.dot(d), 2.0 * q.dot(d), q.dot(q) - s.radius() * s.radius())
        }
        Surface::Cone(c) => {
            let f = c.frame();
            let (qx, qy, qz) = local(f, origin - f.origin());
            let (dx, dy, dz) = local(f, d);
            let k = c.semi_angle().tan();
            let r0 = c.radius() + k * qz;
            quadratic(dx * dx + dy * dy - k * k * dz * dz, 2.0 * (qx * dx + qy * dy - k * dz * r0), qx * qx + qy * qy - r0 * r0)
        }
        Surface::Torus(t) => torus_roots(t, origin, d),
        _ => Vec::new(),
    }
}

/// The real roots of the torus's quartic along the line, re-based at the line's point
/// nearest the centre, polished and checked on the torus.
pub(crate) fn torus_roots(t: &super::surface::Torus, origin: Point, d: Vector) -> Vec<f64> {
    let f = t.frame();
    let local = |v: Vector| (v.dot(Vector::from(f.x())), v.dot(Vector::from(f.y())), v.dot(Vector::from(f.z())));
    let (big, small) = (t.major_radius(), t.minor_radius());
    let dd = d.dot(d);
    let q = origin - f.origin();
    let w0 = -q.dot(d) / dd;
    let (qx, qy, qz) = local(q + d * w0);
    let (dx, dy, dz) = local(d);
    let _ = (dx, dy);
    let a = qx * qx + qy * qy + qz * qz;
    let k = a + big * big - small * small;
    let r2 = 4.0 * big * big;
    let c4 = dd * dd;
    let c2 = 2.0 * dd * k - r2 * (dd - dz * dz);
    let c1 = 2.0 * r2 * qz * dz;
    let c0 = k * k - r2 * (a - qz * qz);
    let quartic = |s: f64| (((c4 * s) * s + c2) * s + c1) * s + c0;
    let slope = |s: f64| ((4.0 * c4 * s) * s + 2.0 * c2) * s + c1;
    let set5::RealRoots::At(roots) = set5::quartic(c4, 0.0, c2, c1, c0) else { return Vec::new() };
    let at = |s: f64| (qx + dx * s, qy + dy * s, qz + dz * s);
    let off_torus = |s: f64| {
        let (x, y, z) = at(s);
        // (Off either circle the tube turns about: a spindle torus's inner sheet, where the
        // circle has crossed the axis, lies on the one across it.)
        let rho = x.hypot(y);
        ((rho - big).hypot(z) - small).abs().min(((rho + big).hypot(z) - small).abs())
    };
    let guard = 1e-6 * (big + small);
    let mut out: Vec<f64> = Vec::new();
    for mut s in roots {
        // (Newton on the quartic while it gains.)
        for _ in 0..4 {
            let (fv, df) = (quartic(s), slope(s));
            if !(df.abs() > 0.0) {
                break;
            }
            let next = s - fv / df;
            if !next.is_finite() || quartic(next).abs() >= fv.abs() {
                break;
            }
            s = next;
        }
        // (And on the distance to the tube, where the quartic is flat at a double root.)
        if off_torus(s) <= guard && !out.iter().any(|&o| (o - s).abs() <= 1e-12 * (1.0 + s.abs())) {
            out.push(s);
        }
    }
    out.into_iter().map(|s| w0 + s).collect()
}
