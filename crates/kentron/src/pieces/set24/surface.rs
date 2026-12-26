//! The four surfaces as level sets `F = 0`, `F` of degree at most two. Everything the
//! drawing needs (hits of a line, tangency, distance) comes from `F` restricted to a line.

use super::vector::*;
use super::{Frame, Surface, P3};

/// A surface with what is worked out once per face.
#[derive(Clone, Copy, Debug)]
pub enum Form {
    Plane { frame: Frame },
    Cylinder { frame: Frame, radius: f64 },
    /// The frame's origin moved to the apex; the half-angle's sine and cosine.
    Cone { frame: Frame, sin: f64, cos: f64 },
    Sphere { frame: Frame, radius: f64 },
}

impl Form {
    pub fn of(surface: &Surface) -> Form {
        match *surface {
            Surface::Plane { frame } => Form::Plane { frame },
            Surface::Cylinder { frame, radius } => Form::Cylinder { frame, radius },
            Surface::Cone { frame, radius, half_angle } => {
                let (sin, cos) = half_angle.sin_cos();
                let origin = apex(&frame, radius, half_angle);
                Form::Cone { frame: Frame { origin, ..frame }, sin, cos }
            }
            Surface::Sphere { frame, radius } => Form::Sphere { frame, radius },
        }
    }
}

/// `F(p + s·d) = a·s² + 2·b·s + c`. Since `2b` is the derivative of `F` along `d` at `p`, a
/// line of sight `d` grazes the surface at a point of it exactly where `b = 0`.
#[derive(Clone, Copy, Debug)]
pub struct Restricted {
    pub a: f64,
    pub b: f64,
    pub c: f64,
}

/// A vector's components in a frame's directions.
fn components(frame: &Frame, w: P3) -> P3 {
    [dot(w, frame.x), dot(w, frame.y), dot(w, frame.z)]
}

pub fn apex(frame: &Frame, radius: f64, half_angle: f64) -> P3 {
    along(frame.origin, frame.z, -radius / half_angle.tan())
}

pub fn restrict(form: &Form, p: P3, d: P3) -> Restricted {
    match form {
        // F = n·(p − o)
        Form::Plane { frame } => Restricted {
            a: 0.0,
            b: 0.5 * dot(frame.z, d),
            c: dot(frame.z, sub(p, frame.origin)),
        },
        // F = ρ² − r²
        Form::Cylinder { frame, radius } => {
            let w = components(frame, sub(p, frame.origin));
            let k = components(frame, d);
            let rho = w[0].hypot(w[1]);
            Restricted {
                a: k[0] * k[0] + k[1] * k[1],
                b: w[0] * k[0] + w[1] * k[1],
                c: (rho - radius) * (rho + radius),
            }
        }
        // F = cos²·ρ² − sin²·h², from the apex
        Form::Cone { frame, sin, cos } => {
            let w = components(frame, sub(p, frame.origin));
            let k = components(frame, d);
            let (sin2, cos2) = (sin * sin, cos * cos);
            let across = cos * w[0].hypot(w[1]);
            let up = (sin * w[2]).abs();
            Restricted {
                a: cos2 * (k[0] * k[0] + k[1] * k[1]) - sin2 * k[2] * k[2],
                b: cos2 * (w[0] * k[0] + w[1] * k[1]) - sin2 * w[2] * k[2],
                c: (across - up) * (across + up),
            }
        }
        // F = |w|² − r²
        Form::Sphere { frame, radius } => {
            let w = sub(p, frame.origin);
            let far = norm(w);
            Restricted {
                a: dot(d, d),
                b: dot(w, d),
                c: (far - radius) * (far + radius),
            }
        }
    }
}

/// How far `p` lies from the surface.
pub fn gap(form: &Form, p: P3) -> f64 {
    match form {
        Form::Plane { frame } => dot(frame.z, sub(p, frame.origin)).abs(),
        Form::Cylinder { frame, radius } => {
            let w = components(frame, sub(p, frame.origin));
            (w[0].hypot(w[1]) - radius).abs()
        }
        Form::Cone { frame, sin, cos } => {
            let w = components(frame, sub(p, frame.origin));
            (cos * w[0].hypot(w[1]) - (sin * w[2]).abs()).abs()
        }
        Form::Sphere { frame, radius } => (norm(sub(p, frame.origin)) - radius).abs(),
    }
}

/// The direction from the surface's axis (or centre) to `p`, not unit; zero for a plane.
pub fn radial(surface: &Surface, p: P3) -> P3 {
    match surface {
        Surface::Plane { .. } => [0.0; 3],
        Surface::Cylinder { frame, .. } | Surface::Cone { frame, .. } => {
            let w = sub(p, frame.origin);
            along(w, frame.z, -dot(w, frame.z))
        }
        Surface::Sphere { frame, .. } => sub(p, frame.origin),
    }
}

impl Restricted {
    /// Where `F` vanishes along the line. The two roots have product `c/a` and sum `−2b/a`;
    /// the one whose terms add without cancelling is found first, the other from the
    /// product, which also covers `a = 0` (its first root is then infinite, and left out).
    pub fn roots(&self) -> [Option<f64>; 2] {
        let disc = self.b * self.b - self.a * self.c;
        if disc.is_nan() || disc < 0.0 {
            return [None, None];
        }
        let sum = -(self.b + disc.sqrt().copysign(self.b));
        let finite = |s: f64| if s.is_finite() { Some(s) } else { None };
        if sum == 0.0 {
            return [finite(0.0 / self.a), None];
        }
        [finite(sum / self.a), finite(self.c / sum)]
    }

    /// The line's point nearest to touching, when it does not cross.
    pub fn closest_miss(&self) -> Option<f64> {
        let disc = self.b * self.b - self.a * self.c;
        let s = -self.b / self.a;
        if disc < 0.0 && s.is_finite() {
            Some(s)
        } else {
            None
        }
    }

    /// For a line starting on the surface (`c` is zero but for noise): its other crossing.
    pub fn other_root(&self) -> Option<f64> {
        if self.a.abs() > 1e-14 {
            Some(-2.0 * self.b / self.a)
        } else {
            None
        }
    }
}
