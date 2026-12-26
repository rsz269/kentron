//! Small vector arithmetic on `[f64; 3]`.

use super::P3;

pub(crate) fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn mul(k: f64, a: P3) -> P3 {
    [k * a[0], k * a[1], k * a[2]]
}

pub(crate) fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: P3, b: P3) -> P3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn len(a: P3) -> f64 {
    dot(a, a).sqrt()
}

/// The point `t` along `dir` from `base`.
pub(crate) fn along(base: P3, t: f64, dir: P3) -> P3 {
    add(base, mul(t, dir))
}

pub(crate) fn finite(a: P3) -> bool {
    a.iter().all(|x| x.is_finite())
}

pub(crate) fn largest(a: P3) -> f64 {
    a[0].abs().max(a[1].abs()).max(a[2].abs())
}

/// A direction split as `m · n · unit`, in two factors so that no product overflows.
#[derive(Clone, Copy)]
pub(crate) struct Heading {
    pub unit: P3,
    m: f64,
    n: f64,
}

impl Heading {
    /// `None` for a zero or non-finite direction.
    pub fn new(direction: P3) -> Option<Heading> {
        let m = largest(direction);
        if !finite(direction) || m == 0.0 {
            return None;
        }
        let scaled = [direction[0] / m, direction[1] / m, direction[2] / m];
        let n = len(scaled);
        Some(Heading { unit: mul(1.0 / n, scaled), m, n })
    }

    /// Length along the line for the line parameter `w`.
    pub fn length(&self, w: f64) -> f64 {
        w * self.m * self.n
    }

    /// Line parameter for a length along the line.
    pub fn parameter(&self, length: f64) -> f64 {
        length / self.m / self.n
    }
}
