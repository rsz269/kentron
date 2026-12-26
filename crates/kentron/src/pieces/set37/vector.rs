//! Arithmetic on points and vectors.

use crate::pieces::set37::P3;

pub(crate) fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn scale(a: P3, factor: f64) -> P3 {
    a.map(|c| c * factor)
}

pub(crate) fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub(crate) fn finite(a: P3) -> bool {
    a.iter().all(|c| c.is_finite())
}

/// Length, also of vectors whose squares would overflow or vanish; not a number for a vector that is not finite.
pub(crate) fn length(a: P3) -> f64 {
    if !finite(a) {
        return f64::NAN;
    }
    let largest = a.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    if largest == 0.0 {
        return 0.0;
    }
    let b = a.map(|c| c / largest);
    largest * dot(b, b).sqrt()
}

pub(crate) fn distance(a: P3, b: P3) -> f64 {
    length(sub(a, b))
}

/// The direction of a vector; None for zero or a vector that is not finite.
pub(crate) fn unit(a: P3) -> Option<P3> {
    let size = length(a);
    (size > 0.0 && size.is_finite()).then(|| a.map(|c| c / size))
}

/// The part of `a` square to the unit vector `axis`.
pub(crate) fn across(a: P3, axis: P3) -> P3 {
    sub(a, scale(axis, dot(a, axis)))
}
