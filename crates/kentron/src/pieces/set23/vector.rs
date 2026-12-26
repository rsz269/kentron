//! The few vector operations the pieces need.

use super::P3;

pub(crate) fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a + k b`.
pub(crate) fn along(a: P3, k: f64, b: P3) -> P3 {
    [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]]
}

pub(crate) fn scaled(k: f64, a: P3) -> P3 {
    [k * a[0], k * a[1], k * a[2]]
}

/// Length; the components are rescaled only where their squares would leave the range of
/// doubles, so that ordinary lengths are not rounded twice.
pub(crate) fn norm(a: P3) -> f64 {
    let big = a[0].abs().max(a[1].abs()).max(a[2].abs());
    if big == 0.0 {
        0.0
    } else if (1e-140..=1e140).contains(&big) {
        dot(a, a).sqrt()
    } else {
        let b = [a[0] / big, a[1] / big, a[2] / big];
        big * dot(b, b).sqrt()
    }
}

/// The unit vector along `a`; None for a zero (or not finite) one.
pub(crate) fn unit(a: P3) -> Option<P3> {
    let big = a[0].abs().max(a[1].abs()).max(a[2].abs());
    if !(big > 0.0 && big.is_finite()) {
        return None;
    }
    let b = [a[0] / big, a[1] / big, a[2] / big];
    let n = dot(b, b).sqrt();
    Some([b[0] / n, b[1] / n, b[2] / n])
}
