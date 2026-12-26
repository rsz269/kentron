//! The few vector operations the pieces share.

use super::V3;

pub(crate) fn sub(p: V3, q: V3) -> V3 {
    [p[0] - q[0], p[1] - q[1], p[2] - q[2]]
}

pub(crate) fn dot(p: V3, q: V3) -> f64 {
    p[0] * q[0] + p[1] * q[1] + p[2] * q[2]
}

pub(crate) fn cross(p: V3, q: V3) -> V3 {
    [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]
}

/// `p + amount·q`.
pub(crate) fn along(p: V3, amount: f64, q: V3) -> V3 {
    [p[0] + amount * q[0], p[1] + amount * q[1], p[2] + amount * q[2]]
}

/// The length of `v` and the unit vector along it (length 0 and the zero vector for a zero
/// vector), also where the squares of the components would over- or underflow.
pub(crate) fn size_and_direction(v: V3) -> (f64, V3) {
    let squared = dot(v, v);
    if (1e-200..1e200).contains(&squared) {
        let size = squared.sqrt();
        return (size, [v[0] / size, v[1] / size, v[2] / size]);
    }
    let largest = v[0].abs().max(v[1].abs()).max(v[2].abs());
    if largest == 0.0 {
        return (0.0, [0.0; 3]);
    }
    let scaled = [v[0] / largest, v[1] / largest, v[2] / largest];
    let size = dot(scaled, scaled).sqrt();
    (largest * size, [scaled[0] / size, scaled[1] / size, scaled[2] / size])
}
