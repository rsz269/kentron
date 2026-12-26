//! Small vector helpers shared by the modules.

use super::P3;

/// a + s · b
pub fn add_scaled(a: P3, s: f64, b: P3) -> P3 {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}

pub fn sub(a: P3, b: P3) -> P3 {
    add_scaled(a, -1.0, b)
}

pub fn scaled(a: P3, s: f64) -> P3 {
    a.map(|x| x * s)
}

pub fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// Length, without overflow or underflow on the way.
pub fn length(a: P3) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}

/// The vector divided by its length; not finite for the zero vector.
pub fn unit(a: P3) -> P3 {
    let size = length(a);
    a.map(|x| x / size)
}

/// Value and first derivative at `at` of the polynomial of lowest degree through `points` at the distinct `params`
/// (Neville's scheme, differentiated along with the values).
pub fn polynomial_at(points: &[P3], params: &[f64], at: f64) -> (P3, P3) {
    let mut value = points.to_vec();
    let mut slope = vec![[0.0; 3]; points.len()];
    for width in 1..points.len() {
        for i in 0..points.len() - width {
            let span = params[i + width] - params[i];
            let s = (at - params[i]) / span;
            let rise = sub(value[i + 1], value[i]);
            let mixed_slope = add_scaled(slope[i], s, sub(slope[i + 1], slope[i]));
            slope[i] = add_scaled(mixed_slope, 1.0 / span, rise);
            value[i] = add_scaled(value[i], s, rise);
        }
    }
    (value[0], slope[0])
}
