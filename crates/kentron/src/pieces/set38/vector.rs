//! Small vector arithmetic shared by the cards.

use super::P3;

pub fn plus(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub fn minus(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn times(a: P3, factor: f64) -> P3 {
    a.map(|x| x * factor)
}

pub fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub fn length(a: P3) -> f64 {
    dot(a, a).sqrt()
}

/// The unit vector along `a`; zero for a zero vector.
pub fn unit(a: P3) -> P3 {
    let size = length(a);
    if size > 0.0 {
        times(a, 1.0 / size)
    } else {
        [0.0; 3]
    }
}

/// Unit vectors x, y with x × y = `normal` (a unit vector).
pub fn plane_axes(normal: P3) -> [P3; 2] {
    let [x, y, z] = normal.map(f64::abs);
    let far_from_normal = if x <= y && x <= z {
        [1.0, 0.0, 0.0]
    } else if y <= z {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let first = unit(cross(far_from_normal, normal));
    [first, cross(normal, first)]
}

/// Half the sum of p × q over the sides pq of a closed polygon: its length is the enclosed area for a flat polygon, and its
/// component along any unit direction is the signed area seen from there.
pub fn vector_area(polygon: &[P3]) -> P3 {
    let Some(&origin) = polygon.first() else { return [0.0; 3] };
    let sides = polygon.iter().zip(polygon.iter().cycle().skip(1));
    let doubled = sides.fold([0.0; 3], |sum, (p, q)| plus(sum, cross(minus(*p, origin), minus(*q, origin))));
    times(doubled, 0.5)
}
