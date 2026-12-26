use super::P3;

/// The unit X axis that belongs to the direction `z` when nothing else is known.
///
/// It is perpendicular to `z` and has a zero component where `z` is smallest in absolute value (ties: y, then x, then z).
/// The larger of the other two components of `z` stands, with its sign, on the axis of the smaller one.
/// No component is −0.0. A zero `z` has no answer and gives NaN.
///
/// Which axis is as good as any other; this one, its ties included, is the one CadQuery gives
/// (`Plane(origin, None, normal).xDir`), so that sketches on planes given only a normal land
/// where CadQuery scripts expect them. `test_default_x_directions_as_cadquery` holds the two
/// to the same results.
pub fn default_x(z: P3) -> P3 {
    let by_size = |i: &usize, j: &usize| z[*i].abs().total_cmp(&z[*j].abs());
    // `min_by` keeps the first of equals, `max_by` the last, so the two never coincide.
    let smallest = [1, 0, 2].into_iter().min_by(by_size).unwrap_or(1);
    let largest = [0, 1, 2].into_iter().max_by(by_size).unwrap_or(2);
    let middle = 3 - smallest - largest;

    let ratio = z[middle] / z[largest].abs();
    let norm = ratio.hypot(1.0);
    let mut x = [0.0; 3];
    x[middle] = z[largest].signum() / norm;
    x[largest] = 0.0 - ratio / norm;
    if z[largest] == 0.0 {
        return [f64::NAN; 3];
    }
    x
}
