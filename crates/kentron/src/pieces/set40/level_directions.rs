use crate::pieces::set40::{cross, dot, P3};

/// Two unit tangent directions, square to each other, with first × second = `normal`, for a point where the surface
/// bends alike in all directions. They halve the angles between the parameter lines, so the speeds of the
/// parameters do not matter and neither parameter is favoured.
pub fn level_directions(du: P3, dv: P3, normal: P3) -> (P3, P3) {
    let (u, v) = (unit(du), unit(dv));
    let sum = [u[0] + v[0], u[1] + v[1], u[2] + v[2]];
    let difference = [v[0] - u[0], v[1] - u[1], v[2] - u[2]];
    // Sum and difference of unit vectors are square to each other; the longer one is hardly touched by rounding.
    if dot(sum, sum) >= dot(difference, difference) {
        let first = tangent(sum, normal);
        (first, cross(normal, first))
    } else {
        let second = tangent(difference, normal);
        (cross(second, normal), second)
    }
}

/// The unit direction of `v` without its part along the unit vector `normal`.
fn tangent(v: P3, normal: P3) -> P3 {
    let off = dot(v, normal);
    unit([v[0] - off * normal[0], v[1] - off * normal[1], v[2] - off * normal[2]])
}

/// `v` at length one, also where the square of its length is too large or too small for a number.
fn unit(v: P3) -> P3 {
    let largest = v[0].abs().max(v[1].abs()).max(v[2].abs());
    let w = v.map(|x| x / largest);
    let length = dot(w, w).sqrt();
    w.map(|x| x / length)
}

#[cfg(test)]
mod tests {
    use super::{level_directions, unit};
    use crate::pieces::set40::{cross, dot, P3};

    fn gap(a: P3, b: P3) -> f64 {
        (0..3).map(|i| (a[i] - b[i]).abs()).fold(0.0, f64::max)
    }

    fn times(a: P3, k: f64) -> P3 {
        a.map(|x| x * k)
    }

    fn pairs() -> Vec<(P3, P3, f64)> {
        // The last number is what rounding of the derivatives does to the tangent plane.
        let close = 1e-6f64;
        vec![
            ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1e-14),
            ([1.0, 2.0, 3.0], [-2.0, 0.3, 1.0], 1e-14),
            ([1.0, 2.0, 3.0], [-1.0, -2.0, -2.0], 1e-14),
            ([0.6, 0.8, 0.0], [0.6 * close.cos(), 0.8 * close.cos(), close.sin()], 1e-8),
            ([0.6, 0.8, 0.0], [-0.6 * close.cos(), -0.8 * close.cos(), close.sin()], 1e-8),
        ]
    }

    #[test]
    fn right_handed_unit_frame() {
        for (du, dv, _) in pairs() {
            let normal = unit(cross(du, dv));
            let (first, second) = level_directions(du, dv, normal);
            assert!((dot(first, first) - 1.0).abs() < 1e-14 && (dot(second, second) - 1.0).abs() < 1e-14);
            assert!(dot(first, second).abs() < 1e-14 && dot(first, normal).abs() < 1e-14 && dot(second, normal).abs() < 1e-14);
            assert!(gap(cross(first, second), normal) < 1e-14);
        }
    }

    #[test]
    fn speeds_do_not_matter() {
        for (du, dv, allowed) in pairs() {
            let normal = unit(cross(du, dv));
            let (first, second) = level_directions(du, dv, normal);
            for (a, b) in [(3.0, 0.7), (1e-9, 1e9), (1e200, 1e-200), (1.0, 1e6)] {
                let (p, q) = level_directions(times(du, a), times(dv, b), normal);
                assert!(gap(p, first) < allowed && gap(q, second) < allowed);
            }
        }
    }

    #[test]
    fn exchanged_parameters_give_the_same_lines() {
        for (du, dv, allowed) in pairs() {
            let normal = unit(cross(du, dv));
            let (first, second) = level_directions(du, dv, normal);
            let (p, q) = level_directions(dv, du, times(normal, -1.0));
            let same_line = |a: P3, b: P3| gap(a, b).min(gap(a, times(b, -1.0))) < allowed;
            assert!((same_line(p, first) && same_line(q, second)) || (same_line(p, second) && same_line(q, first)));
        }
    }

    #[test]
    fn bad_numbers_do_not_panic() {
        for bad in [f64::NAN, f64::INFINITY, 0.0] {
            level_directions([bad; 3], [1.0, bad, 0.0], [0.0, 0.0, bad]);
        }
    }
}
