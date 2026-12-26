use crate::pieces::set40::P3;

/// Which edge of `next` to join to edge 0 of `previous`, the others following in order, so that a loft between the
/// two closed outlines twists least. 0 where the question has no answer.
///
/// Least twist is the smallest sum of squared distances between corresponding points once both outlines are moved to
/// a common centre and brought to one size.
pub fn best_start(previous: &[[P3; 3]], next: &[[P3; 3]]) -> usize {
    if previous.len() != next.len() {
        return 0;
    }
    let (Some((p, p_noise)), Some((q, q_noise))) = (at_unit_size(previous), at_unit_size(next)) else {
        return 0;
    };
    let distances: Vec<f64> = (0..next.len())
        .map(|start| {
            let shifted = q[3 * start..].iter().chain(&q[..3 * start]);
            let squares = p.iter().zip(shifted).map(|(a, b)| (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>());
            squares.sum::<f64>().sqrt()
        })
        .collect();
    let least = distances.iter().copied().fold(f64::INFINITY, f64::min);
    // Errors of the points change each of these distances by no more than their own size.
    let equally_good = least + 1e-10 + 100.0 * (p_noise + q_noise);
    distances.iter().position(|&d| d <= equally_good).unwrap_or(0)
}

/// All points of the outline, centred, and scaled so that their squares add up to one, with the size that the
/// rounding of the given coordinates has on this scale. `None` for no points, one single place, or bad numbers.
fn at_unit_size(outline: &[[P3; 3]]) -> Option<(Vec<P3>, f64)> {
    let points: Vec<P3> = outline.iter().flatten().copied().collect();
    if !points.iter().flatten().all(|x| x.is_finite()) {
        return None;
    }
    let largest = points.iter().flatten().fold(0.0, |m: f64, x| m.max(x.abs()));
    if largest == 0.0 {
        return None;
    }
    let count = points.len() as f64;
    let centre = [0, 1, 2].map(|i| points.iter().map(|p| p[i] / largest).sum::<f64>() / count);
    let centred: Vec<P3> = points.iter().map(|p| [0, 1, 2].map(|i| p[i] / largest - centre[i])).collect();
    let size = centred.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
    if size == 0.0 {
        return None;
    }
    let noise = f64::EPSILON * (3.0 * count).sqrt() / size;
    Some((centred.iter().map(|p| p.map(|x| x / size)).collect(), noise))
}

#[cfg(test)]
mod tests {
    use super::best_start;
    use crate::pieces::set40::P3;
    use std::f64::consts::{PI, TAU};

    type Outline = Vec<[P3; 3]>;

    fn polygon(corners: &[P3]) -> Outline {
        let n = corners.len();
        let at = |i: usize, t: f64| [0, 1, 2].map(|k| corners[i][k] * (1.0 - t) + corners[(i + 1) % n][k] * t);
        (0..n).map(|i| [at(i, 0.0), at(i, 1.0 / 3.0), at(i, 2.0 / 3.0)]).collect()
    }

    fn regular(n: usize) -> Outline {
        let corners: Vec<P3> = (0..n).map(|i| (i as f64 * TAU / n as f64).sin_cos()).map(|(s, c)| [c, s, 0.0]).collect();
        polygon(&corners)
    }

    fn irregular() -> Outline {
        polygon(&[[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [5.0, 2.0, 0.0], [2.0, 3.0, 0.0], [-1.0, 2.0, 0.0]])
    }

    fn mapped(outline: &Outline, change: impl Fn(P3) -> P3) -> Outline {
        outline.iter().map(|edge| edge.map(&change)).collect()
    }

    /// The outline with its numbering moved on, so that the old edge 0 has the number `k`.
    fn renumbered(outline: &Outline, k: usize) -> Outline {
        let mut out = outline.clone();
        out.rotate_right(k);
        out
    }

    #[test]
    fn moved_and_scaled_copies() {
        let outline = irregular();
        for k in 0..5 {
            for (size, shift) in [(1.0, 0.0), (0.01, 7.0), (300.0, -1e4), (1.0, 1e6)] {
                let copy = mapped(&outline, |p| p.map(|x| x * size + shift));
                assert_eq!(best_start(&outline, &renumbered(&copy, k)), k);
            }
        }
    }

    #[test]
    fn nearly_symmetric_copy_is_told_apart() {
        let mut corners = [[1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [-1.0, -1.0, 0.0], [1.0, -1.0, 0.0]];
        corners[1][0] -= 1e-6;
        let outline = polygon(&corners);
        for k in 0..4 {
            assert_eq!(best_start(&outline, &renumbered(&outline, k)), k);
        }
    }

    #[test]
    fn turned_about_its_own_axis() {
        for n in [2, 3, 4, 7, 300] {
            // Two corners alone lie on a line; bulging edges make an outline of them.
            let outline = if n == 2 {
                let at = |a: f64| [a.cos(), a.sin(), 0.0];
                vec![[at(0.0), at(PI / 3.0), at(2.0 * PI / 3.0)], [at(PI), at(4.0 * PI / 3.0), at(5.0 * PI / 3.0)]]
            } else {
                regular(n)
            };
            for part in [-0.45, -0.2, 0.3, 0.45] {
                let (s, c) = (part * TAU / n as f64).sin_cos();
                let turned = mapped(&outline, |p| [c * p[0] - s * p[1] + 3.0, s * p[0] + c * p[1], p[2] + 5.0]);
                for k in [0, 1, n - 1] {
                    assert_eq!(best_start(&outline, &renumbered(&turned, k)), k, "{n} corners, {part}");
                }
            }
        }
    }

    #[test]
    fn tilted_about_any_line_in_its_plane() {
        for outline in [irregular(), regular(4), regular(6), regular(200)] {
            for step in 0..12 {
                let (sin_line, cos_line) = (step as f64 * PI / 12.0).sin_cos();
                for tilt in [-1.4f64, -0.8, 0.5, 1.4] {
                    let (s, c) = tilt.sin_cos();
                    let tilted = mapped(&outline, |p| {
                        let (x, y) = (p[0] * cos_line + p[1] * sin_line, p[1] * cos_line - p[0] * sin_line);
                        [x * cos_line - c * y * sin_line - 40.0, x * sin_line + c * y * cos_line + 9.0, s * y - 25.0]
                    });
                    for k in [0, 1, 3] {
                        assert_eq!(best_start(&outline, &renumbered(&tilted, k)), k);
                    }
                }
            }
        }
    }

    #[test]
    fn equally_good_starts_give_the_smallest() {
        for n in [3, 4, 6] {
            let half = PI / n as f64;
            let turned = mapped(&regular(n), |p| {
                [half.cos() * p[0] - half.sin() * p[1] + 1000.0, half.sin() * p[0] + half.cos() * p[1], p[2] + 77.0]
            });
            // Half way between two corners: the starts 0 and n - 1 are equally good.
            assert_eq!(best_start(&regular(n), &turned), 0);
        }
        // Points on a line square to the plane of the other outline are equally far from it with every start.
        let upright = mapped(&regular(4), |p| [0.0, 0.0, p[0]]);
        assert_eq!(best_start(&regular(4), &upright), 0);
    }

    #[test]
    fn no_answer_is_zero() {
        let outline = irregular();
        assert_eq!(best_start(&[], &[]), 0);
        assert_eq!(best_start(&outline, &regular(4)), 0);
        assert_eq!(best_start(&outline[..1], &outline[1..2]), 0);
        for bad in [f64::NAN, f64::INFINITY] {
            let mut broken = renumbered(&outline, 2);
            broken[3][1][2] = bad;
            assert_eq!(best_start(&outline, &broken), 0);
            assert_eq!(best_start(&broken, &outline), 0);
        }
        assert_eq!(best_start(&outline, &mapped(&outline, |_| [1.0, 2.0, 3.0])), 0);
        let huge = mapped(&outline, |p| p.map(|x| x * 1e300));
        assert_eq!(best_start(&outline, &renumbered(&huge, 2)), 2);
    }
}
