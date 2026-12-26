//! Card 6: the corners of a planar B-spline curve.

type V2 = [f64; 2];

/// A turn by more than this (radians) is a corner: it opens an offset by five hundred times the curve's size by 1e-7 of
/// that size.
const CORNER: f64 = 2e-10;
/// Samples taken towards a place where the derivative is zero, each half as far away as the one before.
const SAMPLES: usize = 9;

/// How the curve arrives at a place or leaves it.
struct Course {
    direction: V2,
    /// Likely error of the direction.
    doubt: f64,
    /// Whether it is the direction of the derivative given at the place itself.
    given: bool,
}

/// The parameters strictly inside (lo, hi), increasing, at which the curve's direction jumps. `tangents(t)` is the
/// derivative just before and just after `t`. If the curve stands still for a while and then leaves in another
/// direction, the corner is where it came to stand.
pub fn tangent_jumps(
    knots: &[f64],
    multiplicities: &[usize],
    degree: usize,
    tangents: &dyn Fn(f64) -> (V2, V2),
    lo: f64,
    hi: f64,
) -> Vec<f64> {
    if !(lo < hi) || !(hi - lo).is_finite() {
        return Vec::new();
    }
    let rounding = 1e-12 * (hi - lo) + 4.0 * f64::EPSILON * lo.abs().max(hi.abs());
    let inner: Vec<(f64, usize)> = knots
        .iter()
        .enumerate()
        .filter(|(_, &t)| t > lo + rounding && t < hi - rounding)
        .map(|(i, &t)| (t, multiplicities.get(i).copied().unwrap_or(degree)))
        .collect();
    let stops: Vec<f64> = [lo].into_iter().chain(inner.iter().map(|k| k.0)).chain([hi]).collect();
    let top_speed = stops.windows(2).map(|w| speed(tangents(0.5 * (w[0] + w[1])).1)).filter(|s| s.is_finite()).fold(0.0, f64::max);

    let mut corners = Vec::new();
    for (i, &(knot, multiplicity)) in inner.iter().enumerate() {
        // The knot is stops[i + 1].
        let Some(arrival) = course(tangents, knot, stops[i], top_speed) else {
            continue;
        };
        let Some(leaving) = stops[i + 1..].windows(2).find_map(|w| course(tangents, w[0], w[1], top_speed)) else {
            continue;
        };
        // Below full multiplicity the derivative is continuous, and any difference is rounding.
        if multiplicity < degree && arrival.given && leaving.given {
            continue;
        }
        let (a, b) = (arrival.direction, leaving.direction);
        let turn = (a[0] * b[1] - a[1] * b[0]).abs().atan2(a[0] * b[0] + a[1] * b[1]);
        if turn > CORNER + 10.0 * (arrival.doubt + leaving.doubt) {
            corners.push(knot);
        }
    }
    corners
}

fn speed(v: V2) -> f64 {
    v[0].hypot(v[1])
}

/// The direction of the curve at `at`, on the side of the neighbouring knot `towards`. None if it stands still between.
fn course(tangents: &dyn Fn(f64) -> (V2, V2), at: f64, towards: f64, top_speed: f64) -> Option<Course> {
    let mut samples = Vec::with_capacity(SAMPLES);
    let mut local_speed = 0.0_f64;
    let mut width = 0.5 * (towards - at);
    for _ in 0..SAMPLES {
        let t = at + width;
        let v = tangents(t).1;
        let size = speed(v);
        if size.is_finite() && size > 0.0 && t != at {
            local_speed = local_speed.max(size);
            samples.push(((t - at).abs(), [v[0] / size, v[1] / size]));
        }
        width *= 0.5;
    }
    if !(local_speed > 1e-10 * top_speed) {
        return None;
    }
    let (before, after) = tangents(at);
    let given = if towards < at { before } else { after };
    let size = speed(given);
    if size.is_finite() && size > 1e-9 * local_speed {
        return Some(Course { direction: [given[0] / size, given[1] / size], doubt: 0.0, given: true });
    }
    let (limit, doubt) = limit_at_zero(&samples)?;
    let size = speed(limit);
    (size > 0.0).then(|| Course { direction: [limit[0] / size, limit[1] / size], doubt, given: false })
}

/// The value at 0 of a smooth function sampled at distances falling towards 0, and its likely error.
///
/// The polynomials through ever more neighbouring samples are followed to 0; the value taken is the one that changed
/// least when a sample was added, so it is made neither from too few samples nor from those lost in rounding.
fn limit_at_zero(samples: &[(f64, V2)]) -> Option<(V2, f64)> {
    let mut best = (samples.last()?.1, f64::INFINITY);
    let mut values: Vec<V2> = samples.iter().map(|s| s.1).collect();
    for more in 1..samples.len() {
        // values[i] is the value at 0 of the polynomial through samples i ..= i + more − 1.
        let longer: Vec<V2> = (0..samples.len() - more)
            .map(|i| {
                let (far, near) = (samples[i].0, samples[i + more].0);
                std::array::from_fn(|c| (far * values[i + 1][c] - near * values[i][c]) / (far - near))
            })
            .collect();
        for (i, v) in longer.iter().enumerate() {
            let change = values[i..i + 2].iter().map(|w| speed([v[0] - w[0], v[1] - w[1]])).fold(0.0, f64::max);
            if more > 1 && change < best.1 {
                best = (*v, change);
            }
        }
        values = longer;
    }
    Some(best)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Derivative of the cubic with the given control points on [from, from + 1].
    fn cubic(points: [V2; 4], from: f64, t: f64) -> V2 {
        let x = t - from;
        let weights = [3.0 * (1.0 - x) * (1.0 - x), 6.0 * x * (1.0 - x), 3.0 * x * x];
        std::array::from_fn(|c| (0..3).map(|i| weights[i] * (points[i + 1][c] - points[i][c])).sum())
    }

    /// Corners of cubics end to end on [0, n], every knot of multiplicity 3 unless said otherwise.
    fn corners(spans: &[[V2; 4]], multiplicity: usize) -> Vec<f64> {
        let last = spans.len() - 1;
        let tangents = |t: f64| {
            let above = (t.max(0.0) as usize).min(last);
            let below = if t == above as f64 && above > 0 { above - 1 } else { above };
            (cubic(spans[below], below as f64, t), cubic(spans[above], above as f64, t))
        };
        let knots: Vec<f64> = (0..=spans.len()).map(|i| i as f64).collect();
        tangent_jumps(&knots, &vec![multiplicity; knots.len()], 3, &tangents, 0.0, spans.len() as f64)
    }

    const FIRST: [V2; 4] = [[0.0, 0.0], [1.0, 1.0], [2.0, 1.0], [3.0, 1.0]];

    #[test]
    fn tells_corners_from_smooth_knots() {
        // Straight on at twice the speed; a right angle; right back.
        assert!(corners(&[FIRST, [[3.0, 1.0], [5.0, 1.0], [6.0, 2.0], [7.0, 0.0]]], 3).is_empty());
        assert_eq!(corners(&[FIRST, [[3.0, 1.0], [3.0, 2.0], [4.0, 2.0], [5.0, 2.0]]], 3), vec![1.0]);
        assert_eq!(corners(&[FIRST, [[3.0, 1.0], [2.0, 1.0], [1.0, 1.0], [0.0, 3.0]]], 3), vec![1.0]);
        // Slight corners on either side of the limit.
        for (slope, found) in [(1e-8, 1), (1e-9, 1), (1e-11, 0)] {
            assert_eq!(corners(&[FIRST, [[3.0, 1.0], [4.0, 1.0 + slope], [6.0, 2.0], [7.0, 0.0]]], 3).len(), found);
        }
    }

    #[test]
    fn zero_derivatives_have_the_direction_of_the_limit() {
        // The first curve arrives along +x at rest; the second leaves from rest along +x, or upwards.
        let arriving = [[0.0, 0.0], [1.0, 1.0], [3.0, 1.0], [3.0, 1.0]];        let onwards = [[3.0, 1.0], [3.0, 1.0], [5.0, 1.0], [6.0, 4.0]];
        let upwards = [[3.0, 1.0], [3.0, 1.0], [3.0, 2.0], [6.0, 4.0]];
        assert!(corners(&[arriving, onwards], 1).is_empty());
        assert_eq!(corners(&[arriving, upwards], 1), vec![1.0]);
        // Rest on one side only.
        assert!(corners(&[FIRST, onwards], 3).is_empty());
        assert_eq!(corners(&[FIRST, upwards], 3), vec![1.0]);
    }

    #[test]
    fn standing_still_makes_one_corner_where_it_begins() {
        let still = [[3.0, 1.0]; 4];
        let upwards = [[3.0, 1.0], [3.0, 2.0], [4.0, 2.0], [5.0, 2.0]];
        let onwards = [[3.0, 1.0], [4.0, 1.0], [5.0, 2.0], [6.0, 2.0]];
        assert_eq!(corners(&[FIRST, still, upwards], 3), vec![1.0]);
        assert!(corners(&[FIRST, still, onwards], 3).is_empty());
        assert!(corners(&[still, upwards], 3).is_empty());
        assert!(corners(&[FIRST, still], 3).is_empty());
    }

    #[test]
    fn only_places_inside_count() {
        // A zigzag that turns at every whole number.
        let tangents = |t: f64| {
            let slope = |k: f64| [1.0, if k.rem_euclid(2.0) == 0.0 { 1.0 } else { -1.0 }];
            (slope(t.ceil() - 1.0), slope(t.floor()))
        };
        let knots = [-1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
        let found = |lo, hi| tangent_jumps(&knots, &[1; 7], 1, &tangents, lo, hi);
        assert_eq!(found(0.0, 4.0), vec![1.0, 2.0, 3.0]);
        assert_eq!(found(1.0 - 1e-15, 3.0 + 1e-15), vec![2.0]);
        assert_eq!(found(0.5, 1.5), vec![1.0]);
        assert!(found(3.0, 1.0).is_empty() && found(f64::NAN, 1.0).is_empty());
    }
}
