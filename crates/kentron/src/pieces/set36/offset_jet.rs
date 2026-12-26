use super::vector::{add_scaled, dot, length, scaled};
use super::P3;

/// Relative size below which a normal vector is taken for rounding noise.
const NEGLIGIBLE: f64 = 1e-11;
/// The highest order of a zero of the normal vector that is recognised.
const HIGHEST_ZERO: usize = 32;

/// Value and derivatives up to `order` at `t` of the curve B + distance · N/|N|, N = normal(B′), for B on [first, last].
///
/// Where N is zero at `t` alone these are one-sided limits: from within at the ends, and inside from the side of the farther end.
/// Entries without a finite value are NaN in all coordinates; all of them are where N is zero around `t`.
///
/// N counts as zero below 1e-11 of the largest |B′| (times the magnification of `normal`) among a few parameters of the range at most
/// max(1, |t|) away. This grows in proportion to the curve, so curves of any size are treated alike.
pub fn offset_curve_jet(
    basis: &dyn Fn(f64, usize) -> Vec<P3>,
    first: f64,
    last: f64,
    distance: f64,
    normal: &dyn Fn(P3) -> P3,
    t: f64,
    order: usize,
) -> Vec<P3> {
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let magnification = length(axes.map(|axis| length(normal(axis))));
    let unbounded_window = t.abs().max(1.0);
    let window = if last > first { unbounded_window.min(last - first) } else { unbounded_window };
    let top_speed = [-1.0f64, -0.5, 0.0, 0.5, 1.0]
        .iter()
        .map(|part| length(basis((t + part * window).max(first).min(last), 1)[1]))
        .filter(|speed| speed.is_finite())
        .fold(0.0, f64::max);
    let noise = NEGLIGIBLE * magnification * top_speed;

    let mut jet = basis(t, order + 1);
    let mut zero_order = 0;
    if !(length(normal(jet[1])) > noise) {
        jet = basis(t, order + 1 + HIGHEST_ZERO);
        let mut taylor_weight = 1.0;
        let found = (0..=HIGHEST_ZERO).find(|&j| {
            if j > 0 {
                taylor_weight *= window / j as f64;
            }
            let size = length(normal(jet[j + 1]));
            // A size that is not a number ends the search too; the entries then come out as NaN.
            size.is_nan() || (size * taylor_weight > noise && size > NEGLIGIBLE * magnification * length(jet[j + 1]))
        });
        match found {
            Some(j) => zero_order = j,
            None => return vec![[f64::NAN; 3]; order + 1],
        }
    }

    // N(t + s) = sᵐ M(s) with M(0) not zero, so N/|N| is M/|M|, negated for negative s if m is odd.
    let reduced: Vec<P3> = (0..=order)
        .map(|k| {
            let shrink: f64 = (1..=zero_order).map(|i| 1.0 / (k + i) as f64).product();
            scaled(normal(jet[zero_order + k + 1]), shrink)
        })
        .collect();
    let from_below = t - first > last - t;
    let signed_distance = if from_below && zero_order % 2 == 1 { -distance } else { distance };
    unit_vector_jet(&reduced)
        .iter()
        .zip(&jet)
        .map(|(direction, base)| add_scaled(*base, signed_distance, *direction))
        .map(|entry| if entry.iter().all(|x| x.is_finite()) { entry } else { [f64::NAN; 3] })
        .collect()
}

/// Derivatives 0, 1, … of V/|V| from those of V, whose value must not be zero.
///
/// With L = |V| and W = V/|V|, Leibniz' rule for L·L = V·V and L·W = V gives each derivative of L and W from the lower ones.
fn unit_vector_jet(vector: &[P3]) -> Vec<P3> {
    let size = length(vector[0]);
    let vector: Vec<P3> = vector.iter().map(|v| v.map(|x| x / size)).collect();
    let mut lengths: Vec<f64> = vec![1.0];
    let mut directions: Vec<P3> = vec![vector[0]];
    let mut binomials = vec![1.0];
    for k in 1..vector.len() {
        binomials.push(0.0);
        for i in (1..=k).rev() {
            binomials[i] += binomials[i - 1];
        }
        let square: f64 = (0..=k).map(|i| binomials[i] * dot(vector[i], vector[k - i])).sum();
        let known_part: f64 = (1..k).map(|i| binomials[i] * lengths[i] * lengths[k - i]).sum();
        lengths.push((square - known_part) / 2.0);
        let direction = (1..=k).fold(vector[k], |rest, i| add_scaled(rest, -binomials[i] * lengths[i], directions[k - i]));
        directions.push(direction);
    }
    directions
}
