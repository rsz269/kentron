//! Card 2: the bilinearly blended Coons patch of four B-spline curves.
//!
//! The coefficients of a spline in any space that holds it are values of its polar form at runs of knots (Ramshaw's blossoming
//! principle); everything here that raises a degree or adds a knot rests on that one fact.

use super::vector::{length, minus, plus, times};
use super::{LINEAR, P3};

/// A B-spline curve: distinct increasing knots, the first and last of multiplicity degree + 1; weights, if any, positive.
#[derive(Clone, Debug, PartialEq)]
pub struct Spline {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub multiplicities: Vec<usize>,
    pub poles: Vec<P3>,
    pub weights: Option<Vec<f64>>,
}

/// A B-spline surface; `poles[i][j]` and `weights[i][j]` have i along u.
#[derive(Clone, Debug, PartialEq)]
pub struct Net {
    pub u_degree: usize,
    pub v_degree: usize,
    pub u_knots: Vec<f64>,
    pub v_knots: Vec<f64>,
    pub u_multiplicities: Vec<usize>,
    pub v_multiplicities: Vec<usize>,
    pub poles: Vec<Vec<P3>>,
    pub weights: Option<Vec<Vec<f64>>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CoonsError {
    /// The curves do not close a loop within `LINEAR`.
    NotALoop,
    /// A curve is not a proper B-spline, or the numbers leave the range of `f64`.
    NoSurface,
}

/// Knots over [0, 1] closer than this are taken for the same knot.
const SAME_KNOT: f64 = 1e-12;

/// The Coons patch of four curves that close a loop, over the unit square. u runs along the first curve, which lies at v = 0; the
/// others may come in any order and direction. Of several ways to join them, the one with opposite sides closest together.
/// Curves with weights give a patch with these sides whose poles are blended as in the plain one and whose weights are positive.
pub fn coons(curves: [&Spline; 4]) -> Result<Net, CoonsError> {
    let mut sides = Vec::with_capacity(4);
    for curve in curves {
        sides.push(Side::new(curve).ok_or(CoonsError::NoSurface)?);
    }
    let [mut c0, mut c1, mut d0, mut d1] = joined(&sides).ok_or(CoonsError::NotALoop)?;

    let corners = [meet(&mut c0, 0, &mut d0, 0), meet(&mut c0, 1, &mut d1, 0), meet(&mut c1, 0, &mut d0, 1), meet(&mut c1, 1, &mut d1, 1)];
    let [p00, p10, p01, p11] = corners;
    let weighted = [&c0, &c1, &d0, &d1].iter().any(|side| side.poles.iter().any(|pole| pole[3] != 1.0));
    let (c0, c1) = in_one_space(c0.with_unit_end_weights(), c1.with_unit_end_weights());
    let (d0, d1) = in_one_space(d0.with_unit_end_weights(), d1.with_unit_end_weights());

    let (u_places, v_places) = (c0.coefficients_of_parameter(), d0.coefficients_of_parameter());
    let mut poles = Vec::with_capacity(u_places.len());
    let mut weights = Vec::with_capacity(u_places.len());
    for (i, &u) in u_places.iter().enumerate() {
        let mut pole_row = Vec::with_capacity(v_places.len());
        let mut weight_row = Vec::with_capacity(v_places.len());
        for (j, &v) in v_places.iter().enumerate() {
            let along_u = mix(point(c0.poles[i]), point(c1.poles[i]), v);
            let along_v = mix(point(d0.poles[j]), point(d1.poles[j]), u);
            pole_row.push(plus(along_u, minus(along_v, mix(mix(p00, p10, u), mix(p01, p11, u), v))));
            let u_weight = (1.0 - v) * c0.poles[i][3] + v * c1.poles[i][3];
            let v_weight = (1.0 - u) * d0.poles[j][3] + u * d1.poles[j][3];
            weight_row.push(u_weight * v_weight);
        }
        poles.push(pole_row);
        weights.push(weight_row);
    }
    let sound = poles.iter().flatten().flatten().all(|x| x.is_finite()) && weights.iter().flatten().all(|w| w.is_finite() && *w > 0.0);
    if !sound {
        return Err(CoonsError::NoSurface);
    }
    let (u_knots, u_multiplicities) = c0.knots.into_iter().unzip();
    let (v_knots, v_multiplicities) = d0.knots.into_iter().unzip();
    let weights = weighted.then_some(weights);
    Ok(Net { u_degree: c0.degree, v_degree: d0.degree, u_knots, v_knots, u_multiplicities, v_multiplicities, poles, weights })
}

/// A curve over [0, 1], its poles as (w x, w y, w z, w).
#[derive(Clone)]
struct Side {
    degree: usize,
    /// Distinct knots with their multiplicities.
    knots: Vec<(f64, usize)>,
    poles: Vec<[f64; 4]>,
}

impl Side {
    fn new(curve: &Spline) -> Option<Side> {
        let (degree, count) = (curve.degree, curve.poles.len());
        let last = curve.knots.len().checked_sub(1)?;
        let total = curve.multiplicities.iter().try_fold(0usize, |sum, m| sum.checked_add(*m))?;
        let clamped = |i: usize| curve.multiplicities[i].checked_sub(1) == Some(degree);
        let fits = degree >= 1
            && last >= 1
            && curve.multiplicities.len() == last + 1
            && clamped(0)
            && clamped(last)
            && curve.multiplicities[1..last].iter().all(|m| (1..=degree).contains(m))
            && total.checked_sub(degree + 1) == Some(count)
            && curve.poles.iter().flatten().chain(&curve.knots).all(|x| x.is_finite());
        if !fits {
            return None;
        }
        let (start, range) = (curve.knots[0], curve.knots[last] - curve.knots[0]);
        let knots: Vec<(f64, usize)> = curve.knots.iter().map(|k| (k - start) / range).zip(curve.multiplicities.iter().copied()).collect();
        if !range.is_finite() || !knots.windows(2).all(|pair| pair[1].0 - pair[0].0 > 4.0 * SAME_KNOT) {
            return None;
        }
        let weights = match &curve.weights {
            None => vec![1.0; count],
            Some(weights) => {
                if weights.len() != count || !weights.iter().all(|w| w.is_finite() && *w > 0.0) {
                    return None;
                }
                // Equal weights become exactly 1.
                let largest = weights.iter().copied().fold(0.0, f64::max);
                weights.iter().map(|w| w / largest).collect()
            }
        };
        let poles = curve.poles.iter().zip(weights).map(|(p, w)| [p[0] * w, p[1] * w, p[2] * w, w]).collect();
        Some(Side { degree, knots, poles })
    }

    fn reversed(&self) -> Side {
        let knots = self.knots.iter().rev().map(|(knot, times)| (1.0 - knot, *times)).collect();
        Side { degree: self.degree, knots, poles: self.poles.iter().rev().copied().collect() }
    }

    fn end(&self, which: usize) -> P3 {
        point(self.poles[if which == 0 { 0 } else { self.poles.len() - 1 }])
    }

    fn at(&self, parameter: f64) -> P3 {
        point(self.polar(&repeated(&self.knots), parameter, &vec![parameter; self.degree]))
    }

    /// The polar form of the polynomial piece round `inside`: symmetric, affine in each of its `degree` arguments, and equal to the
    /// curve where all of them agree. `knots` are the side's own, repeated.
    fn polar(&self, knots: &[f64], inside: f64, arguments: &[f64]) -> [f64; 4] {
        let after = knots.partition_point(|k| *k <= inside).clamp(self.degree + 1, self.poles.len());
        // The poles that matter are polar values at runs of `degree` consecutive knots; each argument in turn takes the place of
        // the knot in which two neighbouring runs differ.
        let mut values = self.poles[after - 1 - self.degree..after].to_vec();
        for (replaced, argument) in arguments.iter().enumerate() {
            let lows = &knots[after - self.degree + replaced..after];
            let highs = &knots[after..];
            values = (0..lows.len())
                .map(|i| {
                    let share = (argument - lows[i]) / (highs[i] - lows[i]);
                    std::array::from_fn(|k| (1.0 - share) * values[i][k] + share * values[i + 1][k])
                })
                .collect();
        }
        values[0]
    }

    /// The side multiplied by the linear function with the given values at 0 and 1, one degree higher.
    fn times_linear(&self, at_start: f64, at_end: f64) -> Side {
        let own = repeated(&self.knots);
        let knots: Vec<(f64, usize)> = self.knots.iter().map(|(knot, times)| (*knot, times + 1)).collect();
        let degree = self.degree + 1;
        let poles = coefficients(&repeated(&knots), degree, |inside, run| {
            // The polar form of a product with a linear factor averages over which argument the factor takes.
            let mut sum = [0.0; 4];
            for taken in 0..degree {
                let others: Vec<f64> = (0..degree).filter(|k| *k != taken).map(|k| run[k]).collect();
                let factor = (1.0 - run[taken]) * at_start + run[taken] * at_end;
                let value = self.polar(&own, inside, &others);
                sum = std::array::from_fn(|k| sum[k] + factor * value[k] / degree as f64);
            }
            sum
        });
        Side { degree, knots, poles }
    }

    /// The same side over knots that include its own.
    fn over(&self, knots: &[(f64, usize)]) -> Side {
        let own = repeated(&self.knots);
        let poles = coefficients(&repeated(knots), self.degree, |inside, run| self.polar(&own, inside, run));
        Side { degree: self.degree, knots: knots.to_vec(), poles }
    }

    /// The same curve, run the same way, with weight 1 at both ends.
    fn with_unit_end_weights(self) -> Side {
        let (start, end) = (self.poles[0][3], self.poles[self.poles.len() - 1][3]);
        if start != end {
            return self.times_linear(1.0 / start, 1.0 / end);
        }
        let poles = self.poles.iter().map(|pole| pole.map(|x| x / start)).collect();
        Side { poles, ..self }
    }

    /// The coefficients that give the parameter itself in this side's space.
    fn coefficients_of_parameter(&self) -> Vec<f64> {
        coefficients(&repeated(&self.knots), self.degree, |_, run| run.iter().sum::<f64>() / run.len() as f64)
    }
}

/// For each basis function of the space: the value of `polar` at the knots inside its support, given also a place in the middle
/// of a piece near the middle of the support.
fn coefficients<T>(knots: &[f64], degree: usize, polar: impl Fn(f64, &[f64]) -> T) -> Vec<T> {
    (0..knots.len() - degree - 1)
        .map(|i| {
            let pieces = (i..=i + degree).filter(|k| knots[k + 1] > knots[*k]);
            let piece = pieces.min_by_key(|k| (2 * k).abs_diff(2 * i + degree)).unwrap_or(i);
            polar(0.5 * (knots[piece] + knots[piece + 1]), &knots[i + 1..=i + degree])
        })
        .collect()
}

fn repeated(knots: &[(f64, usize)]) -> Vec<f64> {
    knots.iter().flat_map(|(knot, times)| std::iter::repeat(*knot).take(*times)).collect()
}

fn point(pole: [f64; 4]) -> P3 {
    [pole[0] / pole[3], pole[1] / pole[3], pole[2] / pole[3]]
}

fn mix(a: P3, b: P3, share: f64) -> P3 {
    plus(times(a, 1.0 - share), times(b, share))
}

/// The sides as [c₀, c₁, d₀, d₁], turned so that the corners meet.
fn joined(sides: &[Side]) -> Option<[Side; 4]> {
    const SAMPLES: usize = 9;
    let both_ways: Vec<[Side; 2]> = sides.iter().map(|side| [side.clone(), side.reversed()]).collect();
    let sample = |side: &Side| -> Vec<P3> { (0..SAMPLES).map(|k| side.at(k as f64 / (SAMPLES - 1) as f64)).collect() };
    let sampled: Vec<[Vec<P3>; 2]> = both_ways.iter().map(|ways| [sample(&ways[0]), sample(&ways[1])]).collect();
    let apart = |a: (usize, usize), b: (usize, usize)| -> f64 {
        sampled[a.0][a.1].iter().zip(&sampled[b.0][b.1]).map(|(p, q)| length(minus(*p, *q))).sum()
    };
    let touch = |a: (usize, usize), a_end: usize, b: (usize, usize), b_end: usize| {
        length(minus(both_ways[a.0][a.1].end(a_end), both_ways[b.0][b.1].end(b_end))) <= LINEAR
    };
    let mut best: Option<(f64, [(usize, usize); 4])> = None;
    for [opposite, left, right] in [[2, 1, 3], [2, 3, 1], [1, 2, 3], [1, 3, 2], [3, 1, 2], [3, 2, 1]] {
        for turns in 0..8 {
            let (c0, c1, d0, d1) = ((0, 0), (opposite, turns & 1), (left, turns >> 1 & 1), (right, turns >> 2));
            if touch(c0, 0, d0, 0) && touch(c0, 1, d1, 0) && touch(c1, 0, d0, 1) && touch(c1, 1, d1, 1) {
                let spread = apart(c0, c1) + apart(d0, d1);
                if best.map_or(true, |(least, _)| spread < least * (1.0 - 1e-9)) {
                    best = Some((spread, [c0, c1, d0, d1]));
                }
            }
        }
    }
    best.map(|(_, chosen)| chosen.map(|(side, way)| both_ways[side][way].clone()))
}

/// Moves two ends (0 the start, 1 the end) that lie within the tolerance to the point midway, and gives it.
fn meet(a: &mut Side, a_end: usize, b: &mut Side, b_end: usize) -> P3 {
    let (p, q) = (a.end(a_end), b.end(b_end));
    let corner = if p == q { p } else { mix(p, q, 0.5) };
    for (side, end) in [(a, a_end), (b, b_end)] {
        let index = if end == 0 { 0 } else { side.poles.len() - 1 };
        let weight = side.poles[index][3];
        side.poles[index] = [corner[0] * weight, corner[1] * weight, corner[2] * weight, weight];
    }
    corner
}

/// Both sides with the higher of their degrees and the knots of either.
fn in_one_space(mut a: Side, mut b: Side) -> (Side, Side) {
    while a.degree < b.degree {
        a = a.times_linear(1.0, 1.0);
    }
    while b.degree < a.degree {
        b = b.times_linear(1.0, 1.0);
    }
    let mut common: Vec<(f64, usize)> = Vec::with_capacity(a.knots.len() + b.knots.len());
    let (mut i, mut j) = (0, 0);
    while i < a.knots.len() && j < b.knots.len() {
        let gap = a.knots[i].0 - b.knots[j].0;
        if gap.abs() <= SAME_KNOT {
            b.knots[j].0 = a.knots[i].0;
            common.push((a.knots[i].0, a.knots[i].1.max(b.knots[j].1)));
            i += 1;
            j += 1;
        } else if gap < 0.0 {
            common.push(a.knots[i]);
            i += 1;
        } else {
            common.push(b.knots[j]);
            j += 1;
        }
    }
    (a.over(&common), b.over(&common))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Basis function i by its defining recurrence, on repeated knots; right-continuous, with the end of the range included.
    fn basis(knots: &[f64], degree: usize, i: usize, x: f64) -> f64 {
        if degree == 0 {
            let end = knots[knots.len() - 1];
            let inside = knots[i] <= x && x < knots[i + 1];
            let at_end = x == end && knots[i] < end && knots[i + 1] == end;
            return if inside || at_end { 1.0 } else { 0.0 };
        }
        let part = |over: f64, under: f64, lower: f64| if under > 0.0 { over / under * lower } else { 0.0 };
        part(x - knots[i], knots[i + degree] - knots[i], basis(knots, degree - 1, i, x))
            + part(knots[i + degree + 1] - x, knots[i + degree + 1] - knots[i + 1], basis(knots, degree - 1, i + 1, x))
    }

    fn all_basis(knots: &[f64], multiplicities: &[usize], degree: usize, share: f64) -> Vec<f64> {
        let repeated: Vec<f64> = knots.iter().zip(multiplicities).flat_map(|(k, m)| vec![*k; *m]).collect();
        let (start, end) = (knots[0], knots[knots.len() - 1]);
        let x = if share == 1.0 { end } else { start + share * (end - start) };
        (0..repeated.len() - degree - 1).map(|i| basis(&repeated, degree, i, x)).collect()
    }

    fn curve_at(curve: &Spline, share: f64) -> P3 {
        let values = all_basis(&curve.knots, &curve.multiplicities, curve.degree, share);
        let (mut sum, mut total) = ([0.0; 3], 0.0);
        for (i, value) in values.iter().enumerate() {
            let weight = value * curve.weights.as_ref().map_or(1.0, |w| w[i]);
            sum = plus(sum, times(curve.poles[i], weight));
            total += weight;
        }
        times(sum, 1.0 / total)
    }

    fn surface_at(net: &Net, u: f64, v: f64) -> P3 {
        let along_u = all_basis(&net.u_knots, &net.u_multiplicities, net.u_degree, u);
        let along_v = all_basis(&net.v_knots, &net.v_multiplicities, net.v_degree, v);
        assert_eq!((along_u.len(), along_v.len()), (net.poles.len(), net.poles[0].len()));
        let (mut sum, mut total) = ([0.0; 3], 0.0);
        for (i, a) in along_u.iter().enumerate() {
            for (j, b) in along_v.iter().enumerate() {
                let weight = a * b * net.weights.as_ref().map_or(1.0, |w| w[i][j]);
                sum = plus(sum, times(net.poles[i][j], weight));
                total += weight;
            }
        }
        times(sum, 1.0 / total)
    }

    fn formula(c: [&Spline; 2], d: [&Spline; 2], u: f64, v: f64) -> P3 {
        let ruled = plus(mix(curve_at(c[0], u), curve_at(c[1], u), v), mix(curve_at(d[0], v), curve_at(d[1], v), u));
        let corner = |k: usize, end: f64| curve_at(c[k], end);
        minus(ruled, mix(mix(corner(0, 0.0), corner(0, 1.0), u), mix(corner(1, 0.0), corner(1, 1.0), u), v))
    }

    fn line(a: P3, b: P3) -> Spline {
        Spline { degree: 1, knots: vec![0.0, 1.0], multiplicities: vec![2, 2], poles: vec![a, b], weights: None }
    }

    fn turned(curve: &Spline) -> Spline {
        let end = curve.knots[0] + curve.knots[curve.knots.len() - 1];
        let mut result = curve.clone();
        result.knots = curve.knots.iter().rev().map(|k| end - k).collect();
        result.multiplicities.reverse();
        result.poles.reverse();
        result.weights = curve.weights.as_ref().map(|w| w.iter().rev().copied().collect());
        result
    }

    /// Four curves of mixed degrees and knots: c₀, c₁, d₀, d₁.
    fn mixed() -> [Spline; 4] {
        let (a, b, c, d) = ([0.0, 0.0, 0.0], [5.0, 0.0, 1.0], [0.0, 4.0, -1.0], [6.0, 5.0, 2.0]);
        let c0 = Spline {
            degree: 3,
            knots: vec![2.0, 3.0, 4.5, 7.0],
            multiplicities: vec![4, 1, 2, 4],
            poles: vec![a, [1.0, 1.0, 0.0], [2.0, -1.0, 1.0], [2.5, 0.0, 3.0], [3.0, 1.0, 1.0], [4.0, 0.0, 0.0], b],
            weights: None,
        };
        let c1 = Spline {
            degree: 2,
            knots: vec![0.0, 1.0, 2.0, 5.0],
            multiplicities: vec![3, 1, 1, 3],
            poles: vec![c, [1.0, 5.0, 0.0], [3.0, 3.0, 4.0], [5.0, 5.0, 0.0], d],
            weights: None,
        };
        let d1 = Spline {
            degree: 4,
            knots: vec![-1.0, 1.0],
            multiplicities: vec![5, 5],
            poles: vec![b, [6.0, 1.0, 0.0], [5.0, 2.0, 1.0], [7.0, 3.0, 5.0], d],
            weights: None,
        };
        [c0, c1, line(a, c), d1]
    }

    const SHARES: [f64; 9] = [0.0, 0.07, 0.2, 0.31, 0.4, 0.5555, 0.77, 0.93, 1.0];

    fn assert_near(a: P3, b: P3, tolerance: f64) {
        assert!(length(minus(a, b)) <= tolerance, "{a:?} {b:?}");
    }

    #[test]
    fn skew_quadrilateral_gives_the_hyperbolic_paraboloid() {
        let [a, b, c, d] = [[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0], [0.0, 1.0, 1.0]];
        let net = coons([&line(a, b), &line(b, c), &line(c, d), &line(d, a)]).unwrap();
        for u in SHARES {
            for v in SHARES {
                assert_near(surface_at(&net, u, v), [u, v, u + v - 2.0 * u * v], 1e-14);
            }
        }
    }

    #[test]
    fn formula_holds_for_mixed_degrees_in_any_order_and_direction() {
        let [c0, c1, d0, d1] = mixed();
        let others = [&c1, &d0, &d1];
        for order in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            for turns in 0..8 {
                let turn = |(k, side): (usize, usize)| if turns >> k & 1 == 1 { turned(others[side]) } else { others[side].clone() };
                let given: Vec<Spline> = order.into_iter().enumerate().map(turn).collect();
                let net = coons([&c0, &given[0], &given[1], &given[2]]).unwrap();
                assert!(net.weights.is_none());
                for u in SHARES {
                    for v in SHARES {
                        assert_near(surface_at(&net, u, v), formula([&c0, &c1], [&d0, &d1], u, v), 1e-12);
                    }
                }
            }
        }
    }

    #[test]
    fn weighted_sides_are_kept_and_equal_weights_change_nothing() {
        let mut curves = mixed();
        let plain = coons([&curves[0], &curves[1], &curves[2], &curves[3]]).unwrap();
        for (k, curve) in curves.iter_mut().enumerate() {
            curve.weights = Some(vec![0.3 + k as f64; curve.poles.len()]);
        }
        let [c0, c1, d0, d1] = &curves;
        let equal = coons([c0, c1, d0, d1]).unwrap();
        for u in SHARES {
            for v in SHARES {
                assert_near(surface_at(&equal, u, v), surface_at(&plain, u, v), 1e-12);
            }
        }
        curves[0].weights = Some(vec![1.0, 3.0, 0.2, 1.0, 5.0, 0.1, 2.0]);
        curves[1].weights = Some(vec![0.01, 1.0, 2.0, 0.5, 1.0]);
        curves[3].weights = Some(vec![4.0, 0.02, 1.0, 0.03, 4.0]);
        let [c0, c1, d0, d1] = &curves;
        let net = coons([c0, d1, c1, d0]).unwrap();
        assert!(net.weights.as_ref().unwrap().iter().flatten().all(|w| *w > 0.0));
        for x in SHARES {
            assert_near(surface_at(&net, x, 0.0), curve_at(c0, x), 1e-11);
            assert_near(surface_at(&net, x, 1.0), curve_at(c1, x), 1e-11);
            assert_near(surface_at(&net, 0.0, x), curve_at(d0, x), 1e-11);
            assert_near(surface_at(&net, 1.0, x), curve_at(d1, x), 1e-11);
        }
    }

    #[test]
    fn quarter_arcs_and_lines_give_the_cylinder() {
        let arc = |z: f64| Spline {
            degree: 2,
            knots: vec![0.0, 1.0],
            multiplicities: vec![3, 3],
            poles: vec![[1.0, 0.0, z], [1.0, 1.0, z], [0.0, 1.0, z]],
            weights: Some(vec![1.0, 0.5f64.sqrt(), 1.0]),
        };
        let net = coons([&arc(0.0), &line([1.0, 0.0, 0.0], [1.0, 0.0, 2.0]), &line([0.0, 1.0, 2.0], [0.0, 1.0, 0.0]), &arc(2.0)]).unwrap();
        for u in SHARES {
            for v in SHARES {
                let p = surface_at(&net, u, v);
                assert!((p[0].hypot(p[1]) - 1.0).abs() < 1e-14 && (p[2] - 2.0 * v).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn closed_and_collapsed_sides_are_accepted() {
        let tip = [0.0, 0.0, 3.0];
        let loop_curve = |z: f64| Spline {
            degree: 2,
            knots: vec![0.0, 1.0, 2.0],
            multiplicities: vec![3, 1, 3],
            poles: vec![[1.0, 0.0, z], [0.0, 2.0, z], [-2.0, -2.0, z], [1.0, 0.0, z]],
            weights: None,
        };
        let seam = line([1.0, 0.0, 0.0], tip);
        let cone = coons([&loop_curve(0.0), &seam, &line(tip, tip), &seam]).unwrap();
        for u in SHARES {
            assert_near(surface_at(&cone, u, 1.0), tip, 1e-14);
            assert_near(surface_at(&cone, u, 0.0), curve_at(&loop_curve(0.0), u), 1e-14);
        }
        // The far loop is given backwards; the untwisted tube is chosen.
        let wall = line([1.0, 0.0, 0.0], [1.0, 0.0, 4.0]);
        let tube = coons([&loop_curve(0.0), &wall, &turned(&loop_curve(4.0)), &wall]).unwrap();
        for u in SHARES {
            assert_near(surface_at(&tube, u, 0.5), plus(curve_at(&loop_curve(0.0), u), [0.0, 0.0, 2.0]), 1e-13);
        }
        // Two sides collapsed: a surface between two curves with common ends.
        let (a, b) = ([0.0; 3], [1.0, 0.0, 0.0]);
        let bow = Spline { degree: 2, knots: vec![0.0, 1.0], multiplicities: vec![3, 3], poles: vec![a, [0.5, 1.0, 0.0], b], weights: None };
        let lens = coons([&bow, &line(a, a), &line(b, b), &line(b, a)]).unwrap();
        assert_near(surface_at(&lens, 0.5, 0.5), [0.5, 0.25, 0.0], 1e-14);
    }

    #[test]
    fn gaps_within_the_tolerance_are_closed_and_larger_ones_refused() {
        let [a, b, c, d] = [[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 1.0]];
        let shifted = |by: f64| line(plus(b, [0.0, 0.0, by]), c);
        let net = coons([&line(a, b), &shifted(0.9e-7), &line(c, d), &line(d, a)]).unwrap();
        for x in SHARES {
            assert_near(surface_at(&net, x, 0.0), [x, 0.0, 0.0], LINEAR);
            assert_near(surface_at(&net, 1.0, x), curve_at(&shifted(0.9e-7), x), LINEAR);
        }
        assert_eq!(coons([&line(a, b), &shifted(2e-7), &line(c, d), &line(d, a)]), Err(CoonsError::NotALoop));
    }

    #[test]
    fn improper_curves_are_refused() {
        let [a, b, c, d] = [[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 1.0]];
        let spoil = |change: &dyn Fn(&mut Spline)| {
            let mut bad = line(b, c);
            change(&mut bad);
            assert_eq!(coons([&line(a, b), &bad, &line(c, d), &line(d, a)]), Err(CoonsError::NoSurface));
        };
        spoil(&|s| s.degree = 2);
        spoil(&|s| s.degree = 0);
        spoil(&|s| s.degree = usize::MAX);
        spoil(&|s| s.knots = vec![]);
        spoil(&|s| s.knots = vec![1.0, 1.0]);
        spoil(&|s| s.knots[1] = f64::NAN);
        spoil(&|s| s.multiplicities = vec![2]);
        spoil(&|s| s.multiplicities = vec![2, usize::MAX]);
        spoil(&|s| s.poles.clear());
        spoil(&|s| s.poles[0][1] = f64::INFINITY);
        spoil(&|s| s.weights = Some(vec![1.0]));
        spoil(&|s| s.weights = Some(vec![1.0, 0.0]));
        spoil(&|s| s.weights = Some(vec![1.0, f64::NAN]));
    }
}
