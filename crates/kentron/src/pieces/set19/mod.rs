//! Pieces: a Newton minimizer, joining B-spline curves, gathering a point–curve search's
//! extrema, and small sampling rules, written in a clean room from behavioural requirements
//! (2026-12-22).

#[cfg(test)]
mod tests;

pub type P3 = [f64; 3];

// ---------------------------------------------------------------------------------------
// N. Newton's method for an unconstrained minimum
// ---------------------------------------------------------------------------------------

/// When N1 stops.
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    /// Stop (Optimal) once no gradient component exceeds this in magnitude.
    pub tolerance: f64,
    /// Stop (Acceptable) once no gradient component exceeds this and the objective changed
    /// over the last iteration by at most `acceptable_change` relative to |objective| (or to
    /// 1 where |objective| < 1).
    pub acceptable: f64,
    pub acceptable_change: f64,
    pub max_iterations: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    Optimal,
    Acceptable,
    /// `max_iterations` iterations taken.
    Iterations,
    /// No step lowers the objective (the halving below gave out).
    Stalled,
}

/// The objective, gradient and Hessian (dense, row-major, symmetric) at some variables.
pub struct Evaluation {
    pub objective: f64,
    pub gradient: Vec<f64>,
    pub hessian: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct Outcome {
    pub variables: Vec<f64>,
    pub objective: f64,
    /// Iterations taken (Newton steps accepted).
    pub iterations: usize,
    /// Calls of `evaluate`.
    pub evaluations: usize,
    pub stop: Stop,
    /// The shift δ (below) of each iteration made, in order; where the last one's line search
    /// failed (Stalled) its δ is included, though it is not counted in `iterations`.
    pub regularizations: Vec<f64>,
}

/// N1. A local minimum of the function `evaluate` describes, from `start`, by Newton steps.
///
/// Before each step the stopping tests above are made at the current point (the first
/// evaluation included; Optimal before Acceptable; the Acceptable test needs one iteration
/// taken). Each iteration solves `(H + δI) d = −g`. δ is 0 when H is positive definite
/// (a Cholesky factorization with every pivot above 0 succeeds). Otherwise, in the first
/// iteration that needs one, δ starts at 1e-4 and is multiplied by 100 until `H + δI` is
/// positive definite; in later iterations it starts at a third of the last non-zero δ and
/// is multiplied by 8 until it is. The step taken is `α d` with α = 1, 1/2, 1/4, … the
/// first for which `f(x + α d) <= f(x) + 1e-8 · α · (g·d)` as computed in f64 (at most 50
/// halvings; none passing: Stalled, at the current point). So where the foretold fall is
/// below the rounding of `f(x)`, a step leaving the objective unchanged is taken. Non-finite
/// objective values never pass. A zero-length variable vector is Optimal at once.
///
/// The shift's rule and constants are Algorithm IC of Wächter and Biegler (Mathematical
/// Programming 106(1), 2006); for the constant 1e-8 and the Acceptable test see
/// `constraints::newton`.
pub fn minimize(start: &[f64], evaluate: &mut dyn FnMut(&[f64]) -> Evaluation, settings: Settings) -> Outcome {
    let mut variables = start.to_vec();
    let mut here = evaluate(&variables);
    let mut evaluations = 1;
    let mut iterations = 0;
    let mut regularizations: Vec<f64> = Vec::new();
    let mut objective_before: Option<f64> = None;
    let mut last_shift: Option<f64> = None;

    let stop = loop {
        if variables.is_empty() || gradient_within(&here.gradient, settings.tolerance) {
            break Stop::Optimal;
        }
        if let Some(before) = objective_before {
            let allowed = settings.acceptable_change * here.objective.abs().max(1.0);
            if gradient_within(&here.gradient, settings.acceptable) && (here.objective - before).abs() <= allowed {
                break Stop::Acceptable;
            }
        }
        if iterations >= settings.max_iterations {
            break Stop::Iterations;
        }

        let Some((shift, direction)) = newton_direction(&here, last_shift) else {
            break Stop::Stalled;
        };
        regularizations.push(shift);
        let slope: f64 = here.gradient.iter().zip(&direction).map(|(g, d)| g * d).sum();
        let Some((next, there)) = descend(&variables, &direction, here.objective, slope, evaluate, &mut evaluations) else {
            break Stop::Stalled;
        };

        if shift > 0.0 {
            last_shift = Some(shift);
        }
        iterations += 1;
        objective_before = Some(here.objective);
        variables = next;
        here = there;
    };

    Outcome {
        variables,
        objective: here.objective,
        iterations,
        evaluations,
        stop,
        regularizations,
    }
}

/// Whether no component exceeds `bound` in magnitude (a NaN component does).
fn gradient_within(gradient: &[f64], bound: f64) -> bool {
    gradient.iter().all(|g| g.abs() <= bound)
}

/// The shift δ and the solution of `(H + δI) d = −g`. None where the derivatives are not
/// finite or no finite shift serves.
fn newton_direction(at: &Evaluation, last_shift: Option<f64>) -> Option<(f64, Vec<f64>)> {
    if !at.gradient.iter().chain(&at.hessian).all(|v| v.is_finite()) {
        return None;
    }
    let downhill: Vec<f64> = at.gradient.iter().map(|g| -g).collect();
    if let Some(direction) = solve_positive(&at.hessian, 0.0, &downhill) {
        return Some((0.0, direction));
    }
    let (mut shift, growth) = match last_shift {
        // The floor keeps a shift that has shrunk over very many iterations from becoming 0,
        // which no multiplication would raise again.
        Some(last) => ((last / 3.0).max(f64::MIN_POSITIVE), 8.0),
        None => (1e-4, 100.0),
    };
    while shift.is_finite() {
        if let Some(direction) = solve_positive(&at.hessian, shift, &downhill) {
            return Some((shift, direction));
        }
        shift *= growth;
    }
    None
}

/// Solves `(H + shift·I) x = right` by symmetric elimination, H = L D Lᵀ with L unit lower
/// triangular; the entries of D are the squares of the Cholesky factor's diagonal. None
/// unless every one is above 0. Reads H's lower triangle only.
fn solve_positive(hessian: &[f64], shift: f64, right: &[f64]) -> Option<Vec<f64>> {
    let n = right.len();
    let mut rows: Vec<Vec<f64>> = (0..n)
        .map(|r| {
            let mut row = hessian[r * n..=r * n + r].to_vec();
            row[r] += shift;
            row
        })
        .collect();
    let mut x = right.to_vec();

    // Eliminate one variable after another from the remaining block and the right side.
    for k in 0..n {
        let pivot = rows[k][k];
        if !(pivot > 0.0 && pivot.is_finite()) {
            return None;
        }
        let column: Vec<f64> = rows[k + 1..].iter().map(|row| row[k]).collect();
        let eliminated = x[k];
        for (below, row) in rows[k + 1..].iter_mut().enumerate() {
            let share = column[below] / pivot;
            for (entry, value) in row[k + 1..].iter_mut().zip(&column) {
                *entry -= share * value;
            }
            row[k] = share;
            x[k + 1 + below] -= share * eliminated;
        }
    }
    // What is left is D Lᵀ x = (the reduced right side).
    for k in (0..n).rev() {
        let known: f64 = (k + 1..n).map(|i| rows[i][k] * x[i]).sum();
        x[k] = x[k] / rows[k][k] - known;
    }
    Some(x)
}

/// The first of the points `from + α·direction`, α = 1, 1/2, …, 2⁻⁵⁰, that passes the
/// sufficient-decrease test, with its evaluation. `slope` is g·d, below 0.
fn descend(
    from: &[f64],
    direction: &[f64],
    objective: f64,
    slope: f64,
    evaluate: &mut dyn FnMut(&[f64]) -> Evaluation,
    evaluations: &mut usize,
) -> Option<(Vec<f64>, Evaluation)> {
    const HALVINGS: usize = 50;
    let mut fraction: f64 = 1.0;
    for _ in 0..=HALVINGS {
        let trial: Vec<f64> = from.iter().zip(direction).map(|(x, d)| x + fraction * d).collect();
        // An overflowing trial is no point of the function's domain: not evaluated.
        if trial.iter().all(|x| x.is_finite()) {
            let there = evaluate(&trial);
            *evaluations += 1;
            // Not to be rearranged: the bound rounding to `objective` itself is what lets the
            // last steps near a minimum through.
            let bound = objective + 1e-8 * fraction * slope;
            if there.objective.is_finite() && there.objective <= bound {
                return Some((trial, there));
            }
        }
        fraction *= 0.5;
    }
    None
}

// ---------------------------------------------------------------------------------------
// J. Joining B-spline curves
// ---------------------------------------------------------------------------------------

/// A non-periodic B-spline curve: `knots` strictly increasing, `multiplicities` (at most
/// `degree` inside, `degree + 1` at both ends), `poles.len()` = Σ multiplicities − degree − 1,
/// and `weights` (positive, one per pole) for a rational curve. 2D curves have z = 0.
#[derive(Clone, Debug, PartialEq)]
pub struct Spline {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub multiplicities: Vec<usize>,
    pub poles: Vec<P3>,
    pub weights: Option<Vec<f64>>,
}

/// J1. `curve` joined to `chain`, or None (the chain left as it is) where no end of `curve`
/// lies within `tolerance` of an end of `chain`. `curve` is reversed where needed, so the
/// joined curve runs as `chain` does, and appended after the chain's end or put before
/// its start (the end of the chain nearer, by distance, wins; at a tie, after the end).
/// The two keep their shapes; the lower-degree one is raised to the other's degree
/// (exactly). `chain` keeps its parameters; `curve` is moved (not scaled) to continue them.
/// At the joint the knot has multiplicity `degree` and the joint pole is the chain's end
/// pole. A rational piece's weights are scaled (which does not change its points) so the
/// two weights meeting at the joint are equal; a polynomial piece joined to a rational
/// one gets unit weights first. The result is rational only where either one is.
pub fn join(chain: &Spline, curve: &Spline, tolerance: f64) -> Option<Spline> {
    if !well_formed(chain) || !well_formed(curve) {
        return None;
    }
    let (chain_first, chain_last) = (chain.poles[0], chain.poles[chain.poles.len() - 1]);
    let (curve_first, curve_last) = (curve.poles[0], curve.poles[curve.poles.len() - 1]);

    // For each end of the chain: how near the curve comes, and whether with its last end.
    let approach = |to: P3| {
        let (first, last) = (distance(to, curve_first), distance(to, curve_last));
        (first.min(last), first, last)
    };
    let at_end = approach(chain_last);
    let at_start = approach(chain_first);
    let after = at_end.0 <= at_start.0;
    let (gap, to_first, to_last) = if after { at_end } else { at_start };
    let touches = gap <= tolerance;
    if !touches {
        return None;
    }
    // At a tie the curve keeps its own direction: it begins at the chain's end, or ends at
    // the chain's start.
    let meets_with_first = if after { to_first <= to_last } else { to_first < to_last };

    let degree = chain.degree.max(curve.degree);
    let chain = raised(chain, degree);
    let mut outward = raised(curve, degree);

    // Turn the curve so that it leads away from the joint, its knots as distances from it.
    let joint_knot = if meets_with_first { outward.knots[0] } else { outward.knots[outward.knots.len() - 1] };
    for knot in &mut outward.knots {
        *knot = (*knot - joint_knot).abs();
    }
    if !meets_with_first {
        turn(&mut outward);
    }

    let rational = chain.weights.is_some() || outward.weights.is_some();
    let mut joined = chain;
    if rational {
        let count = joined.poles.len();
        let kept = joined.weights.get_or_insert_with(|| vec![1.0; count]);
        let meeting = if after { kept[count - 1] } else { kept[0] };
        let scaled = outward.weights.get_or_insert_with(|| vec![1.0; outward.poles.len()]);
        let own = scaled[0];
        for weight in scaled.iter_mut() {
            *weight = (*weight / own * meeting).clamp(f64::MIN_POSITIVE, f64::MAX);
        }
    }

    // Putting it before the start is appending after the end with everything turned round.
    if !after {
        turn(&mut joined);
    }
    let base = joined.knots[joined.knots.len() - 1];
    let side = if after { 1.0 } else { -1.0 };
    let joint = joined.multiplicities.len() - 1;
    joined.multiplicities[joint] = degree;
    joined.multiplicities.extend_from_slice(&outward.multiplicities[1..]);
    joined.knots.extend(outward.knots[1..].iter().map(|away| base + side * away));
    joined.poles.extend_from_slice(&outward.poles[1..]);
    if let (Some(all), Some(more)) = (&mut joined.weights, &outward.weights) {
        all.extend_from_slice(&more[1..]);
    }
    if !after {
        turn(&mut joined);
    }

    // Far from 0 the moved knots can round together; then there is no joined curve to give.
    strictly_increasing(&joined.knots).then_some(joined)
}

fn strictly_increasing(knots: &[f64]) -> bool {
    knots.iter().all(|k| k.is_finite()) && knots.windows(2).all(|pair| pair[0] < pair[1])
}

/// Whether the conditions stated at `Spline` hold.
fn well_formed(spline: &Spline) -> bool {
    let Spline { degree, knots, multiplicities, poles, weights } = spline;
    let spans = knots.len();
    *degree >= 1
        && spans >= 2
        && multiplicities.len() == spans
        && multiplicities[0] == degree + 1
        && multiplicities[spans - 1] == degree + 1
        && multiplicities[1..spans - 1].iter().all(|m| (1..=*degree).contains(m))
        && strictly_increasing(knots)
        && poles.len() + degree + 1 == multiplicities.iter().sum::<usize>()
        && weights.as_ref().is_none_or(|w| w.len() == poles.len() && w.iter().all(|v| *v > 0.0 && v.is_finite()))
}

fn distance(a: P3, b: P3) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}

/// Lists everything in the opposite order; the knots' values are the caller's matter.
fn turn(spline: &mut Spline) {
    spline.knots.reverse();
    spline.multiplicities.reverse();
    spline.poles.reverse();
    if let Some(weights) = &mut spline.weights {
        weights.reverse();
    }
}

fn raised(spline: &Spline, degree: usize) -> Spline {
    let mut result = spline.clone();
    while result.degree < degree {
        result = raised_once(&result);
    }
    result
}

type Homogeneous = [f64; 4];

/// The same curve, one degree higher.
///
/// By polar forms: a polynomial of degree p has one symmetric, multi-affine form
/// f(t₁, …, t_p) with f(t, …, t) its value at t, and a spline's pole is the form of any of
/// its pieces under that pole's basis function, at the p consecutive knots inside the
/// function's support. The same polynomial seen as one of degree q = p + 1 has the form
/// F(t₁, …, t_q) = the mean over i of f(all but tᵢ), so the new poles are such means at q
/// consecutive knots of the new knot sequence, where each knot stands once more.
fn raised_once(spline: &Spline) -> Spline {
    let p = spline.degree;
    let q = p + 1;
    let multiplicities: Vec<usize> = spline.multiplicities.iter().map(|m| m + 1).collect();
    let old_sites = sites(&spline.multiplicities);
    let new_sites = sites(&multiplicities);
    let old_knots: Vec<f64> = old_sites.iter().map(|&s| spline.knots[s]).collect();

    // Weights relative to the largest, so that the products with the poles cannot overflow.
    let top = spline.weights.as_ref().map_or(1.0, |w| w.iter().copied().fold(0.0, f64::max));
    let lifted: Vec<Homogeneous> = (0..spline.poles.len())
        .map(|i| {
            let w = spline.weights.as_ref().map_or(1.0, |w| w[i] / top);
            let [x, y, z] = spline.poles[i];
            [x * w, y * w, z * w, w]
        })
        .collect();

    let count = new_sites.len() - q - 1;
    let mut poles = Vec::with_capacity(count);
    let mut weights = Vec::with_capacity(count);
    for j in 0..count {
        let window = &new_sites[j + 1..=j + q];
        let span = piece_for(window, &spline.knots);
        // The last place in the old sequence of the knot that begins the span.
        let begin = old_sites.partition_point(|&s| s <= span) - 1;
        let local = &lifted[begin - p..=begin];
        let around = &old_knots[begin + 1 - p..=begin + p];

        let mut total = [0.0; 4];
        let mut term = [0.0; 4];
        for left_out in 0..q {
            // Leaving out either of two equal knots gives the same value.
            if left_out == 0 || window[left_out] != window[left_out - 1] {
                let arguments = (0..q).filter(|&i| i != left_out).map(|i| spline.knots[window[i]]);
                term = polar_value(local, around, arguments);
            }
            for (sum, value) in total.iter_mut().zip(term) {
                *sum += value / q as f64;
            }
        }

        if spline.weights.is_some() {
            // The exact new weight is a mean of these old ones; rounding must not leave them.
            let least = local.iter().map(|h| h[3]).fold(f64::INFINITY, f64::min).max(f64::MIN_POSITIVE);
            let most = local.iter().map(|h| h[3]).fold(least, f64::max);
            let w = total[3].clamp(least, most);
            poles.push([total[0] / w, total[1] / w, total[2] / w]);
            weights.push((w * top).max(f64::MIN_POSITIVE));
        } else {
            poles.push([total[0], total[1], total[2]]);
        }
    }

    // The ends stay where they are, to the last bit.
    let old_last = spline.poles.len() - 1;
    poles[0] = spline.poles[0];
    poles[count - 1] = spline.poles[old_last];
    let weights = spline.weights.as_ref().map(|old| {
        weights[0] = old[0];
        weights[count - 1] = old[old_last];
        weights
    });
    Spline { degree: q, knots: spline.knots.clone(), multiplicities, poles, weights }
}

/// For each place of the knot sequence with repetitions, the index of its distinct knot.
fn sites(multiplicities: &[usize]) -> Vec<usize> {
    multiplicities.iter().enumerate().flat_map(|(site, &m)| std::iter::repeat_n(site, m)).collect()
}

/// The span (by its first knot's index) whose polynomial piece to take a new pole from:
/// the widest one the window of knots covers, which keeps the ratios in `polar_value`
/// small however uneven the knots are; where the window is one knot, a span beside it.
fn piece_for(window: &[usize], knots: &[f64]) -> usize {
    let (low, high) = (window[0], window[window.len() - 1]);
    let mut best = low.saturating_sub(1);
    let mut width = 0.0;
    for span in low..high {
        let this = knots[span + 1] - knots[span];
        if this > width {
            best = span;
            width = this;
        }
    }
    best
}

/// The polar form of one polynomial piece at `arguments` (p of them). `local` are the p + 1
/// poles acting on the piece and `around` the p knots up to its beginning and the p from its
/// end. Pole k is the form's value at `around[k..k + p]`; two neighbours differ in one
/// argument only, so interpolating between them puts a wanted argument in its place.
fn polar_value(local: &[Homogeneous], around: &[f64], arguments: impl Iterator<Item = f64>) -> Homogeneous {
    let p = local.len() - 1;
    let mut values = local.to_vec();
    for (placed, wanted) in arguments.enumerate() {
        for k in 0..p - placed {
            let (left, right) = (around[k + placed], around[k + p]);
            let t = (wanted - left) / (right - left);
            let next = values[k + 1];
            for (value, other) in values[k].iter_mut().zip(next) {
                *value = (1.0 - t) * *value + t * other;
            }
        }
    }
    values[0]
}

// ---------------------------------------------------------------------------------------
// S. Sampling rules
// ---------------------------------------------------------------------------------------

/// S1. How many equal steps a circular arc of `radius` spanning `angle` radians (positive)
/// takes so that each chord is within `deflection` (positive) of its arc and no step
/// exceeds half a turn: the fewest that do, at least 1. A deflection at least the radius
/// asks only for the half-turn limit.
pub fn arc_steps(radius: f64, angle: f64, deflection: f64) -> usize {
    // A chord over the angle t lies r (1 − cos(t/2)) = 2 r sin²(t/4) inside its arc.
    let widest = if deflection >= radius {
        std::f64::consts::PI
    } else {
        4.0 * (deflection / radius * 0.5).sqrt().asin()
    };
    // A quotient above a whole number by rounding only must not cost another step.
    const ROUNDING: f64 = 1e-12;
    let steps = (angle / widest * (1.0 - ROUNDING)).ceil();
    (steps as usize).max(1)
}

/// S2. The inner knots of a B-spline (`knots` strictly increasing, with `multiplicities`)
/// where it may have a corner: those of multiplicity at least `degree`, strictly inside
/// `(first, last)`, in increasing order.
pub fn corner_knots(knots: &[f64], multiplicities: &[usize], degree: usize, first: f64, last: f64) -> Vec<f64> {
    let inner = 1..knots.len().saturating_sub(1);
    knots
        .iter()
        .zip(multiplicities)
        .enumerate()
        .filter(|(i, (&knot, &m))| inner.contains(i) && m >= degree && first < knot && knot < last)
        .map(|(_, (&knot, _))| knot)
        .collect()
}
