//! Bounded damped Gauss–Newton steps over a sparse Jacobian (L1): Levenberg and Marquardt's
//! method, the damping grown after failures as H. B. Nielsen has it ("Damping Parameter in
//! Marquardt's Method", IMM-REP-1999-05).

use super::{Evaluation, Outcome, Settings, Stop};

/// The damping at the start, over the largest diagonal entry of `JᵀJ`.
const FIRST_DAMPING: f64 = 1e-3;
/// The damping never falls below this share of the largest diagonal entry: below it,
/// rounding in the factorization would decide how far free directions move.
const LEAST_DAMPING: f64 = 1e-13;
/// The first growth of the damping after a failure; each further failure doubles it.
const FIRST_GROWTH: f64 = 4.0;

pub(crate) fn minimise(
    start: &[f64],
    lower: &[f64],
    upper: &[f64],
    evaluate: &mut dyn FnMut(&[f64]) -> Evaluation,
    settings: Settings,
) -> Outcome {
    let n = start.len();
    let inside = |i: usize, value: f64| value.max(lower[i]).min(upper[i]);
    let mut x: Vec<f64> = (0..n).map(|i| inside(i, start[i])).collect();
    let mut here = evaluate(&x);
    let mut evaluations = 1;
    let mut steps = 0;
    let mut cost = squares(&here.residuals);
    if !usable(&here, cost) {
        return Outcome { variables: x, cost, steps, evaluations, stop: Stop::Step };
    }
    let mut normal = Normal::new(n);
    normal.assemble(&here.rows);
    let mut slope = half_gradient(n, &here);
    let mut damping = FIRST_DAMPING * normal.largest_diagonal();
    if damping <= 0.0 {
        damping = 1.0;
    }
    let mut growth = FIRST_GROWTH;

    let stop = loop {
        if cost <= settings.cost {
            break Stop::Cost;
        }
        let held: Vec<bool> = (0..n)
            .map(|i| {
                lower[i] >= upper[i]
                    || (x[i] <= lower[i] && slope[i] > 0.0)
                    || (x[i] >= upper[i] && slope[i] < 0.0)
            })
            .collect();
        if (0..n).all(|i| held[i] || slope[i].abs() <= settings.gradient) {
            break Stop::Gradient;
        }
        if steps >= settings.max_steps {
            break Stop::Steps;
        }
        steps += 1;

        let Some(wish) = damped_step(&mut normal, &slope, &x, lower, upper, held, &mut damping) else {
            break Stop::Step;
        };
        let trial: Vec<f64> = (0..n).map(|i| inside(i, x[i] + wish[i])).collect();
        let moved: Vec<f64> = trial.iter().zip(&x).map(|(to, from)| to - from).collect();
        let distance = squares(&moved).sqrt();
        if distance == 0.0 {
            // Smaller steps would not move the variables either.
            break Stop::Step;
        }
        if !distance.is_finite() {
            damping *= growth;
            growth *= 2.0;
            continue;
        }
        let small = distance < settings.step_relative * squares(&x).sqrt() + settings.step_absolute;

        let there = evaluate(&trial);
        evaluations += 1;
        let reached = squares(&there.residuals);
        if reached < cost && usable(&there, reached) {
            let foretold = foretold_fall(&here, &slope, &moved);
            let agreement = if foretold > 0.0 { (cost - reached) / foretold } else { 0.0 };
            x = trial;
            cost = reached;
            here = there;
            normal.assemble(&here.rows);
            slope = half_gradient(n, &here);
            damping = (damping * easing(agreement)).max(LEAST_DAMPING * normal.largest_diagonal());
            growth = FIRST_GROWTH;
        } else {
            damping *= growth;
            growth *= 2.0;
        }
        if small {
            break Stop::Step;
        }
    };
    Outcome { variables: x, cost, steps, evaluations, stop }
}

/// The factor on the damping after a taken step whose fall was `agreement` times the
/// foretold one: twice the relative error of the forecast, within limits. A fall greater
/// than foretold never raises the damping.
fn easing(agreement: f64) -> f64 {
    let most = if agreement > 1.0 { 1.0 } else { 2.0 };
    (2.0 * (1.0 - agreement).abs()).max(0.1).min(most)
}

fn squares(values: &[f64]) -> f64 {
    values.iter().map(|v| v * v).sum()
}

fn usable(evaluation: &Evaluation, cost: f64) -> bool {
    cost.is_finite() && evaluation.rows.iter().flatten().all(|entry| entry.1.is_finite())
}

/// `Jᵀr`.
fn half_gradient(n: usize, at: &Evaluation) -> Vec<f64> {
    let mut sum = vec![0.0; n];
    for (row, residual) in at.rows.iter().zip(&at.residuals) {
        for &(i, value) in row {
            sum[i] += value * residual;
        }
    }
    sum
}

/// How far the linearized residuals' sum of squares falls over a move.
fn foretold_fall(at: &Evaluation, slope: &[f64], moved: &[f64]) -> f64 {
    let linear: f64 = slope.iter().zip(moved).map(|(g, s)| g * s).sum();
    let bent: f64 = at
        .rows
        .iter()
        .map(|row| {
            let change: f64 = row.iter().map(|&(i, value)| value * moved[i]).sum();
            change * change
        })
        .sum();
    -2.0 * linear - bent
}

/// The damped step over the variables free to move. Variables on a bound that the step
/// would push outwards are held too, and the step found again without them, so that the
/// others don't count on moves that clamping would undo. (One variable at least with a
/// nonzero gradient always stays free, since the step runs downhill.) The damping is
/// raised where rounding spoils the factorization.
fn damped_step(
    normal: &mut Normal,
    slope: &[f64],
    x: &[f64],
    lower: &[f64],
    upper: &[f64],
    mut held: Vec<bool>,
    damping: &mut f64,
) -> Option<Vec<f64>> {
    loop {
        while !normal.factor(*damping, &held) {
            *damping *= 10.0;
            if !damping.is_finite() {
                return None;
            }
        }
        let target: Vec<f64> = slope.iter().zip(&held).map(|(g, h)| if *h { 0.0 } else { -g }).collect();
        let step = normal.solve(&target);
        let mut again = false;
        for i in 0..x.len() {
            let outwards = (x[i] <= lower[i] && step[i] < 0.0) || (x[i] >= upper[i] && step[i] > 0.0);
            if outwards && !held[i] {
                held[i] = true;
                again = true;
            }
        }
        if !again {
            return Some(step);
        }
    }
}

/// `JᵀJ` and the factorization `L D Lᵀ` of it (damped), its unknowns reordered to keep `L`
/// sparse. The pattern is kept between evaluations and only widened when a new entry
/// turns up.
struct Normal {
    n: usize,
    /// Which variables share a residual: one row of bits for each variable.
    links: Vec<Vec<u64>>,
    /// The variable at each place of the elimination order, and each variable's place.
    order: Vec<usize>,
    place: Vec<usize>,
    /// For each column (by place) the places below the diagonal where `L` may be nonzero,
    /// ascending; `JᵀJ` and `L` are stored on that same pattern.
    below: Vec<Vec<usize>>,
    /// For each place, the earlier columns reaching it, as (column, index in its list).
    earlier: Vec<Vec<(usize, usize)>>,
    diagonal: Vec<f64>,
    entries: Vec<Vec<f64>>,
    pivots: Vec<f64>,
    factors: Vec<Vec<f64>>,
}

impl Normal {
    fn new(n: usize) -> Normal {
        Normal {
            n,
            links: vec![vec![0; n.div_ceil(64)]; n],
            order: (0..n).collect(),
            place: (0..n).collect(),
            below: vec![Vec::new(); n],
            earlier: vec![Vec::new(); n],
            diagonal: vec![0.0; n],
            entries: vec![Vec::new(); n],
            pivots: vec![0.0; n],
            factors: vec![Vec::new(); n],
        }
    }

    fn largest_diagonal(&self) -> f64 {
        self.diagonal.iter().fold(0.0, |most, d| d.max(most))
    }

    fn assemble(&mut self, rows: &[Vec<(usize, f64)>]) {
        if self.accumulate(rows) {
            return;
        }
        for row in rows {
            for &(i, _) in row {
                for &(j, _) in row {
                    if i != j {
                        self.links[i][j / 64] |= 1 << (j % 64);
                    }
                }
            }
        }
        self.arrange();
        let complete = self.accumulate(rows);
        debug_assert!(complete);
    }

    /// Sums `JᵀJ` on the present pattern; false if an entry has no place in it.
    fn accumulate(&mut self, rows: &[Vec<(usize, f64)>]) -> bool {
        self.diagonal.fill(0.0);
        for column in &mut self.entries {
            column.fill(0.0);
        }
        for row in rows {
            for (count, &(i, a)) in row.iter().enumerate() {
                let p = self.place[i];
                self.diagonal[p] += a * a;
                for &(j, b) in &row[..count] {
                    let q = self.place[j];
                    if p == q {
                        // The variable is listed twice: its derivatives add up.
                        self.diagonal[p] += 2.0 * a * b;
                        continue;
                    }
                    let (column, line) = (p.min(q), p.max(q));
                    match self.below[column].binary_search(&line) {
                        Ok(at) => self.entries[column][at] += a * b,
                        Err(_) => return false,
                    }
                }
            }
        }
        true
    }

    /// Chooses the elimination order, always taking the variable with the fewest
    /// neighbours left (the first of equals); eliminating it links its neighbours with
    /// each other, and those neighbours are its column's pattern.
    fn arrange(&mut self) {
        let mut graph = self.links.clone();
        let mut degree: Vec<u32> = graph.iter().map(|bits| ones(bits)).collect();
        let mut waiting: Vec<usize> = (0..self.n).collect();
        let mut patterns = Vec::with_capacity(self.n);
        self.order.clear();
        while let Some(at) = (0..waiting.len()).min_by_key(|&at| (degree[waiting[at]], waiting[at])) {
            let chosen = waiting.swap_remove(at);
            let bits = std::mem::take(&mut graph[chosen]);
            let neighbours = members(&bits);
            for &other in &neighbours {
                let own = &mut graph[other];
                for (word, more) in own.iter_mut().zip(&bits) {
                    *word |= more;
                }
                own[other / 64] &= !(1 << (other % 64));
                own[chosen / 64] &= !(1 << (chosen % 64));
                degree[other] = ones(own);
            }
            self.place[chosen] = self.order.len();
            self.order.push(chosen);
            patterns.push(neighbours);
        }
        self.earlier = vec![Vec::new(); self.n];
        for (column, pattern) in patterns.into_iter().enumerate() {
            let mut places: Vec<usize> = pattern.into_iter().map(|variable| self.place[variable]).collect();
            places.sort_unstable();
            for (at, &line) in places.iter().enumerate() {
                self.earlier[line].push((column, at));
            }
            self.entries[column] = vec![0.0; places.len()];
            self.factors[column] = vec![0.0; places.len()];
            self.below[column] = places;
        }
    }

    /// Factors `JᵀJ + damping · I`, the held variables cut out of it (their rows and
    /// columns left diagonal). False if a pivot comes out well below the damping, which
    /// exact arithmetic would not allow.
    fn factor(&mut self, damping: f64, held: &[bool]) -> bool {
        let mut line_sums = vec![0.0; self.n];
        for column in 0..self.n {
            let free = !held[self.order[column]];
            let mut pivot = damping + if free { self.diagonal[column] } else { 1.0 };
            if free {
                for (&line, &entry) in self.below[column].iter().zip(&self.entries[column]) {
                    if !held[self.order[line]] {
                        line_sums[line] = entry;
                    }
                }
            }
            for &(before, at) in &self.earlier[column] {
                let factor = self.factors[before][at];
                if factor == 0.0 {
                    continue;
                }
                let weight = factor * self.pivots[before];
                pivot -= factor * weight;
                let lines = &self.below[before][at + 1..];
                for (&line, value) in lines.iter().zip(&self.factors[before][at + 1..]) {
                    line_sums[line] -= value * weight;
                }
            }
            if !(pivot > 0.1 * damping && pivot.is_finite()) {
                return false;
            }
            self.pivots[column] = pivot;
            for (&line, factor) in self.below[column].iter().zip(&mut self.factors[column]) {
                *factor = line_sums[line] / pivot;
                line_sums[line] = 0.0;
            }
        }
        true
    }

    /// Solves with the last factorization; both sides are in the variables' own order.
    fn solve(&self, target: &[f64]) -> Vec<f64> {
        let mut y: Vec<f64> = self.order.iter().map(|&variable| target[variable]).collect();
        for column in 0..self.n {
            let known = y[column];
            for (&line, factor) in self.below[column].iter().zip(&self.factors[column]) {
                y[line] -= factor * known;
            }
        }
        for column in (0..self.n).rev() {
            let later: f64 = self.below[column].iter().zip(&self.factors[column]).map(|(&line, factor)| factor * y[line]).sum();
            y[column] = y[column] / self.pivots[column] - later;
        }
        self.place.iter().map(|&place| y[place]).collect()
    }
}

fn ones(bits: &[u64]) -> u32 {
    bits.iter().map(|word| word.count_ones()).sum()
}

fn members(bits: &[u64]) -> Vec<usize> {
    let mut found = Vec::new();
    for (index, &word) in bits.iter().enumerate() {
        let mut left = word;
        while left != 0 {
            found.push(index * 64 + left.trailing_zeros() as usize);
            left &= left - 1;
        }
    }
    found
}
