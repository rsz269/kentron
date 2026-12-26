//! Exact B-spline surgery (knot insertion, degree raising) by polar forms.
//!
//! A polynomial piece of degree p has a polar form: the symmetric function f(s1, .., sp),
//! affine in each argument, with f(t, .., t) the curve. For a B-spline, the pole that
//! belongs to p consecutive knots is f at those knots. Two facts give everything here:
//!
//! - affinity: f(R, t) lies between f(R, lo) and f(R, hi) in the ratio in which t lies
//!   between lo and hi (R: the other p - 1 arguments), which is knot insertion;
//! - the polar form of the same curve seen as of degree p + 1 is the mean of f over the
//!   p + 1 ways of leaving one argument out, which is degree raising.
//!
//! Every step below is a convex combination, so weights stay positive and rounding errors
//! are not amplified.

use super::{BSpline, P3};

/// A pole in homogeneous form: (w x, w y, w z, w).
type Heavy = [f64; 4];

/// A clamped B-spline seen as a string of knots with one pole per window of `degree`
/// consecutive knots. It is the flat knot vector without its outermost knot at either end
/// (those two influence nothing), so both ends appear exactly `degree` times.
///
/// Pieces cut out of such a string are used as well; there the ends may be any knots.
#[derive(Clone, Debug)]
pub(crate) struct Strand {
    pub degree: usize,
    pub string: Vec<f64>,
    pub poles: Vec<Heavy>,
}

/// Where `t` lies from `from` (0) to `to` (1); safe where the width overflows.
pub(crate) fn fraction(t: f64, from: f64, to: f64) -> f64 {
    let width = to - from;
    if width.is_finite() {
        (t - from) / width
    } else {
        (0.5 * t - 0.5 * from) / (0.5 * to - 0.5 * from)
    }
}

fn between(a: &Heavy, b: &Heavy, r: f64) -> Heavy {
    std::array::from_fn(|x| (1.0 - r) * a[x] + r * b[x])
}

/// The distinct values of an ascending list, each with its number of copies.
pub(crate) fn runs(ascending: &[f64]) -> Vec<(f64, usize)> {
    ascending.chunk_by(|a, b| a == b).map(|run| (run[0], run.len())).collect()
}

fn unrolled(runs: &[(f64, usize)]) -> Vec<f64> {
    runs.iter().flat_map(|&(value, copies)| std::iter::repeat_n(value, copies)).collect()
}

impl Strand {
    pub fn of(curve: &BSpline) -> Strand {
        let flat = curve.flat_knots();
        let poles = curve
            .poles
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let w = curve.weights.as_ref().map_or(1.0, |all| all[i]);
                [w * p[0], w * p[1], w * p[2], w]
            })
            .collect();
        Strand { degree: curve.degree, string: flat[1..flat.len() - 1].to_vec(), poles }
    }

    /// Back to a curve; the weights are dropped where `rational` is false (they are 1 up to
    /// rounding then).
    pub fn curve(&self, rational: bool) -> BSpline {
        let mut steps = runs(&self.string);
        let last = steps.len() - 1;
        steps[0].1 += 1;
        steps[last].1 += 1;
        let place = |h: &Heavy| -> P3 {
            if rational {
                [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
            } else {
                [h[0], h[1], h[2]]
            }
        };
        BSpline {
            degree: self.degree,
            poles: self.poles.iter().map(place).collect(),
            weights: rational.then(|| self.poles.iter().map(|h| h[3]).collect()),
            knots: steps.iter().map(|s| s.0).collect(),
            multiplicities: steps.iter().map(|s| s.1).collect(),
        }
    }

    /// The number of knots below `t`, and the number at or below it.
    fn rank(&self, t: f64) -> (usize, usize) {
        (self.string.partition_point(|&k| k < t), self.string.partition_point(|&k| k <= t))
    }

    fn copies(&self, t: f64) -> usize {
        let (below, up_to) = self.rank(t);
        up_to - below
    }

    /// One more copy of `t`, which must have at least `degree` knots at or below it and
    /// `degree` above it.
    fn insert(&mut self, t: f64) {
        let p = self.degree;
        let at = self.rank(t).1;
        let old = &self.string;
        // Windows of the new string that end before the new knot, or start after it, are
        // windows of the old one and keep their poles. One that holds the new knot has the
        // other p - 1 knots in common with the two old windows that reach one knot further
        // down (`lo`) and one further up (`hi`); lo <= t < hi.
        let mixed = (at + 1 - p..=at).map(|start| {
            let (lo, hi) = (old[start - 1], old[start + p - 1]);
            between(&self.poles[start - 1], &self.poles[start], fraction(t, lo, hi))
        });
        let poles = self.poles[..at + 1 - p].iter().copied().chain(mixed).chain(self.poles[at..].iter().copied()).collect();
        self.poles = poles;
        self.string.insert(at, t);
    }

    /// Insert `t` (an interior value) until it has `copies` copies.
    pub fn fill(&mut self, t: f64, copies: usize) {
        for _ in self.copies(t)..copies {
            self.insert(t);
        }
    }

    /// The part from `a` to `b` (a < b, both in the range), clamped at both.
    pub fn cut(mut self, a: f64, b: f64) -> Strand {
        let p = self.degree;
        self.fill(a, p);
        self.fill(b, p);
        let (from, to) = (self.rank(a).0, self.rank(b).0);
        Strand { degree: p, string: self.string[from..to + p].to_vec(), poles: self.poles[from..=to].to_vec() }
    }

    /// The polar form at `args`: ascending, `degree` many, all of them knots, and
    /// consecutive once the string has as many copies of each as `args` asks for.
    fn polar(&self, args: &[f64]) -> Heavy {
        let p = self.degree;
        let wanted = runs(args);
        let scarce: Vec<(f64, usize)> = wanted.iter().copied().filter(|&(k, c)| c > self.copies(k)).collect();
        let window_in = |s: &Strand| s.rank(wanted[0].0).1 - wanted[0].1;
        let (Some(low), Some(high)) = (scarce.first(), scarce.last()) else {
            return self.poles[window_in(self)];
        };
        // Only the p knots to either side of the insertions matter.
        let (from, to) = (self.rank(low.0).0 - p, self.rank(high.0).1 + p);
        let mut part = Strand { degree: p, string: self.string[from..to].to_vec(), poles: self.poles[from..=to - p].to_vec() };
        for &(k, c) in &scarce {
            part.fill(k, c);
        }
        part.poles[window_in(&part)]
    }

    /// The same curve, one degree higher (every knot gains one copy, so that the
    /// smoothness at each stays what it was).
    pub fn raised(&self) -> Strand {
        let degree = self.degree + 1;
        let steps: Vec<(f64, usize)> = runs(&self.string).iter().map(|&(k, c)| (k, c + 1)).collect();
        let string = unrolled(&steps);
        let poles = string
            .windows(degree)
            .map(|window| {
                let mut mean = [0.0; 4];
                let mut passed = 0;
                // Leaving out any copy of the same knot gives the same term.
                for (_, copies) in runs(window) {
                    let mut rest = window.to_vec();
                    rest.remove(passed);
                    passed += copies;
                    let share = copies as f64 / degree as f64;
                    let term = self.polar(&rest);
                    for (m, t) in mean.iter_mut().zip(term) {
                        *m += share * t;
                    }
                }
                mean
            })
            .collect();
        Strand { degree, string, poles }
    }

    /// Give the distinct knots new values (strictly increasing, one for each).
    pub fn relabel(&mut self, values: &[f64]) {
        let steps: Vec<(f64, usize)> = runs(&self.string).iter().zip(values).map(|(s, &v)| (v, s.1)).collect();
        self.string = unrolled(&steps);
    }

    /// The parameter mapped linearly so that `first` goes to 0 and `last` to 1, these being
    /// the string's two ends in either order.
    pub fn onto_unit(&mut self, first: f64, last: f64) {
        if first > last {
            self.string.reverse();
            self.poles.reverse();
        }
        let mut values: Vec<f64> = runs(&self.string).iter().map(|s| fraction(s.0, first, last)).collect();
        let end = values.len() - 1;
        values[0] = 0.0;
        values[end] = 1.0;
        // Knots a rounding error apart may have met; keep them distinct by the least step.
        for i in 1..end {
            if values[i] <= values[i - 1] {
                values[i] = f64::from_bits(values[i - 1].to_bits() + 1);
            }
        }
        for i in (1..end).rev() {
            if values[i] >= values[i + 1] {
                values[i] = f64::from_bits(values[i + 1].to_bits() - 1);
            }
        }
        self.relabel(&values);
    }
}

/// How far apart (on [0, 1]) knots of different curves may lie and still be taken as one
/// knot that came out of different roundings.
const SAME_KNOT: f64 = 1e-13;

/// Bring curves over [0, 1] to one degree and one knot vector.
pub(crate) fn align(strands: &mut [Strand]) {
    let degree = strands.iter().map(|s| s.degree).max().unwrap_or(1);
    for s in strands.iter_mut() {
        while s.degree < degree {
            *s = s.raised();
        }
    }

    // All interior knots in order; those of different curves that agree to rounding form
    // one shared knot, two of the same curve never do.
    struct Shared {
        value: f64,
        copies: usize,
        owners: Vec<usize>,
    }
    let ladders: Vec<Vec<(f64, usize)>> = strands.iter().map(|s| runs(&s.string)).collect();
    let mut all: Vec<(f64, usize, usize)> = Vec::new();
    for (owner, ladder) in ladders.iter().enumerate() {
        all.extend(ladder[1..ladder.len() - 1].iter().map(|&(value, copies)| (value, copies, owner)));
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
    let mut shared: Vec<Shared> = Vec::new();
    let mut labels: Vec<Vec<f64>> = vec![vec![0.0]; strands.len()];
    for (value, copies, owner) in all {
        match shared.last_mut() {
            Some(s) if value - s.value <= SAME_KNOT && !s.owners.contains(&owner) => {
                s.copies = s.copies.max(copies);
                s.owners.push(owner);
                labels[owner].push(s.value);
            }
            _ => {
                shared.push(Shared { value, copies, owners: vec![owner] });
                labels[owner].push(value);
            }
        }
    }

    for (strand, mut own) in strands.iter_mut().zip(labels) {
        own.push(1.0);
        strand.relabel(&own);
        for s in &shared {
            strand.fill(s.value, s.copies);
        }
    }
}
