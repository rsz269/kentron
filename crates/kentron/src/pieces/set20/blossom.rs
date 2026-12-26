//! Polar forms ("blossoms") of B-spline segments, in homogeneous coordinates.
//!
//! A polynomial `F` of degree p has one symmetric function `f` of p arguments, affine in
//! each, with `f(t, …, t) = F(t)`. The poles of a B-spline are the values of `f` at runs of p
//! consecutive knots, so rewriting a curve on other knots, or one degree higher, is only a
//! matter of evaluating `f` at other arguments.

pub type P4 = [f64; 4];

/// The knots, each repeated by its multiplicity.
pub fn flatten(knots: &[f64], multiplicities: &[usize]) -> Vec<f64> {
    let mut flat = Vec::with_capacity(multiplicities.iter().sum());
    for (&k, &m) in knots.iter().zip(multiplicities) {
        flat.extend(std::iter::repeat_n(k, m));
    }
    flat
}

/// The polar form, at `args` (one per degree), of the polynomial piece the spline has on
/// `[flat[span], flat[span + 1]]`, an interval of positive length.
///
/// The piece's own poles are the values at runs of consecutive knots. Trading the knots for
/// the arguments one by one shortens the runs: a value whose run is `k_i … k_(i+run-1)`
/// follows, by affinity, from the two whose runs also hold the knot just before or after.
pub fn blossom(flat: &[f64], poles: &[P4], span: usize, args: &[f64]) -> P4 {
    let degree = args.len();
    let mut values: Vec<P4> = poles[span - degree..=span].to_vec();
    for (done, &x) in args.iter().enumerate() {
        let run = degree - 1 - done;
        for q in 0..=run {
            let before = flat[span - run + q];
            let after = flat[span + q + 1];
            let w = (x - before) / (after - before);
            let (low, high) = (values[q], values[q + 1]);
            for c in 0..4 {
                values[q][c] = (1.0 - w) * low[c] + w * high[c];
            }
        }
    }
    values[0]
}

/// The poles of the same curve over the knots `target`, either at the same degree (`target`
/// containing the old knots) or one degree higher (each old knot once more in `target`).
/// `None` if a new pole has no interval to act on.
pub fn recast(flat: &[f64], poles: &[P4], degree: usize, target: &[f64], new_degree: usize) -> Option<Vec<P4>> {
    let count = target.len().checked_sub(new_degree + 1)?;
    let mut out = Vec::with_capacity(count);
    let mut fewer: Vec<f64> = Vec::with_capacity(degree);
    for j in 0..count {
        let args = &target[j + 1..=j + new_degree];

        // Any interval the pole acts on gives its value; take the one from which the
        // arguments are the least extrapolated.
        let mut choice: Option<(f64, usize)> = None;
        for s in j..=j + new_degree {
            let (lo, hi) = (target[s], target[s + 1]);
            if hi > lo {
                let outside = (lo - args[0]).max(args[new_degree - 1] - hi).max(0.0);
                let strain = outside / (hi - lo);
                if choice.is_none_or(|(best, _)| strain < best) {
                    choice = Some((strain, s));
                }
            }
        }
        let (_, s) = choice?;
        let span = flat.partition_point(|&k| k <= target[s]).checked_sub(1)?;
        if span < degree || span >= poles.len() {
            return None;
        }

        if new_degree == degree {
            let kept = (span - degree..=span).find(|&i| flat[i + 1..=i + degree] == *args);
            out.push(match kept {
                Some(i) => poles[i],
                None => blossom(flat, poles, span, args),
            });
        } else {
            // The polar form one degree up is the mean of the old one over all the ways of
            // leaving one argument out.
            let mut sum = [0.0; 4];
            for left_out in 0..new_degree {
                fewer.clear();
                fewer.extend(args.iter().enumerate().filter(|(i, _)| *i != left_out).map(|(_, &x)| x));
                let value = blossom(flat, poles, span, &fewer);
                for c in 0..4 {
                    sum[c] += value[c];
                }
            }
            out.push(sum.map(|x| x / new_degree as f64));
        }
    }
    // The curve is clamped: its end poles are its end points, kept to the last bit.
    *out.first_mut()? = *poles.first()?;
    *out.last_mut()? = *poles.last()?;
    Some(out)
}
