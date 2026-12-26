//! Q1/Q2: derivatives of B-spline curves.
//!
//! Method (from the mathematics, see NOTES.md): the derivative of a degree-q spline is a
//! degree-(q-1) spline on the same knots whose coefficients are scaled differences of the
//! old ones. On the span s only the coefficients s-q ..= s matter. For each derivative
//! order j we form those coefficients (in homogeneous coordinates for rational curves) and
//! evaluate the degree-(p-j) piece at t as the sum of coefficient times basis value. The
//! basis values come from `basis_values`, which builds them up from degree 0. Each
//! function of the lower degree hands the share ω of its value to the function of the
//! same index and 1 − ω to the one below it, written into a separate buffer. Rational
//! curves then get the quotient rule in Leibniz form.
//!
//! Everything works in caller-provided buffers so that Q2 can run without allocation and
//! give bit-identical results to Q1.

use super::BSpline;

/// The span index for `t` as documented in Q1: the last `s` in `p ..= last - 1` with
/// `flat[s] <= t`, clamped to that range (and moved off empty spans on malformed input).
pub(crate) fn find_span(flat: &[f64], p: usize, last: usize, t: f64) -> usize {
    let lowest = p;
    let highest = last - 1;
    let mut s = if !(t >= flat[lowest]) {
        lowest
    } else if t >= flat[highest] {
        highest
    } else {
        // flat[lo] <= t < flat[hi]
        let (mut lo, mut hi) = (lowest, highest);
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if flat[mid] <= t {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    };
    while s > lowest && !(flat[s] < flat[s + 1]) {
        s -= 1;
    }
    while s < highest && !(flat[s] < flat[s + 1]) {
        s += 1;
    }
    s
}

/// Brings `t` into `[start, end]` by a whole number of periods (periodic curves).
fn wrap(t: f64, start: f64, end: f64) -> f64 {
    if t >= start && t <= end {
        return t;
    }
    let period = end - start;
    if !(period > 0.0) || !t.is_finite() {
        return t;
    }
    let x = start + (t - start).rem_euclid(period);
    x.max(start).min(end)
}

/// The values at `x` of the degree-`q` basis functions `s − q ..= s`, as the polynomials of
/// span `s` (so also outside it), in that order. `one` and `two` are scratch buffers of at
/// least `q + 1` entries; the result lies in one of them.
///
/// Built up from degree 0 (the indicator of span s). Going from degree r − 1 to r, the
/// function k of degree r − 1 contributes ω·N to function k and (1 − ω)·N to function
/// k − 1 of degree r, with ω = (x − u_k)/(u_{k+r} − u_k). That is the recurrence
/// N_{k,r} = ω_{k,r} N_{k,r−1} + (1 − ω_{k+1,r}) N_{k+1,r−1}, read from the giving side.
/// Every denominator here spans [u_s, u_{s+1}], so none is zero.
fn basis_values<'b>(flat: &[f64], s: usize, q: usize, x: f64, one: &'b mut [f64], two: &'b mut [f64]) -> &'b [f64] {
    let mut have: &'b mut [f64] = one;
    let mut make: &'b mut [f64] = two;
    have[0] = 1.0;
    for r in 1..=q {
        // have[m] = N_{s−r+1+m, r−1} for m < r; make[m] will be N_{s−r+m, r} for m ≤ r.
        for slot in make[..=r].iter_mut() {
            *slot = 0.0;
        }
        for (m, &given) in have[..r].iter().enumerate() {
            let k = s + 1 + m - r;
            let start = flat[k];
            let share = (x - start) / (flat[k + r] - start);
            make[m + 1] += share * given;
            make[m] += (1.0 - share) * given;
        }
        std::mem::swap(&mut have, &mut make);
    }
    let done: &'b [f64] = have;
    &done[..=q]
}

/// The shared evaluator. `ctrl`, `basis_a` and `basis_b` hold at least `degree + 1`
/// entries; `hom` and `out` hold `order + 1` entries each (the requested order is
/// `out.len() - 1`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn eval_core(
    curve: &BSpline,
    t: f64,
    span: Option<usize>,
    ctrl: &mut [[f64; 4]],
    basis_a: &mut [f64],
    basis_b: &mut [f64],
    hom: &mut [[f64; 4]],
    out: &mut [[f64; 3]],
) {
    let p = curve.degree;
    let n = curve.poles.len();
    let flat = curve.flat;
    let order = out.len() - 1;
    let last = if curve.periodic { n + p } else { n };

    let (s, x) = match span {
        Some(s) => (s, t),
        None => {
            let x = if curve.periodic { wrap(t, flat[p], flat[last]) } else { t };
            (find_span(flat, p, last, x), x)
        }
    };

    // Local coefficients: ctrl[l] belongs to basis function s - p + l.
    for (l, slot) in ctrl.iter_mut().enumerate().take(p + 1) {
        let i = (s + l - p) % n;
        let w = match curve.weights {
            Some(ws) => ws[i],
            None => 1.0,
        };
        let q = curve.poles[i];
        *slot = [q[0] * w, q[1] * w, q[2] * w, w];
    }

    let top = order.min(p);
    for j in 0..=top {
        if j > 0 {
            // Coefficients of the j-th derivative (degree p - j) from those of the
            // (j-1)-th, highest index first so that ctrl[l - 1] is still the old value.
            let factor = (p - j + 1) as f64;
            for l in (j..=p).rev() {
                let i = s + l - p;
                let c = factor / (flat[i + p + 1 - j] - flat[i]);
                let lo = ctrl[l - 1];
                let hi = ctrl[l];
                ctrl[l] = [
                    c * (hi[0] - lo[0]),
                    c * (hi[1] - lo[1]),
                    c * (hi[2] - lo[2]),
                    c * (hi[3] - lo[3]),
                ];
            }
        }
        // The degree-q piece with coefficients ctrl[j ..= p] at x: Σ basis · coefficient.
        let q = p - j;
        let values = basis_values(flat, s, q, x, &mut *basis_a, &mut *basis_b);
        let mut sum = [0.0f64; 4];
        for (&b, c) in values.iter().zip(&ctrl[j..=p]) {
            sum[0] += b * c[0];
            sum[1] += b * c[1];
            sum[2] += b * c[2];
            sum[3] += b * c[3];
        }
        hom[j] = sum;
    }
    for h in hom.iter_mut().take(order + 1).skip(top + 1) {
        *h = [0.0; 4];
    }

    match curve.weights {
        None => {
            for k in 0..=order {
                out[k] = [hom[k][0], hom[k][1], hom[k][2]];
            }
        }
        Some(_) => {
            // A = w C, so A^(k) = sum_i binom(k, i) w^(i) C^(k-i): solve for C^(k).
            let w0 = hom[0][3];
            for k in 0..=order {
                let mut v = [hom[k][0], hom[k][1], hom[k][2]];
                let mut binom = 1.0f64;
                for i in 1..=k.min(p) {
                    binom = binom * ((k - i + 1) as f64) / (i as f64);
                    let c = binom * hom[i][3];
                    let prev = out[k - i];
                    v = [v[0] - c * prev[0], v[1] - c * prev[1], v[2] - c * prev[2]];
                }
                out[k] = [v[0] / w0, v[1] / w0, v[2] / w0];
            }
        }
    }
}
