//! R1–R3: real roots of quartics and bracketed root finding.

use std::convert::Infallible;

use super::RealRoots;

const EPS: f64 = f64::EPSILON;

/// A leading coefficient at most this many ulps (relative) of the largest other one is
/// dropped ("a few hundred ulps").
const DROP_ULPS: f64 = 256.0;

// ---------------------------------------------------------------------------------------
// Floating-point helpers
// ---------------------------------------------------------------------------------------

/// The next representable number above `x` (towards +inf).
fn next_up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f64::from_bits(1);
    }
    let bits = x.to_bits();
    if x > 0.0 {
        f64::from_bits(bits + 1)
    } else {
        f64::from_bits(bits - 1)
    }
}

fn next_down(x: f64) -> f64 {
    -next_up(-x)
}

fn next_toward(x: f64, target: f64) -> f64 {
    if target > x {
        next_up(x)
    } else if target < x {
        next_down(x)
    } else {
        x
    }
}

/// Half of `b - a`, without overflow.
fn half_width(a: f64, b: f64) -> f64 {
    let d = b - a;
    if d.is_finite() {
        d * 0.5
    } else {
        b * 0.5 - a * 0.5
    }
}

/// 2^e for e in the normal exponent range.
fn pow2(e: i32) -> f64 {
    debug_assert!((-1022..=1023).contains(&e));
    f64::from_bits(((e + 1023) as u64) << 52)
}

/// Exact power-of-two scaling `x * 2^e`, stepping so intermediate factors stay normal.
fn scale_pow2(mut x: f64, mut e: i32) -> f64 {
    while e > 1000 {
        x *= pow2(1000);
        e -= 1000;
        if x.is_infinite() {
            return x;
        }
    }
    while e < -1000 {
        x *= pow2(-1000);
        e += 1000;
        if x == 0.0 {
            return x;
        }
    }
    x * pow2(e)
}

// ---------------------------------------------------------------------------------------
// R1: Real roots of polynomials of degree <= 4
//     - Degree 0, 1: direct
//     - Degree 2: Citardauq's stable quadratic formula with compensated discriminant
//     - Degree 3, 4: Bini/Aberth-Ehrlich simultaneous complex root iteration,
//       near-multiple root clustering, and compensated Halley/Newton real polishing
// ---------------------------------------------------------------------------------------

/// Double-double (compensated) accumulator `hi + lo` for accurate polynomial evaluation
/// and discriminant computation.
#[derive(Clone, Copy)]
struct Comp {
    hi: f64,
    lo: f64,
}

impl Comp {
    fn two_sum(a: f64, b: f64) -> Comp {
        let hi = a + b;
        let bv = hi - a;
        let av = hi - bv;
        let lo = (b - bv) + (a - av);
        Comp { hi, lo }
    }

    fn two_prod(a: f64, b: f64) -> Comp {
        let hi = a * b;
        let lo = a.mul_add(b, -hi);
        Comp { hi, lo }
    }

    fn fma(self, x: f64, c: f64) -> Comp {
        let p = Comp::two_prod(self.hi, x);
        let s = Comp::two_sum(p.hi, c);
        let err = s.lo + self.lo.mul_add(x, p.lo);
        Comp::two_sum(s.hi, err)
    }

    fn value(self) -> f64 {
        let r = self.hi + self.lo;
        if r.is_finite() {
            r
        } else {
            self.hi
        }
    }
}

/// Compensated Horner evaluation of ascending polynomial `q` at real `x`.
fn eval_poly(q: &[f64], x: f64) -> f64 {
    let mut acc = Comp { hi: 0.0, lo: 0.0 };
    for &c in q.iter().rev() {
        acc = acc.fma(x, c);
    }
    acc.value()
}

/// Sum of absolute terms `sum |q[i]| |x|^i` for rounding-floor estimation.
fn eval_poly_abs(q: &[f64], x: f64) -> f64 {
    let ax = x.abs();
    q.iter().rev().fold(0.0, |acc, &c| acc * ax + c.abs())
}

/// Formal derivative of ascending polynomial `q`.
fn deriv_poly(q: &[f64]) -> Vec<f64> {
    if q.len() <= 1 {
        return vec![0.0];
    }
    (1..q.len()).map(|i| q[i] * i as f64).collect()
}

/// Minimal complex number with overflow/underflow-safe Smith division and hypot magnitude.
#[derive(Clone, Copy, Debug)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    const ZERO: Complex = Complex { re: 0.0, im: 0.0 };
    const ONE: Complex = Complex { re: 1.0, im: 0.0 };

    fn from_real(re: f64) -> Complex {
        Complex { re, im: 0.0 }
    }

    fn add(self, rhs: Complex) -> Complex {
        Complex { re: self.re + rhs.re, im: self.im + rhs.im }
    }

    fn sub(self, rhs: Complex) -> Complex {
        Complex { re: self.re - rhs.re, im: self.im - rhs.im }
    }

    fn mul(self, rhs: Complex) -> Complex {
        Complex {
            re: self.re * rhs.re - self.im * rhs.im,
            im: self.re * rhs.im + self.im * rhs.re,
        }
    }

    fn scale(self, s: f64) -> Complex {
        Complex { re: self.re * s, im: self.im * s }
    }

    /// Smith's algorithm for complex division, avoiding intermediate overflow/underflow.
    fn div(self, rhs: Complex) -> Complex {
        if rhs.re.abs() >= rhs.im.abs() {
            let r = rhs.im / rhs.re;
            let denom = rhs.re + rhs.im * r;
            Complex {
                re: (self.re + self.im * r) / denom,
                im: (self.im - self.re * r) / denom,
            }
        } else {
            let r = rhs.re / rhs.im;
            let denom = rhs.im + rhs.re * r;
            Complex {
                re: (self.re * r + self.im) / denom,
                im: (self.im * r - self.re) / denom,
            }
        }
    }

    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }
}

/// Drop leading coefficients that are negligible relative to the lower terms at the
/// characteristic root radius of the remaining polynomial (in log2 space, so any finite
/// f64 scale works without overflow or underflow).
fn strip_negligible_leading(q: &mut Vec<f64>) {
    let drop_log2 = (DROP_ULPS * EPS).log2();
    while q.len() > 1 {
        let top = q.len() - 1;
        if q[top] == 0.0 {
            q.pop();
            continue;
        }
        let rest = &q[..top];
        let Some(d) = rest.iter().rposition(|&c| c != 0.0) else {
            break;
        };
        let log_cd = rest[d].abs().log2();
        let mut log_r = f64::NEG_INFINITY;
        for (i, &c) in rest.iter().enumerate().take(d) {
            if c != 0.0 {
                let cand = (c.abs().log2() - log_cd) / (d - i) as f64;
                log_r = log_r.max(cand);
            }
        }
        if !log_r.is_finite() {
            log_r = 0.0;
        }
        let log_lead = q[top].abs().log2() + top as f64 * log_r;
        let mut log_rest = f64::NEG_INFINITY;
        for (i, &c) in rest.iter().enumerate().take(d + 1) {
            if c != 0.0 {
                log_rest = log_rest.max(c.abs().log2() + i as f64 * log_r);
            }
        }
        if log_lead - log_rest <= drop_log2 {
            q.pop();
        } else {
            break;
        }
    }
}

/// Scale variable `x = 2^k y` using the geometric-mean root radius `|c_0 / c_n|^(1/n)`,
/// then normalize coefficients by an exact power of two so the max-norm is O(1).
fn normalize_polynomial(q: &[f64]) -> Option<(Vec<f64>, i32)> {
    let n = q.len() - 1;
    let k = ((q[0].abs().log2() - q[n].abs().log2()) / n as f64).round() as i32;
    let mut top_exp = i64::MIN;
    for (i, &c) in q.iter().enumerate() {
        if c != 0.0 {
            let ei = c.abs().log2().floor() as i64;
            top_exp = top_exp.max(ei + k as i64 * i as i64);
        }
    }
    let scaled: Vec<f64> = q
        .iter()
        .enumerate()
        .map(|(i, &c)| {
            if c == 0.0 {
                0.0
            } else {
                let shift = k as i64 * i as i64 - top_exp;
                scale_pow2(c, shift.clamp(-2000, 2000) as i32)
            }
        })
        .collect();
    if scaled[n] == 0.0 || scaled[0] == 0.0 || scaled.iter().any(|v| !v.is_finite()) {
        return None;
    }
    Some((scaled, k))
}

/// Closed-form quadratic solver using Citardauq's stable form and a compensated
/// discriminant `b^2 - 4ac`.
fn solve_quadratic(c: f64, b: f64, a: f64) -> Vec<f64> {
    let bb = Comp::two_prod(b, b);
    let four_ac = Comp::two_prod(4.0 * a, c);
    let diff_hi = Comp::two_sum(bb.hi, -four_ac.hi);
    let disc = (diff_hi.hi + (diff_hi.lo + bb.lo - four_ac.lo)).clamp(f64::NEG_INFINITY, f64::INFINITY);
    let scale = bb.hi.abs().max(four_ac.hi.abs());

    if disc.abs() <= 4.0 * EPS * scale {
        let r = -b / (2.0 * a);
        return vec![r, r];
    }
    if disc < 0.0 {
        return Vec::new();
    }
    let sqrt_d = disc.sqrt();
    let q = if b >= 0.0 { -0.5 * (b + sqrt_d) } else { -0.5 * (b - sqrt_d) };
    if q == 0.0 {
        let r = (-c / a).max(0.0).sqrt();
        vec![-r, r]
    } else {
        vec![q / a, c / q]
    }
}

/// Evaluate the Newton ratio `P(z) / P'(z)` safely for any complex `z`:
/// directly via Horner when `|z| <= 1`, and via the reversed polynomial in `u = 1/z`
/// when `|z| > 1` (Bini 1996) to prevent overflow at large `|z|`.
fn complex_newton_step(q: &[f64], z: Complex) -> Option<Complex> {
    let n = q.len() - 1;
    if z.abs() <= 1.0 {
        let mut p = Complex::from_real(q[n]);
        let mut dp = Complex::ZERO;
        for &c in q[..n].iter().rev() {
            dp = dp.mul(z).add(p);
            p = p.mul(z).add(Complex::from_real(c));
        }
        if p.re == 0.0 && p.im == 0.0 {
            return Some(Complex::ZERO);
        }
        if dp.re == 0.0 && dp.im == 0.0 {
            return None;
        }
        let step = p.div(dp);
        if step.is_finite() { Some(step) } else { None }
    } else {
        let u = Complex::ONE.div(z);
        // Q(u) = sum_{i=0..=n} q[n - i] * u^i = u^n P(1/u)
        // P(z) / P'(z) = z * Q(u) / (n * Q(u) - u * Q'(u))
        let mut val = Complex::from_real(q[0]);
        let mut dval = Complex::ZERO;
        for &c in q[1..].iter() {
            dval = dval.mul(u).add(val);
            val = val.mul(u).add(Complex::from_real(c));
        }
        if val.re == 0.0 && val.im == 0.0 {
            return Some(Complex::ZERO);
        }
        let denom = val.scale(n as f64).sub(u.mul(dval));
        if denom.re == 0.0 && denom.im == 0.0 {
            return None;
        }
        let step = z.mul(val.div(denom));
        if step.is_finite() { Some(step) } else { None }
    }
}

/// Initial complex root approximations for Aberth-Ehrlich using the upper convex hull
/// of `(i, log2|q[i]|)` (Bini's Newton-polygon circles, which reduce to the single
/// geometric-mean circle `|q[0] / q[n]|^(1/n)` for uniform-scale polynomials) with
/// deterministic asymmetric phase offsets.
fn aberth_initial_guesses(q: &[f64]) -> Vec<Complex> {
    let n = q.len() - 1;
    let mut hull: Vec<(usize, f64)> = Vec::with_capacity(n + 1);
    for (i, &c) in q.iter().enumerate() {
        if c == 0.0 {
            continue;
        }
        let y = c.abs().log2();
        while hull.len() >= 2 {
            let (x1, y1) = hull[hull.len() - 2];
            let (x2, y2) = hull[hull.len() - 1];
            if (y2 - y1) * (i - x1) as f64 <= (y - y1) * (x2 - x1) as f64 {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push((i, y));
    }

    let mut roots = Vec::with_capacity(n);
    for (seg_idx, w) in hull.windows(2).enumerate() {
        let (k0, y0) = w[0];
        let (k1, y1) = w[1];
        let m = k1 - k0;
        let log2_r = (y0 - y1) / m as f64;
        let r = 2.0_f64.powf(log2_r);
        let phase0 = 0.1234567 + 0.37 * seg_idx as f64;
        for j in 0..m {
            let theta = 2.0 * std::f64::consts::PI * (j as f64) / (m as f64) + phase0;
            roots.push(Complex { re: r * theta.cos(), im: r * theta.sin() });
        }
    }
    roots
}

/// Aberth-Ehrlich simultaneous complex root iteration (Gauss-Seidel update order).
fn aberth_ehrlich(q: &[f64]) -> Vec<Complex> {
    let n = q.len() - 1;
    let mut z = aberth_initial_guesses(q);
    const MAX_ITER: usize = 200;

    for iter in 0..MAX_ITER {
        let mut max_rel = 0.0f64;
        for i in 0..n {
            let Some(newton) = complex_newton_step(q, z[i]) else {
                // Landed on a critical point: apply a small deterministic nudge.
                let scale = z[i].abs().max(1e-30);
                let angle = 0.7 * (i as f64 + 1.0) + 0.13 * (iter as f64);
                z[i] = z[i].add(Complex {
                    re: 1e-6 * scale * angle.cos(),
                    im: 1e-6 * scale * angle.sin(),
                });
                max_rel = 1.0;
                continue;
            };
            if newton.re == 0.0 && newton.im == 0.0 {
                continue;
            }
            let mut sum = Complex::ZERO;
            for j in 0..n {
                if j == i {
                    continue;
                }
                let diff = z[i].sub(z[j]);
                if diff.re != 0.0 || diff.im != 0.0 {
                    sum = sum.add(Complex::ONE.div(diff));
                }
            }
            let denom = Complex::ONE.sub(newton.mul(sum));
            let step = if denom.re != 0.0 || denom.im != 0.0 {
                let s = newton.div(denom);
                if s.is_finite() { s } else { newton }
            } else {
                newton
            };
            z[i] = z[i].sub(step);
            let rel = step.abs() / z[i].abs().max(f64::MIN_POSITIVE);
            if rel > max_rel {
                max_rel = rel;
            }
        }
        if max_rel <= 1e-15 {
            break;
        }
    }
    z
}

/// Polish a simple real root of `q` using Halley's method (falling back to Newton)
/// with compensated Horner evaluation.
fn polish_real_root(q: &[f64], dq: &[f64], d2q: &[f64], mut x: f64) -> f64 {
    for _ in 0..32 {
        let fx = eval_poly(q, x);
        if fx == 0.0 || !fx.is_finite() {
            break;
        }
        let dfx = eval_poly(dq, x);
        if dfx == 0.0 || !dfx.is_finite() {
            break;
        }
        let newton = fx / dfx;
        let d2fx = eval_poly(d2q, x);
        let denom = 1.0 - 0.5 * newton * (d2fx / dfx);
        let step = if denom.is_finite() && denom.abs() > 0.25 {
            newton / denom
        } else {
            newton
        };
        if !step.is_finite() {
            break;
        }
        let next = x - step;
        if next == x {
            break;
        }
        x = next;
        if step.abs() <= 0.5 * EPS * x.abs() {
            break;
        }
    }
    x
}

/// Polish a root of `dq` (a critical point of `q`) using Newton's method.
fn polish_newton(p: &[f64], dp: &[f64], mut x: f64) -> f64 {
    for _ in 0..32 {
        let fx = eval_poly(p, x);
        if fx == 0.0 || !fx.is_finite() {
            break;
        }
        let dfx = eval_poly(dp, x);
        if dfx == 0.0 || !dfx.is_finite() {
            break;
        }
        let step = fx / dfx;
        if !step.is_finite() {
            break;
        }
        let next = x - step;
        if next == x {
            break;
        }
        x = next;
        if step.abs() <= 0.5 * EPS * x.abs() {
            break;
        }
    }
    x
}

/// Synthetic division of ascending polynomial `q` by `(x - r)`.
fn deflate_linear(q: &[f64], r: f64) -> Vec<f64> {
    let n = q.len() - 1;
    let mut out = vec![0.0; n];
    let mut acc = q[n];
    out[n - 1] = acc;
    for i in (1..n).rev() {
        acc = acc * r + q[i];
        out[i - 1] = acc;
    }
    out
}

/// Group complex roots into connected components within relative distance `rel_tol`.
fn cluster_roots(roots: &[Complex], rel_tol: f64) -> Vec<Vec<Complex>> {
    let n = roots.len();
    let mut visited = vec![false; n];
    let mut clusters = Vec::new();
    for i in 0..n {
        if visited[i] {
            continue;
        }
        visited[i] = true;
        let mut cluster = vec![roots[i]];
        let mut stack = vec![i];
        while let Some(u) = stack.pop() {
            for v in 0..n {
                if visited[v] {
                    continue;
                }
                let scale = roots[u].abs().max(roots[v].abs()).max(f64::MIN_POSITIVE);
                if roots[u].sub(roots[v]).abs() <= rel_tol * scale {
                    visited[v] = true;
                    cluster.push(roots[v]);
                    stack.push(v);
                }
            }
        }
        clusters.push(cluster);
    }
    clusters
}

/// Resolve a cluster of `m` complex approximations of `q` into real roots (with multiplicities).
fn resolve_cluster(q: &[f64], dq: &[f64], d2q: &[f64], d3q: &[f64], cluster: &[Complex], out: &mut Vec<f64>) {
    let n = q.len() - 1;
    let m = cluster.len();
    let avg_re = cluster.iter().map(|z| z.re).sum::<f64>() / m as f64;
    let avg_im = cluster.iter().map(|z| z.im).sum::<f64>() / m as f64;
    let ref_scale = avg_re.abs().max(avg_im.abs()).max(f64::MIN_POSITIVE);

    // If the cluster centroid is well off the real axis, it represents complex root(s).
    if avg_im.abs() > 0.05 * ref_scale {
        return;
    }

    let rounding = (2 * n + 2) as f64 * EPS;

    match m {
        1 => {
            let z = cluster[0];
            if z.im.abs() <= 1e-6 * z.re.abs().max(f64::MIN_POSITIVE) {
                let r = polish_real_root(q, dq, d2q, z.re);
                out.push(r);
            }
        }
        2 => {
            // Polish the critical point P'(y) = 0 near the cluster centroid.
            let cand = polish_newton(dq, d2q, avg_re);
            let crit = if (cand - avg_re).abs() <= 0.1 * avg_re.abs().max(1e-30) {
                cand
            } else {
                avg_re
            };
            let val = eval_poly(q, crit);
            let abs_val = eval_poly_abs(q, crit);
            let d2 = eval_poly(d2q, crit);
            let zero_tol = rounding * abs_val;

            if val.abs() <= zero_tol {
                // Critical point is zero within the polynomial's rounding floor: double real root.
                out.push(crit);
                out.push(crit);
            } else if val * d2 < 0.0 && d2 != 0.0 {
                // Statistically significant opposite signs of P(crit) and P''(crit):
                // two distinct real roots bracketing crit.
                let delta = (-2.0 * val / d2).sqrt();
                let r1 = polish_real_root(q, dq, d2q, crit - delta);
                let r2 = polish_real_root(q, dq, d2q, crit + delta);
                out.push(r1);
                out.push(r2);
            }
            // Otherwise val * d2 >= 0 and |val| > zero_tol: genuine complex conjugate pair.
        }
        3 => {
            // Polish the inflection point P''(y) = 0 near the centroid.
            let cand = polish_newton(d2q, d3q, avg_re);
            let infl = if (cand - avg_re).abs() <= 0.1 * avg_re.abs().max(1e-30) {
                cand
            } else {
                avg_re
            };
            let v0 = eval_poly(q, infl);
            let v1 = eval_poly(dq, infl);
            if v0.abs() <= rounding * eval_poly_abs(q, infl)
                && v1.abs() <= rounding * eval_poly_abs(dq, infl)
            {
                out.push(infl);
                out.push(infl);
                out.push(infl);
                return;
            }
            // Not a triple root: at least one root of a 3-root near-real cluster is real.
            // Polish the most-real root, deflate, and resolve the remaining pair.
            let best_idx = cluster
                .iter()
                .enumerate()
                .min_by(|(_, a), (_, b)| a.im.abs().partial_cmp(&b.im.abs()).unwrap())
                .map(|(i, _)| i)
                .unwrap();
            let r1 = polish_real_root(q, dq, d2q, cluster[best_idx].re);
            out.push(r1);
            let q_def = deflate_linear(q, r1);
            let dq_def = deriv_poly(&q_def);
            let d2q_def = deriv_poly(&dq_def);
            let d3q_def = deriv_poly(&d2q_def);
            let rem: Vec<Complex> = cluster
                .iter()
                .enumerate()
                .filter(|&(i, _)| i != best_idx)
                .map(|(_, &z)| z)
                .collect();
            resolve_cluster(&q_def, &dq_def, &d2q_def, &d3q_def, &rem, out);
        }
        4 => {
            // For a quartic, P'''(y) = 0 has the exact solution y* = -q[3] / (4 * q[4]).
            let center = -q[3] / (4.0 * q[4]);
            let v0 = eval_poly(q, center);
            let v1 = eval_poly(dq, center);
            let v2 = eval_poly(d2q, center);
            if v0.abs() <= rounding * eval_poly_abs(q, center)
                && v1.abs() <= rounding * eval_poly_abs(dq, center)
                && v2.abs() <= rounding * eval_poly_abs(d2q, center)
            {
                out.extend_from_slice(&[center; 4]);
                return;
            }
            // Not a quadruple root: re-cluster with a tighter tolerance to separate sub-structures.
            let sub = cluster_roots(cluster, 1e-5);
            if sub.len() > 1 {
                for sc in &sub {
                    resolve_cluster(q, dq, d2q, d3q, sc, out);
                }
            } else {
                // Still tightly clustered: check if P''(y) = 0 yields a triple root.
                for r_infl in solve_quadratic(d2q[0], d2q[1], d2q[2]) {
                    if eval_poly(q, r_infl).abs() <= rounding * eval_poly_abs(q, r_infl)
                        && eval_poly(dq, r_infl).abs() <= rounding * eval_poly_abs(dq, r_infl)
                    {
                        out.extend_from_slice(&[r_infl; 3]);
                        let q_def = deflate_linear(&deflate_linear(&deflate_linear(q, r_infl), r_infl), r_infl);
                        if q_def.len() == 2 && q_def[1] != 0.0 {
                            out.push(-q_def[0] / q_def[1]);
                        }
                        return;
                    }
                }
                // Otherwise check each critical point of P' (degree 3) via Aberth on P'.
                let crit_roots = aberth_ehrlich(dq);
                let mut crits: Vec<f64> = crit_roots
                    .iter()
                    .filter(|z| z.im.abs() <= 1e-6 * z.re.abs().max(f64::MIN_POSITIVE))
                    .map(|z| polish_newton(dq, d2q, z.re))
                    .collect();
                crits.sort_by(|a, b| a.partial_cmp(b).unwrap());
                for c in crits {
                    if eval_poly(q, c).abs() <= rounding * eval_poly_abs(q, c) {
                        out.push(c);
                        out.push(c);
                    }
                }
            }
        }
        _ => {}
    }
}

/// Find all real roots (with multiplicities) of a normalized degree-3 or degree-4
/// polynomial `q` (ascending coefficients, `q[0] != 0`, `q[n] != 0`).
fn solve_cubic_or_quartic(q: &[f64]) -> Vec<f64> {
    let complex_roots = aberth_ehrlich(q);
    let dq = deriv_poly(q);
    let d2q = deriv_poly(&dq);
    let d3q = deriv_poly(&d2q);

    let clusters = cluster_roots(&complex_roots, 2e-2);
    let mut out = Vec::new();
    for cluster in &clusters {
        resolve_cluster(q, &dq, &d2q, &d3q, cluster, &mut out);
    }
    out
}

pub(crate) fn quartic(a: f64, b: f64, c: f64, d: f64, e: f64) -> RealRoots {
    let given = [a, b, c, d, e];
    if given.iter().any(|x| !x.is_finite()) {
        return RealRoots::Overflow;
    }
    if given.iter().all(|&x| x == 0.0) {
        return RealRoots::Everywhere;
    }

    // Ascending coefficients: q[0] + q[1]*x + ... + q[n]*x^n.
    let mut q = vec![e, d, c, b, a];
    strip_negligible_leading(&mut q);

    let mut roots = Vec::new();

    // Factor out exact zero roots.
    let mut low = 0;
    while low + 1 < q.len() && q[low] == 0.0 {
        low += 1;
        roots.push(0.0);
    }
    let q = &q[low..];
    let n = q.len() - 1;
    if n == 0 {
        return RealRoots::At(roots);
    }
    if n == 1 {
        let r = -q[0] / q[1];
        if !r.is_finite() {
            return RealRoots::Overflow;
        }
        roots.push(r);
        return RealRoots::At(roots);
    }

    let Some((scaled, k)) = normalize_polynomial(q) else {
        return RealRoots::Overflow;
    };

    let scaled_roots = if n == 2 {
        solve_quadratic(scaled[0], scaled[1], scaled[2])
    } else {
        solve_cubic_or_quartic(&scaled)
    };

    for y in scaled_roots {
        let x = scale_pow2(y, k);
        if !x.is_finite() {
            return RealRoots::Overflow;
        }
        roots.push(x);
    }
    RealRoots::At(roots)
}

// ---------------------------------------------------------------------------------------
// R2 / R3
// ---------------------------------------------------------------------------------------

/// The secant through two points, if it is defined.
fn secant(p1: (f64, f64), p2: (f64, f64)) -> Option<f64> {
    let (x1, f1) = p1;
    let (x2, f2) = p2;
    if f1 == f2 {
        return None;
    }
    let z = x1 - f1 * ((x1 - x2) / (f1 - f2));
    if z.is_finite() {
        Some(z)
    } else {
        None
    }
}

/// The linear interpolation of a bracket with values of opposite signs; inside `[a, b]`.
fn false_position(a: f64, fa: f64, b: f64, fb: f64) -> f64 {
    let t = fa / (fa - fb);
    if !(0.0..=1.0).contains(&t) {
        return a + half_width(a, b);
    }
    let h = half_width(a, b);
    a + t * h + t * h
}

/// The bracketed solver shared by R1, R2 and R3.
///
/// Iterations alternate between an *estimate* (secant through the two latest points, or
/// false position) and a *guard* that steps past the estimate by twice its latest
/// correction, so that the root is normally enclosed tightly from both sides. Whenever an
/// evaluation fails to halve the bracket, the next one is confined to where it must halve
/// the bracket as it was before the failing one; so the bracket halves at least every two
/// evaluations, whatever `f` does.
///
/// Stops when `|f| <= zero_tol` at an evaluated point or the bracket has closed to adjacent
/// floating-point numbers.
pub(crate) fn enclose<E>(
    f: &dyn Fn(f64) -> Result<f64, E>,
    x0: f64,
    x1: f64,
    f0: f64,
    f1: f64,
    zero_tol: f64,
) -> Result<f64, E> {
    if f0.abs() <= zero_tol {
        return Ok(x0);
    }
    if f1.abs() <= zero_tol {
        return Ok(x1);
    }
    let (mut a, mut fa, mut b, mut fb) = if x0 <= x1 { (x0, f0, x1, f1) } else { (x1, f1, x0, f0) };
    let better = |a: f64, fa: f64, b: f64, fb: f64| if fa.abs() <= fb.abs() { a } else { b };
    if (fa < 0.0) == (fb < 0.0) || !(a < b) {
        // Not a bracket (outside the stated conditions): the better end.
        return Ok(better(a, fa, b, fb));
    }

    let mut latest = (b, fb);
    let mut previous = (a, fa);
    let mut guard = false;
    // Half the width before the last evaluation, when that evaluation failed to halve it.
    let mut must_halve: Option<f64> = None;

    loop {
        let half = half_width(a, b);
        let mid = a + half;
        if !(a < mid && mid < b) {
            return Ok(better(a, fa, b, fb));
        }

        let proposal = if guard {
            let z = secant(latest, previous).unwrap_or_else(|| false_position(a, fa, b, fb));
            let c = latest.0;
            c + 2.0 * (z - c)
        } else {
            match secant(latest, previous) {
                Some(z) if a < z && z < b => z,
                _ => false_position(a, fa, b, fb),
            }
        };

        let (lo, hi) = match must_halve {
            Some(h) => ((b - h).max(a), (a + h).min(b)),
            None => (a, b),
        };
        let mut x = proposal.max(lo).min(hi);
        if !(a < x && x < b) {
            let nudged = if x <= a { next_toward(a, b) } else { next_toward(b, a) };
            x = if a < nudged && nudged < b && nudged >= lo && nudged <= hi { nudged } else { mid };
        }

        let fx = f(x)?;
        if fx.abs() <= zero_tol {
            return Ok(x);
        }
        if (fx < 0.0) == (fa < 0.0) {
            a = x;
            fa = fx;
        } else {
            b = x;
            fb = fx;
        }
        previous = latest;
        latest = (x, fx);
        guard = !guard;
        must_halve = if half_width(a, b) <= 0.5 * half { None } else { Some(half) };
    }
}

pub(crate) fn root01(f: &dyn Fn(f64) -> f64, fa: f64, fb: f64) -> f64 {
    let tol = 2.0 * EPS * fa.abs().max(fb.abs());
    let g = |x: f64| -> Result<f64, Infallible> { Ok(f(x)) };
    enclose::<Infallible>(&g, 0.0, 1.0, fa, fb, tol).unwrap_or_else(|e| match e {})
}
