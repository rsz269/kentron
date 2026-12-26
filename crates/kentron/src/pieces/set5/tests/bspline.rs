//! Q1/Q2 tests.

// Indexing by derivative order reads more plainly here than zipped iterators.
#![allow(clippy::needless_range_loop)]

use super::super::{bspline_derivatives, bspline_derivatives_upto3, BSpline};

/// Basis function i of degree p, k-th derivative, as the polynomial of span s (the
/// degree-0 functions are the indicator of span s, so outside the span this is the
/// span's polynomial continued), straight from the recurrence definition.
fn basis(flat: &[f64], i: usize, p: usize, k: usize, s: usize, t: f64) -> f64 {
    if p == 0 {
        return if k == 0 && i == s { 1.0 } else { 0.0 };
    }
    let dl = flat[i + p] - flat[i];
    let dr = flat[i + p + 1] - flat[i + 1];
    if k == 0 {
        let mut v = 0.0;
        if dl != 0.0 {
            v += (t - flat[i]) / dl * basis(flat, i, p - 1, 0, s, t);
        }
        if dr != 0.0 {
            v += (flat[i + p + 1] - t) / dr * basis(flat, i + 1, p - 1, 0, s, t);
        }
        v
    } else {
        let mut v = 0.0;
        if dl != 0.0 {
            v += p as f64 / dl * basis(flat, i, p - 1, k - 1, s, t);
        }
        if dr != 0.0 {
            v -= p as f64 / dr * basis(flat, i + 1, p - 1, k - 1, s, t);
        }
        v
    }
}

/// Reference derivative of a polynomial curve on span s.
fn reference(c: &BSpline, s: usize, t: f64, k: usize) -> [f64; 3] {
    let p = c.degree;
    let n = c.poles.len();
    let mut v = [0.0; 3];
    for i in s - p..=s {
        let b = basis(c.flat, i, p, k, s, t);
        let q = c.poles[i % n];
        for a in 0..3 {
            v[a] += b * q[a];
        }
    }
    v
}

fn close(a: [f64; 3], b: [f64; 3], tol: f64) -> bool {
    (0..3).all(|i| (a[i] - b[i]).abs() <= tol * (1.0 + b[i].abs()))
}

fn span_of(c: &BSpline, t: f64) -> usize {
    let p = c.degree;
    let last = if c.periodic { c.poles.len() + p } else { c.poles.len() };
    let mut s = p;
    for j in p..last {
        if c.flat[j] <= t {
            s = j;
        }
    }
    s
}

const POLES7: [[f64; 3]; 7] = [
    [0.0, 0.0, 0.0],
    [1.0, 2.0, -1.0],
    [2.5, 2.0, 0.5],
    [4.0, -1.0, 2.0],
    [5.0, 0.5, 1.0],
    [6.5, 3.0, -2.0],
    [8.0, 1.0, 0.0],
];

#[test]
fn polynomial_against_definition_and_extrapolation() {
    let flat = [0.0, 0.0, 0.0, 0.0, 0.5, 1.25, 2.0, 3.0, 3.0, 3.0, 3.0];
    let c = BSpline { degree: 3, poles: &POLES7, weights: None, flat: &flat, periodic: false };
    for &t in &[-0.5, 0.0, 0.1, 0.5, 0.7, 1.25, 1.9, 2.0, 2.5, 3.0, 3.7] {
        let s = span_of(&c, t).min(6);
        let got = bspline_derivatives(&c, t, 6, None);
        assert_eq!(got.len(), 7);
        for k in 0..=6 {
            let want = reference(&c, s, t, k);
            assert!(close(got[k], want, 1e-12), "t={t} k={k} got {:?} want {want:?}", got[k]);
        }
        // orders above the degree are exactly zero
        for k in 4..=6 {
            assert_eq!(got[k], [0.0; 3]);
        }
    }
}

#[test]
fn finite_differences_low_orders() {
    let flat = [0.0, 0.0, 0.0, 0.0, 0.5, 1.25, 2.0, 3.0, 3.0, 3.0, 3.0];
    let c = BSpline { degree: 3, poles: &POLES7, weights: None, flat: &flat, periodic: false };
    let t = 0.9;
    let h = 1e-6;
    let d = bspline_derivatives(&c, t, 2, None);
    let p = bspline_derivatives(&c, t + h, 1, None);
    let m = bspline_derivatives(&c, t - h, 1, None);
    for a in 0..3 {
        let fd1 = (p[0][a] - m[0][a]) / (2.0 * h);
        let fd2 = (p[1][a] - m[1][a]) / (2.0 * h);
        assert!((fd1 - d[1][a]).abs() < 1e-6);
        assert!((fd2 - d[2][a]).abs() < 1e-5);
    }
}

#[test]
fn full_multiplicity_interior_knot() {
    let poles: Vec<[f64; 3]> = (0..8).map(|i| [i as f64, ((i * 7) % 5) as f64, (i * i) as f64 * 0.25]).collect();
    let flat = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    let c = BSpline { degree: 3, poles: &poles, weights: None, flat: &flat, periodic: false };
    // At the knot itself the piece to the right is used (span 7).
    let got = bspline_derivatives(&c, 1.0, 4, None);
    for k in 0..=4 {
        assert!(close(got[k], reference(&c, 7, 1.0, k), 1e-12));
    }
    // The curve is two Bézier pieces: at t = 1 it passes through pole 4 (right piece).
    assert!(close(got[0], poles[4], 1e-14));
    // Asking for the left piece explicitly gives pole 3 there.
    let left = bspline_derivatives(&c, 1.0, 4, Some(3));
    assert!(close(left[0], poles[3], 1e-14));
    for k in 0..=4 {
        assert!(close(left[k], reference(&c, 3, 1.0, k), 1e-12));
    }
    for &t in &[0.0, 0.3, 0.99, 1.5, 2.0] {
        let s = span_of(&c, t).min(7);
        let got = bspline_derivatives(&c, t, 3, None);
        for k in 0..=3 {
            assert!(close(got[k], reference(&c, s, t, k), 1e-12));
        }
    }
}

#[test]
fn given_span_evaluated_anywhere() {
    let flat = [0.0, 0.0, 0.0, 0.0, 0.5, 1.25, 2.0, 3.0, 3.0, 3.0, 3.0];
    let c = BSpline { degree: 3, poles: &POLES7, weights: None, flat: &flat, periodic: false };
    for s in 3..7 {
        for &t in &[-1.0, 0.2, 1.0, 2.2, 4.0] {
            let got = bspline_derivatives(&c, t, 3, Some(s));
            for k in 0..=3 {
                assert!(close(got[k], reference(&c, s, t, k), 1e-11), "s={s} t={t} k={k}");
            }
        }
    }
}

#[test]
fn periodic_wraps_parameters() {
    let poles: Vec<[f64; 3]> = vec![
        [1.0, 0.0, 0.0],
        [0.3, 1.0, 0.5],
        [-0.8, 0.6, 0.0],
        [-0.8, -0.6, -0.5],
        [0.3, -1.0, 0.0],
    ];
    let n = poles.len();
    let p = 3;
    let flat: Vec<f64> = (0..n + 2 * p + 1).map(|i| i as f64 - p as f64).collect();
    let c = BSpline { degree: p, poles: &poles, weights: None, flat: &flat, periodic: true };
    for &t in &[0.25, 1.5, 3.75, 4.5] {
        let base = bspline_derivatives(&c, t, 4, None);
        let s = span_of(&c, t);
        for k in 0..=4 {
            assert!(close(base[k], reference(&c, s, t, k), 1e-12));
        }
        for shift in [-10.0, -5.0, 5.0, 15.0] {
            let moved = bspline_derivatives(&c, t + shift, 4, None);
            assert_eq!(moved, base, "t={t} shift={shift}");
        }
    }
    // Closed: the end of the period meets the start.
    let start = bspline_derivatives(&c, 0.0, 3, None);
    let end = bspline_derivatives(&c, 5.0, 3, None);
    for k in 0..=2 {
        assert!(close(end[k], start[k], 1e-12));
    }
}

#[test]
fn degree_one_and_high_degree() {
    let flat1 = [0.0, 0.0, 1.0, 2.0, 2.0];
    let poles1 = [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [3.0, 0.0, 1.0]];
    let c1 = BSpline { degree: 1, poles: &poles1, weights: None, flat: &flat1, periodic: false };
    let r = bspline_derivatives(&c1, 1.5, 3, None);
    assert!(close(r[0], [2.0, 0.5, 0.5], 1e-15));
    assert!(close(r[1], [2.0, -1.0, 1.0], 1e-15));
    assert_eq!(r[2], [0.0; 3]);

    // Degree 7 Bézier.
    let poles: Vec<[f64; 3]> = (0..8).map(|i| [(i as f64).sin(), (i as f64 * 0.7).cos(), i as f64]).collect();
    let flat: Vec<f64> = [0.0; 8].iter().chain([1.0; 8].iter()).copied().collect();
    let c = BSpline { degree: 7, poles: &poles, weights: None, flat: &flat, periodic: false };
    for &t in &[0.0, 0.33, 0.5, 1.0, 1.2] {
        let got = bspline_derivatives(&c, t, 9, None);
        for k in 0..=7 {
            let want = reference(&c, 7, t, k);
            let scale = 1.0 + (1..=k).map(|j| j as f64 * 8.0).product::<f64>();
            assert!(close(got[k], want, 1e-13 * scale), "t={t} k={k}");
        }
        assert_eq!(got[8], [0.0; 3]);
        assert_eq!(got[9], [0.0; 3]);
    }
}

fn circle_arc() -> (Vec<[f64; 3]>, Vec<f64>, Vec<f64>) {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    (
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        vec![1.0, h, 1.0],
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
    )
}

#[test]
fn rational_circle_arc_all_orders() {
    let (poles, weights, flat) = circle_arc();
    let c = BSpline { degree: 2, poles: &poles, weights: Some(&weights), flat: &flat, periodic: false };
    let order = 7;
    for &t in &[0.0, 0.2, 0.5, 0.8, 1.0, 1.3, -0.2] {
        let d = bspline_derivatives(&c, t, order, None);
        // On the unit circle.
        let r2: f64 = d[0].iter().map(|x| x * x).sum();
        assert!((r2 - 1.0).abs() < 1e-14, "t={t}");
        // d^k/dt^k (C·C) = sum binom(k,i) C^(i)·C^(k-i) = 0 for every k ≥ 1, also above
        // the degree (the rational derivatives do not vanish there).
        for k in 1..=order {
            let mut sum = 0.0;
            let mut size = 0.0;
            let mut b = 1.0;
            for i in 0..=k {
                if i > 0 {
                    b = b * (k - i + 1) as f64 / i as f64;
                }
                let term = b * (0..3).map(|a| d[i][a] * d[k - i][a]).sum::<f64>();
                sum += term;
                size += term.abs();
            }
            assert!(sum.abs() <= 1e-12 * size.max(1.0), "t={t} k={k} sum={sum} size={size}");
        }
        assert!(d[3] != [0.0; 3]);
    }
    // First derivative against finite differences.
    let h = 1e-6;
    let t = 0.4;
    let d = bspline_derivatives(&c, t, 2, None);
    let p = bspline_derivatives(&c, t + h, 1, None);
    let m = bspline_derivatives(&c, t - h, 1, None);
    for a in 0..3 {
        assert!(((p[0][a] - m[0][a]) / (2.0 * h) - d[1][a]).abs() < 1e-7);
        assert!(((p[1][a] - m[1][a]) / (2.0 * h) - d[2][a]).abs() < 1e-6);
    }
}

fn bits(v: &[[f64; 3]]) -> Vec<u64> {
    v.iter().flat_map(|p| p.iter().map(|x| x.to_bits())).collect()
}

#[test]
fn upto3_bit_identical() {
    let flat = [0.0, 0.0, 0.0, 0.0, 0.5, 1.25, 2.0, 3.0, 3.0, 3.0, 3.0];
    let c = BSpline { degree: 3, poles: &POLES7, weights: None, flat: &flat, periodic: false };
    let (cp, cw, cf) = circle_arc();
    let circle = BSpline { degree: 2, poles: &cp, weights: Some(&cw), flat: &cf, periodic: false };
    let ppoles: Vec<[f64; 3]> = (0..5).map(|i| [(i as f64).cos(), (i as f64).sin(), 0.1 * i as f64]).collect();
    let pflat: Vec<f64> = (0..12).map(|i| i as f64 * 0.75 - 2.25).collect();
    let periodic = BSpline { degree: 3, poles: &ppoles, weights: None, flat: &pflat, periodic: true };
    for curve in [&c, &circle, &periodic] {
        for &t in &[-0.7, 0.0, 0.31, 0.5, 1.0, 2.9, 3.0, 4.2, 11.3] {
            for order in 0..=3 {
                let q1 = bspline_derivatives(curve, t, order, None);
                let stack = bspline_derivatives_upto3::<8>(curve, t, order);
                let heap = bspline_derivatives_upto3::<2>(curve, t, order);
                assert_eq!(bits(&stack[..=order]), bits(&q1));
                assert_eq!(bits(&heap[..=order]), bits(&q1));
                for k in order + 1..4 {
                    assert_eq!(stack[k], [0.0; 3]);
                    assert_eq!(heap[k], [0.0; 3]);
                }
            }
        }
    }
}
