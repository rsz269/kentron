//! R1–R3 tests.

use std::cell::Cell;

use super::super::{bracketed_root, quartic, root, RealRoots};

/// Descending coefficients of lead · Π (x - r).
fn expand(lead: f64, roots: &[f64]) -> Vec<f64> {
    let mut c = vec![lead];
    for &r in roots {
        let mut next = vec![0.0; c.len() + 1];
        for (i, &v) in c.iter().enumerate() {
            next[i] += v;
            next[i + 1] -= v * r;
        }
        c = next;
    }
    c
}

fn quartic_of(c: &[f64]) -> RealRoots {
    assert_eq!(c.len(), 5);
    quartic(c[0], c[1], c[2], c[3], c[4])
}

/// Sorted comparison, each root within `tol` relative to its size (absolute near 0).
fn assert_roots(got: &RealRoots, want: &[f64], tol: f64) {
    let RealRoots::At(roots) = got else { panic!("{got:?}") };
    let mut g = roots.clone();
    g.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut w = want.to_vec();
    w.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(g.len(), w.len(), "got {g:?} want {w:?}");
    for (x, y) in g.iter().zip(&w) {
        let scale = y.abs().max(f64::MIN_POSITIVE);
        assert!((x - y).abs() <= tol * scale, "got {g:?} want {w:?}");
    }
}

#[test]
fn four_distinct_roots() {
    assert_roots(&quartic_of(&expand(1.0, &[1.0, 2.0, 3.0, 4.0])), &[1.0, 2.0, 3.0, 4.0], 4e-16);
    let r = [-2.5, -0.5, 0.75, 3.0];
    assert_roots(&quartic_of(&expand(-3.0, &r)), &r, 4e-16);
    // Inexact coefficients.
    let r = [-1.1, 0.2, 0.3, 7.7];
    assert_roots(&quartic_of(&expand(2.0, &r)), &r, 1e-13);
}

#[test]
fn double_roots() {
    let r = [1.0, 1.0, 3.0, -2.0];
    assert_roots(&quartic_of(&expand(1.0, &r)), &r, 1e-7);
    let r = [0.5, 0.5, -1.5, -1.5];
    assert_roots(&quartic_of(&expand(2.0, &r)), &r, 1e-7);
    // Inexact coefficients: (x - 0.1)^2 (x^2 + 1) still has its double root.
    let mut c = expand(1.0, &[0.1, 0.1]);
    c.extend_from_slice(&[0.0, 0.0]);
    let c = [c[0], c[1], c[2] + c[0], c[1], c[2]]; // times (x^2 + 1)
    assert_roots(&quartic(c[0], c[1], c[2], c[3], c[4]), &[0.1, 0.1], 1e-7);
}

#[test]
fn triple_and_quadruple_roots() {
    let r = [2.0, 2.0, 2.0, -1.0];
    assert_roots(&quartic_of(&expand(1.0, &r)), &r, 1e-5);
    let r = [1.5; 4];
    assert_roots(&quartic_of(&expand(1.0, &r)), &r, 1e-3);
    let r = [-0.75; 4];
    assert_roots(&quartic_of(&expand(5.0, &r)), &r, 1e-3);
}

#[test]
fn complex_pairs() {
    // (x^2 + 1)(x^2 + 2x + 5)
    assert_roots(&quartic(1.0, 2.0, 6.0, 2.0, 5.0), &[], 0.0);
    // A pair close to the real axis (1 ± 1e-3 i) times (x^2 + 1): nothing real.
    let q = [1.0, -2.0, 1.0 + 1e-6]; // x^2 - 2x + 1 + 1e-6
    let c = [q[0], q[1], q[2] + q[0], q[1], q[2]];
    assert_roots(&quartic(c[0], c[1], c[2], c[3], c[4]), &[], 0.0);
    // One real pair, one complex pair.
    let q = [1.0, -1.0, -6.0]; // (x - 3)(x + 2)
    let c = [q[0], q[1], q[2] + q[0], q[1], q[2]];
    assert_roots(&quartic(c[0], c[1], c[2], c[3], c[4]), &[-2.0, 3.0], 4e-16);
}

#[test]
fn negligible_leading_coefficient() {
    let c = expand(1.0, &[1.0, 2.0, 3.0]);
    assert_roots(&quartic(1e-20, c[0], c[1], c[2], c[3]), &[1.0, 2.0, 3.0], 1e-15);
    assert_roots(&quartic(0.0, c[0], c[1], c[2], c[3]), &[1.0, 2.0, 3.0], 1e-15);
    // Small in absolute terms only: kept. (1e-20 is not representable, so these
    // coefficients are rounded; this polynomial's roots move by up to ~ε·Σ|terms|/|p'|,
    // about 6e-14 relative, so that is the accuracy it allows.)
    let c = expand(1e-20, &[1.0, 2.0, 3.0, 4.0]);
    assert_roots(&quartic_of(&c), &[1.0, 2.0, 3.0, 4.0], 1e-13);
    // The same with an exact scale factor: exact coefficients, roots to an ulp.
    let c = expand(2f64.powi(-70), &[1.0, 2.0, 3.0, 4.0]);
    assert_roots(&quartic_of(&c), &[1.0, 2.0, 3.0, 4.0], 4e-16);
    // Negligible at the scale of the other roots, though not next to the largest
    // coefficient (the scale-invariant reading, NOTES.md): with the cubic's roots of size
    // ~2^-60, 2^-30·x⁴ is ~2^-88 of the other terms there. Its own root, near -2^30, is
    // ~2^90 times the others and is dropped with it, as 1e-20·x⁴ is above.
    let s = 2f64.powi(-60);
    let c = expand(1.0, &[s, 2.0 * s, 3.0 * s]);
    let r = quartic(2f64.powi(-30), c[0], c[1], c[2], c[3]);
    assert_roots(&r, &[s, 2.0 * s, 3.0 * s], 1e-15);
    // Conversely, all roots of size ~2^125 (largest coefficient ~2^500 next to a = 1) is
    // a genuine quartic: kept (see coefficient_scales).
    // Down to a quadratic and a linear equation.
    assert_roots(&quartic(0.0, 0.0, 1.0, -3.0, 2.0), &[1.0, 2.0], 1e-15);
    assert_roots(&quartic(0.0, 1e-300, 0.0, 2.0, -1.0), &[0.5], 1e-15);
    // A constant: no roots.
    assert_roots(&quartic(0.0, 0.0, 0.0, 0.0, 3.0), &[], 0.0);
}

#[test]
fn zero_roots() {
    assert_roots(&quartic(1.0, 0.0, -1.0, 0.0, 0.0), &[-1.0, 0.0, 0.0, 1.0], 1e-15);
    assert_roots(&quartic(2.0, 0.0, 0.0, 0.0, 0.0), &[0.0; 4], 0.0);
}

#[test]
fn coefficient_scales() {
    // Roots of size 2^-125 (~2e-38): coefficients from 1 down to ~7e-150.
    let s = 2f64.powi(-125);
    let r: Vec<f64> = [1.0, 2.0, 3.0, 4.0].iter().map(|x| x * s).collect();
    let c = expand(1.0, &r);
    assert!(c[4] < 1e-149 && c[4] > 1e-151);
    assert_roots(&quartic_of(&c), &r, 4e-16);
    // Roots of size 2^125: coefficients up to ~8e151.
    let s = 2f64.powi(125);
    let r: Vec<f64> = [-1.0, 2.0, 3.5, 4.0].iter().map(|x| x * s).collect();
    let c = expand(1.0, &r);
    assert!(c[4].abs() > 1e150);
    assert_roots(&quartic_of(&c), &r, 4e-16);
    // The whole polynomial multiplied by 1e150.
    let c: Vec<f64> = expand(1.0, &[1.0, 2.0, 3.0, 4.0]).iter().map(|x| x * 1e150).collect();
    assert_roots(&quartic_of(&c), &[1.0, 2.0, 3.0, 4.0], 1e-14);
    // Mixed: double root of size 1e-100 and simple roots near 1.
    let c = expand(1.0, &[1e-100, 1e-100, 1.0, 2.0]);
    assert_roots(&quartic_of(&c), &[1e-100, 1e-100, 1.0, 2.0], 1e-7);
}

#[test]
fn identically_zero_and_overflow() {
    assert_eq!(quartic(0.0, 0.0, 0.0, 0.0, 0.0), RealRoots::Everywhere);
    assert_eq!(quartic(-0.0, 0.0, 0.0, -0.0, 0.0), RealRoots::Everywhere);
    // Small coefficients, however small, are still a polynomial's.
    let c: Vec<f64> = expand(1.0, &[1.0, 2.0, 3.0, 4.0]).iter().map(|x| x * 1e-150).collect();
    assert_roots(&quartic_of(&c), &[1.0, 2.0, 3.0, 4.0], 1e-13);
    assert_eq!(quartic(f64::NAN, 1.0, 0.0, 0.0, 1.0), RealRoots::Overflow);
    assert_eq!(quartic(1.0, f64::INFINITY, 0.0, 0.0, 1.0), RealRoots::Overflow);
}

#[test]
fn deterministic() {
    let c = expand(1.3, &[0.1, -0.7, 2.9, 2.9000001]);
    let a = quartic_of(&c);
    let b = quartic_of(&c);
    assert_eq!(a, b);
}

// ----------------------------------------------------------------------------------------
// R2 / R3
// ----------------------------------------------------------------------------------------

fn counted<'a>(f: impl Fn(f64) -> f64 + 'a, count: &'a Cell<usize>) -> impl Fn(f64) -> Result<f64, ()> + 'a {
    move |x| {
        count.set(count.get() + 1);
        Ok(f(x))
    }
}

/// The root lies within one ulp of `x`: f changes sign across x's neighbours, or is 0.
fn tight(f: &dyn Fn(f64) -> f64, x: f64) -> bool {
    if f(x) == 0.0 {
        return true;
    }
    let below = f(x - x.abs() * f64::EPSILON - f64::MIN_POSITIVE);
    let above = f(x + x.abs() * f64::EPSILON + f64::MIN_POSITIVE);
    (below <= 0.0 && above >= 0.0) || (below >= 0.0 && above <= 0.0)
}

#[test]
fn smooth_superlinear() {
    let f = |x: f64| x.cos() - x;
    let n = Cell::new(0);
    let g = counted(f, &n);
    let r = bracketed_root::<()>(&g, 0.0, 1.0, f(0.0), f(1.0)).unwrap();
    assert!(tight(&f, r), "r={r}");
    assert!((r - 0.739_085_133_215_160_6).abs() <= 2e-16);
    assert!(n.get() <= 16, "{} evaluations", n.get());

    let f = |x: f64| x.exp() - 2.0;
    let n = Cell::new(0);
    let g = counted(f, &n);
    let r = bracketed_root::<()>(&g, -3.0, 5.0, f(-3.0), f(5.0)).unwrap();
    assert!((r - std::f64::consts::LN_2).abs() <= 2e-16);
    assert!(n.get() <= 24, "{} evaluations", n.get());
}

#[test]
fn reversed_bracket() {
    let f = |x: f64| x * x - 2.0;
    let g = |x: f64| -> Result<f64, ()> { Ok(f(x)) };
    let r = bracketed_root::<()>(&g, 2.0, 0.0, f(2.0), f(0.0)).unwrap();
    assert!((r - std::f64::consts::SQRT_2).abs() <= 3e-16);
    assert!((0.0..=2.0).contains(&r));
}

#[test]
fn kinked() {
    let third = 1.0 / 3.0;
    let f = move |x: f64| if x < third { 0.01 * (x - third) } else { 100.0 * (x - third) };
    let n = Cell::new(0);
    let g = counted(f, &n);
    let r = bracketed_root::<()>(&g, 0.0, 1.0, f(0.0), f(1.0)).unwrap();
    assert!(tight(&f, r));
    assert!(n.get() <= 120, "{} evaluations", n.get());

    // A kink at the root itself, steep on one side and flat on the other.
    let f = |x: f64| if x < 0.6 { -(0.6 - x).powi(3) } else { (x - 0.6).sqrt() };
    let n = Cell::new(0);
    let g = counted(f, &n);
    let r = bracketed_root::<()>(&g, 0.0, 1.0, f(0.0), f(1.0)).unwrap();
    assert!((r - 0.6).abs() < 1e-5);
    assert!(n.get() <= 140, "{} evaluations", n.get());
}

#[test]
fn root_at_an_end() {
    let n = Cell::new(0);
    let g = counted(|x| x - 1.0, &n);
    assert_eq!(bracketed_root::<()>(&g, 1.0, 3.0, 0.0, 2.0).unwrap(), 1.0);
    assert_eq!(bracketed_root::<()>(&g, -1.0, 1.0, -2.0, 0.0).unwrap(), 1.0);
    assert_eq!(n.get(), 0);
    assert_eq!(root(&|x| x, 0.0, 1.0), 0.0);
    assert_eq!(root(&|x| x - 1.0, -1.0, 0.0), 1.0);
}

#[test]
fn flat_at_rounding_level() {
    // x^200 underflows to 0 for x below ~0.03: f is exactly -1e-10 over a wide range next
    // to 0, so false position from that end gains nothing.
    let f = |x: f64| x.powi(200) - 1e-10;
    let n = Cell::new(0);
    let g = counted(f, &n);
    let r = bracketed_root::<()>(&g, 0.0, 1.0, f(0.0), f(1.0)).unwrap();
    assert!(tight(&f, r));
    assert!(n.get() <= 2 * 60, "{} evaluations", n.get());

    // Values quantised by rounding around the root: still closes, never leaves.
    let f = |x: f64| (1.0 + (x - 0.3) * 1e-15) - 1.0;
    let n = Cell::new(0);
    let g = counted(f, &n);
    let r = bracketed_root::<()>(&g, -1.0, 1.0, f(-1.0), f(1.0)).unwrap();
    assert!((-1.0..=1.0).contains(&r));
    assert!((r - 0.3).abs() < 0.5);
    assert!(n.get() <= 2 * 60, "{} evaluations", n.get());
}

#[test]
fn errors_are_passed_on() {
    let n = Cell::new(0);
    let g = |x: f64| -> Result<f64, String> {
        n.set(n.get() + 1);
        if n.get() == 3 {
            Err("boom".to_string())
        } else {
            Ok(x.powi(3) - 0.2)
        }
    };
    assert_eq!(bracketed_root::<String>(&g, 0.0, 1.0, -0.2, 0.8), Err("boom".to_string()));
    assert_eq!(n.get(), 3);
}

#[test]
fn halving_every_two_evaluations() {
    // Record the bracket from the evaluated points: after every two evaluations the
    // interval known to hold the root must have at least halved.
    let pts = std::cell::RefCell::new(Vec::new());
    let f = |x: f64| x.powi(200) - 1e-10;
    let g = |x: f64| -> f64 {
        pts.borrow_mut().push(x);
        f(x)
    };
    let fa = f(0.0);
    let fb = f(1.0);
    let _ = root(&g, fa, fb);
    let mut lo = 0.0f64;
    let mut hi = 1.0f64;
    let mut widths = vec![hi - lo];
    for &x in pts.borrow().iter() {
        assert!(x > lo && x < hi, "left the bracket");
        if f(x) < 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        widths.push(hi - lo);
    }
    for i in 2..widths.len() {
        // (a relative 1e-9 for the rounding of the computed widths)
        assert!(widths[i] <= 0.5 * widths[i - 2] * (1.0 + 1e-9), "{widths:?}");
    }
}

#[test]
fn r3_smooth_and_rounding_zero() {
    let f = |x: f64| (2.0 * x).sin() - 0.5;
    let n = Cell::new(0);
    let g = |x: f64| {
        n.set(n.get() + 1);
        f(x)
    };
    let r = root(&g, f(0.0), f(1.0));
    assert!((r - std::f64::consts::PI / 12.0).abs() <= 1e-15);
    assert!(n.get() <= 14, "{} evaluations", n.get());

    // Large values: done once |f| is at the rounding level of the end values.
    let f = |x: f64| 1e10 * (x - 0.25);
    let r = root(&f, f(0.0), f(1.0));
    assert!((r - 0.25).abs() <= 1e-15);
}
