use crate::pieces::set36::quadratic_roots;

fn assert_roots(found: Vec<f64>, expected: &[f64]) {
    assert_eq!(found.len(), expected.len(), "{found:?} is not {expected:?}");
    for (x, y) in found.iter().zip(expected) {
        assert!((x - y).abs() <= 4.0 * f64::EPSILON * y.abs(), "{found:?} is not {expected:?}");
    }
}

#[test]
fn whole_numbers_as_roots() {
    // All products are exact, so the roots are known.
    for a in [-3.0, 1.0, 2.0] {
        for p in -6..=6 {
            for q in p..=6 {
                let (p, q) = (p as f64, q as f64);
                let expected = if p == q { vec![p] } else { vec![p, q] };
                assert_roots(quadratic_roots(a, -a * (p + q), a * p * q), &expected);
            }
        }
    }
}

#[test]
fn degenerate_equations() {
    assert_roots(quadratic_roots(0.0, 2.0, -3.0), &[1.5]);
    assert_roots(quadratic_roots(0.0, 0.0, 1.0), &[]);
    assert_roots(quadratic_roots(0.0, 0.0, 0.0), &[]);
    assert_roots(quadratic_roots(1.0, 0.0, 1.0), &[]);
    assert_roots(quadratic_roots(5.0, 0.0, 0.0), &[0.0]);
    for bad in [f64::NAN, f64::INFINITY] {
        assert_roots(quadratic_roots(bad, 1.0, 1.0), &[]);
        assert_roots(quadratic_roots(1.0, bad, 1.0), &[]);
        assert_roots(quadratic_roots(0.0, 1.0, bad), &[]);
    }
    assert!(quadratic_roots(-1.0, 0.0, 0.0)[0].is_sign_positive());
}

#[test]
fn small_root_beside_a_large_one() {
    // x² − bx + 1 for large b: the roots are b − 1/b and 1/b + 1/b³ up to smaller terms.
    for b in [1e6, 1e9, 1e100] {
        assert_roots(quadratic_roots(1.0, -b, 1.0), &[1.0 / b + 1.0 / b / b / b, b - 1.0 / b]);
        assert_roots(quadratic_roots(1.0, b, 1.0), &[1.0 / b - b, -1.0 / b - 1.0 / b / b / b]);
    }
}

#[test]
fn coefficients_of_any_size() {
    for size in [1e-300, 1e-160, 1e160, 1e307] {
        assert_roots(quadratic_roots(size, -3.0 * size, 2.0 * size), &[1.0, 2.0]);
        assert_roots(quadratic_roots(size, 0.0, -size), &[-1.0, 1.0]);
    }
    assert_roots(quadratic_roots(1e-300, 0.0, -1e300), &[-1e300, 1e300]);
    assert_roots(quadratic_roots(1e300, 0.0, -1e-300), &[-1e-300, 1e-300]);
    assert_roots(quadratic_roots(f64::MAX, f64::MAX, -f64::MAX), &[(-1.0 - 5f64.sqrt()) / 2.0, (5f64.sqrt() - 1.0) / 2.0]);
    // The other root is −1e310.
    assert_roots(quadratic_roots(1e-310, 1.0, -1.0), &[1.0]);
    assert_roots(quadratic_roots(1e-200, 1e200, 1e200), &[-1.0]);
    assert_roots(quadratic_roots(0.0, 1e-200, 1e200), &[]);
}

#[test]
fn tangency() {
    // A line at distance h from the centre of a unit circle: t² + 2t·cos + (cos² + h² − 1) with contact at t = −cos.
    let cos: f64 = 0.6;
    for miss in [-1, 0, 1] {
        let c = cos * cos * (1.0 + miss as f64 * f64::EPSILON);
        let roots = quadratic_roots(1.0, 2.0 * cos, c);
        assert_eq!(roots.len(), 1);
        assert!((roots[0] + cos).abs() < 1e-15);
    }
    // A miss well above rounding is a miss, and a cut well above rounding gives two roots.
    assert_roots(quadratic_roots(1.0, -2.0, 1.0 + 1e-13), &[]);
    let two = quadratic_roots(1.0, -2.0, 1.0 - 1e-12);
    assert_eq!(two.len(), 2);
    assert!((two[1] - two[0] - 2e-6).abs() < 1e-9);
}

/// Close roots: with p and q = p + 2⁻²⁰, all coefficients are exact.
#[test]
fn close_roots_stay_accurate() {
    let gap = (-20f64).exp2();
    let (p, q) = (3.0, 3.0 + gap);
    assert_roots(quadratic_roots(1.0, -(p + q), p * q), &[p, q]);
}
