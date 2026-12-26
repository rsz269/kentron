use crate::pieces::set36::{offset_curve_jet, P3};
use std::f64::consts::{FRAC_PI_2, PI};

/// Derivatives 0..=m at s of the polynomial with these coefficients (constant first).
fn polynomial(coefficients: &[P3], s: f64, m: usize) -> Vec<P3> {
    let entry = |j: usize| {
        let mut sum = [0.0; 3];
        for (i, c) in coefficients.iter().enumerate().skip(j) {
            let factor = (i - j + 1..=i).map(|q| q as f64).product::<f64>() * s.powi((i - j) as i32);
            for axis in 0..3 {
                sum[axis] += factor * c[axis];
            }
        }
        sum
    };
    (0..=m).map(entry).collect()
}

fn quarter_turn(v: P3) -> P3 {
    [v[1], -v[0], 0.0]
}

fn assert_close(a: &[P3], b: &[P3], tolerance: f64) {
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(b) {
        assert!((0..3).all(|i| (x[i] - y[i]).abs() <= tolerance), "{a:?} is not {b:?}");
    }
}

fn all_nan(jet: &[P3]) -> bool {
    jet.iter().flatten().all(|x| x.is_nan())
}

const CUSP: [P3; 4] = [[0.0; 3], [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
/// CUSP at 1 − t.
const REVERSED: [P3; 4] = [[1.0, 1.0, 0.0], [-2.0, -3.0, 0.0], [1.0, 3.0, 0.0], [0.0, -1.0, 0.0]];

#[test]
fn circles_have_circles_as_offsets() {
    let (radius, distance) = (2.0, 0.5);
    let point = |r: f64, s: f64, k: usize| {
        let angle = s + k as f64 * FRAC_PI_2;
        [r * angle.cos(), r * angle.sin(), 0.0]
    };
    let circle = |s: f64, m: usize| (0..=m).map(|k| point(radius, s, k)).collect::<Vec<P3>>();
    for (first, last) in [(0.0, 2.0 * PI), (0.0, 100.0), (f64::NEG_INFINITY, f64::INFINITY)] {
        for t in [0.0, 0.3, 2.0, 6.0] {
            let jet = offset_curve_jet(&circle, first, last, distance, &quarter_turn, t, 8);
            let expected: Vec<P3> = (0..=8).map(|k| point(radius + distance, t, k)).collect();
            assert_close(&jet, &expected, 1e-10);
        }
    }
}

#[test]
fn entries_are_derivatives_of_each_other() {
    let coefficients = [[0.0, 1.0, 2.0], [1.0, 0.0, 0.5], [0.0, 1.0, 0.0], [0.3, 0.0, 1.0]];
    let basis = |s: f64, m: usize| polynomial(&coefficients, s, m);
    let jet = |t: f64| offset_curve_jet(&basis, -2.0, 2.0, 0.7, &quarter_turn, t, 5);
    let step = 1e-5;
    for t in [-1.5, -0.2, 0.0, 0.9] {
        let (low, here, high) = (jet(t - step), jet(t), jet(t + step));
        for k in 0..5 {
            for axis in 0..3 {
                let difference = (high[k][axis] - low[k][axis]) / (2.0 * step);
                let scale = 1.0 + here.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
                assert!((difference - here[k + 1][axis]).abs() < 1e-5 * scale, "t = {t}, order {k}");
            }
        }
    }
}

/// N/|N| for the cusp (t², t³) is (3t, −2)/√(4 + 9t²) = (3t/2 − 27t³/16 …, −1 + 9t²/8 …).
#[test]
fn cusp_at_the_start_and_reversed_at_the_end() {
    let d = 0.25;
    let direction = [[0.0, -1.0], [1.5, 0.0], [0.0, 2.25], [-81.0 / 8.0, 0.0]];
    let base = polynomial(&CUSP, 0.0, 3);
    let expected: Vec<P3> = (0..4).map(|k| [base[k][0] + d * direction[k][0], base[k][1] + d * direction[k][1], 0.0]).collect();
    // Backwards the normal is the opposite one, and odd derivatives change sign.
    let backwards: Vec<P3> = (0..4)
        .map(|k| {
            let sign = if k % 2 == 1 { -1.0 } else { 1.0 };
            [sign * (base[k][0] - d * direction[k][0]), sign * (base[k][1] - d * direction[k][1]), 0.0]
        })
        .collect();
    // The curve's size must not matter.
    for size in [1e-6, 1.0, 1e6] {
        let grown = |jet: &[P3]| jet.iter().map(|p| p.map(|x| x * size)).collect::<Vec<P3>>();
        let forward_basis = |s: f64, m: usize| grown(&polynomial(&CUSP, s, m));
        let reversed_basis = |s: f64, m: usize| grown(&polynomial(&REVERSED, s, m));
        let start = offset_curve_jet(&forward_basis, 0.0, 1.0, d * size, &quarter_turn, 0.0, 3);
        assert_close(&start, &grown(&expected), 1e-12 * size);
        let end = offset_curve_jet(&reversed_basis, 0.0, 1.0, d * size, &quarter_turn, 1.0, 3);
        assert_close(&end, &grown(&backwards), 1e-12 * size);
    }
}

#[test]
fn limits_are_approached() {
    let double_stop = [[0.0; 3], [0.0; 3], [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    for coefficients in [&CUSP[..], &double_stop[..]] {
        let basis = |s: f64, m: usize| polynomial(coefficients, s, m);
        let at_zero = offset_curve_jet(&basis, 0.0, 1.0, 0.3, &quarter_turn, 0.0, 2);
        let near = offset_curve_jet(&basis, 0.0, 1.0, 0.3, &quarter_turn, 1e-4, 2);
        assert_close(&at_zero, &near, 1e-2);
        // Values and first derivatives at the small parameter are close in proportion to it.
        assert_close(&at_zero[..2], &near[..2], 1e-3);
    }
}

/// N/|N| for (t³, t⁴) is (4t, −3)/√(9 + 16t²) = (4t/3 − 32t³/27 …, −1 + 8t²/9 …).
#[test]
fn zero_of_second_order() {
    let basis = |s: f64, m: usize| polynomial(&[[0.0; 3], [0.0; 3], [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], s, m);
    let expected = [[0.0, -1.0, 0.0], [4.0 / 3.0, 0.0, 0.0], [0.0, 16.0 / 9.0, 0.0], [6.0 - 64.0 / 9.0, 0.0, 0.0]];
    // The normal does not turn round here, so both sides agree.
    for (first, last) in [(0.0, 1.0), (-1.0, 0.0), (-1.0, 1.0), (f64::NEG_INFINITY, f64::INFINITY)] {
        let jet = offset_curve_jet(&basis, first, last, 1.0, &quarter_turn, 0.0, 3);
        assert_close(&jet, &expected, 1e-12);
    }
}

#[test]
fn tangent_in_the_fixed_direction() {
    // B = (t², 0, t) and N = B′ × z = (0, −2t, 0).
    let basis = |s: f64, m: usize| polynomial(&[[0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], s, m);
    let expected = |side: f64| [[0.0, -side, 0.0], [0.0, 0.0, 1.0], [2.0, 0.0, 0.0], [0.0; 3]];
    assert_close(&offset_curve_jet(&basis, 0.0, 1.0, 1.0, &quarter_turn, 0.0, 3), &expected(1.0), 1e-14);
    assert_close(&offset_curve_jet(&basis, -1.0, 0.0, 1.0, &quarter_turn, 0.0, 3), &expected(-1.0), 1e-14);
    // Inside, one of the two sides, for all entries.
    let inside = offset_curve_jet(&basis, -1.0, 1.0, 1.0, &quarter_turn, 0.0, 3);
    assert_close(&inside, &expected(-inside[0][1].signum()), 1e-14);
}

#[test]
fn a_cusp_that_is_missed_by_rounding() {
    // (t − 0.3)², (t − 0.3)³ expanded: the first derivative at 0.3 is rounding noise.
    let q = 0.3;
    let basis = |s: f64, m: usize| polynomial(&[[q * q, -q * q * q, 0.0], [-2.0 * q, 3.0 * q * q, 0.0], [1.0, -3.0 * q, 0.0], [0.0, 1.0, 0.0]], s, m);
    let jet = offset_curve_jet(&basis, q, 1.0, 1.0, &quarter_turn, q, 2);
    assert_close(&jet, &[[0.0, -1.0, 0.0], [1.5, 0.0, 0.0], [2.0, 2.25, 0.0]], 1e-9);
}

#[test]
fn no_offset() {
    let point = |s: f64, m: usize| polynomial(&[[1.0, 2.0, 3.0]], s, m);
    assert!(all_nan(&offset_curve_jet(&point, 0.0, 1.0, 1.0, &quarter_turn, 0.5, 2)));
    let vertical = |s: f64, m: usize| polynomial(&[[1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]], s, m);
    assert!(all_nan(&offset_curve_jet(&vertical, 0.0, 1.0, 1.0, &quarter_turn, 0.5, 2)));
    // Along a slanted fixed direction the cross product leaves noise only.
    let along = [0.1, 0.7, 0.3];
    let cross = |v: P3| [v[1] * along[2] - v[2] * along[1], v[2] * along[0] - v[0] * along[2], v[0] * along[1] - v[1] * along[0]];
    let slanted = |s: f64, m: usize| polynomial(&[[0.0; 3], along.map(|x| x / 3.0), along.map(|x| x * 0.7)], s, m);
    for t in [0.0, 0.37, 1.0] {
        assert!(all_nan(&offset_curve_jet(&slanted, 0.0, 1.0, 1.0, &cross, t, 2)));
    }
}

#[test]
fn high_orders_of_a_straight_line() {
    let line = |s: f64, m: usize| polynomial(&[[0.0; 3], [3.0, 4.0, 0.0]], s, m);
    let jet = offset_curve_jet(&line, 0.0, 1.0, 5.0, &quarter_turn, 0.5, 200);
    assert_close(&jet[..2], &[[5.5, -1.0, 0.0], [3.0, 4.0, 0.0]], 1e-14);
    assert_close(&jet[2..], &vec![[0.0; 3]; 199], 1e-14);
}
