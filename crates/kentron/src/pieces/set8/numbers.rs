//! X. Numbers.

use super::{SpeedCurve, P3};

/// Slots of a row in the elimination window at unknown `k`: the unknowns `k`, `k + 1` and
/// `k + 2`, then the two last unknowns of the system, which are kept apart to the end.
const SLOTS: usize = 5;
const SECOND_LAST: usize = 3;
const LAST: usize = 4;

/// An equation, its coefficients by slot.
struct Equation {
    coefficients: [f64; SLOTS],
    right: P3,
}

/// The power of two at or below `size` (positive): dividing by it rounds nothing.
fn binade(size: f64) -> f64 {
    f64::from_bits(size.to_bits() & 0x7ff0_0000_0000_0000).max(f64::MIN_POSITIVE)
}

fn divided(v: P3, by: f64) -> P3 {
    v.map(|c| c / by)
}

/// `v − factor·w`
fn less(v: P3, factor: f64, w: P3) -> P3 {
    [v[0] - factor * w[0], v[1] - factor * w[1], v[2] - factor * w[2]]
}

/// Takes from `live` the equation with the largest coefficient in `slot`, and clears the
/// slot in the others with it. `None` where nothing but rounding is left in the slot,
/// measured against the largest coefficient the unknown ever had.
fn take_pivot(live: &mut Vec<Equation>, slot: usize, largest: &mut [f64; SLOTS], tolerance: f64) -> Option<Equation> {
    let mut best = 0;
    for (i, equation) in live.iter().enumerate() {
        if equation.coefficients[slot].abs() > live[best].coefficients[slot].abs() {
            best = i;
        }
    }
    let size = live.get(best)?.coefficients[slot].abs();
    if size.is_nan() || size <= tolerance * largest[slot] {
        return None;
    }
    let pivot = live.swap_remove(best);
    for equation in live.iter_mut() {
        let factor = equation.coefficients[slot] / pivot.coefficients[slot];
        if factor != 0.0 {
            for s in 0..SLOTS {
                equation.coefficients[s] -= factor * pivot.coefficients[s];
                largest[s] = largest[s].max(equation.coefficients[s].abs());
            }
            equation.right = less(equation.right, factor, pivot.right);
        }
        equation.coefficients[slot] = 0.0;
    }
    Some(pivot)
}

/// See [`super::solve_cyclic_tridiagonal`].
///
/// Unknown `k` occurs in equations `k − 1`, `k`, `k + 1` only (cyclically). Starting with
/// the first and the last equation as the live ones, unknown `k` is in the two live
/// equations and in equation `k + 1`, nowhere else: the best of the three is its pivot,
/// and the other two, freed of it, are the live ones for `k + 1`. They hold at most
/// unknowns `k + 1`, `k + 2` and the last two, so a row is always five numbers. In the
/// end two equations in the last two unknowns remain.
pub fn solve_cyclic_tridiagonal(below: &[f64], diagonal: &[f64], above: &[f64], rhs: Vec<P3>) -> Option<Vec<P3>> {
    let n = diagonal.len();
    if n == 0 || below.len() != n || above.len() != n || rhs.len() != n {
        return None;
    }
    let finite = |values: &[f64]| values.iter().all(|v| v.is_finite());
    if !(finite(below) && finite(diagonal) && finite(above) && rhs.iter().all(|r| finite(r))) {
        return None;
    }
    let tolerance = 4.0 * f64::EPSILON * (n as f64).sqrt();

    if n == 1 {
        let terms = [below[0], diagonal[0], above[0]];
        let top = terms.iter().fold(0.0_f64, |m, t| m.max(t.abs()));
        if top == 0.0 {
            return None;
        }
        let unit = binade(top);
        let sum: f64 = terms.iter().map(|t| t / unit).sum();
        if sum.abs() <= tolerance * (top / unit) {
            return None;
        }
        let x = divided(divided(rhs[0], unit), sum);
        return finite(&x).then(|| vec![x]);
    }

    // Equation `i`, scaled to a largest coefficient in [1, 2), in the window at `k`.
    let load = |i: usize, k: usize, largest: &mut [f64; SLOTS]| -> Option<Equation> {
        let terms = [((i + n - 1) % n, below[i]), (i, diagonal[i]), ((i + 1) % n, above[i])];
        let top = terms.iter().fold(0.0_f64, |m, t| m.max(t.1.abs()));
        if top == 0.0 {
            return None;
        }
        let unit = binade(top);
        let mut coefficients = [0.0; SLOTS];
        for (unknown, value) in terms {
            let slot = if unknown == n - 1 {
                LAST
            } else if unknown == n - 2 {
                SECOND_LAST
            } else {
                unknown - k
            };
            let scaled = value / unit;
            coefficients[slot] += scaled;
            largest[slot] = largest[slot].max(scaled.abs());
        }
        Some(Equation { coefficients, right: divided(rhs[i], unit) })
    };

    let mut largest = [0.0; SLOTS];
    let mut live = Vec::with_capacity(3);
    live.push(load(0, 0, &mut largest)?);
    live.push(load(n - 1, 0, &mut largest)?);
    let mut pivots = Vec::with_capacity(n - 2);
    for k in 0..n - 2 {
        live.push(load(k + 1, k, &mut largest)?);
        pivots.push(take_pivot(&mut live, 0, &mut largest, tolerance)?);
        for row in live.iter_mut().map(|e| &mut e.coefficients).chain([&mut largest]) {
            row[0] = row[1];
            row[1] = row[2];
            row[2] = 0.0;
        }
    }
    let second_last = take_pivot(&mut live, SECOND_LAST, &mut largest, tolerance)?;
    let last = take_pivot(&mut live, LAST, &mut largest, tolerance)?;

    let mut x = vec![[0.0; 3]; n];
    let end = divided(last.right, last.coefficients[LAST]);
    let before_end = divided(
        less(second_last.right, second_last.coefficients[LAST], end),
        second_last.coefficients[SECOND_LAST],
    );
    x[n - 1] = end;
    x[n - 2] = before_end;
    for (k, pivot) in pivots.iter().enumerate().rev() {
        let c = &pivot.coefficients;
        // Slots 1 and 2 are zero where their unknown is one of the last two.
        let mut right = less(pivot.right, c[1], x[k + 1]);
        right = less(right, c[2], x[k + 2]);
        right = less(right, c[SECOND_LAST], before_end);
        right = less(right, c[LAST], end);
        x[k] = divided(right, c[0]);
    }
    x.iter().all(|p| finite(p)).then_some(x)
}

fn length(v: P3) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}

/// See [`super::constant_speed`].
pub fn constant_speed(curve: &SpeedCurve) -> Option<f64> {
    let speed = match curve {
        SpeedCurve::Line { direction } => length(*direction),
        SpeedCurve::Circle { radius } => radius.abs(),
        SpeedCurve::Spline { degree: 1, poles, weights, range } => {
            let [from, to] = poles.as_slice() else { return None };
            match weights.as_deref() {
                None => {}
                Some([a, b]) if a == b && *a != 0.0 => {}
                Some(_) => return None,
            }
            let span = (range.1 - range.0).abs();
            if span == 0.0 || !span.is_finite() {
                return None;
            }
            length([to[0] - from[0], to[1] - from[1], to[2] - from[2]]) / span
        }
        SpeedCurve::Spline { .. } | SpeedCurve::Other => return None,
    };
    speed.is_finite().then_some(speed)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Repeatable numbers in [-1, 1).
    struct Noise(u64);

    impl Noise {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        }
        fn many(&mut self, n: usize) -> Vec<f64> {
            (0..n).map(|_| self.next()).collect()
        }
        fn points(&mut self, n: usize) -> Vec<P3> {
            (0..n).map(|_| [self.next(), self.next(), self.next()]).collect()
        }
    }

    /// Solves by clearing every column of the full matrix in all other rows.
    fn dense(below: &[f64], diagonal: &[f64], above: &[f64], rhs: &[P3]) -> Vec<P3> {
        let n = diagonal.len();
        let mut m = vec![vec![0.0; n + 3]; n];
        for i in 0..n {
            m[i][(i + n - 1) % n] += below[i];
            m[i][i] += diagonal[i];
            m[i][(i + 1) % n] += above[i];
            m[i][n..].copy_from_slice(&rhs[i]);
        }
        for c in 0..n {
            let p = (c..n).max_by(|&a, &b| m[a][c].abs().total_cmp(&m[b][c].abs())).unwrap();
            m.swap(c, p);
            let pivot = m[c].clone();
            for (r, row) in m.iter_mut().enumerate() {
                if r != c {
                    let f = row[c] / pivot[c];
                    for (v, w) in row.iter_mut().zip(&pivot) {
                        *v -= f * w;
                    }
                }
            }
        }
        (0..n).map(|i| [m[i][n] / m[i][i], m[i][n + 1] / m[i][i], m[i][n + 2] / m[i][i]]).collect()
    }

    fn worst_residual(below: &[f64], diagonal: &[f64], above: &[f64], rhs: &[P3], x: &[P3]) -> f64 {
        let n = diagonal.len();
        let mut worst = 0.0_f64;
        for i in 0..n {
            for c in 0..3 {
                let left = below[i] * x[(i + n - 1) % n][c] + diagonal[i] * x[i][c] + above[i] * x[(i + 1) % n][c];
                worst = worst.max((left - rhs[i][c]).abs());
            }
        }
        worst
    }

    #[test]
    fn size_one_adds_all_terms() {
        let x = solve_cyclic_tridiagonal(&[1.0], &[2.0], &[1.0], vec![[4.0, 8.0, -2.0]]);
        assert_eq!(x, Some(vec![[1.0, 2.0, -0.5]]));
        assert_eq!(solve_cyclic_tridiagonal(&[1.0], &[-2.0], &[1.0], vec![[1.0; 3]]), None);
        assert_eq!(solve_cyclic_tridiagonal(&[0.0], &[0.0], &[0.0], vec![[1.0; 3]]), None);
    }

    #[test]
    fn size_two_adds_the_outer_terms() {
        // [5 3; 3 6] x = rhs, for x = (1, 2, 0), (1, 0, 1)
        let x = solve_cyclic_tridiagonal(&[1.0, 2.0], &[5.0, 6.0], &[2.0, 1.0], vec![[8.0, 10.0, 3.0], [9.0, 6.0, 6.0]]).unwrap();
        for (p, q) in x.iter().zip([[1.0, 2.0, 0.0], [1.0, 0.0, 1.0]]) {
            for c in 0..3 {
                assert!((p[c] - q[c]).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn agrees_with_a_dense_solve() {
        let mut noise = Noise(7);
        for n in 1..40 {
            let (below, above) = (noise.many(n), noise.many(n));
            let diagonal: Vec<f64> = noise.many(n).iter().map(|d| d + 3.0).collect();
            let rhs = noise.points(n);
            let x = solve_cyclic_tridiagonal(&below, &diagonal, &above, rhs.clone()).unwrap();
            for (p, q) in x.iter().zip(dense(&below, &diagonal, &above, &rhs)) {
                for c in 0..3 {
                    assert!((p[c] - q[c]).abs() < 1e-12, "size {n}");
                }
            }
        }
    }

    #[test]
    fn needs_no_dominant_diagonal() {
        // A zero diagonal: x[i−1] + x[i+1] = rhs, regular for odd sizes.
        for n in [3, 5, 7, 101] {
            let ones = vec![1.0; n];
            let rhs = Noise(n as u64).points(n);
            let x = solve_cyclic_tridiagonal(&ones, &vec![0.0; n], &ones, rhs.clone()).unwrap();
            assert!(worst_residual(&ones, &vec![0.0; n], &ones, &rhs, &x) < 1e-11);
        }
    }

    #[test]
    fn large() {
        let n = 200_000;
        let (off, diagonal) = (vec![1.0; n], vec![4.0; n]);
        let rhs = Noise(3).points(n);
        let x = solve_cyclic_tridiagonal(&off, &diagonal, &off, rhs.clone()).unwrap();
        assert!(worst_residual(&off, &diagonal, &off, &rhs, &x) < 1e-14);
    }

    #[test]
    fn singular() {
        // Rows summing to zero: the constant vector is in the kernel.
        for n in [2, 3, 4, 10, 57, 1000] {
            let off = vec![-1.0; n];
            assert_eq!(solve_cyclic_tridiagonal(&off, &vec![2.0; n], &off, vec![[1.0, 0.0, 0.0]; n]), None, "size {n}");
        }
        // A zero row.
        assert_eq!(solve_cyclic_tridiagonal(&[1.0, 0.0, 1.0], &[4.0, 0.0, 4.0], &[1.0, 0.0, 1.0], vec![[1.0; 3]; 3]), None);
    }

    #[test]
    fn badly_scaled_rows_are_not_singular() {
        let x = solve_cyclic_tridiagonal(&[1e-200, 1e200, 1.0], &[4e-200, 4e200, 4.0], &[1e-200, 1e200, 1.0], vec![[6e-200; 3], [6e200; 3], [6.0; 3]]).unwrap();
        assert!(x.iter().flatten().all(|v| (v - 1.0).abs() < 1e-14));
    }

    #[test]
    fn wrong_sizes_give_none() {
        assert_eq!(solve_cyclic_tridiagonal(&[], &[], &[], vec![]), None);
        assert_eq!(solve_cyclic_tridiagonal(&[1.0], &[1.0, 2.0], &[1.0], vec![[0.0; 3]]), None);
    }

    fn segment(weights: Option<Vec<f64>>, range: (f64, f64)) -> SpeedCurve {
        SpeedCurve::Spline { degree: 1, poles: vec![[1.0, 1.0, 1.0], [4.0, 5.0, 1.0]], weights, range }
    }

    #[test]
    fn constant_speeds() {
        assert_eq!(constant_speed(&SpeedCurve::Line { direction: [0.0, 3.0, 4.0] }), Some(5.0));
        assert_eq!(constant_speed(&SpeedCurve::Circle { radius: 2.5 }), Some(2.5));
        assert_eq!(constant_speed(&segment(None, (0.0, 1.0))), Some(5.0));
        assert_eq!(constant_speed(&segment(Some(vec![0.5, 0.5]), (1.0, 3.0))), Some(2.5));
    }

    #[test]
    fn no_constant_speed() {
        assert_eq!(constant_speed(&segment(Some(vec![1.0, 2.0]), (0.0, 1.0))), None);
        assert_eq!(constant_speed(&segment(None, (2.0, 2.0))), None);
        assert_eq!(constant_speed(&SpeedCurve::Other), None);
        let straight = vec![[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        assert_eq!(constant_speed(&SpeedCurve::Spline { degree: 2, poles: straight, weights: None, range: (0.0, 1.0) }), None);
    }
}
