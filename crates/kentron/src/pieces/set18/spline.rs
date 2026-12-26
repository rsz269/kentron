//! What D1 and D2 share: spans, basis functions with derivatives, and the division by the
//! weight.

use super::P3;

/// Table size kept on the stack: all derivatives up to degree 7, or the first two up to
/// degree 20. Larger tables go to the heap.
pub(crate) const ROOM: usize = 64;

/// A zeroed table of `len` numbers, in `near` if it fits.
pub(crate) fn room<'a>(near: &'a mut [f64; ROOM], far: &'a mut Vec<f64>, len: usize) -> &'a mut [f64] {
    if len <= ROOM {
        &mut near[..len]
    } else {
        far.resize(len, 0.0);
        far
    }
}

/// The index `s` of the span `[knots[s], knots[s + 1]]`, not empty, whose polynomial is
/// used at `u`: the one starting at or before `u`, the end spans outside the range.
pub(crate) fn span_at(knots: &[f64], degree: usize, u: f64) -> usize {
    let end = knots.len() - degree - 1;
    let mut s = degree + knots[degree + 1..end].partition_point(|&t| t <= u);
    // Only at or beyond the ends can the span found be empty.
    while s > degree && knots[s + 1] <= knots[s] {
        s -= 1;
    }
    while s + 1 < end && knots[s + 1] <= knots[s] {
        s += 1;
    }
    s
}

/// Turns the derivatives of `A = w S` in `s` into those of `S`, for `k ≤ most[0]`,
/// `l ≤ most[1]`, `k + l ≤ total`. The derivatives of `w` are zero beyond `reach`.
///
/// By Leibniz' rule `A(m, n)` is the sum of `C(m, k) C(n, l) w(m − k, n − l) S(k, l)`. In
/// the order taken here, all other terms are gone from an entry by the time it is reached;
/// it is then `w S(k, l)`, and once divided its own terms are taken from the later entries.
pub(crate) fn divide_by_weight(s: &mut [Vec<P3>], most: [usize; 2], total: usize, reach: [usize; 2], w: impl Fn(usize, usize) -> f64) {
    let weight = w(0, 0);
    let [ku, kv] = most;
    for k in 0..=ku.min(total) {
        for l in 0..=kv.min(total - k) {
            let known = s[k][l].map(|x| x / weight);
            s[k][l] = known;
            let left = total - k - l;
            let mut choose_u = 1.0; // C(k + i, k)
            for i in 0..=reach[0].min(ku - k).min(left) {
                if i > 0 {
                    choose_u = choose_u * (k + i) as f64 / i as f64;
                }
                let mut choose_v = 1.0; // C(l + j, l)
                for j in 0..=reach[1].min(kv - l).min(left - i) {
                    if j > 0 {
                        choose_v = choose_v * (l + j) as f64 / j as f64;
                    }
                    if i + j == 0 {
                        continue;
                    }
                    let factor = choose_u * choose_v * w(i, j);
                    let later = &mut s[k + i][l + j];
                    for (x, y) in later.iter_mut().zip(known) {
                        *x -= factor * y;
                    }
                }
            }
        }
    }
}
