
use super::*;

/// Reproducible numbers: a Weyl sequence, its bits mixed by multiplications and shifts.
struct Dice(u64);

impl Dice {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut x = self.0;
        x = (x ^ (x >> 32)).wrapping_mul(0xD6E8_FEB8_6659_FD93);
        x = (x ^ (x >> 32)).wrapping_mul(0xD6E8_FEB8_6659_FD93);
        x ^ (x >> 32)
    }
    fn within(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn point(&mut self, size: f64) -> P3 {
        [self.within(-size, size), self.within(-size, size), self.within(-size, size)]
    }
}

fn close(a: P3, b: P3, tolerance: f64) -> bool {
    (0..3).all(|i| (a[i] - b[i]).abs() <= tolerance)
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

// ------------------------------------------------------------------------------------ D1

fn factorial(n: usize) -> f64 {
    (1..=n).map(|i| i as f64).product()
}

/// The polynomial with the derivatives `h` at the origin.
fn taylor<const N: usize>(h: &[Vec<[f64; N]>], total: usize, u: f64, v: f64) -> [f64; N] {
    let mut sum = [0.0; N];
    for k in 0..=total {
        for l in 0..=total - k {
            let f = u.powi(k as i32) * v.powi(l as i32) / (factorial(k) * factorial(l));
            for i in 0..N {
                sum[i] += f * h[k][l][i];
            }
        }
    }
    sum
}

#[test]
fn rational_against_differences() {
    let mut dice = Dice(3);
    for _ in 0..200 {
        let total = 4;
        let mut h = vec![vec![[0.0; 4]; total + 1]; total + 1];
        for x in h.iter_mut().flatten().flatten() {
            *x = dice.within(-1.0, 1.0);
        }
        h[0][0][3] = dice.within(1.0, 2.0);
        let s = |u: f64, v: f64| {
            let a = taylor(&h, total, u, v);
            [a[0] / a[3], a[1] / a[3], a[2] / a[3]]
        };
        let out = rational_derivatives(&h, total);
        assert!(out.len() == total + 1 && out.iter().all(|r| r.len() == total + 1));
        let t = 1e-4;
        for i in 0..3 {
            let du = (s(t, 0.0)[i] - s(-t, 0.0)[i]) / (2.0 * t);
            let dv = (s(0.0, t)[i] - s(0.0, -t)[i]) / (2.0 * t);
            let duu = (s(t, 0.0)[i] - 2.0 * s(0.0, 0.0)[i] + s(-t, 0.0)[i]) / (t * t);
            let duv = (s(t, t)[i] - s(t, -t)[i] - s(-t, t)[i] + s(-t, -t)[i]) / (4.0 * t * t);
            assert!((out[0][0][i] - s(0.0, 0.0)[i]).abs() < 1e-14);
            assert!((out[1][0][i] - du).abs() < 1e-5);
            assert!((out[0][1][i] - dv).abs() < 1e-5);
            assert!((out[2][0][i] - duu).abs() < 1e-4);
            assert!((out[1][1][i] - duv).abs() < 1e-4);
        }
        // All orders: the Taylor polynomial approximates the quotient to order total + 1.
        let (u, v) = (0.004, -0.003);
        assert!(close(taylor(&out, total, u, v), s(u, v), 1e-8));
        for k in 0..=total {
            for l in 0..=total {
                assert!(k + l <= total || out[k][l] == [0.0; 3]);
            }
        }
    }
}

// ------------------------------------------------------------------------------------ D2

struct Surface {
    knots: [Vec<f64>; 2],
    degrees: [usize; 2],
    poles: Vec<Vec<P3>>,
    weights: Option<Vec<Vec<f64>>>,
}

impl Surface {
    fn random(dice: &mut Dice, rational: bool) -> Surface {
        let mut knots = [Vec::new(), Vec::new()];
        let mut degrees = [0; 2];
        let mut counts = [0; 2];
        for i in 0..2 {
            let p = 1 + dice.below(4) as usize;
            // Inner knots 1, 2, 3, some repeated.
            let mut t = vec![0.0; p + 1];
            for inner in 1..4 {
                let times = 1 + dice.below(p as u64) as usize;
                t.extend(vec![inner as f64; times]);
            }
            t.extend(vec![4.0; p + 1]);
            if dice.below(3) == 0 {
                // Not clamped.
                let n = t.len();
                for j in 0..p {
                    t[j] = j as f64 - p as f64;
                    t[n - 1 - j] = 4.0 + (p - j) as f64;
                }
            }
            degrees[i] = p;
            counts[i] = t.len() - p - 1;
            knots[i] = t;
        }
        let poles = (0..counts[0]).map(|_| (0..counts[1]).map(|_| dice.point(2.0)).collect()).collect();
        let weights = rational.then(|| (0..counts[0]).map(|_| (0..counts[1]).map(|_| dice.within(0.8, 1.6)).collect()).collect());
        Surface { knots, degrees, poles, weights }
    }

    fn at(&self, u: f64, v: f64, ku: usize, kv: usize, total: usize) -> Vec<Vec<P3>> {
        let [pu, pv] = self.degrees;
        surface_derivatives(&self.knots[0], &self.knots[1], pu, pv, &self.poles, self.weights.as_deref(), u, v, ku, kv, total)
    }

    /// The point from the definition of the basis functions, inside the range.
    fn point(&self, u: f64, v: f64) -> P3 {
        let mut sum = [0.0; 4];
        for (i, row) in self.poles.iter().enumerate() {
            for (j, p) in row.iter().enumerate() {
                let w = self.weights.as_ref().map_or(1.0, |w| w[i][j]);
                let n = w * by_definition(&self.knots[0], i, self.degrees[0], u) * by_definition(&self.knots[1], j, self.degrees[1], v);
                for a in 0..3 {
                    sum[a] += n * p[a];
                }
                sum[3] += n;
            }
        }
        [sum[0] / sum[3], sum[1] / sum[3], sum[2] / sum[3]]
    }
}

fn by_definition(t: &[f64], i: usize, p: usize, u: f64) -> f64 {
    if p == 0 {
        return if t[i] <= u && u < t[i + 1] { 1.0 } else { 0.0 };
    }
    let mut n = 0.0;
    if t[i + p] > t[i] {
        n += (u - t[i]) / (t[i + p] - t[i]) * by_definition(t, i, p - 1, u);
    }
    if t[i + p + 1] > t[i + 1] {
        n += (t[i + p + 1] - u) / (t[i + p + 1] - t[i + 1]) * by_definition(t, i + 1, p - 1, u);
    }
    n
}

#[test]
fn surface_against_definition_and_differences() {
    let mut dice = Dice(4);
    for round in 0..300 {
        let s = Surface::random(&mut dice, round % 2 == 0);
        // Inside a span, away from the knots.
        let u = dice.below(4) as f64 + dice.within(0.1, 0.9);
        let v = dice.below(4) as f64 + dice.within(0.1, 0.9);
        let d = s.at(u, v, 3, 3, 6);
        assert!(close(d[0][0], s.point(u, v), 1e-12));
        let t = 1e-5;
        let (up, down) = (s.at(u + t, v, 3, 3, 6), s.at(u - t, v, 3, 3, 6));
        let (right, left) = (s.at(u, v + t, 3, 3, 6), s.at(u, v - t, 3, 3, 6));
        for k in 0..=3 {
            for l in 0..=3 {
                for i in 0..3 {
                    let size = 1.0 + d.iter().flatten().flatten().fold(0.0, |m: f64, x| m.max(x.abs()));
                    if k > 0 {
                        let x = (up[k - 1][l][i] - down[k - 1][l][i]) / (2.0 * t);
                        assert!((d[k][l][i] - x).abs() < 1e-5 * size, "{k} {l}: {} {x}", d[k][l][i]);
                    }
                    if l > 0 {
                        let x = (right[k][l - 1][i] - left[k][l - 1][i]) / (2.0 * t);
                        assert!((d[k][l][i] - x).abs() < 1e-5 * size, "{k} {l}: {} {x}", d[k][l][i]);
                    }
                }
            }
        }
    }
}

#[test]
fn surface_at_knots_uses_the_span_after() {
    let mut dice = Dice(5);
    for round in 0..200 {
        let s = Surface::random(&mut dice, round % 2 == 0);
        for knot in 0..4 {
            let u = knot as f64;
            let at = s.at(u, 1.0, 2, 2, 2);
            let after = s.at(u + 1e-9, 1.0 + 1e-9, 2, 2, 2);
            for (a, b) in at.iter().flatten().zip(after.iter().flatten()) {
                assert!(close(*a, *b, 1e-4));
            }
        }
        // The far end belongs to the last span.
        let at = s.at(4.0, 4.0, 2, 2, 2);
        let before = s.at(4.0 - 1e-9, 4.0 - 1e-9, 2, 2, 2);
        for (a, b) in at.iter().flatten().zip(before.iter().flatten()) {
            assert!(close(*a, *b, 1e-4));
        }
    }
}

#[test]
fn surface_continues_outside() {
    let mut dice = Dice(6);
    for _ in 0..200 {
        let s = Surface::random(&mut dice, false);
        for (inside, outside) in [(0.5, -0.5), (3.5, 4.5)] {
            // The polynomial's own Taylor expansion, complete at order 4 in each direction.
            let d = s.at(inside, inside, 4, 4, 8);
            let step: f64 = outside - inside;
            let mut sum = [0.0; 3];
            for k in 0..=4 {
                for l in 0..=4 {
                    let f = step.powi((k + l) as i32) / (factorial(k) * factorial(l));
                    for i in 0..3 {
                        sum[i] += f * d[k][l][i];
                    }
                }
            }
            assert!(close(sum, s.at(outside, outside, 0, 0, 0)[0][0], 1e-9));
        }
    }
}

#[test]
fn surface_orders() {
    let mut dice = Dice(7);
    for round in 0..200 {
        let rational = round % 2 == 0;
        let s = Surface::random(&mut dice, rational);
        let (u, v) = (dice.within(0.0, 4.0), dice.within(0.0, 4.0));
        let whole = s.at(u, v, 7, 7, 14);
        let [pu, pv] = s.degrees;
        for (ku, kv, total) in [(0, 0, 0), (1, 1, 1), (2, 1, 2), (7, 0, 3), (1, 6, 9), (3, 3, 0)] {
            let part = s.at(u, v, ku, kv, total);
            assert_eq!(part.len(), ku + 1);
            for (k, row) in part.iter().enumerate() {
                assert_eq!(row.len(), kv + 1);
                for (l, x) in row.iter().enumerate() {
                    if k + l > total {
                        assert_eq!(*x, [0.0; 3]);
                    } else {
                        let size = 1.0 + whole[k][l].iter().fold(0.0, |m: f64, y| m.max(y.abs()));
                        assert!(close(*x, whole[k][l], 1e-12 * size));
                    }
                }
            }
        }
        if !rational {
            for (k, row) in whole.iter().enumerate() {
                for (l, x) in row.iter().enumerate() {
                    assert!((k <= pu && l <= pv) || *x == [0.0; 3]);
                }
            }
        }
    }
}

#[test]
fn surface_of_high_degree() {
    // x = u, y = v from evenly spaced poles, with a table too large for the stack.
    let p = 24;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![1.0; p + 1]);
    let poles: Vec<Vec<P3>> = (0..=p).map(|i| (0..=p).map(|j| [i as f64 / p as f64, j as f64 / p as f64, 1.0]).collect()).collect();
    let weights = vec![vec![2.0; p + 1]; p + 1];
    for w in [None, Some(&weights[..])] {
        let d = surface_derivatives(&knots, &knots, p, p, &poles, w, 0.3, 0.6, 3, 3, 6);
        assert!(close(d[0][0], [0.3, 0.6, 1.0], 1e-12));
        assert!(close(d[1][0], [1.0, 0.0, 0.0], 1e-10));
        assert!(close(d[0][1], [0.0, 1.0, 0.0], 1e-10));
        assert!(close(d[1][1], [0.0; 3], 1e-9));
    }
}

#[test]
fn rational_quarter_cylinder() {
    let r = 0.5f64.sqrt();
    let ku = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let kv = [0.0, 0.0, 1.0, 1.0];
    let poles: Vec<Vec<P3>> = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]].iter().map(|p| vec![[p[0], p[1], 0.0], [p[0], p[1], 5.0]]).collect();
    let weights = vec![vec![1.0; 2], vec![r; 2], vec![1.0; 2]];
    for i in 0..=10 {
        let d = surface_derivatives(&ku, &kv, 2, 1, &poles, Some(&weights), i as f64 / 10.0, 0.4, 2, 1, 2);
        let (s, t, a) = (d[0][0], d[1][0], d[2][0]);
        assert!((s[0].hypot(s[1]) - 1.0).abs() < 1e-14 && (s[2] - 2.0).abs() < 1e-14);
        assert!((s[0] * t[0] + s[1] * t[1]).abs() < 1e-13);
        // (s·s)'' = 0
        assert!((s[0] * a[0] + s[1] * a[1] + t[0] * t[0] + t[1] * t[1]).abs() < 1e-12);
        assert!(close(d[0][1], [0.0, 0.0, 5.0], 1e-13));
    }
}

// ------------------------------------------------------------------------------------ E1

fn check_envelope(f: &[u32], out: &mut Vec<u32>) {
    envelope(f, out);
    let expected: Vec<u32> = (0..f.len() as i64)
        .map(|q| {
            let costs = f.iter().enumerate().filter(|(_, &h)| h != FAR);
            let least = costs.map(|(p, &h)| (q - p as i64).pow(2) as u64 + h as u64).min();
            least.map_or(FAR, |m| m.min(FAR as u64) as u32)
        })
        .collect();
    assert_eq!(*out, expected, "{f:?}");
}

#[test]
fn envelope_against_all() {
    let mut dice = Dice(8);
    // Not empty: it must be cleared.
    let mut out = vec![7; 500];
    for round in 0..4000 {
        let n = dice.below(120) as usize;
        let range = [3, 50, 5000, 1 << 32][round % 4];
        let gaps = dice.below(4);
        let f: Vec<u32> = (0..n)
            .map(|_| match dice.below(4) {
                x if x < gaps => FAR,
                _ if round % 7 == 0 => FAR - dice.below(range.min(10_000)) as u32,
                _ => dice.below(range) as u32,
            })
            .collect();
        check_envelope(&f, &mut out);
    }
}

#[test]
fn envelope_special_rows() {
    let mut out = vec![1];
    check_envelope(&[], &mut out);
    check_envelope(&[FAR; 9], &mut out);
    check_envelope(&[FAR - 1; 9], &mut out);
    check_envelope(&[FAR, FAR - 1, FAR], &mut out);
    check_envelope(&[0, FAR, FAR, FAR, 0], &mut out);
    check_envelope(&[FAR - 1, 0], &mut out);
    check_envelope(&[0, FAR - 1], &mut out);
}

#[test]
fn envelope_long_row() {
    // One site: distances beyond 65535 cells do not fit.
    let n = 1_000_000;
    let site = 400_000;
    let mut f = vec![FAR; n];
    f[site] = 0;
    let mut out = Vec::new();
    envelope(&f, &mut out);
    for (q, &d) in out.iter().enumerate() {
        let far = q.abs_diff(site) as u64;
        assert_eq!(d as u64, (far * far).min(FAR as u64));
    }
}

// --------------------------------------------------------------------------------- S2-S3

#[test]
fn planes() {
    let (p, n) = plane_from_equation(0.0, 0.0, 2.0, -6.0).unwrap();
    assert_eq!((p, n), ([0.0, 0.0, 3.0], [0.0, 0.0, 1.0]));
    let (p, n) = plane_from_equation(3.0, -4.0, 0.0, 8.0).unwrap();
    assert!(close(p, [-0.96, 1.28, 0.0], 1e-15) && close(n, [0.6, -0.8, 0.0], 1e-15));
    let (p, n) = plane_from_equation(-5.0, 1.0, 1.0, 10.0).unwrap();
    assert!(close(p, [50.0 / 27.0, -10.0 / 27.0, -10.0 / 27.0], 1e-14) && n[0] < 0.0);
    for size in [1e-299, 1e-200, 1e200, 1.7e308] {
        let (p, n) = plane_from_equation(size, size, -size, size).unwrap();
        assert!((dot(n, n) - 1.0).abs() < 1e-14 && (p[0] + 1.0 / 3.0).abs() < 1e-14);
    }
    assert!(plane_from_equation(0.0, 0.0, 0.0, 1.0).is_none());
    assert!(plane_from_equation(1e-300, 0.0, 0.0, 1.0).is_none());
    assert!(plane_from_equation(0.0, 5e-324, 0.0, 1.0).is_none());
    assert!(plane_from_equation(1.0, f64::NAN, 0.0, 1.0).is_none());
    assert!(plane_from_equation(1.0, 0.0, 0.0, f64::INFINITY).is_none());
}

