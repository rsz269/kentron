use super::blossom::{blossom, flatten, P4};
use super::vector::{cross, dot, mul, norm, sub};
use super::*;

fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// A B-spline curve to measure: distinct knots with multiplicities, weights if rational.
#[derive(Clone, Debug, PartialEq)]
struct Spline {
    degree: usize,
    knots: Vec<f64>,
    multiplicities: Vec<usize>,
    poles: Vec<P3>,
    weights: Option<Vec<f64>>,
    periodic: bool,
}
use std::f64::consts::{PI, TAU};

// ----- Curves to test with ---------------------------------------------------------------

struct Straight {
    o: P3,
    d: P3,
    range: (f64, f64),
}

impl CurveView for Straight {
    fn range(&self) -> (f64, f64) {
        self.range
    }
    fn d2(&self, t: f64) -> (P3, P3, P3) {
        (add(self.o, mul(self.d, t)), self.d, [0.0; 3])
    }
}

impl Straight {
    fn new(o: P3, d: P3, lo: f64, hi: f64) -> Straight {
        Straight { o, d: mul(d, 1.0 / norm(d)), range: (lo, hi) }
    }
    fn endless(o: P3, d: P3) -> Straight {
        Straight::new(o, d, -1e100, 1e100)
    }
    fn form(&self) -> Form {
        Form::Line { origin: self.o, direction: self.d }
    }
}

/// An ellipse; a circle when `r == q`.
struct Oval {
    c: P3,
    x: P3,
    y: P3,
    r: f64,
    q: f64,
    range: (f64, f64),
}

impl CurveView for Oval {
    fn range(&self) -> (f64, f64) {
        self.range
    }
    fn d2(&self, t: f64) -> (P3, P3, P3) {
        let (s, c) = t.sin_cos();
        let mix = |a: f64, b: f64| add(mul(self.x, a * self.r), mul(self.y, b * self.q));
        (add(self.c, mix(c, s)), mix(-s, c), mix(-c, -s))
    }
}

impl Oval {
    /// About `normal`, x being across `normal` and `hint`.
    fn new(c: P3, normal: P3, hint: P3, r: f64, q: f64) -> Oval {
        let n = mul(normal, 1.0 / norm(normal));
        let x = cross(hint, n);
        let x = mul(x, 1.0 / norm(x));
        Oval { c, x, y: cross(n, x), r, q, range: (0.0, TAU) }
    }
    fn flat(c: P3, r: f64) -> Oval {
        Oval { c, x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0], r, q: r, range: (0.0, TAU) }
    }
    fn arc(mut self, lo: f64, hi: f64) -> Oval {
        self.range = (lo, hi);
        self
    }
    fn form(&self) -> Form {
        Form::Circle { center: self.c, x: self.x, y: self.y, normal: cross(self.x, self.y), radius: self.r }
    }
}

/// A spline unrolled for evaluation.
struct Eval {
    degree: usize,
    flat: Vec<f64>,
    poles: Vec<P4>,
    range: (f64, f64),
}

impl Eval {
    fn new(s: &Spline) -> Eval {
        let p = s.degree;
        let weight = |i: usize| s.weights.as_ref().map_or(1.0, |w| w[i]);
        let mut poles: Vec<P4> = s
            .poles
            .iter()
            .enumerate()
            .map(|(i, q)| [q[0] * weight(i), q[1] * weight(i), q[2] * weight(i), weight(i)])
            .collect();
        let range = (s.knots[0], *s.knots.last().unwrap());
        let mut flat = flatten(&s.knots, &s.multiplicities);
        if s.periodic {
            let n = poles.len();
            let first = s.multiplicities[0];
            flat.truncate(flat.len() - s.multiplicities.last().unwrap());
            assert_eq!(flat.len(), n);
            let period = range.1 - range.0;
            // The last copy of the first knot comes at index p.
            let at = |q: usize| {
                let k = q as i64 - p as i64 + first as i64 - 1;
                flat[k.rem_euclid(n as i64) as usize] + period * k.div_euclid(n as i64) as f64
            };
            let long: Vec<f64> = (0..n + 2 * p + 1).map(at).collect();
            flat = long;
            poles = (0..n + p).map(|i| poles[i % n]).collect();
        }
        assert_eq!(flat.len(), poles.len() + p + 1);
        Eval { degree: p, flat, poles, range }
    }

    fn homogeneous(&self, t: f64) -> [P4; 3] {
        let p = self.degree;
        let mut r = p;
        while r + 1 < self.poles.len() && self.flat[r + 1] <= t {
            r += 1;
        }
        while self.flat[r] == self.flat[r + 1] {
            r -= 1;
        }
        let (a, b) = (self.flat[r], self.flat[r + 1]);
        let mut args = vec![t; p];
        let mut value = |ends: &[f64]| {
            args.fill(t);
            args[..ends.len()].copy_from_slice(ends);
            blossom(&self.flat, &self.poles, r, &args)
        };
        let point = value(&[]);
        let (fa, fb) = (value(&[a]), value(&[b]));
        let first = [0, 1, 2, 3].map(|c| p as f64 * (fb[c] - fa[c]) / (b - a));
        let second = if p < 2 {
            [0.0; 4]
        } else {
            let (aa, ab, bb) = (value(&[a, a]), value(&[a, b]), value(&[b, b]));
            [0, 1, 2, 3].map(|c| (p * (p - 1)) as f64 * (aa[c] - 2.0 * ab[c] + bb[c]) / ((b - a) * (b - a)))
        };
        [point, first, second]
    }

    fn at(&self, t: f64) -> P3 {
        self.d2(t).0
    }
}

impl CurveView for Eval {
    fn range(&self) -> (f64, f64) {
        self.range
    }
    fn d2(&self, t: f64) -> (P3, P3, P3) {
        let [h, h1, h2] = self.homogeneous(t);
        let p = [0, 1, 2].map(|c| h[c] / h[3]);
        let d = [0, 1, 2].map(|c| (h1[c] - p[c] * h1[3]) / h[3]);
        let dd = [0, 1, 2].map(|c| (h2[c] - 2.0 * d[c] * h1[3] - p[c] * h2[3]) / h[3]);
        (p, d, dd)
    }
}

fn clamped(degree: usize, inner: &[f64], poles: &[P3]) -> Spline {
    let mut knots = vec![0.0];
    knots.extend_from_slice(inner);
    knots.push(1.0);
    let mut multiplicities = vec![1; knots.len()];
    multiplicities[0] = degree + 1;
    *multiplicities.last_mut().unwrap() = degree + 1;
    assert_eq!(poles.len(), inner.len() + degree + 1);
    Spline { degree, knots, multiplicities, poles: poles.to_vec(), weights: None, periodic: false }
}

// ----- Checks ----------------------------------------------------------------------------

#[track_caller]
fn close(p: P3, q: P3, tol: f64) {
    assert!(norm(sub(p, q)) <= tol, "{p:?} is not {q:?}");
}

#[track_caller]
fn isolated(e: Extrema) -> Vec<Extremum> {
    match e {
        Extrema::Isolated(list) => list,
        other => panic!("{other:?}"),
    }
}

#[track_caller]
fn parallel(e: Extrema, expected: f64) {
    match e {
        Extrema::Parallel { distance } => assert!((distance - expected).abs() < 1e-9, "{distance}"),
        other => panic!("{other:?}"),
    }
}

#[track_caller]
fn distances(list: &[Extremum], expected: &[f64]) {
    assert_eq!(list.len(), expected.len(), "{list:#?}");
    for (e, x) in list.iter().zip(expected) {
        assert!((e.distance - x).abs() < 1e-9, "{} is not {x}: {list:#?}", e.distance);
    }
}

/// Each result is square to both curves, in range, and listed once in order.
#[track_caller]
fn sound(a: &dyn CurveView, b: &dyn CurveView, list: &[Extremum]) {
    for e in list {
        let ((la, ha), (lb, hb)) = (a.range(), b.range());
        assert!(e.t1 >= la && e.t1 <= ha && e.t2 >= lb && e.t2 <= hb, "{e:?}");
        let (p, d, _) = a.d2(e.t1);
        let (q, f, _) = b.d2(e.t2);
        close(p, e.p1, 1e-12);
        close(q, e.p2, 1e-12);
        let gap = sub(p, q);
        assert!((norm(gap) - e.distance).abs() < 1e-12);
        assert!(dot(gap, d).abs() <= 1e-9 * norm(d), "{e:?}");
        assert!(dot(gap, f).abs() <= 1e-9 * norm(f), "{e:?}");
    }
    assert!(list.windows(2).all(|w| w[0].distance <= w[1].distance));
}

/// From a grid point to the local minimum (`sign` 1) or maximum (-1) of the distance, by
/// trying the eight neighbours at ever smaller steps. `None` when it runs into a range's end
/// or does not settle.
fn follow(a: &dyn CurveView, b: &dyn CurveView, start: [f64; 2], step: [f64; 2], sign: f64) -> Option<[f64; 2]> {
    let ((la, ha), (lb, hb)) = (a.range(), b.range());
    let value = |x: [f64; 2]| {
        let gap = sub(a.d2(x[0]).0, b.d2(x[1]).0);
        sign * dot(gap, gap)
    };
    let mut x = start;
    let mut best = value(x);
    let mut scale = 1.0;
    for _ in 0..5000 {
        let from = x;
        for (i, j) in [(-1.0, -1.0), (-1.0, 0.0), (-1.0, 1.0), (0.0, -1.0), (0.0, 1.0), (1.0, -1.0), (1.0, 0.0), (1.0, 1.0)] {
            let y = [from[0] + i * scale * step[0], from[1] + j * scale * step[1]];
            if y[0] <= la || y[0] >= ha || y[1] <= lb || y[1] >= hb {
                return None;
            }
            let v = value(y);
            if v < best {
                best = v;
                x = y;
            }
        }
        if x == from {
            scale *= 0.5;
            if scale < 1e-5 {
                return Some(x);
            }
        }
    }
    None
}

/// Every local minimum and maximum of the distance reached from a grid of parameter pairs
/// is among the results.
#[track_caller]
fn complete(a: &dyn CurveView, b: &dyn CurveView, list: &[Extremum]) {
    const N: usize = 300;
    let grid = |c: &dyn CurveView| -> Vec<(f64, P3)> {
        let (lo, hi) = c.range();
        (0..=N)
            .map(|i| {
                let t = (lo + (hi - lo) * i as f64 / N as f64).min(hi);
                (t, c.d2(t).0)
            })
            .collect()
    };
    let (ga, gb) = (grid(a), grid(b));
    let (wa, wb) = (a.range().1 - a.range().0, b.range().1 - b.range().0);
    let far = |i: usize, j: usize| norm(sub(ga[i].1, gb[j].1));
    for (i, &(si, _)) in ga.iter().enumerate().take(N).skip(1) {
        for (j, &(tj, _)) in gb.iter().enumerate().take(N).skip(1) {
            let here = far(i, j);
            let around = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1), (2, 2)].map(|(x, y)| far(i + x - 1, j + y - 1));
            let sign = if around.iter().all(|&x| x > here) {
                1.0
            } else if around.iter().all(|&x| x < here) {
                -1.0
            } else {
                continue;
            };
            let step = [wa / N as f64, wb / N as f64];
            if let Some([s, t]) = follow(a, b, [si, tj], step, sign) {
                let found = list.iter().any(|e| (e.t1 - s).abs() < 1e-3 * wa && (e.t2 - t).abs() < 1e-3 * wb);
                assert!(found, "missed near {s} {t} at {here}: {list:#?}");
            }
        }
    }
}

/// The angle by which `field` turns from x to y, halving the way until each part is small.
fn turning(field: &dyn Fn([f64; 2]) -> [f64; 2], x: [f64; 2], y: [f64; 2], depth: u32) -> f64 {
    let middle = [0.5 * (x[0] + y[0]), 0.5 * (x[1] + y[1])];
    let [f, m, g] = [field(x), field(middle), field(y)];
    let angle = |p: [f64; 2], q: [f64; 2]| (p[0] * q[1] - p[1] * q[0]).atan2(p[0] * q[0] + p[1] * q[1]);
    let (first, second) = (angle(f, m), angle(m, g));
    if depth == 0 || (depth < 38 && first.abs() < 0.5 && second.abs() < 0.5) {
        first + second
    } else {
        turning(field, x, middle, depth - 1) + turning(field, middle, y, depth - 1)
    }
}

/// An independent count, saddles included. Around any block of the parameter plane the
/// gradient of the squared distance turns once forward for each minimum or maximum inside
/// and once backward for each saddle; the results in the block must add up to the same.
#[track_caller]
fn counted(a: &dyn CurveView, b: &dyn CurveView, list: &[Extremum]) {
    const BLOCKS: usize = 16;
    let field = |x: [f64; 2]| {
        let ((p, d, _), (q, f, _)) = (a.d2(x[0]), b.d2(x[1]));
        let gap = sub(p, q);
        [dot(gap, d), -dot(gap, f)]
    };
    let ((la, ha), (lb, hb)) = (a.range(), b.range());
    let cut = |lo: f64, hi: f64, i: usize| (lo + (hi - lo) * i as f64 / BLOCKS as f64).min(hi);
    for i in 0..BLOCKS {
        for j in 0..BLOCKS {
            let (s0, s1) = (cut(la, ha, i), cut(la, ha, i + 1));
            let (t0, t1) = (cut(lb, hb, j), cut(lb, hb, j + 1));
            let corners = [[s0, t0], [s1, t0], [s1, t1], [s0, t1], [s0, t0]];
            let turns = corners.windows(2).map(|w| turning(&field, w[0], w[1], 40)).sum::<f64>() / TAU;
            let inside: i32 = list
                .iter()
                .filter(|e| e.t1 > s0 && e.t1 < s1 && e.t2 > t0 && e.t2 < t1)
                .map(|e| bend_sign(a, b, e))
                .sum();
            assert!((turns - inside as f64).abs() < 1e-6, "{turns} turns, {inside} found in {s0}..{s1} x {t0}..{t1}: {list:#?}");
        }
    }
}

/// 1 at a minimum or maximum, -1 at a saddle.
fn bend_sign(a: &dyn CurveView, b: &dyn CurveView, e: &Extremum) -> i32 {
    let ((p, d, dd), (q, f, ff)) = (a.d2(e.t1), b.d2(e.t2));
    let gap = sub(p, q);
    let det = (dot(d, d) + dot(gap, dd)) * (dot(f, f) - dot(gap, ff)) - dot(d, f).powi(2);
    if det > 0.0 {
        1
    } else {
        -1
    }
}

/// On two closed smooth curves, minima and maxima are as many as saddles.
#[track_caller]
fn balanced(a: &dyn CurveView, b: &dyn CurveView, list: &[Extremum]) {
    let sum: i32 = list.iter().map(|e| bend_sign(a, b, e)).sum();
    assert_eq!(sum, 0, "{list:#?}");
}

// ----- E1 --------------------------------------------------------------------------------

#[test]
fn line_line_skew_and_crossing() {
    let a = Straight::endless([0.0; 3], [1.0, 0.0, 0.0]);
    let b = Straight::endless([3.0, 5.0, 2.0], [0.0, 1.0, 0.0]);
    let list = isolated(curve_extrema(&a, &a.form(), &b, &b.form()));
    distances(&list, &[2.0]);
    assert!((list[0].t1 - 3.0).abs() < 1e-12 && (list[0].t2 + 5.0).abs() < 1e-12);

    let c = Straight::endless([1.0, 1.0, 0.0], [1.0, 1.0, 0.0]);
    let list = isolated(curve_extrema(&a, &a.form(), &c, &c.form()));
    distances(&list, &[0.0]);
    close(list[0].p1, [0.0; 3], 1e-12);

    // Cut off by the range; kept exactly at its end.
    let short = Straight::new([0.0; 3], [1.0, 0.0, 0.0], 0.0, 2.9);
    assert!(isolated(curve_extrema(&short, &short.form(), &b, &b.form())).is_empty());
    let just = Straight::new([0.0; 3], [1.0, 0.0, 0.0], 0.0, 3.0);
    distances(&isolated(curve_extrema(&just, &just.form(), &b, &b.form())), &[2.0]);
}

#[test]
fn line_line_parallel() {
    let a = Straight::endless([0.0; 3], [1.0, 2.0, 2.0]);
    let b = Straight::endless(add([7.0, 14.0, 14.0], [0.0, 3.0, -3.0]), [-1.0, -2.0, -2.0]);
    parallel(curve_extrema(&a, &a.form(), &b, &b.form()), 18f64.sqrt());

    let x = [1.0, 0.0, 0.0];
    let a = Straight::new([0.0; 3], x, 0.0, 1.0);
    let beside = Straight::new([0.5, 1.0, 0.0], x, 0.0, 1.0);
    parallel(curve_extrema(&a, &a.form(), &beside, &beside.form()), 1.0);
    let beyond = Straight::new([2.0, 1.0, 0.0], x, 0.0, 1.0);
    assert!(isolated(curve_extrema(&a, &a.form(), &beyond, &beyond.form())).is_empty());
    let next = Straight::new([1.0, 0.0, 0.0], x, 0.0, 1.0);
    let list = isolated(curve_extrema(&a, &a.form(), &next, &next.form()));
    distances(&list, &[0.0]);
    assert_eq!((list[0].t1, list[0].t2), (1.0, 0.0));
}

#[test]
fn line_circle_axis_and_plane() {
    let circle = Oval::flat([1.0, 2.0, 3.0], 2.0);
    let axis = Straight::endless([1.0, 2.0, -5.0], [0.0, 0.0, 1.0]);
    parallel(curve_extrema(&axis, &axis.form(), &circle, &circle.form()), 2.0);
    parallel(curve_extrema(&circle, &circle.form(), &axis, &axis.form()), 2.0);

    let unit = Oval::flat([0.0; 3], 1.0);
    let secant = Straight::endless([0.0, 0.5, 0.0], [1.0, 0.0, 0.0]);
    let list = isolated(curve_extrema(&secant, &secant.form(), &unit, &unit.form()));
    distances(&list, &[0.0, 0.0, 0.5, 1.5]);
    sound(&secant, &unit, &list);

    let tangent = Straight::endless([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let list = isolated(curve_extrema(&unit, &unit.form(), &tangent, &tangent.form()));
    distances(&list, &[0.0, 2.0]);
    assert!((list[0].t1 - PI / 2.0).abs() < 1e-12);

    let outside = Straight::endless([0.0, 3.0, 4.0], [1.0, 0.0, 0.0]);
    let list = isolated(curve_extrema(&outside, &outside.form(), &unit, &unit.form()));
    distances(&list, &[20f64.sqrt(), 32f64.sqrt()]);

    // Only the half away from the line.
    let lower = Oval::flat([0.0; 3], 1.0).arc(PI, TAU);
    let list = isolated(curve_extrema(&outside, &outside.form(), &lower, &lower.form()));
    distances(&list, &[32f64.sqrt()]);
}

#[test]
fn line_circle_askew() {
    let unit = Oval::flat([0.0; 3], 1.0);
    for (o, d) in [
        ([0.3, 0.2, 0.0], [0.2, 0.5, 1.0]),
        ([0.1, -0.7, 0.4], [1.0, 0.3, 0.2]),
        ([4.0, 1.0, 2.0], [0.1, 1.0, -0.6]),
        ([1.0, 0.0, 0.0], [0.0, 1.0, 1.0]),
        ([0.0, 0.01, 0.0], [0.01, 0.0, 1.0]),
    ] {
        let line = Straight::endless(o, d);
        let list = isolated(curve_extrema(&line, &line.form(), &unit, &unit.form()));
        assert!(list.len() == 2 || list.len() == 4, "{list:#?}");
        sound(&line, &unit, &list);
        let near = Straight::new(o, d, -10.0, 10.0);
        complete(&near, &unit, &list);
        let turned = isolated(curve_extrema(&unit, &unit.form(), &line, &line.form()));
        assert_eq!(turned.len(), list.len());
        assert_eq!(turned[0].t1, list[0].t2);
        // The same circle not known to be one, and the line neither.
        let blind = isolated(curve_extrema(&near, &Form::Other, &unit, &Form::Other));
        distances(&blind, &list.iter().map(|e| e.distance).collect::<Vec<_>>());
    }
    // Through the circle at a point.
    let line = Straight::endless([1.0, 0.0, 0.0], [0.0, 1.0, 1.0]);
    let list = isolated(curve_extrema(&line, &line.form(), &unit, &unit.form()));
    assert!(list[0].distance < 1e-12);
}

#[test]
fn circle_circle_coplanar() {
    let a = Oval::flat([0.0; 3], 1.0);
    for (x, r, expected) in [
        (3.0, 1.0, vec![1.0, 3.0, 3.0, 5.0]),
        (1.5, 1.0, vec![0.0, 0.0, 0.5, 1.5, 1.5, 3.5]),
        (2.0, 1.0, vec![0.0, 2.0, 2.0, 4.0]),
        (0.5, 0.5, vec![0.0, 1.0, 1.0, 2.0]),
        (0.25, 0.5, vec![0.25, 0.75, 1.25, 1.75]),
    ] {
        let b = Oval::flat([x, 0.0, 0.0], r);
        let list = isolated(curve_extrema(&a, &a.form(), &b, &b.form()));
        distances(&list, &expected);
        sound(&a, &b, &list);
        // The search finds the same, tangencies included.
        let blind = isolated(curve_extrema(&a, &Form::Other, &b, &Form::Other));
        distances(&blind, &expected);
        sound(&a, &b, &blind);
    }
    // Raised by 1: seen from above the same pairs.
    let b = Oval::flat([1.5, 0.0, 1.0], 1.0);
    let list = isolated(curve_extrema(&a, &a.form(), &b, &b.form()));
    distances(&list, &[1.0, 1.0, 1.25f64.sqrt(), 3.25f64.sqrt(), 3.25f64.sqrt(), 13.25f64.sqrt()]);
}

#[test]
fn circle_circle_coaxial() {
    let a = Oval::flat([0.0; 3], 3.0);
    let b = Oval::new([0.0, 0.0, 4.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0], 6.0, 6.0);
    parallel(curve_extrema(&a, &a.form(), &b, &b.form()), 5.0);
    parallel(curve_extrema(&a, &Form::Other, &b, &Form::Other), 5.0);
    parallel(curve_extrema(&a, &a.form(), &a, &a.form()), 0.0);

    // Two arcs of one circle, one going on where the other ends.
    let p = Oval::flat([0.0; 3], 1.0).arc(0.0, 1.0);
    let q = Oval::flat([0.0; 3], 1.0).arc(1.0, 2.0);
    let list = isolated(curve_extrema(&p, &p.form(), &q, &q.form()));
    distances(&list, &[0.0]);
    assert!((list[0].t1 - 1.0).abs() < 1e-12 && (list[0].t2 - 1.0).abs() < 1e-12);
}

#[test]
fn circle_circle_skew() {
    let a = Oval::flat([0.0; 3], 1.0);
    for (c, n, r) in [
        ([0.5, 0.2, 0.1], [1.0, 0.3, 0.2], 1.0),
        ([3.0, 1.0, 0.7], [0.4, -0.5, 1.0], 2.0),
        ([0.1, 0.05, 0.3], [0.1, 0.2, 1.0], 1.1),
        ([1.0, 0.0, 0.0], [0.1, 1.0, 0.0], 1.3),
    ] {
        let b = Oval::new(c, n, [0.3, 0.1, -0.7], r, r);
        let list = isolated(curve_extrema(&a, &a.form(), &b, &b.form()));
        assert!(list.len() >= 4, "{list:#?}");
        sound(&a, &b, &list);
        complete(&a, &b, &list);
        balanced(&a, &b, &list);
    }
}

#[test]
fn circle_ellipse() {
    let a = Oval::flat([0.0; 3], 1.0);
    let mut b = Oval::flat([0.0; 3], 3.0);
    b.q = 2.0;
    let list = isolated(curve_extrema(&a, &a.form(), &b, &Form::Other));
    distances(&list, &[1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0]);
    sound(&a, &b, &list);
    balanced(&a, &b, &list);

    let b = Oval::new([0.4, 0.3, 0.2], [0.2, 0.3, 1.0], [1.0, 0.0, 0.0], 2.0, 0.5);
    let list = isolated(curve_extrema(&a, &a.form(), &b, &Form::Other));
    sound(&a, &b, &list);
    complete(&a, &b, &list);
    balanced(&a, &b, &list);
}

/// Ten spans, winding.
fn winding(shift: P3, phase: f64) -> Spline {
    let inner: Vec<f64> = (1..10).map(|i| i as f64 / 10.0).collect();
    let poles: Vec<P3> = (0..13)
        .map(|i| {
            let x = i as f64;
            add(shift, [x, 1.5 * (1.3 * x + phase).sin(), 0.8 * (0.9 * x + 2.0 * phase).cos()])
        })
        .collect();
    clamped(3, &inner, &poles)
}

#[test]
fn spline_spline() {
    for (shift, phase) in [([0.0, 0.5, 0.3], 1.0), ([0.7, 4.0, 0.0], 2.5), ([-0.4, 0.0, 1.0], 0.2)] {
        let a = Eval::new(&winding([0.0; 3], 0.0));
        let b = Eval::new(&winding(shift, phase));
        let list = isolated(curve_extrema(&a, &Form::Other, &b, &Form::Other));
        println!("shift {shift:?}, phase {phase}: {} extrema", list.len());
        sound(&a, &b, &list);
        complete(&a, &b, &list);
        counted(&a, &b, &list);
        assert_eq!(list, isolated(curve_extrema(&a, &Form::Other, &b, &Form::Other)));
    }
}

#[test]
fn splines_crossing() {
    // Flat ones: every crossing of the plane curves is a pair at distance 0.
    let level = |s: Spline| Spline { poles: s.poles.iter().map(|p| [p[0], p[1], 0.0]).collect(), ..s };
    let a = Eval::new(&level(winding([0.0; 3], 0.0)));
    let b = Eval::new(&level(winding([0.0; 3], PI)));
    let list = isolated(curve_extrema(&a, &Form::Other, &b, &Form::Other));
    sound(&a, &b, &list);
    complete(&a, &b, &list);
    // They have the same x at the same parameter: count the changes of order.
    let above = |i: usize| a.at(i as f64 / 1000.0)[1] > b.at(i as f64 / 1000.0)[1];
    let changes = (2..999).filter(|&i| above(i) != above(i + 1)).count();
    let crossings = list.iter().filter(|e| e.distance < 1e-9 && e.t1 > 0.002 && e.t1 < 0.998).count();
    assert!(changes >= 3);
    assert_eq!(crossings, changes);
}

#[test]
fn splines_touching() {
    // y = x² and y = -x².
    let up = Eval::new(&clamped(2, &[], &[[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]]));
    let down = Eval::new(&clamped(2, &[], &[[-1.0, -1.0, 0.0], [0.0, 1.0, 0.0], [1.0, -1.0, 0.0]]));
    let list = isolated(curve_extrema(&up, &Form::Other, &down, &Form::Other));
    distances(&list, &[0.0]);
    assert!((list[0].t1 - 0.5).abs() < 1e-12 && (list[0].t2 - 0.5).abs() < 1e-12);

    let line = Straight::endless([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let list = isolated(curve_extrema(&up, &Form::Other, &line, &line.form()));
    distances(&list, &[0.0]);
    assert!((list[0].t1 - 0.5).abs() < 1e-12 && (list[0].t2 + 5.0).abs() < 1e-12);

    // End to end with a common tangent, and without.
    let on = Eval::new(&clamped(1, &[], &[[1.0, 1.0, 0.0], [2.0, 3.0, 0.0]]));
    let off = Eval::new(&clamped(1, &[], &[[1.0, 1.0, 0.0], [2.0, 1.0, 1.0]]));
    for next in [on, off] {
        let list = isolated(curve_extrema(&up, &Form::Other, &next, &Form::Other));
        assert!(list[0].distance < 1e-12, "{list:#?}");
        assert!((list[0].t1 - 1.0).abs() < 1e-9 && list[0].t2.abs() < 1e-9);
    }
}

#[test]
fn line_and_spline() {
    let curve = Eval::new(&winding([0.0; 3], 0.0));
    let line = Straight::endless([-100.0, 0.2, 0.1], [1.0, 0.01, 0.0]);
    let list = isolated(curve_extrema(&line, &line.form(), &curve, &Form::Other));
    sound(&line, &curve, &list);
    let near = Straight::new([-100.0, 0.2, 0.1], [1.0, 0.01, 0.0], 95.0, 118.0);
    complete(&near, &curve, &list);
    let blind = isolated(curve_extrema(&near, &Form::Other, &curve, &Form::Other));
    distances(&blind, &list.iter().map(|e| e.distance).collect::<Vec<_>>());

    // Cut off: exactly those within the range stay.
    let half = Straight::new([-100.0, 0.2, 0.1], [1.0, 0.01, 0.0], 95.0, 106.0);
    let fewer = isolated(curve_extrema(&half, &half.form(), &curve, &Form::Other));
    let kept: Vec<f64> = list.iter().filter(|e| e.t1 <= 106.0).map(|e| e.distance).collect();
    assert!(!kept.is_empty() && kept.len() < list.len());
    distances(&fewer, &kept);
}

#[test]
fn bounded_ranges() {
    let a = Oval::flat([0.0; 3], 1.0);
    let b = Oval::new([0.5, 0.2, 0.1], [1.0, 0.3, 0.2], [0.3, 0.1, -0.7], 1.0, 1.0);
    let all = isolated(curve_extrema(&a, &a.form(), &b, &b.form()));
    let c = Oval { range: (0.5, 3.5), ..Oval::flat([0.0; 3], 1.0) };
    let some = isolated(curve_extrema(&c, &c.form(), &b, &b.form()));
    let kept: Vec<f64> = all.iter().filter(|e| e.t1 > 0.5 && e.t1 < 3.5).map(|e| e.distance).collect();
    distances(&some, &kept);
}

#[test]
fn coinciding_and_straight_splines() {
    let a = Eval::new(&winding([0.0; 3], 0.0));
    parallel(curve_extrema(&a, &Form::Other, &a, &Form::Other), 0.0);
    let straight = Eval::new(&clamped(1, &[], &[[0.0, 1.0, 0.0], [4.0, 1.0, 0.0]]));
    let line = Straight::endless([0.0; 3], [1.0, 0.0, 0.0]);
    parallel(curve_extrema(&line, &line.form(), &straight, &Form::Other), 1.0);
}

/// `cargo test --release -- --ignored --nocapture`
#[test]
#[ignore]
fn timing() {
    let a = Eval::new(&winding([0.0; 3], 0.0));
    let b = Eval::new(&winding([0.0, 0.5, 0.3], 1.0));
    let start = std::time::Instant::now();
    let mut count = 0;
    for _ in 0..200 {
        count += isolated(curve_extrema(&a, &Form::Other, &b, &Form::Other)).len();
    }
    println!("E1, two ten-span cubics: {:?} each, {} extrema", start.elapsed() / 200, count / 200);
}
