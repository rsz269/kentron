//! Crossings of general 2D curves with a parameter line (requirements 1–3 of round 3),
//! found from `point` and `d1` only, compared with closed forms and with an independent
//! dense-sampling search.

use crate::geometry::curve2::Curve2;
#[allow(unused_imports)]
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::Direction2;
use crate::geometry::curve2::Line2;
use crate::math::Point2;

use super::support::bezier;
use super::super::param2::{coord, crossings, lies_along, PARAM_TOL};

/// Sign changes of the coordinate minus `value` between 199 999 equal steps (an odd count,
/// so that no sample falls on a round root), each refined by bisection: a slow,
/// independent answer for curves whose crossings are well apart and clean (no touches).
fn oracle(c: &Curve2, (lo, hi): (f64, f64), axis: usize, value: f64) -> Vec<f64> {
    let n = 199_999;
    let f = |t: f64| coord(c.point(t), axis) - value;
    let mut out = Vec::new();
    let mut prev = (lo, f(lo));
    for i in 1..=n {
        let t = lo + (hi - lo) * i as f64 / n as f64;
        let cur = (t, f(t));
        if (prev.1 < 0.0 && cur.1 > 0.0) || (prev.1 > 0.0 && cur.1 < 0.0) {
            let (mut a, mut b) = (prev, cur);
            for _ in 0..100 {
                let m = 0.5 * (a.0 + b.0);
                let fm = f(m);
                if (fm < 0.0) == (a.1 < 0.0) {
                    a = (m, fm);
                } else {
                    b = (m, fm);
                }
            }
            out.push(0.5 * (a.0 + b.0));
        }
        prev = cur;
    }
    out
}

fn assert_same(found: &[f64], expected: &[f64]) {
    assert_eq!(found.len(), expected.len(), "found {:?}, expected {:?}", found, expected);
    for (x, y) in found.iter().zip(expected) {
        assert!((x - y).abs() <= PARAM_TOL, "found {:?}, expected {:?}", found, expected);
    }
}

/// x(s) = 4 (s − 1/2)² + c, y(s) = s: a parabola with its turning point at s = 1/2.
fn parabola(c: f64) -> Curve2 {
    bezier(&[(1.0 + c, 0.0), (c - 1.0, 0.5), (1.0 + c, 1.0)])
}

#[test]
fn one_crossing() {
    let c = bezier(&[(0.0, 0.0), (1.0, 3.0), (2.0, -1.0), (3.0, 2.0)]);
    let found = crossings(&c, (0.0, 1.0), 0, 1.3);
    assert_same(&found, &oracle(&c, (0.0, 1.0), 0, 1.3));
    assert_eq!(found.len(), 1);
    assert!((c.point(found[0]).x - 1.3).abs() <= 1e-12);
    // A crossing in the middle of a curve built round it.
    let c = with_roots(&[0.37], 2.0, 0.6);
    assert_same(&crossings(&c, (0.0, 1.0), 0, 0.6), &[0.37]);
    // Along the other axis too.
    let found = crossings(&c, (0.0, 1.0), 1, 0.4);
    assert_same(&found, &oracle(&c, (0.0, 1.0), 1, 0.4));
}

/// The Bézier curve with x(s) = value + scale · Π (s − root) and y(s) = s: its x poles
/// are the Bernstein coefficients of that polynomial (b_k = Σ_{i≤k} C(k,i)/C(n,i) a_i
/// from the power coefficients a_i), its y poles k/n.
fn with_roots(roots: &[f64], scale: f64, value: f64) -> Curve2 {
    // Power coefficients of Π (s − r), lowest first.
    let mut a = vec![1.0];
    for &r in roots {
        let mut next = vec![0.0; a.len() + 1];
        for (i, &c) in a.iter().enumerate() {
            next[i + 1] += c;
            next[i] -= r * c;
        }
        a = next;
    }
    let n = roots.len();
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |acc, j| acc * (n - j) as f64 / (j + 1) as f64);
    let poles: Vec<(f64, f64)> = (0..=n)
        .map(|k| {
            let b: f64 = (0..=k).map(|i| choose(k, i) / choose(n, i) * a[i]).sum();
            (value + scale * b, k as f64 / n as f64)
        })
        .collect();
    bezier(&poles)
}

#[test]
fn several_crossings_on_one_curve() {
    let roots = [0.11, 0.27, 0.46, 0.68, 0.93];
    let c = with_roots(&roots, 10.0, 0.37);
    let found = crossings(&c, (0.0, 1.0), 0, 0.37);
    assert_same(&found, &roots);
    assert_same(&found, &oracle(&c, (0.0, 1.0), 0, 0.37));
    // Part of the range: only the crossings inside it.
    assert_same(&crossings(&c, (0.2, 0.7), 0, 0.37), &roots[1..4]);
}

#[test]
fn crossings_close_to_each_other() {
    // Two crossings 1e-4 apart, the curve going 1e-8 past the line between them.
    let found = crossings(&parabola(-1e-8), (0.0, 1.0), 0, 0.0);
    assert_same(&found, &[0.5 - 5e-5, 0.5 + 5e-5]);
    // 2e-3 apart, inside a part of the range.
    let found = crossings(&parabola(-1e-6), (0.2, 0.9), 0, 0.0);
    assert_same(&found, &[0.5 - 5e-4, 0.5 + 5e-4]);
}

#[test]
fn touching_is_not_crossing() {
    // From the high side, exactly; from the low side, exactly; near misses on both sides;
    // and an excursion past the line smaller than PARAM_TOL.
    for c in [-1e-13, 0.0, 1e-7] {
        assert_eq!(crossings(&parabola(c), (0.0, 1.0), 0, 0.0), Vec::<f64>::new(), "c = {}", c);
    }
    let below = bezier(&[(-1.0, 0.0), (1.0, 0.5), (-1.0, 1.0)]);
    assert_eq!(crossings(&below, (0.0, 1.0), 0, 0.0), Vec::<f64>::new());
    assert_eq!(crossings(&below, (0.0, 1.0), 0, 1e-7), Vec::<f64>::new());
    // A crossing at 0.3 and a touch (double root) at 0.7: only the crossing.
    let c = with_roots(&[0.3, 0.7, 0.7], 10.0, 0.25);
    assert_same(&crossings(&c, (0.0, 1.0), 0, 0.25), &[0.3]);
    // Two touches and three crossings on one curve.
    let c = with_roots(&[0.1, 0.25, 0.25, 0.5, 0.75, 0.75, 0.9], 50.0, -0.4);
    assert_same(&crossings(&c, (0.0, 1.0), 0, -0.4), &[0.1, 0.5, 0.9]);
}

#[test]
fn only_crossings_inside_the_range() {
    let c = bezier(&[(0.0, 0.0), (1.0, 1.0), (2.0, 2.0)]);
    assert_eq!(crossings(&c, (0.0, 0.3), 0, 1.0), Vec::<f64>::new());
    assert_eq!(crossings(&c, (0.5, 1.0), 0, 1.0), Vec::<f64>::new());
    assert_same(&crossings(&c, (0.4, 1.0), 0, 1.0), &[0.5]);
}

#[test]
fn a_straight_bezier_agrees_with_the_line() {
    let b = bezier(&[(0.0, 0.0), (1.0, 2.0), (2.0, 4.0)]);
    let l = Curve2::Line(Line2::new(Point2::ORIGIN, Direction2::new(1.0, 2.0)));
    let len = 2.0 * 5f64.sqrt();
    let on_line = crossings(&l, (0.0, len), 0, 1.25);
    let on_bezier = crossings(&b, (0.0, 1.0), 0, 1.25);
    assert_eq!((on_line.len(), on_bezier.len()), (1, 1));
    assert!(l.point(on_line[0]).distance(b.point(on_bezier[0])) <= 1e-12);
}

#[test]
fn runs_along_for_any_kind() {
    let along = bezier(&[(0.5, 0.0), (0.5, 1.0), (0.5, 2.0)]);
    assert!(lies_along(&along, (0.0, 1.0), 0, 0.5));
    assert!(!lies_along(&along, (0.0, 1.0), 1, 0.5));
    let off = bezier(&[(0.5, 0.0), (0.5 + 1e-6, 1.0), (0.5, 2.0)]);
    assert!(!lies_along(&off, (0.0, 1.0), 0, 0.5));
    // Only the range counts: this curve leaves the line after s = 1/2.
    let partly = bezier(&[(0.5, 0.0), (0.5, 1.0), (0.5, 2.0), (2.0, 3.0)]);
    assert!(!lies_along(&partly, (0.0, 1.0), 0, 0.5));
}
