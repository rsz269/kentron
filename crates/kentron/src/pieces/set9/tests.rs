//! Tests with surfaces of our own.

use super::vec3::{add, along, cross, dot, len, mul, sub};
use super::*;
use std::cell::Cell;
use std::f64::consts::{PI, TAU};
use std::time::Instant;

const ALL: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);

// ---------------------------------------------------------------- closed-form surfaces

struct Plane {
    at: P3,
    /// Orthonormal.
    x: P3,
    y: P3,
    range: (f64, f64, f64, f64),
}

impl LineSurface for Plane {
    fn point(&self, uv: P2) -> P3 {
        add(self.at, add(mul(uv[0], self.x), mul(uv[1], self.y)))
    }
    fn derivatives(&self, _: P2) -> (P3, P3) {
        (self.x, self.y)
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        self.range
    }
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (None, None)
    }
    fn closed_form(&self, o: P3, d: P3) -> Option<Vec<f64>> {
        let n = cross(self.x, self.y);
        let rate = dot(n, d);
        if rate.abs() < 1e-14 * len(d) {
            return Some(vec![]);
        }
        Some(vec![dot(n, sub(self.at, o)) / rate])
    }
    fn parameters(&self, p: P3) -> Option<P2> {
        let q = sub(p, self.at);
        Some([dot(q, self.x), dot(q, self.y)])
    }
}

/// Both roots of `a w² + 2 b w + c`.
fn quadratic(a: f64, b: f64, c: f64) -> Vec<f64> {
    let disc = b * b - a * c;
    if a == 0.0 || disc < 0.0 {
        return vec![];
    }
    let q = -(b + if b < 0.0 { -disc.sqrt() } else { disc.sqrt() });
    if q == 0.0 {
        return vec![0.0];
    }
    vec![q / a, c / q]
}

struct Sphere {
    centre: P3,
    radius: f64,
    range: (f64, f64, f64, f64),
    /// Whether to admit to a closed form.
    closed: bool,
}

impl LineSurface for Sphere {
    fn point(&self, [u, v]: P2) -> P3 {
        let r = self.radius;
        add(self.centre, [r * v.cos() * u.cos(), r * v.cos() * u.sin(), r * v.sin()])
    }
    fn derivatives(&self, [u, v]: P2) -> (P3, P3) {
        let r = self.radius;
        (
            [-r * v.cos() * u.sin(), r * v.cos() * u.cos(), 0.0],
            [-r * v.sin() * u.cos(), -r * v.sin() * u.sin(), r * v.cos()],
        )
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        self.range
    }
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (Some(TAU), None)
    }
    fn closed_form(&self, o: P3, d: P3) -> Option<Vec<f64>> {
        if !self.closed {
            return None;
        }
        let q = sub(o, self.centre);
        Some(quadratic(dot(d, d), dot(q, d), dot(q, q) - self.radius * self.radius))
    }
    fn parameters(&self, p: P3) -> Option<P2> {
        let q = sub(p, self.centre);
        Some([q[1].atan2(q[0]), q[2].atan2(q[0].hypot(q[1]))])
    }
}

fn sphere(closed: bool, centre: P3) -> Sphere {
    Sphere { centre, radius: 1.0, range: (0.0, TAU, -PI / 2.0, PI / 2.0), closed }
}

struct Cylinder {
    radius: f64,
    range: (f64, f64, f64, f64),
}

impl LineSurface for Cylinder {
    fn point(&self, [u, v]: P2) -> P3 {
        [self.radius * u.cos(), self.radius * u.sin(), v]
    }
    fn derivatives(&self, [u, _]: P2) -> (P3, P3) {
        ([-self.radius * u.sin(), self.radius * u.cos(), 0.0], [0.0, 0.0, 1.0])
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        self.range
    }
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (Some(TAU), None)
    }
    fn closed_form(&self, o: P3, d: P3) -> Option<Vec<f64>> {
        let (a, b) = (d[0] * d[0] + d[1] * d[1], o[0] * d[0] + o[1] * d[1]);
        Some(quadratic(a, b, o[0] * o[0] + o[1] * o[1] - self.radius * self.radius))
    }
    fn parameters(&self, p: P3) -> Option<P2> {
        Some([p[1].atan2(p[0]), p[2]])
    }
}

// ---------------------------------------------------------------- free-form surfaces

/// A free-form surface from a function giving the point and both derivatives.
struct Free<G: Fn(f64, f64) -> [P3; 3]> {
    shape: G,
    range: (f64, f64, f64, f64),
    asked: Cell<usize>,
}

fn free<G: Fn(f64, f64) -> [P3; 3]>(range: (f64, f64, f64, f64), shape: G) -> Free<G> {
    Free { shape, range, asked: Cell::new(0) }
}

impl<G: Fn(f64, f64) -> [P3; 3]> LineSurface for Free<G> {
    fn point(&self, [u, v]: P2) -> P3 {
        self.asked.set(self.asked.get() + 1);
        (self.shape)(u, v)[0]
    }
    fn derivatives(&self, [u, v]: P2) -> (P3, P3) {
        let [_, a, b] = (self.shape)(u, v);
        (a, b)
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        self.range
    }
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (None, None)
    }
    fn closed_form(&self, _: P3, _: P3) -> Option<Vec<f64>> {
        None
    }
    fn parameters(&self, _: P3) -> Option<P2> {
        None
    }
}

const UNIT: (f64, f64, f64, f64) = (-1.0, 1.0, -1.0, 1.0);

fn saddle(u: f64, v: f64) -> [P3; 3] {
    [[u, v, u * v], [1.0, 0.0, v], [0.0, 1.0, u]]
}

fn bowl(u: f64, v: f64) -> [P3; 3] {
    [[u, v, u * u + v * v], [1.0, 0.0, 2.0 * u], [0.0, 1.0, 2.0 * v]]
}

/// A circle of radius `r` turned about the z axis at distance `big`.
fn ring(big: f64, r: f64) -> impl Fn(f64, f64) -> [P3; 3] {
    move |u, v| {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        let q = big + r * cv;
        [
            [q * cu, q * su, r * sv],
            [-q * su, q * cu, 0.0],
            [-r * sv * cu, -r * sv * su, r * cv],
        ]
    }
}

/// A bicubic patch over a 4 × 4 net, in the Bernstein basis.
fn bicubic(u: f64, v: f64) -> [P3; 3] {
    let height = [
        [0.0, 0.3, -0.2, 0.1],
        [0.2, 0.9, 0.4, 0.0],
        [-0.3, 0.5, -0.8, 0.2],
        [0.1, 0.0, 0.3, -0.1],
    ];
    let basis = |t: f64| {
        let s = 1.0 - t;
        (
            [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t],
            [
                -3.0 * s * s,
                3.0 * s * s - 6.0 * s * t,
                6.0 * s * t - 3.0 * t * t,
                3.0 * t * t,
            ],
        )
    };
    let ((bu, du), (bv, dv)) = (basis(u), basis(v));
    let mut out = [[0.0; 3]; 3];
    for i in 0..4 {
        for j in 0..4 {
            let c = [i as f64 / 3.0 + 0.05 * j as f64, j as f64 / 3.0, height[i][j]];
            out[0] = add(out[0], mul(bu[i] * bv[j], c));
            out[1] = add(out[1], mul(du[i] * bv[j], c));
            out[2] = add(out[2], mul(bu[i] * dv[j], c));
        }
    }
    out
}

// ---------------------------------------------------------------- helpers

/// Hits, checked for order, box and lying on both line and surface.
fn shoot(s: &dyn LineSurface, ready: &Prepared, o: P3, d: P3, range: (f64, f64)) -> Vec<f64> {
    let hits = line_hits(s, ready, o, d, range.0, range.1);
    let (u0, u1, v0, v1) = s.bounds();
    let mut before = f64::NEG_INFINITY;
    for h in &hits {
        assert!(h.w > before && h.w >= range.0 && h.w <= range.1, "{hits:?}");
        before = h.w;
        let (a, b) = (1.0001e-9 * (u1 - u0), 1.0001e-9 * (v1 - v0));
        assert!(h.uv[0] >= u0 - a && h.uv[0] <= u1 + a, "{hits:?}");
        assert!(h.uv[1] >= v0 - b && h.uv[1] <= v1 + b, "{hits:?}");
        let apart = len(sub(s.point(h.uv), along(o, h.w, d)));
        // 1e-9 of the size, or rounding for the surfaces at 1e6.
        let size = freeform::measure(s).unwrap().0;
        assert!(apart < (1e-9 * size).max(2e-9),"{apart:e} off: {hits:?}");
    }
    hits.iter().map(|h| h.w).collect()
}

fn hits_of(s: &dyn LineSurface, o: P3, d: P3) -> Vec<f64> {
    let ready = prepare(s).expect("ready");
    shoot(s, &ready, o, d, ALL)
}

fn same(found: &[f64], expected: &[f64], tolerance: f64) {
    let fits = found.len() == expected.len()
        && found.iter().zip(expected).all(|(a, b)| (a - b).abs() <= tolerance);
    assert!(fits, "found {found:?}, expected {expected:?}");
}

/// A fixed sequence of numbers in [0, 1).
struct Numbers(u64);

impl Numbers {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(0xd134_2543_de82_ef95).wrapping_add(0x2545_f491_4f6c_dd1d);
        (self.0 >> 40) as f64 / (1u64 << 24) as f64
    }
    fn between(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.next()
    }
    fn vector(&mut self, r: f64) -> P3 {
        [self.between(-r, r), self.between(-r, r), self.between(-r, r)]
    }
}

// ---------------------------------------------------------------- A1, A2: closed forms

#[test]
fn plane_inside_and_outside_its_box() {
    let s = Plane { at: [0.0, 0.0, 2.0], x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0], range: (0.0, 1.0, 0.0, 1.0) };
    same(&hits_of(&s, [0.5, 0.5, 0.0], [0.0, 0.0, 4.0]), &[0.5], 1e-15);
    same(&hits_of(&s, [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]), &[2.0], 1e-15);
    same(&hits_of(&s, [1.001, 0.5, 0.0], [0.0, 0.0, 1.0]), &[], 0.0);
    same(&hits_of(&s, [0.5, 0.5, 2.0], [1.0, 0.0, 0.0]), &[], 0.0);
    let ready = prepare(&s).unwrap();
    same(&shoot(&s, &ready, [0.5, 0.5, 0.0], [0.0, 0.0, 1.0], (0.0, 1.9)), &[], 0.0);
    same(&shoot(&s, &ready, [0.5, 0.5, 0.0], [0.0, 0.0, 1.0], (2.0, 3.0)), &[2.0], 0.0);
}

#[test]
fn cylinder_box_across_the_seam() {
    let around = |a: f64, b: f64| Cylinder { radius: 1.0, range: (a, b, -1.0, 1.0) };
    let (o, d) = ([-3.0, 0.0, 0.5], [1.0, 0.0, 0.0]);
    same(&hits_of(&around(0.0, TAU), o, d), &[2.0, 4.0], 1e-12);
    // u = 0 only as 2π.
    same(&hits_of(&around(1.5 * PI, 2.5 * PI), o, d), &[4.0], 1e-12);
    // u = π only as -π, and far-off turns.
    same(&hits_of(&around(-1.5 * PI, -0.5 * PI), o, d), &[2.0], 1e-12);
    same(&hits_of(&around(20.5 * PI, 21.5 * PI), o, d), &[2.0], 1e-12);
    same(&hits_of(&around(0.0, TAU), [-3.0, 0.0, 1.5], d), &[], 0.0);
}

#[test]
fn closed_sphere_far_off() {
    let c = [1e6, -1e6, 1e6];
    let s = sphere(true, c);
    same(&hits_of(&s, add(c, [-3.0, 0.0, 0.0]), [2.0, 0.0, 0.0]), &[1.0, 2.0], 1e-9);
}

// ---------------------------------------------------------------- A1, A2: free forms

#[test]
fn saddle_agrees_with_its_equation() {
    let s = free(UNIT, saddle);
    let ready = prepare(&s).unwrap();
    let mut n = Numbers(1);
    for _ in 0..3000 {
        let (o, d) = (n.vector(1.0), n.vector(1.0));
        let mut roots = quadratic(d[0] * d[1], 0.5 * (o[0] * d[1] + o[1] * d[0] - d[2]), o[0] * o[1] - o[2]);
        roots.sort_by(f64::total_cmp);
        let p = |w: f64| along(o, w, d);
        let edge = |w: f64| p(w)[0].abs().max(p(w)[1].abs()) - 1.0;
        if roots.iter().any(|w| edge(*w).abs() < 1e-7) {
            continue;
        }
        roots.retain(|w| edge(*w) < 0.0);
        same(&shoot(&s, &ready, o, d, ALL), &roots, 1e-7);
    }
}

#[test]
fn free_sphere_agrees_with_the_closed_one() {
    for c in [[0.0; 3], [1e6, 1e6, -1e6]] {
        let (s, exact) = (sphere(false, c), sphere(true, c));
        let (ready, plain) = (prepare(&s).unwrap(), prepare(&exact).unwrap());
        let tolerance = if c[0] == 0.0 { 1e-9 } else { 1e-7 };
        let mut n = Numbers(7);
        for _ in 0..2000 {
            let (o, d) = (add(c, n.vector(1.5)), n.vector(1.0));
            let expected = shoot(&exact, &plain, o, d, ALL);
            if expected.len() == 2 && (expected[1] - expected[0]) * len(d) < 1e-2 {
                continue;
            }
            let q = sub(o, c);
            let nearest = len(cross(q, d)) / len(d);
            if (nearest - 1.0).abs() < 1e-5 {
                continue;
            }
            same(&shoot(&s, &ready, o, d, ALL), &expected, tolerance / len(d));
        }
    }
}

#[test]
fn lines_through_poles_and_seam() {
    let s = sphere(false, [0.0; 3]);
    same(&hits_of(&s, [0.0, 0.0, -3.0], [0.0, 0.0, 1.0]), &[2.0, 4.0], 3e-9);
    same(&hits_of(&s, [-3.0, 0.0, 0.0], [1.0, 0.0, 0.0]), &[2.0, 4.0], 1e-9);
    // Through the north pole, shallow: chord from (0,0,1) along (1,0,-0.1).
    let w = 0.2 / 1.01;
    same(&hits_of(&s, [0.0, 0.0, 1.0], [1.0, 0.0, -0.1]), &[0.0, w], 5e-8);
}

#[test]
fn two_meetings_close_together() {
    let s = free(UNIT, bowl);
    let ready = prepare(&s).unwrap();
    for x in [2e-6, 1e-5, 1e-4, 1e-2] {
        for y in [0.0, 0.123, -0.77] {
            let o = [0.0, y, y * y + x * x];
            same(&shoot(&s, &ready, o, [1.0, 0.0, 0.0], ALL), &[-x, x], 2e-9);
        }
    }
    // Just missing, and touching (one or none).
    assert!(shoot(&s, &ready, [0.0, 0.1, 0.01 - 1e-9], [1.0, 0.0, 0.0], ALL).is_empty());
    assert!(shoot(&s, &ready, [-0.4, 0.0, 0.0], [1.0, 0.0, 0.0], ALL).len() <= 1);
}

#[test]
fn bicubic_patch_agrees_with_dense_sampling() {
    let s = free((0.0, 1.0, 0.0, 1.0), bicubic);
    let ready = prepare(&s).unwrap();
    let mut n = Numbers(3);
    for _ in 0..500 {
        // Aim at a point of the patch: it must be among the hits.
        let uv = [n.between(0.01, 0.99), n.between(0.01, 0.99)];
        let p = s.point(uv);
        let mut d = n.vector(1.0);
        d[2] *= 0.2;
        let found = shoot(&s, &ready, sub(p, d), d, ALL);
        let near = found.iter().map(|w| (w - 1.0).abs()).fold(f64::INFINITY, f64::min);
        assert!(near * len(d) < 1e-7, "missed {uv:?} along {d:?}: {found:?}");

        // The patch is a graph over (x, y), x = u + 0.15 v, y = v: count sign changes.
        let height = |w: f64| {
            let q = along(p, w, d);
            let (u, v) = (q[0] - 0.15 * q[1], q[1]);
            let inside = (0.0..=1.0).contains(&u) && (0.0..=1.0).contains(&v);
            inside.then(|| q[2] - bicubic(u, v)[0][2])
        };
        let reach = 2.0 / d[0].hypot(d[1]);
        let values: Vec<_> = (0..4001).map(|i| height(reach * (i as f64 / 2000.0 - 1.00001))).collect();
        let changes = values
            .windows(2)
            .filter(|w| matches!((w[0], w[1]), (Some(a), Some(b)) if (a > 0.0) != (b > 0.0)))
            .count();
        assert!(found.len() >= changes, "{} of {changes} found", found.len());
    }
}

#[test]
fn thin_ring() {
    let s = free((0.0, TAU, 0.0, TAU), ring(10.0, 0.01));
    let ready = prepare(&s).unwrap();
    same(&shoot(&s, &ready, [10.0, 0.0, -1.0], [0.0, 0.0, 1.0], ALL), &[0.99, 1.01], 1e-8);
    let across = [-20.0, 0.0, 0.0];
    same(&shoot(&s, &ready, across, [1.0, 0.0, 0.0], ALL), &[9.99, 10.01, 29.99, 30.01], 1e-8);
    // Grazing the outside of the tube.
    let off: f64 = 1e-7;
    let half = (2.0 * 0.01 * off - off * off).sqrt();
    let o = [10.01 - off, 0.0, 0.0];
    same(&shoot(&s, &ready, o, [0.0, 0.0, 1.0], ALL), &[-half, half], 1e-8);
    assert!(shoot(&s, &ready, [10.01 + 1e-7, 0.0, 0.0], [0.0, 0.0, 1.0], ALL).is_empty());
}

#[test]
fn sharp_ridge() {
    // Radius of curvature 1e-3 along x = 0.
    let s = free(UNIT, |u, v| {
        let h = (u * u + 1e-6).sqrt();
        [[u, v, h], [1.0, 0.0, u / h], [0.0, 1.0, 0.0]]
    });
    let ready = prepare(&s).unwrap();
    let x = 3e-6f64.sqrt();
    same(&shoot(&s, &ready, [0.0, 0.3, 2e-3], [1.0, 0.0, 0.0], ALL), &[-x, x], 1e-8);
    same(&shoot(&s, &ready, [0.0, 0.3, -1.0], [0.0, 0.0, 1.0], ALL), &[1.001], 1e-8);
}

#[test]
fn crease_and_collapsed_edge() {
    let s = free(UNIT, |u, v| {
        let c = u - 0.1;
        [[u, v, c.abs()], [1.0, 0.0, if c < 0.0 { -1.0 } else { 1.0 }], [0.0, 1.0, 0.0]]
    });
    let ready = prepare(&s).unwrap();
    same(&shoot(&s, &ready, [0.1, 0.3, -1.0], [0.0, 0.0, 1.0], ALL), &[1.0], 3e-9);
    same(&shoot(&s, &ready, [0.1, 0.3, 1e-3], [1.0, 0.0, 0.0], ALL), &[-1e-3, 1e-3], 3e-9);
    // S_v vanishes along the curved side v = 0.
    let s = free((0.0, 1.0, 0.0, 1.0), |u, v| {
        let (r, t) = (1.0 + v * v, u);
        [
            [r * t.cos(), r * t.sin(), 0.0],
            [-r * t.sin(), r * t.cos(), 0.0],
            [2.0 * v * t.cos(), 2.0 * v * t.sin(), 0.0],
        ]
    });
    let ready = prepare(&s).unwrap();
    for r in [1.0 + 1e-12, 1.0 + 1e-6, 1.5] {
        let o = [r * 0.4f64.cos(), r * 0.4f64.sin(), -1.0];
        same(&shoot(&s, &ready, o, [0.0, 0.0, 1.0], ALL), &[1.0], 3e-9);
    }
}

#[test]
fn lines_along_the_surface() {
    let s = free(UNIT, saddle);
    let ready = prepare(&s).unwrap();
    // Rulings lie in the surface: they count as touching.
    for v in [0.0, 0.25, 0.3, -0.7] {
        assert!(shoot(&s, &ready, [0.0, v, 0.0], [1.0, 0.0, v], ALL).len() <= 1);
    }
    // Nearly a ruling: one shallow crossing.
    same(&shoot(&s, &ready, [0.0, 0.3, 0.0], [1.0, 0.0, 0.3 + 1e-5], ALL), &[0.0], 1e-8);
}

#[test]
fn ranges_of_w() {
    let s = free((0.0, TAU, 0.0, TAU), ring(3.0, 1.0));
    let ready = prepare(&s).unwrap();
    let (o, d) = ([-5.0, 0.0, 0.0], [0.5, 0.0, 0.0]);
    same(&shoot(&s, &ready, o, d, ALL), &[2.0, 6.0, 14.0, 18.0], 1e-8);
    same(&shoot(&s, &ready, o, d, (3.0, f64::INFINITY)), &[6.0, 14.0, 18.0], 1e-8);
    same(&shoot(&s, &ready, o, d, (f64::NEG_INFINITY, 6.0)), &[2.0, 6.0], 1e-8);
    same(&shoot(&s, &ready, o, d, (7.0, 13.0)), &[], 0.0);
    // Extreme lengths of the direction.
    same(&shoot(&s, &ready, o, [1e-200, 0.0, 0.0], (0.0, 4e200)), &[1e200, 3e200], 1e192);
}

#[test]
fn far_off_patch() {
    let c = [1e6, 1e6, 1e6];
    let s = free(UNIT, move |u, v| {
        let [p, a, b] = bowl(u, v);
        [add(p, c), a, b]
    });
    let ready = prepare(&s).unwrap();
    let o = add(c, [0.0, 0.1, 0.01 + 1e-4]);
    same(&shoot(&s, &ready, o, [1.0, 0.0, 0.0], ALL), &[-0.01, 0.01], 1e-7);
    let o = add(c, [0.25, 0.5, -1.0]);
    same(&shoot(&s, &ready, o, [0.0, 0.0, 1.0], ALL), &[1.3125], 2e-9);
}

#[test]
fn degenerate_boxes_are_not_ready() {
    for range in [(0.0, 1e-9, 0.0, 1.0), (0.0, 1.0, 0.5, 0.5), (0.0, f64::NAN, 0.0, 1.0)] {
        assert!(prepare(&free(range, saddle)).is_err());
    }
    assert!(prepare(&free(UNIT, |_, _| [[1.0; 3], [0.0; 3], [0.0; 3]])).is_err());
}

#[test]
fn unusable_input_gives_nothing() {
    let s = free(UNIT, saddle);
    let ready = prepare(&s).unwrap();
    assert!(line_hits(&s, &ready, [0.0; 3], [0.0; 3], 0.0, 1.0).is_empty());
    assert!(line_hits(&s, &ready, [f64::NAN; 3], [1.0; 3], 0.0, 1.0).is_empty());
    assert!(line_hits(&s, &ready, [0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 2.0, 0.0).is_empty());
    // Derivatives that do not exist somewhere.
    let s = free(UNIT, |u, v| [[u, v, 0.0], [u / u, 0.0, 0.0], [0.0, 1.0, 0.0]]);
    same(&hits_of(&s, [0.4, 0.3, -1.0], [0.0, 0.0, 1.0]), &[1.0], 1e-9);
}

#[test]
fn few_evaluations_per_line() {
    let s = free((0.0, TAU, 0.0, TAU), ring(3.0, 1.0));
    let ready = prepare(&s).unwrap();
    s.asked.set(0);
    assert!(line_hits(&s, &ready, [0.0, 0.0, -9.0], [0.1, 0.0, 1.0], ALL.0, ALL.1).is_empty());
    assert_eq!(s.asked.get(), 0);
    assert_eq!(line_hits(&s, &ready, [3.1, 0.2, -9.0], [0.0, 0.0, 1.0], ALL.0, ALL.1).len(), 2);
    assert!(s.asked.get() <= 60, "{}", s.asked.get());
}

// ---------------------------------------------------------------- A3, A4

struct Face<S: LineSurface> {
    surface: S,
    ready: Result<Prepared, NotReady>,
    span: (P3, P3),
    asked: Cell<usize>,
}

impl<S: LineSurface> RayFace for Face<S> {
    fn bounds(&self) -> (P3, P3) {
        self.span
    }
    fn hits(&self, o: P3, d: P3, w_min: f64, w_max: f64) -> Result<Vec<Hit>, NotReady> {
        self.asked.set(self.asked.get() + 1);
        match &self.ready {
            Ok(ready) => Ok(line_hits(&self.surface, ready, o, d, w_min, w_max)),
            Err(e) => Err(*e),
        }
    }
    fn contains(&self, uv: P2, _: P3) -> bool {
        let (u0, u1, v0, v1) = self.surface.bounds();
        let t = 1e-6;
        uv[0] >= u0 - t && uv[0] <= u1 + t && uv[1] >= v0 - t && uv[1] <= v1 + t
    }
}

/// The square with corner `at` and sides along the unit vectors `x` and `y`.
fn square(at: P3, x: P3, y: P3, side: f64) -> Face<Plane> {
    let far = add(at, mul(side, add(x, y)));
    let surface = Plane { at, x, y, range: (0.0, side, 0.0, side) };
    Face { ready: prepare(&surface), surface, span: (at, far), asked: Cell::new(0) }
}

fn cube() -> Vec<Face<Plane>> {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let mut faces = Vec::new();
    for (a, b, n) in [(x, y, z), (y, z, x), (z, x, y)] {
        faces.push(square([0.0; 3], a, b, 1.0));
        faces.push(square(n, a, b, 1.0));
    }
    faces
}

#[test]
fn rays_at_a_cube() {
    let c = Raycaster::new(cube());
    let cast = |o: P3, d: P3| c.cast(o, d).unwrap();
    same(&cast([0.5, 0.4, -2.0], [0.0, 0.0, 7.0]), &[2.0, 3.0], 1e-12);
    // From inside, from a face, and away.
    same(&cast([0.5, 0.5, 0.5], [0.0, 1e-3, 0.0]), &[0.5], 1e-12);
    same(&cast([0.5, 0.4, 0.0], [0.0, 0.0, 1.0]), &[0.0, 1.0], 1e-12);
    same(&cast([0.5, 0.5, 1.5], [0.0, 0.0, 1.0]), &[], 0.0);
    // Through two edges, then through two corners.
    let r = 2f64.sqrt();
    same(&cast([-1.0, -1.0, 0.5], [1.0, 1.0, 0.0]), &[r, r, 2.0 * r, 2.0 * r], 1e-12);
    let r = 3f64.sqrt();
    same(&cast([-1.0; 3], [2.0; 3]), &[r, r, r, 2.0 * r, 2.0 * r, 2.0 * r], 1e-12);
}

#[test]
fn refused_rays() {
    let c = Raycaster::new(cube());
    assert_eq!(c.cast([0.0; 3], [0.0; 3]), Err(RayError::ZeroDirection));
    assert_eq!(c.cast([0.0; 3], [f64::NAN, 1.0, 0.0]), Err(RayError::ZeroDirection));
    assert_eq!(c.cast([0.0; 3], [f64::INFINITY, 1.0, 0.0]), Err(RayError::ZeroDirection));

    let mut faces = cube();
    faces[0].ready = Err(NotReady);
    let c = Raycaster::new(faces);
    // A degenerate (unready) face is skipped rather than aborting hits on the remaining faces.
    same(&c.cast([0.5, 0.5, -1.0], [0.0, 0.0, 1.0]).unwrap(), &[2.0], 1e-12);
    // A ray that does not reach the bad face is served.
    same(&c.cast([-1.0, 0.5, 0.5], [1.0, 0.0, 0.0]).unwrap(), &[1.0, 2.0], 1e-12);

    let none: Raycaster<Face<Plane>> = Raycaster::new(vec![]);
    assert_eq!(none.cast([0.0; 3], [1.0, 0.0, 0.0]), Ok(vec![]));
}

#[test]
fn free_form_face() {
    let surface = free(UNIT, saddle);
    let ready = prepare(&surface);
    let face = Face { surface, ready, span: ([-1.0; 3], [1.0; 3]), asked: Cell::new(0) };
    let c = Raycaster::new(vec![face]);
    same(&c.cast([0.5, 0.5, -1.0], [0.0, 0.0, 3.0]).unwrap(), &[1.25], 1e-9);
    // Starting on the surface.
    same(&c.cast([0.5, 0.5, 0.25], [0.0, 0.0, 3.0]).unwrap(), &[0.0], 1e-9);
}

#[test]
fn layers_find_the_same_boxes_as_asking_each() {
    let mut n = Numbers(11);
    // Counts around whole groups; boxes in space, in a plane, in a row, all in one place.
    for count in [0, 1, 7, 8, 9, 64, 65, 700] {
        for reach in [[9.0, 9.0, 9.0], [9.0, 0.0, 9.0], [0.0, 9.0, 0.0], [0.0; 3]] {
            let mut boxes = Vec::new();
            for i in 0..count {
                let c: P3 = std::array::from_fn(|k| n.between(-1.0, 1.0) * reach[k]);
                // Few large boxes among small ones.
                let half = if i % 50 == 3 { 5.0 } else { n.between(0.0, 0.5) };
                boxes.push(Bounds { lo: c.map(|x| x - half), hi: c.map(|x| x + half) });
            }
            if count == 65 {
                boxes[20] = Bounds { lo: [f64::NEG_INFINITY; 3], hi: [f64::INFINITY; 3] };
            }
            let layers = Layers::new(&boxes);
            let alone: Vec<Layers> = boxes.iter().map(|b| Layers::new(&[*b])).collect();
            for turn in 0..40 {
                let mut d = n.vector(1.0);
                if turn % 4 == 0 {
                    d = [0.0, 0.0, 1.0];
                }
                let probe = Probe::new(n.vector(9.0), mul(1.0 / len(d), d));
                let from = if turn % 2 == 0 { f64::NEG_INFINITY } else { 0.0 };
                let mut found = Vec::new();
                layers.collect(&probe, from, 12.0, &mut found);
                found.sort_unstable();
                let mut expected = Vec::new();
                for (i, one) in alone.iter().enumerate() {
                    let mut met = Vec::new();
                    one.collect(&probe, from, 12.0, &mut met);
                    if !met.is_empty() {
                        expected.push(i);
                    }
                }
                assert_eq!(found, expected);
            }
        }
    }
}

#[test]
fn many_faces() {
    let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let n = 150;
    let mut faces = Vec::new();
    for i in 0..n {
        for j in 0..n {
            faces.push(square([i as f64, j as f64, 0.0], x, y, 1.0));
        }
    }
    let clock = Instant::now();
    let c = Raycaster::new(faces);
    let built = clock.elapsed();
    assert!(built.as_secs_f64() < 1.0, "{built:?}");

    let mut numbers = Numbers(5);
    let clock = Instant::now();
    let rays = 5000;
    for _ in 0..rays {
        let (a, b) = (numbers.between(0.0, 149.0).floor(), numbers.between(0.0, 149.0).floor());
        let o = [a + 0.3, b + 0.6, -2.0];
        same(&c.cast(o, [0.0, 0.0, 1.0]).unwrap(), &[2.0], 1e-12);
    }
    let cast = clock.elapsed();
    assert!(cast.as_secs_f64() < 1.0, "{cast:?}");
    // Only the faces whose boxes are met were asked.
    let asked: usize = c.faces.iter().map(|f| f.asked.get()).sum();
    assert_eq!(asked, rays);
    // At a corner of the grid all four faces answer.
    assert_eq!(c.cast([40.0, 70.0, 1.0], [0.0, 0.0, -1.0]).unwrap(), vec![1.0; 4]);
}
