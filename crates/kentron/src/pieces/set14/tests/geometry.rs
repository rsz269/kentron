use crate::pieces::set14::*;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// A small deterministic generator of numbers in [-1, 1).
struct Numbers(u64);

impl Numbers {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
    fn point(&mut self) -> P3 {
        [self.next(), self.next(), self.next()]
    }
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn mix(a: P3, b: P3, t: f64) -> P3 {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])]
}
fn distance(a: P3, b: P3) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    dot(d, d).sqrt()
}
fn unit(a: P3) -> P3 {
    let n = dot(a, a).sqrt();
    [a[0] / n, a[1] / n, a[2] / n]
}
fn neg(a: P3) -> P3 {
    [-a[0], -a[1], -a[2]]
}
#[track_caller]
fn near(a: P3, b: P3, tolerance: f64) {
    assert!(distance(a, b) <= tolerance, "{a:?} is not {b:?}");
}

// ---- segments ----

#[track_caller]
fn segment_gap(p0: P3, p1: P3, q0: P3, q1: P3) -> f64 {
    let (s, t) = closest_on_segments(p0, p1, q0, q1);
    assert!((0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t), "({s}, {t})");
    distance(mix(p0, p1, s), mix(q0, q1, t))
}

#[test]
fn crossing_segments() {
    let (s, t) = closest_on_segments([0.0; 3], [4.0, 0.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0]);
    assert!((s - 0.25).abs() < 1e-15 && (t - 0.5).abs() < 1e-15);
    let (s, t) = closest_on_segments([0.0; 3], [4.0, 0.0, 0.0], [3.0, -1.0, 2.0], [3.0, 3.0, 2.0]);
    assert!((s - 0.75).abs() < 1e-15 && (t - 0.25).abs() < 1e-15);
}

#[test]
fn parallel_segments() {
    let gap = segment_gap([0.0; 3], [2.0, 0.0, 0.0], [1.0, 1.0, 0.0], [5.0, 1.0, 0.0]);
    assert!((gap - 1.0).abs() < 1e-15);
    let gap = segment_gap([0.0; 3], [1.0, 0.0, 0.0], [4.0, 4.0, 0.0], [8.0, 4.0, 0.0]);
    assert!((gap - 5.0).abs() < 1e-15);
    let gap = segment_gap([0.0; 3], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0], [2.0, 0.0, 0.0]);
    assert!((gap - 1.0).abs() < 1e-15);
}

#[test]
fn segments_of_no_length() {
    let a = [1.0, 2.0, 3.0];
    assert_eq!(closest_on_segments(a, a, [0.0; 3], [0.0; 3]), (0.0, 0.0));
    assert_eq!(closest_on_segments(a, a, [0.0, 2.0, 3.0], [4.0, 2.0, 3.0]), (0.0, 0.25));
    assert_eq!(closest_on_segments([0.0, 2.0, 3.0], [4.0, 2.0, 3.0], a, a), (0.25, 0.0));
}

#[test]
fn segments_against_a_grid() {
    let mut n = Numbers(7);
    for round in 0..500 {
        let (p0, p1, q0) = (n.point(), n.point(), n.point());
        let mut q1 = n.point();
        if round % 3 == 0 {
            // Nearly parallel.
            let k = 10f64.powi(-(round % 17));
            for i in 0..3 {
                q1[i] = q0[i] + (p1[i] - p0[i]) + k * q1[i];
            }
        }
        let gap = segment_gap(p0, p1, q0, q1);
        for i in 0..=40 {
            for j in 0..=40 {
                let d = distance(mix(p0, p1, i as f64 / 40.0), mix(q0, q1, j as f64 / 40.0));
                assert!(gap <= d + 1e-13, "round {round}: {gap} > {d}");
            }
        }
    }
}

#[test]
fn segments_of_extreme_size() {
    let (s, t) = closest_on_segments([0.0; 3], [4e99, 0.0, 0.0], [1e99, -1e99, 0.0], [1e99, 1e99, 0.0]);
    assert!((s - 0.25).abs() < 1e-15 && (t - 0.5).abs() < 1e-15);
    let (s, t) = closest_on_segments([0.0; 3], [4e-150, 0.0, 0.0], [1e-150, -1e-150, 0.0], [1e-150, 1e-150, 0.0]);
    assert!((s - 0.25).abs() < 1e-15 && (t - 0.5).abs() < 1e-15);
}

// ---- circles, helices ----

#[test]
fn helices() {
    assert!((helix_rise(TAU) - 1.0).abs() < 1e-15);
    assert_eq!(helix_widening(3.0, 0.0), 0.0);
    assert!((helix_widening(TAU, PI / 4.0) - 1.0).abs() < 1e-15);
}

// ---- quaternions ----

fn turn(axis: usize, angle: f64) -> Quaternion {
    let mut v = [0.0; 3];
    v[axis] = (0.5 * angle).sin();
    Quaternion { x: v[0], y: v[1], z: v[2], w: (0.5 * angle).cos() }
}

fn times(a: Quaternion, b: Quaternion) -> Quaternion {
    let (u, v) = ([a.x, a.y, a.z], [b.x, b.y, b.z]);
    let c = cross(u, v);
    Quaternion {
        x: a.w * v[0] + b.w * u[0] + c[0],
        y: a.w * v[1] + b.w * u[1] + c[1],
        z: a.w * v[2] + b.w * u[2] + c[2],
        w: a.w * b.w - dot(u, v),
    }
}

fn scaled(q: Quaternion, k: f64) -> Quaternion {
    Quaternion { x: q.x * k, y: q.y * k, z: q.z * k, w: q.w * k }
}

/// How far the rotations are apart, whatever the quaternions' lengths and signs.
fn rotation_gap(a: Quaternion, b: Quaternion) -> f64 {
    let (m, n) = (a.to_matrix(), b.to_matrix());
    (0..3).map(|i| distance(m[i], n[i])).fold(0.0, f64::max)
}

#[test]
fn quaternion_matrix_and_rotation_agree() {
    // A quarter turn about Z takes X to Y.
    near(turn(2, FRAC_PI_2).rotate([1.0, 0.0, 0.0]), [0.0, 1.0, 0.0], 1e-15);
    let mut n = Numbers(5);
    for _ in 0..500 {
        let q = Quaternion { x: n.next(), y: n.next(), z: n.next(), w: n.next() };
        let k = 10f64.powf(100.0 * n.next());
        let (m, v) = (scaled(q, k).to_matrix(), n.point());
        near(q.rotate(v), [dot(m[0], v), dot(m[1], v), dot(m[2], v)], 1e-14);
        near(cross(m[0], m[1]), m[2], 1e-14);
        let back = Quaternion::from_matrix(m);
        assert!(back.w >= 0.0);
        let length = back.x * back.x + back.y * back.y + back.z * back.z + back.w * back.w;
        assert!((length - 1.0).abs() < 1e-14);
        assert!(rotation_gap(back, q) < 1e-14);
    }
}

#[test]
fn half_turn_matrices() {
    for axis in 0..3 {
        let q = Quaternion::from_matrix(turn(axis, PI).to_matrix());
        assert!(q.w >= 0.0);
        assert!(rotation_gap(q, turn(axis, PI)) < 1e-15);
    }
    let q = Quaternion::from_matrix([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    assert_eq!(q, Quaternion { x: 0.0, y: 0.0, z: 0.0, w: 1.0 });
}

// ---- defaults ----

#[test]
fn defaults() {
    let f = FitOptions::default();
    assert_eq!((f.min_degree, f.max_degree, f.continuity), (3, 8, Continuity::C2));
    assert_eq!((f.tolerance, f.smoothing), (1e-3, None));
    let c = CurveApproximationOptions::default();
    assert_eq!((c.tolerance, c.continuity, c.max_segments, c.max_degree), (1e-4, Continuity::C2, 100, 5));
    let w = WriteOptions::with_version(3);
    assert_eq!(w.version, 3);
}
