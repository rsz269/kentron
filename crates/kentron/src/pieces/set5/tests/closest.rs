//! S1 tests.

use super::super::closest_on_triangle;

fn close(a: [f64; 3], b: [f64; 3], tol: f64) -> bool {
    (0..3).all(|i| (a[i] - b[i]).abs() <= tol)
}

fn dist2(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]) * (a[i] - b[i])).sum()
}

const TRI: [[f64; 3]; 3] = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];

#[test]
fn corners_edges_face_both_sides() {
    for z in [-2.0, -0.5, 0.0, 0.5, 2.0] {
        let cases = [
            ([-1.0, -1.0, z], [0.0, 0.0, 0.0]),  // corner A
            ([2.0, -0.5, z], [1.0, 0.0, 0.0]),   // corner B
            ([3.0, 0.5, z], [1.0, 0.0, 0.0]),    // corner B, beyond the hypotenuse side
            ([-0.5, 2.0, z], [0.0, 1.0, 0.0]),   // corner C
            ([0.5, -1.0, z], [0.5, 0.0, 0.0]),   // edge AB
            ([-1.0, 0.5, z], [0.0, 0.5, 0.0]),   // edge CA
            ([1.0, 1.0, z], [0.5, 0.5, 0.0]),    // edge BC
            ([0.25, 0.25, z], [0.25, 0.25, 0.0]), // face
            ([0.0, 0.0, z], [0.0, 0.0, 0.0]),    // above a corner
            ([0.5, 0.0, z], [0.5, 0.0, 0.0]),    // above an edge
        ];
        for (p, want) in cases {
            let got = closest_on_triangle(p, TRI);
            assert!(close(got, want, 1e-15), "p={p:?} got {got:?} want {want:?}");
        }
    }
}

/// Brute force over a fine barycentric grid and the three edges.
fn brute(p: [f64; 3], t: [[f64; 3]; 3]) -> f64 {
    let n = 300;
    let mut best = f64::INFINITY;
    for i in 0..=n {
        for j in 0..=n - i {
            let a = i as f64 / n as f64;
            let b = j as f64 / n as f64;
            let c = 1.0 - a - b;
            let q = [
                c * t[0][0] + a * t[1][0] + b * t[2][0],
                c * t[0][1] + a * t[1][1] + b * t[2][1],
                c * t[0][2] + a * t[1][2] + b * t[2][2],
            ];
            best = best.min(dist2(p, q));
        }
    }
    best
}

/// A small deterministic generator.
fn lcg(state: &mut u64) -> f64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*state >> 11) as f64) / ((1u64 << 53) as f64) * 4.0 - 2.0
}

#[test]
fn general_triangles_against_brute_force() {
    let mut s = 12345u64;
    for _ in 0..40 {
        let t = [
            [lcg(&mut s), lcg(&mut s), lcg(&mut s)],
            [lcg(&mut s), lcg(&mut s), lcg(&mut s)],
            [lcg(&mut s), lcg(&mut s), lcg(&mut s)],
        ];
        let p = [lcg(&mut s), lcg(&mut s), lcg(&mut s)];
        let got = closest_on_triangle(p, t);
        let d = dist2(p, got);
        let b = brute(p, t);
        // Never worse than any sampled point, and close to the best.
        assert!(d <= b + 1e-12, "got {d} brute {b}");
        assert!(b.sqrt() - d.sqrt() < 0.05);
        // On the triangle's plane, within the triangle.
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let off = dot(sub(got, t[0]), n) / dot(n, n).sqrt();
        assert!(off.abs() < 1e-12);
    }
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[test]
fn degenerate_triangles() {
    // A point.
    let t = [[1.0, 2.0, 3.0]; 3];
    assert_eq!(closest_on_triangle([5.0, 5.0, 5.0], t), [1.0, 2.0, 3.0]);
    // Two equal corners: a segment.
    let t = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    assert!(close(closest_on_triangle([1.0, 1.0, 0.0], t), [1.0, 0.0, 0.0], 1e-15));
    assert!(close(closest_on_triangle([3.0, 1.0, 0.0], t), [2.0, 0.0, 0.0], 1e-15));
    assert!(close(closest_on_triangle([-3.0, 1.0, 0.0], t), [0.0, 0.0, 0.0], 1e-15));
    let t = [[2.0, 0.0, 0.0], [0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    assert!(close(closest_on_triangle([1.0, 0.0, 7.0], t), [1.0, 0.0, 0.0], 1e-15));
    // Collinear, the middle corner listed last.
    let t = [[0.0, 0.0, 0.0], [3.0, 3.0, 3.0], [1.0, 1.0, 1.0]];
    assert!(close(closest_on_triangle([5.0, 5.0, 5.0], t), [3.0, 3.0, 3.0], 1e-15));
    assert!(close(closest_on_triangle([-1.0, -1.0, -1.0], t), [0.0, 0.0, 0.0], 1e-15));
    let p = [2.0 + 1.0, 2.0 - 1.0, 2.0]; // (2,2,2) plus a perpendicular offset
    assert!(close(closest_on_triangle(p, t), [2.0, 2.0, 2.0], 1e-14));
    // Nearly collinear (thickness at rounding level): no NaN, on the segment.
    let t = [[0.0, 0.0, 0.0], [1.0, 1e-17, 0.0], [2.0, 0.0, 0.0]];
    let got = closest_on_triangle([0.5, 1.0, 0.0], t);
    assert!(got.iter().all(|x| x.is_finite()));
    assert!(close(got, [0.5, 0.0, 0.0], 1e-15));
}

#[test]
fn extreme_scales() {
    for s in [1e-200, 1e-300, 1e200, 1e300] {
        let t = [[0.0, 0.0, 0.0], [s, 0.0, 0.0], [0.0, s, 0.0]];
        let got = closest_on_triangle([0.25 * s, 0.25 * s, s], t);
        assert!(close(got, [0.25 * s, 0.25 * s, 0.0], 1e-15 * s), "s={s} got {got:?}");
        let got = closest_on_triangle([s, s, -s], t);
        assert!(close(got, [0.5 * s, 0.5 * s, 0.0], 1e-15 * s), "s={s} got {got:?}");
    }
    // Far from the origin, and huge with opposite signs.
    let t = [[-1e308, -1e308, 0.0], [1e308, -1e308, 0.0], [-1e308, 1e308, 0.0]];
    let got = closest_on_triangle([0.0, 0.0, 1e308], t);
    assert!(got.iter().all(|x| x.is_finite()));
    assert!(close(got, [0.0, 0.0, 0.0], 1e293));
    let t = [[1e6, 1e6, 1e6], [1e6 + 1.0, 1e6, 1e6], [1e6, 1e6 + 1.0, 1e6]];
    let got = closest_on_triangle([1e6 + 0.25, 1e6 + 0.25, 0.0], t);
    assert!(close(got, [1e6 + 0.25, 1e6 + 0.25, 1e6], 1e-9));
}
