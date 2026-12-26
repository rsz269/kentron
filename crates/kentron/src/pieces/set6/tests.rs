use super::*;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_3, PI, TAU};

#[track_caller]
fn close(x: f64, y: f64, within: f64) {
    assert!((x - y).abs() <= within, "{x} is not within {within} of {y}");
}

#[track_caller]
fn close3(p: V3, q: V3, within: f64) {
    for k in 0..3 {
        assert!((p[k] - q[k]).abs() <= within, "{p:?} is not within {within} of {q:?}");
    }
}

fn scaled(k: f64, v: V3) -> V3 {
    [k * v[0], k * v[1], k * v[2]]
}

fn plus(p: V3, q: V3) -> V3 {
    along(p, 1.0, q)
}

// ----------------------------------------------------------------------------------- T2

#[test]
fn t2_helix_follows_the_rotation_minimising_normal() {
    // Position (a cos t, a sin t, b t). The normal that turns only with the tangent lags
    // the principal normal N by the integrated torsion: cos θ N + sin θ B, θ = −(b/c)·t.
    let (a, b) = (2.0_f64, 0.5_f64);
    let c = a.hypot(b);
    let point = |t: f64| [a * t.cos(), a * t.sin(), b * t];
    let tangent = |t: f64| [-a * t.sin() / c, a * t.cos() / c, b / c];
    let expected = |t: f64| {
        let principal = [-t.cos(), -t.sin(), 0.0];
        let binormal = [b * t.sin() / c, -b * t.cos() / c, a / c];
        let theta = -b / c * t;
        plus(scaled(theta.cos(), principal), scaled(theta.sin(), binormal))
    };
    let steps = 600;
    let at = |k: i32| TAU * f64::from(k) / f64::from(steps);
    let mut n = expected(0.0);
    for k in 0..steps {
        let (t, u) = (at(k), at(k + 1));
        n = carried_normal(sub(point(u), point(t)), tangent(t), n, tangent(u));
        close(dot(n, tangent(u)), 0.0, 1e-12);
        close(dot(n, n), 1.0, 1e-12);
    }
    close3(n, expected(TAU), 1e-6);
}

#[test]
fn t2_planar_curve() {
    let point = |t: f64| [3.0 * t.cos(), 3.0 * t.sin(), 0.0];
    let tangent = |t: f64| [-t.sin(), t.cos(), 0.0];
    let (mut across, mut within) = ([0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
    for k in 0..10 {
        let (t, u) = (0.4 * f64::from(k), 0.4 * f64::from(k + 1));
        let chord = sub(point(u), point(t));
        across = carried_normal(chord, tangent(t), across, tangent(u));
        within = carried_normal(chord, tangent(t), within, tangent(u));
        close3(across, [0.0, 0.0, 1.0], 1e-14);
        close3(within, [-u.cos(), -u.sin(), 0.0], 1e-13);
    }
}

#[test]
fn t2_straight_step_and_scales() {
    let t = [0.6, 0.0, 0.8];
    let n = [0.8, 0.0, -0.6];
    for length in [1e-12, 1.0, 1e200] {
        close3(carried_normal(scaled(length, t), t, n, t), n, 1e-14);
    }
}

#[test]
fn t2_skipped_reflections() {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let zero = [0.0; 3];
    // No chord, no turn: unchanged.
    assert_eq!(carried_normal(zero, x, y, x), y);
    assert_eq!(carried_normal([1e-18, 0.0, 1e-18], x, y, x), y);
    // No chord, a turn from x to y: only the second reflection.
    close3(carried_normal(zero, x, z, y), z, 1e-15);
    close3(carried_normal(zero, x, y, y), x, 1e-15);
    // The first reflection takes t0 on to t1 already: only the first.
    close3(carried_normal(x, x, y, [-1.0, 0.0, 0.0]), y, 1e-15);
}

// ----------------------------------------------------------------------------------- T3

/// Derivatives (u, v, uu, uv, vv) of a sphere, u the longitude and v the latitude; the
/// normal u × v points outwards.
fn sphere(r: f64, u: f64, v: f64) -> [V3; 5] {
    let ((su, cu), (sv, cv)) = (u.sin_cos(), v.sin_cos());
    [
        [-r * cv * su, r * cv * cu, 0.0],
        [-r * sv * cu, -r * sv * su, r * cv],
        [-r * cv * cu, -r * cv * su, 0.0],
        [r * sv * su, -r * sv * cu, 0.0],
        [-r * cv * cu, -r * cv * su, -r * sv],
    ]
}

fn curvatures(d: [V3; 5]) -> (V3, Curvatures) {
    let (n, k) = normal_and_curvatures(d[0], d[1], d[2], d[3], d[4], 1e-9);
    (n.expect("a normal"), k.expect("curvatures"))
}

#[track_caller]
fn check_umbilic(d: [V3; 5], value: f64) {
    let (n, k) = curvatures(d);
    assert_eq!(k.max, k.min);
    close(k.max, value, 1e-12);
    close(k.mean, value, 1e-12);
    close(k.gaussian, value * value, 1e-12);
    // Any two tangents square to each other.
    close3(cross(k.max_direction, k.min_direction), n, 1e-14);
}

#[test]
fn t3_plane_and_sphere_are_umbilic() {
    let zero = [0.0; 3];
    check_umbilic([[2.0, 0.0, 0.0], [1.0, 3.0, 0.0], zero, zero, zero], 0.0);
    for (u, v) in [(0.0, 0.0), (0.7, 0.4), (2.5, -1.2), (4.0, 1.5)] {
        let d = sphere(2.0, u, v);
        let outwards = [u.cos() * v.cos(), u.sin() * v.cos(), v.sin()];
        close3(curvatures(d).0, outwards, 1e-13);
        check_umbilic(d, -0.5);
        // Parameters exchanged: the normal points inwards, the surface bends towards it.
        let inside = [d[1], d[0], d[4], d[3], d[2]];
        close3(curvatures(inside).0, scaled(-1.0, outwards), 1e-13);
        check_umbilic(inside, 0.5);
    }
}

#[test]
fn t3_cylinder_whatever_the_parametrisation() {
    let (r, u) = (4.0, 0.9_f64);
    let (s, c) = u.sin_cos();
    let zero = [0.0; 3];
    let (du, dv, duu) = ([-r * s, r * c, 0.0], [0.0, 0.0, 1.0], [-r * c, -r * s, 0.0]);
    // Second parametrisation: the first direction replaced by u + 0.7 v.
    let skewed = [along(du, 0.7, dv), dv, duu, zero, zero];
    for d in [[du, dv, duu, zero, zero], skewed] {
        let (n, k) = curvatures(d);
        close3(n, [c, s, 0.0], 1e-14);
        close(k.min, -0.25, 1e-14);
        close(k.max, 0.0, 1e-14);
        close(k.mean, -0.125, 1e-14);
        close(k.gaussian, 0.0, 1e-14);
        close(dot(k.min_direction, [-s, c, 0.0]).abs(), 1.0, 1e-13);
        close(dot(k.max_direction, [0.0, 0.0, 1.0]).abs(), 1.0, 1e-13);
        close(dot(k.min_direction, k.max_direction), 0.0, 1e-14);
    }
}

#[test]
fn t3_saddle() {
    // z = x·y at the origin.
    let zero = [0.0; 3];
    let (n, k) = curvatures([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], zero, [0.0, 0.0, 1.0], zero]);
    assert_eq!(n, [0.0, 0.0, 1.0]);
    close(k.max, 1.0, 1e-15);
    close(k.min, -1.0, 1e-15);
    close(k.mean, 0.0, 1e-15);
    close(k.gaussian, -1.0, 1e-15);
    let h = FRAC_1_SQRT_2;
    close(dot(k.max_direction, [h, h, 0.0]).abs(), 1.0, 1e-14);
    close(dot(k.min_direction, [h, -h, 0.0]).abs(), 1.0, 1e-14);
}

#[test]
fn t3_no_normal_where_degenerate() {
    let some = [0.3, 0.2, 0.1];
    let pole = sphere(1.0, 0.3, FRAC_PI_2);
    assert_eq!(normal_and_curvatures(pole[0], pole[1], pole[2], pole[3], pole[4], 1e-9), (None, None));
    let parallel = ([1.0, 2.0, 3.0], [-2.0, -4.0, -6.0]);
    assert_eq!(normal_and_curvatures(parallel.0, parallel.1, some, some, some, 1e-9), (None, None));
    assert_eq!(normal_and_curvatures([0.0; 3], some, some, some, some, 0.0), (None, None));
    // The parallel test is relative to the lengths.
    let slight = normal_and_curvatures([1e3, 0.0, 0.0], [1e3, 1e-3, 0.0], some, some, some, 1e-5);
    assert_eq!(slight, (None, None));
}

// ----------------------------------------------------------------------------------- T4

const SQUARE: [P2; 4] = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
const ELL: [P2; 6] = [[0.0, 0.0], [4.0, 0.0], [4.0, 1.0], [1.0, 1.0], [1.0, 4.0], [0.0, 4.0]];

/// Checks the depth with either orientation and every starting vertex.
#[track_caller]
fn check_depth(outline: &[P2], p: P2, expected: f64) {
    let mut turned = outline.to_vec();
    for _ in 0..2 {
        for _ in 0..turned.len() {
            close(polygon_depth(&turned, p), expected, 1e-14 * expected.abs().max(1.0));
            turned.rotate_left(1);
        }
        turned.reverse();
    }
}

#[test]
fn t4_convex() {
    check_depth(&SQUARE, [2.0, 2.0], 2.0);
    check_depth(&SQUARE, [1.0, 2.5], 1.0);
    check_depth(&SQUARE, [-3.0, 2.0], -3.0);
    check_depth(&SQUARE, [7.0, 8.0], -5.0);
    // Level with vertices, on both sides.
    check_depth(&SQUARE, [-1.0, 0.0], -1.0);
    check_depth(&SQUARE, [-1.0, 4.0], -1.0);
    check_depth(&SQUARE, [5.0, 4.0], -1.0);
    // On sides and vertices.
    for p in [[0.0, 0.0], [4.0, 4.0], [2.0, 0.0], [4.0, 3.0], [0.0, 1.0]] {
        for outline in [SQUARE.to_vec(), SQUARE.iter().rev().copied().collect()] {
            assert_eq!(polygon_depth(&outline, p), 0.0);
        }
    }
}

#[test]
fn t4_non_convex() {
    check_depth(&ELL, [0.5, 0.5], 0.5);
    check_depth(&ELL, [2.0, 2.0], -1.0);
    check_depth(&ELL, [3.0, 0.75], 0.25);
    // Level with the inner corner.
    check_depth(&ELL, [0.5, 1.0], 0.5);
    // Beyond the inner corner on the inside: the corner itself is nearest.
    check_depth(&ELL, [0.7, 0.6], 0.5);
}

#[test]
fn t4_near_sides_and_vertices() {
    let e = 1e-12;
    let near = |p: P2, expected: f64| close(polygon_depth(&ELL, p), expected, 1e-15);
    near([2.0, e], e);
    near([2.0, -e], -e);
    near([1.0 + 3e-12, 1.0 + 4e-12], -3e-12);
    near([-3e-12, -4e-12], -5e-12);
    near([1.0 - 3e-12, 1.0 - 4e-12], 5e-12);
}

#[test]
fn t4_far_and_extreme() {
    check_depth(&SQUARE, [3e6, 2.0], -(3e6 - 4.0));
    check_depth(&SQUARE, [4.0 + 3e9, 4.0 + 4e9], -5e9);
    for scale in [1e300, 1e-300, 1.0e308 / 4.0] {
        let big: Vec<P2> = SQUARE.iter().map(|q| [q[0] * scale, q[1] * scale]).collect();
        close(polygon_depth(&big, [scale, 2.0 * scale]) / scale, 1.0, 1e-14);
        close(polygon_depth(&big, [-scale, 2.0 * scale]) / scale, -1.0, 1e-14);
    }
}

#[test]
fn t4_even_winding_and_degenerate_outlines() {
    // A five-pointed star drawn in one stroke winds twice round its middle.
    let star: Vec<P2> = (0..5).map(|k| 0.8 * PI * f64::from(k)).map(|t| [t.cos(), t.sin()]).collect();
    check_depth(&star, [0.0, 0.0], -(0.4 * PI).cos());
    // ... and once round a point in one of its tips.
    assert!(polygon_depth(&star, [0.8, 0.0]) > 0.0);

    assert_eq!(polygon_depth(&[[3.0, 4.0]], [0.0, 0.0]), -5.0);
    assert_eq!(polygon_depth(&[[0.0, 0.0], [2.0, 0.0]], [1.0, 1.0]), -1.0);
    assert_eq!(polygon_depth(&[], [0.0, 0.0]), f64::NEG_INFINITY);
    // A repeated vertex changes nothing.
    let mut repeated = SQUARE.to_vec();
    repeated.insert(2, SQUARE[2]);
    check_depth(&repeated, [2.0, 3.0], 1.0);
}

// ----------------------------------------------------------------------------------- U1

const V: V3 = [1.0, 2.0, 5.0];
const DOWN: V3 = [0.0, 0.0, -1.0];
const UP: V3 = [0.0, 0.0, 1.0];

struct Block {
    fillets: Vec<(Corner, f64)>,
    mitred: Vec<[Option<(V3, V3)>; 2]>,
    pivot: Corner,
}

/// A block whose flat top (z = 5) has an inner corner at `V`, open by `opening` between two
/// edges: the first along x, the second turned from it by `opening` towards y. The notch
/// lies between them, the material on the other side; walls and pivot go straight down.
fn block(opening: f64, radius: f64, depth: f64) -> Block {
    let (s, c) = opening.sin_cos();
    let (d0, d1) = ([1.0, 0.0, 0.0], [c, s, 0.0]);
    let (w0, w1) = ([0.0, 1.0, 0.0], [s, -c, 0.0]);
    let edge = |d: V3, w: V3| Corner {
        ends: [V, along(V, 10.0, d)],
        into: [scaled(-1.0, w), DOWN],
        planes: [Some(UP), Some(w)],
        convex: true,
    };
    // The mitre plane holds the bisector of the corner and the vertical.
    let (sm, cm) = (0.5 * opening).sin_cos();
    let mitre = [sm, -cm, 0.0];
    Block {
        fillets: vec![(edge(d0, w0), radius), (edge(d1, w1), radius)],
        mitred: vec![[Some((V, mitre)), None], [Some((V, scaled(-1.0, mitre))), None]],
        pivot: Corner { ends: [V, along(V, depth, DOWN)], into: [d0, d1], planes: [Some(w0), Some(w1)], convex: false },
    }
}

fn turns(b: &Block) -> Vec<RollingCorner> {
    let edges_at = |p: V3| -> Vec<Corner> {
        let all = [b.fillets[0].0.clone(), b.fillets[1].0.clone(), b.pivot.clone()];
        all.into_iter().filter(|e| e.ends.contains(&p)).collect()
    };
    turning_corners(&b.fillets, &b.mitred, &edges_at)
}

/// `v` turned about the unit `axis` by the right-hand rule.
fn turned(v: V3, axis: V3, angle: f64) -> V3 {
    let (s, c) = angle.sin_cos();
    let swung = plus(scaled(c, v), scaled(s, cross(axis, v)));
    along(swung, (1.0 - c) * dot(axis, v), axis)
}

#[test]
fn u1_square_walls() {
    let found = turns(&block(FRAC_PI_2, 0.5, 5.0));
    assert_eq!(found.len(), 1);
    let corner = found[0];
    assert_eq!((corner.first_fillet, corner.first_end, corner.second_fillet, corner.second_end), (0, 0, 1, 0));
    assert_eq!(corner.pivot_origin, V);
    close3(corner.pivot_axis, DOWN, 1e-15);
    close(corner.sweep_angle, FRAC_PI_2, 1e-14);
}

#[test]
fn u1_other_angles_take_one_centre_to_the_other() {
    for opening in [0.1, FRAC_PI_3, FRAC_PI_2, 2.0, 3.0] {
        let b = block(opening, 0.5, 5.0);
        let found = turns(&b);
        assert_eq!(found.len(), 1);
        let corner = found[0];
        close(corner.sweep_angle, PI - opening, 1e-13);
        let centre = |k: usize| scaled(-0.5, b.fillets[k].0.planes[1].unwrap());
        close3(turned(centre(0), corner.pivot_axis, corner.sweep_angle), centre(1), 1e-13);
        // Halfway the centre is on the material's side, away from the notch.
        let (s, c) = (0.5 * opening).sin_cos();
        close3(turned(centre(0), corner.pivot_axis, 0.5 * corner.sweep_angle), [-0.5 * c, -0.5 * s, 0.0], 1e-13);
    }
}

#[test]
fn u1_order_of_fillets_faces_and_ends_does_not_matter() {
    let mut b = block(FRAC_PI_2, 0.5, 5.0);
    b.fillets.swap(0, 1);
    b.mitred.swap(0, 1);
    let flip = |c: &mut Corner| {
        c.ends.swap(0, 1);
        c.into.swap(0, 1);
        c.planes.swap(0, 1);
    };
    flip(&mut b.fillets[1].0);
    b.mitred[1].swap(0, 1);
    flip(&mut b.pivot);
    let found = turns(&b);
    assert_eq!(found.len(), 1);
    let corner = found[0];
    assert_eq!(
        (corner.first_fillet, corner.first_end, corner.second_fillet, corner.second_end, corner.pivot_origin),
        (0, 0, 1, 1, V)
    );
    close3(corner.pivot_axis, UP, 1e-15);
    close(corner.sweep_angle, FRAC_PI_2, 1e-14);
}

#[test]
fn u1_rejected_cases() {
    let good = || block(FRAC_PI_2, 0.5, 5.0);
    let rejects = |change: &dyn Fn(&mut Block)| {
        let mut b = good();
        change(&mut b);
        turns(&b).is_empty()
    };
    assert!(!rejects(&|_| ()));
    // Different radii.
    assert!(rejects(&|b| b.fillets[1].1 = 0.6));
    // A wall leaning, consistently on the fillet and the pivot.
    assert!(rejects(&|b| {
        let leaning = Some([0.0, 0.8, 0.6]);
        b.fillets[0].0.planes[1] = leaning;
        b.pivot.planes[0] = leaning;
    }));
    // A pivot shorter than the radius; one just as long will do.
    assert!(rejects(&|b| b.pivot.ends[1] = along(V, 0.4, DOWN)));
    assert!(!rejects(&|b| b.pivot.ends[1] = along(V, 0.5, DOWN)));
    // A convex pivot.
    assert!(rejects(&|b| b.pivot.convex = true));
    // A curved wall.
    assert!(rejects(&|b| {
        b.fillets[1].0.planes[1] = None;
        b.pivot.planes[1] = None;
    }));
    // A fillet on a concave edge.
    assert!(rejects(&|b| b.fillets[0].0.convex = false));
    // Not mitred, or mitred at another vertex.
    assert!(rejects(&|b| b.mitred[1][0] = None));
    assert!(rejects(&|b| b.mitred[1][0] = Some(([9.0, 9.0, 5.0], UP))));
}
