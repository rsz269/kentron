//! Tests for every piece. Brute-force references are written independently of the code
//! under test.

use super::*;
use crate::geometry::surface::Surface;
use crate::geometry::ParametricSurface;
use crate::math::{Direction, Frame};
use crate::topo::geometry::Motion;

// ---------------------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------------------

/// A small deterministic pseudo-random source (64-bit linear congruential).
struct Lcg(u64);

impl Lcg {
    fn unit(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
}

fn bx(min: [f64; 3], max: [f64; 3]) -> BoundingBox {
    BoundingBox { min: Point::new(min[0], min[1], min[2]), max: Point::new(max[0], max[1], max[2]) }
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn no_nan(b: &BoundingBox) -> bool {
    [b.min.x, b.min.y, b.min.z, b.max.x, b.max.y, b.max.z].iter().all(|v| !v.is_nan())
}

// ---------------------------------------------------------------------------------------
// F
// ---------------------------------------------------------------------------------------

#[derive(Debug, PartialEq, Clone, Copy)]
enum Kind {
    Gap,
    Overlap,
}

#[test]
fn f1_filters_in_order() {
    let items = [(1, Severity::Error), (2, Severity::Warning), (3, Severity::Error), (4, Severity::Warning)];
    let errors: Vec<i32> = of_severity(&items, |i| i.1, Severity::Error).map(|i| i.0).collect();
    assert_eq!(errors, vec![1, 3]);
    let warnings: Vec<i32> = of_severity(&items, |i| i.1, Severity::Warning).map(|i| i.0).collect();
    assert_eq!(warnings, vec![2, 4]);
    let none: [(i32, Severity); 0] = [];
    assert_eq!(of_severity(&none, |i| i.1, Severity::Error).count(), 0);
}

#[test]
fn f2_has_kind_and_severity() {
    let items = [(Kind::Gap, Severity::Warning), (Kind::Overlap, Severity::Error)];
    let d = |i: &(Kind, Severity)| *i;
    assert!(has(&items, d, Kind::Gap, Severity::Warning));
    assert!(has(&items, d, Kind::Overlap, Severity::Error));
    assert!(!has(&items, d, Kind::Gap, Severity::Error));
    assert!(!has(&items, d, Kind::Overlap, Severity::Warning));
    let empty: [(Kind, Severity); 0] = [];
    assert!(!has(&empty, d, Kind::Gap, Severity::Error));
}

// ---------------------------------------------------------------------------------------
// G
// ---------------------------------------------------------------------------------------

fn rot_z(angle: f64, tr: [f64; 3]) -> Transform {
    let (s, c) = angle.sin_cos();
    Transform::from_rows([[c, -s, 0.0, tr[0]], [s, c, 0.0, tr[1]], [0.0, 0.0, 1.0, tr[2]]]).unwrap()
}

#[test]
fn g1_identity_and_translation() {
    let b = bx([0.0, 1.0, 2.0], [3.0, 4.0, 5.0]);
    assert_eq!(transformed_box(&b, &Transform::IDENTITY), b);
    let m = transformed_box(&b, &Transform::translation(Vector::new(1.0, -1.0, 2.0)));
    assert_eq!(m, bx([1.0, 0.0, 4.0], [4.0, 3.0, 7.0]));
    // Translation keeps open sides open and finite sides finite.
    let inf = f64::INFINITY;
    let open = bx([-inf, 0.0, -inf], [inf, 1.0, 2.0]);
    let m = transformed_box(&open, &Transform::translation(Vector::new(5.0, 5.0, 5.0)));
    assert_eq!(m, bx([-inf, 5.0, -inf], [inf, 6.0, 7.0]));
}

#[test]
fn g1_finite_box_is_tight_around_corners() {
    let mut rng = Lcg(7);
    for _ in 0..50 {
        let lo = [rng.range(-5.0, 5.0), rng.range(-5.0, 5.0), rng.range(-5.0, 5.0)];
        let hi = [lo[0] + rng.range(0.0, 3.0), lo[1] + rng.range(0.0, 3.0), lo[2] + rng.range(0.0, 3.0)];
        let b = bx(lo, hi);
        // A general rotation: about z, then about x.
        let a1 = rng.range(0.0, TAU);
        let a2 = rng.range(0.0, TAU);
        let (s2, c2) = a2.sin_cos();
        let rx = Transform::from_rows([[1.0, 0.0, 0.0, 1.0], [0.0, c2, -s2, 2.0], [0.0, s2, c2, 3.0]]).unwrap();
        let t = rot_z(a1, [0.0; 3]).then(&rx);
        let m = transformed_box(&b, &t);
        let mut emin = [f64::INFINITY; 3];
        let mut emax = [f64::NEG_INFINITY; 3];
        for k in 0..8 {
            let p = Point::new(
                if k & 1 == 0 { lo[0] } else { hi[0] },
                if k & 2 == 0 { lo[1] } else { hi[1] },
                if k & 4 == 0 { lo[2] } else { hi[2] },
            );
            let q = t.apply(p);
            let q = [q.x, q.y, q.z];
            for i in 0..3 {
                emin[i] = emin[i].min(q[i]);
                emax[i] = emax[i].max(q[i]);
            }
        }
        let got_min = [m.min.x, m.min.y, m.min.z];
        let got_max = [m.max.x, m.max.y, m.max.z];
        for i in 0..3 {
            assert!(close(got_min[i], emin[i], 1e-12), "{got_min:?} {emin:?}");
            assert!(close(got_max[i], emax[i], 1e-12), "{got_max:?} {emax:?}");
        }
    }
}

#[test]
fn g1_open_sides_under_quarter_turns() {
    let inf = f64::INFINITY;
    let b = bx([-inf, 0.0, 0.0], [1.0, 2.0, 1.0]);
    // Exactly representable quarter turn.
    let exact = Transform::from_rows([[0.0, -1.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]).unwrap();
    let m = transformed_box(&b, &exact);
    assert_eq!(m, bx([-2.0, -inf, 0.0], [0.0, 1.0, 1.0]));
    // Quarter turn from sin/cos (cos(π/2) ≈ 6e-17): x stays finite, y opens.
    let m = transformed_box(&b, &rot_z(PI / 2.0, [0.0; 3]));
    assert!(no_nan(&m));
    assert!(close(m.min.x, -2.0, 1e-12) && close(m.max.x, 0.0, 1e-12), "{m:?}");
    assert_eq!(m.min.y, -inf);
    assert!(close(m.max.y, 1.0, 1e-12));
    assert_eq!((m.min.z, m.max.z), (0.0, 1.0));
    // Minus a quarter turn: the open side points to +y.
    let m = transformed_box(&b, &rot_z(-PI / 2.0, [0.0; 3]));
    assert!(close(m.min.x, 0.0, 1e-12) && close(m.max.x, 2.0, 1e-12), "{m:?}");
    assert!(close(m.min.y, -1.0, 1e-12));
    assert_eq!(m.max.y, inf);
    // Half turn: x open towards +x.
    let m = transformed_box(&b, &rot_z(PI, [0.0; 3]));
    assert_eq!(m.max.x, inf);
    assert!(close(m.min.x, -1.0, 1e-12));
    assert!(m.min.y.is_finite() && m.max.y.is_finite());
}

#[test]
fn g1_open_sides_under_odd_angles() {
    let inf = f64::INFINITY;
    let b = bx([-inf, 0.0, 0.0], [1.0, 2.0, 1.0]);
    let a = 30f64.to_radians();
    let m = transformed_box(&b, &rot_z(a, [1.0, 1.0, 1.0]));
    assert!(no_nan(&m));
    assert_eq!(m.min.x, -inf);
    assert_eq!(m.min.y, -inf);
    assert!(close(m.max.x, a.cos() + 1.0, 1e-12));
    assert!(close(m.max.y, a.sin() + 2.0 * a.cos() + 1.0, 1e-12));
    assert_eq!((m.min.z, m.max.z), (1.0, 2.0));
    // An everywhere-open box stays everywhere open, without NaN.
    let all = bx([-inf; 3], [inf; 3]);
    let m = transformed_box(&all, &rot_z(0.7, [3.0, 4.0, 5.0]));
    assert_eq!(m, bx([-inf, -inf, -inf], [inf, inf, 5.0 + inf]));
    // A slab open on both sides of x, rotated 45° about z.
    let slab = bx([-inf, 0.0, 0.0], [inf, 1.0, 1.0]);
    let m = transformed_box(&slab, &rot_z(PI / 4.0, [0.0; 3]));
    assert_eq!((m.min.x, m.max.x, m.min.y, m.max.y), (-inf, inf, -inf, inf));
    assert_eq!((m.min.z, m.max.z), (0.0, 1.0));
}

#[test]
fn g1_empty_stays_empty() {
    let e = bx([1.0, 0.0, 0.0], [0.0, 1.0, 1.0]);
    for t in [Transform::IDENTITY, rot_z(0.3, [1.0, 2.0, 3.0]), rot_z(PI / 2.0, [0.0; 3])] {
        let m = transformed_box(&e, &t);
        assert!(m.min.x > m.max.x || m.min.y > m.max.y || m.min.z > m.max.z);
    }
}

// ---------------------------------------------------------------------------------------
// H
// ---------------------------------------------------------------------------------------

fn tilted_frame() -> Frame {
    Frame::new(Point::new(1.0, -2.0, 3.0), Direction::new(1.0, 1.0, 1.0), Direction::new(1.0, -0.5, 0.2))
}

fn torus_at(t: &Torus, u: f64, v: f64) -> Point {
    Surface::Torus(t.clone()).point(u, v)
}

fn angle_gap(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

fn in_range(a: f64) -> bool {
    (0.0..TAU).contains(&a)
}

#[test]
fn h1_points_on_ring_torus() {
    for frame in [Frame::WORLD, tilted_frame()] {
        let t = Torus::new(frame, 3.0, 1.0);
        for i in 0..13 {
            for j in 0..13 {
                let u = (i as f64 + 0.3) * TAU / 13.0;
                let v = (j as f64 + 0.1) * TAU / 13.0;
                let (gu, gv) = torus_parameters(&t, torus_at(&t, u, v));
                assert!(in_range(gu) && in_range(gv));
                assert!(angle_gap(gu, u) < 1e-9 && angle_gap(gv, v) < 1e-9, "{u} {v} -> {gu} {gv}");
            }
        }
        // Exact zero angles come back as zero.
        let (gu, gv) = torus_parameters(&t, torus_at(&t, 0.0, 0.0));
        assert!(angle_gap(gu, 0.0) < 1e-12 && angle_gap(gv, 0.0) < 1e-12);
    }
}

#[test]
fn h1_points_off_the_surface() {
    for frame in [Frame::WORLD, tilted_frame()] {
        let (big, small) = (3.0, 1.0);
        let t = Torus::new(frame, big, small);
        // Distances from the centre circle stay below the major radius, so the point keeps
        // to its own side of the axis.
        for delta in [-0.6, 0.4, 1.5] {
            for i in 0..9 {
                let u = 0.2 + i as f64 * 0.7;
                let v = 0.5 + i as f64 * 0.65;
                let s = small + delta;
                let rr = big + s * v.cos();
                let p = frame.at(rr * u.cos(), rr * u.sin(), s * v.sin());
                let (gu, gv) = torus_parameters(&t, p);
                assert!(in_range(gu) && in_range(gv));
                assert!(angle_gap(gu, u) < 1e-9 && angle_gap(gv, v) < 1e-9, "{delta} {u} {v} -> {gu} {gv}");
            }
        }
    }
}

#[test]
fn h1_axis_and_centre_circle() {
    for frame in [Frame::WORLD, tilted_frame()] {
        let t = Torus::new(frame, 3.0, 1.0);
        for z in [-2.0, 0.0, 0.5, 4.0] {
            let (u, v) = torus_parameters(&t, frame.at(0.0, 0.0, z));
            assert_eq!(u, 0.0);
            assert!(in_range(v));
            assert!(angle_gap(v, z.atan2(-3.0)) < 1e-12, "{z} {v}");
        }
        for i in 0..8 {
            let a = i as f64 * 0.8;
            let (u, v) = torus_parameters(&t, frame.at(3.0 * a.cos(), 3.0 * a.sin(), 0.0));
            assert_eq!(v, 0.0);
            assert!(angle_gap(u, a) < 1e-12);
        }
    }
}

#[test]
fn h1_spindle_torus() {
    for frame in [Frame::WORLD, tilted_frame()] {
        let t = Torus::new(frame, 1.0, 2.0);
        for i in 0..17 {
            for j in 0..17 {
                let u = (i as f64 + 0.25) * TAU / 17.0;
                let v = (j as f64 + 0.4) * TAU / 17.0;
                let p = torus_at(&t, u, v);
                let (gu, gv) = torus_parameters(&t, p);
                assert!(in_range(gu) && in_range(gv));
                let q = torus_at(&t, gu, gv);
                assert!(p.distance(q) < 1e-9, "{u} {v} -> {gu} {gv}");
            }
        }
        // v = π lies across the axis: on the tube of the opposite side's centre circle.
        let p = torus_at(&t, 0.5, PI);
        let (gu, gv) = torus_parameters(&t, p);
        assert!(angle_gap(gu, 0.5) < 1e-9 && angle_gap(gv, PI) < 1e-9, "{gu} {gv}");
        // Points on the axis where both tubes meet.
        let z = (4.0f64 - 1.0).sqrt();
        let (gu, gv) = torus_parameters(&t, frame.at(0.0, 0.0, z));
        assert_eq!(gu, 0.0);
        assert!(torus_at(&t, gu, gv).distance(frame.at(0.0, 0.0, z)) < 1e-9);
        // On the centre circle at u = π, hence on the tube of the side u = 0 (v = π).
        let p = frame.at(-1.0, 0.0, 0.0);
        let (gu, gv) = torus_parameters(&t, p);
        assert!(torus_at(&t, gu, gv).distance(p) < 1e-9);
    }
}

// ---------------------------------------------------------------------------------------
// I1
// ---------------------------------------------------------------------------------------

/// Curve point at `u` by repeated affine interpolation of the poles of the span holding u
/// (the polar-form / de Boor evaluation), projected from homogeneous coordinates.
fn curve_point(flat: &[f64], deg: usize, poles: &[[f64; 4]], u: f64) -> [f64; 3] {
    let n = poles.len();
    let mut k = deg;
    while k + 1 < n && flat[k + 1] <= u {
        k += 1;
    }
    while k > deg && flat[k] == flat[k + 1] {
        k -= 1;
    }
    let mut d: Vec<[f64; 4]> = poles[k - deg..=k].to_vec();
    for r in 1..=deg {
        for s in (r..=deg).rev() {
            let i = k - deg + s;
            let lo = flat[i];
            let hi = flat[i + deg + 1 - r];
            let a = (u - lo) / (hi - lo);
            d[s] = blend4(d[s - 1], d[s], a);
        }
    }
    let w = d[deg][3];
    [d[deg][0] / w, d[deg][1] / w, d[deg][2] / w]
}

fn check_refinement(flat: &[f64], deg: usize, poles: &[[f64; 4]], added: &[f64]) -> (Vec<f64>, Vec<[f64; 4]>) {
    let (nk, np) = refine_knots(flat, deg, poles, added);
    assert_eq!(np.len(), poles.len() + added.len());
    assert_eq!(nk.len(), np.len() + deg + 1);
    let mut expected: Vec<f64> = flat.iter().chain(added.iter()).copied().collect();
    expected.sort_by(|a, b| a.total_cmp(b));
    assert_eq!(nk, expected);
    let (a, b) = (flat[deg], flat[poles.len()]);
    for i in 0..=200 {
        let u = a + (b - a) * i as f64 / 200.0;
        let p = curve_point(flat, deg, poles, u);
        let q = curve_point(&nk, deg, &np, u);
        let err = (0..3).map(|c| (p[c] - q[c]).abs()).fold(0.0, f64::max);
        assert!(err < 1e-9, "u={u} {p:?} {q:?}");
    }
    (nk, np)
}

fn plain(points: &[[f64; 3]]) -> Vec<[f64; 4]> {
    points.iter().map(|p| [p[0], p[1], p[2], 1.0]).collect()
}

#[test]
fn i1_cubic_with_repeated_knots() {
    let flat = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0];
    let poles = plain(&[[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, -1.0, 1.0], [3.0, 3.0, 0.0], [4.0, 0.0, 2.0], [5.0, 1.0, 0.0]]);
    check_refinement(&flat, 3, &poles, &[0.5, 1.5, 2.5]);
    // Raising an existing knot to full multiplicity, and beyond: the poles then interpolate.
    let (nk, np) = check_refinement(&flat, 3, &poles, &[1.0, 1.0]);
    assert_eq!(nk.iter().filter(|&&k| k == 1.0).count(), 3);
    let at_one = curve_point(&flat, 3, &poles, 1.0);
    let hit = np.iter().any(|p| (0..3).all(|c| (p[c] - at_one[c]).abs() < 1e-12));
    assert!(hit, "a pole equals the curve point at a knot of full multiplicity");
    check_refinement(&flat, 3, &poles, &[1.0, 1.0, 1.0, 1.0]);
    // The domain ends and a new value repeated.
    check_refinement(&flat, 3, &poles, &[0.0, 0.0, 0.7, 0.7, 0.7, 3.0, 3.0]);
    // Unsorted input is accepted too.
    check_refinement(&flat, 3, &poles, &[2.5, 0.5, 1.0]);
    // Nothing to add.
    let (nk, np) = refine_knots(&flat, 3, &poles, &[]);
    assert_eq!(nk, flat.to_vec());
    assert_eq!(np, poles);
}

#[test]
fn i1_rational_poles() {
    // A quadratic rational curve: two quarter circles and some 3D lift.
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let pts = [[1.0, 0.0, 0.0, 1.0], [1.0, 1.0, 0.5, h], [0.0, 1.0, 1.0, 1.0], [-1.0, 1.0, 0.5, h], [-1.0, 0.0, 0.0, 1.0]];
    let poles: Vec<[f64; 4]> = pts.iter().map(|p| [p[0] * p[3], p[1] * p[3], p[2] * p[3], p[3]]).collect();
    let flat = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    let (nk, np) = check_refinement(&flat, 2, &poles, &[0.25, 0.5, 1.0, 1.5, 1.5, 1.9]);
    // The points stay on the unit cylinder.
    for i in 0..=40 {
        let q = curve_point(&nk, 2, &np, i as f64 / 20.0);
        assert!(((q[0] * q[0] + q[1] * q[1]).sqrt() - 1.0).abs() < 1e-12);
    }
}

#[test]
fn i1_unclamped_and_low_degrees() {
    let flat: Vec<f64> = (0..10).map(|i| i as f64).collect();
    let poles = plain(&[[0.0, 0.0, 0.0], [1.0, 3.0, 0.0], [2.0, 1.0, 1.0], [3.0, 4.0, 0.0], [4.0, 0.0, 1.0], [5.0, 2.0, 2.0]]);
    check_refinement(&flat, 3, &poles, &[3.0, 3.5, 4.0, 4.0, 6.0, 6.0]);
    // Degree 1 and degree 0.
    let flat1 = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0];
    let poles1 = plain(&[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0], [3.0, 2.0, 1.0]]);
    check_refinement(&flat1, 1, &poles1, &[0.5, 1.0, 2.2, 3.0]);
    let flat0 = [0.0, 1.0, 2.0, 3.0];
    let poles0 = plain(&[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]]);
    let (nk, np) = refine_knots(&flat0, 0, &poles0, &[0.5, 1.5, 1.5]);
    assert_eq!(nk, vec![0.0, 0.5, 1.0, 1.5, 1.5, 2.0, 3.0]);
    assert_eq!(np.len(), 6);
    for (u, want) in [(0.25, 0.0), (0.75, 0.0), (1.25, 1.0), (1.75, 1.0), (2.5, 2.0)] {
        assert_eq!(curve_point(&nk, 0, &np, u)[0], want);
    }
}

#[test]
fn i1_many_knots() {
    let mut rng = Lcg(42);
    let deg = 4;
    let mut flat = vec![0.0; deg + 1];
    for i in 1..8 {
        flat.push(i as f64);
    }
    flat.extend(std::iter::repeat_n(8.0, deg + 1));
    let n = flat.len() - deg - 1;
    let poles: Vec<[f64; 4]> = (0..n)
        .map(|_| {
            let w = rng.range(0.5, 2.0);
            [rng.range(-3.0, 3.0) * w, rng.range(-3.0, 3.0) * w, rng.range(-3.0, 3.0) * w, w]
        })
        .collect();
    let mut added: Vec<f64> = (0..400).map(|_| rng.range(0.0, 8.0)).collect();
    added.extend([2.0, 2.0, 2.0, 5.5, 5.5]);
    added.sort_by(|a, b| a.total_cmp(b));
    check_refinement(&flat, deg, &poles, &added);
}

// ---------------------------------------------------------------------------------------
// I2
// ---------------------------------------------------------------------------------------

/// The hull without its closing point, rotated to start at its lexicographically
/// smallest point.
fn normalised(h: &[Uv]) -> Vec<Uv> {
    assert_eq!(h.first(), h.last());
    let ring = &h[..h.len() - 1];
    let start = (0..ring.len()).min_by(|&i, &j| lex_order(&ring[i], &ring[j])).unwrap();
    ring[start..].iter().chain(ring[..start].iter()).copied().collect()
}

#[test]
fn i2_square_with_collinear_and_duplicates() {
    let mut pts = vec![[1.0, 1.0], [2.0, 2.0], [0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 2.0], [0.0, 0.0], [1.0, 2.0], [0.0, 1.0], [2.0, 2.0]];
    let mut out = Vec::new();
    convex_hull_into(&mut pts, &mut out);
    assert_eq!(normalised(&out), vec![[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]]);
}

#[test]
fn i2_degenerate_inputs() {
    let mut out = vec![[9.0, 9.0]];
    convex_hull_into(&mut [], &mut out);
    assert!(out.is_empty());
    convex_hull_into(&mut [[1.0, 2.0]], &mut out);
    assert_eq!(out, vec![[1.0, 2.0], [1.0, 2.0]]);
    convex_hull_into(&mut [[1.0, 2.0], [1.0, 2.0], [1.0, 2.0]], &mut out);
    assert_eq!(out, vec![[1.0, 2.0], [1.0, 2.0]]);
    convex_hull_into(&mut [[1.0, 1.0], [0.0, 0.0], [3.0, 3.0], [2.0, 2.0], [3.0, 3.0], [0.0, 0.0]], &mut out);
    assert_eq!(normalised(&out), vec![[0.0, 0.0], [3.0, 3.0]]);
    assert_eq!(out.len(), 3);
    convex_hull_into(&mut [[0.0, 5.0], [0.0, 1.0], [0.0, 3.0]], &mut out);
    assert_eq!(normalised(&out), vec![[0.0, 1.0], [0.0, 5.0]]);
    convex_hull_into(&mut [[2.0, 0.0], [1.0, 0.0], [2.0, 0.0]], &mut out);
    assert_eq!(normalised(&out), vec![[1.0, 0.0], [2.0, 0.0]]);
    // A triangle given clockwise comes out counter-clockwise.
    convex_hull_into(&mut [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0]], &mut out);
    assert_eq!(normalised(&out), vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]);
}

#[test]
fn i2_random_grid_points() {
    let mut rng = Lcg(3);
    let mut out = Vec::new();
    for round in 0..30 {
        let count = 3 + round * 5;
        let mut pts: Vec<Uv> = (0..count).map(|_| [(rng.unit() * 10.0).floor(), (rng.unit() * 10.0).floor()]).collect();
        let original = pts.clone();
        convex_hull_into(&mut pts, &mut out);
        let ring = normalised(&out);
        if ring.len() >= 3 {
            for i in 0..ring.len() {
                let (a, b, c) = (ring[i], ring[(i + 1) % ring.len()], ring[(i + 2) % ring.len()]);
                assert!(turn(a, b, c) > 0.0, "strict corner");
            }
        }
        for q in &original {
            for i in 0..ring.len() {
                let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
                assert!(turn(a, b, *q) >= 0.0 || ring.len() < 3, "point outside the hull");
            }
        }
        for h in &ring {
            assert!(original.contains(h));
        }
    }
}

/// Checks a hull against its definition: closed, made of input points, strictly convex,
/// counter-clockwise, and holding every input point.
fn check_hull(input: &[Uv], out: &[Uv]) {
    let ring = normalised(out);
    for h in &ring {
        assert!(input.contains(h));
    }
    if ring.len() >= 3 {
        for i in 0..ring.len() {
            let (a, b, c) = (ring[i], ring[(i + 1) % ring.len()], ring[(i + 2) % ring.len()]);
            assert!(turn(a, b, c) > 0.0, "strict corner {ring:?}");
        }
        for q in input {
            for i in 0..ring.len() {
                assert!(turn(ring[i], ring[(i + 1) % ring.len()], *q) >= 0.0, "{q:?} outside {ring:?}");
            }
        }
    }
}

#[test]
fn i2_extremes_repeated_and_vertical_sides() {
    let mut out = Vec::new();
    // The east extreme repeated, with points on both sides of the base line.
    let mut pts = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 0.0], [2.0, 1.0], [2.0, -1.0], [0.0, 0.0], [4.0, 0.0]];
    convex_hull_into(&mut pts, &mut out);
    assert_eq!(normalised(&out), vec![[0.0, 0.0], [2.0, -1.0], [4.0, 0.0], [2.0, 1.0]]);
    // Vertical sides at both extremes, with points in the middle of them.
    let mut pts = vec![[0.0, 0.0], [0.0, 2.0], [3.0, 0.0], [3.0, 2.0], [0.0, 1.0], [3.0, 1.0], [1.5, 1.0]];
    convex_hull_into(&mut pts, &mut out);
    assert_eq!(normalised(&out), vec![[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]]);
    // Only points above the base line (besides its ends), and only below it.
    let mut pts = vec![[0.0, 0.0], [5.0, 0.0], [1.0, 2.0], [4.0, 2.0], [2.5, 3.0], [2.5, 0.0]];
    convex_hull_into(&mut pts, &mut out);
    assert_eq!(normalised(&out), vec![[0.0, 0.0], [5.0, 0.0], [4.0, 2.0], [2.5, 3.0], [1.0, 2.0]]);
    let mut pts = vec![[0.0, 0.0], [5.0, 0.0], [1.0, -2.0], [4.0, -2.0], [2.5, -3.0], [2.5, 0.0]];
    convex_hull_into(&mut pts, &mut out);
    assert_eq!(normalised(&out), vec![[0.0, 0.0], [1.0, -2.0], [2.5, -3.0], [4.0, -2.0], [5.0, 0.0]]);
    // Points barely off the base line.
    let tiny = 1e-12;
    let input = vec![[0.0, 0.0], [10.0, 0.0], [5.0, tiny], [3.0, -tiny], [7.0, 0.0]];
    let mut pts = input.clone();
    convex_hull_into(&mut pts, &mut out);
    check_hull(&input, &out);
    assert_eq!(normalised(&out), vec![[0.0, 0.0], [3.0, -tiny], [10.0, 0.0], [5.0, tiny]]);
}

#[test]
fn i2_random_real_points_with_repeats() {
    let mut rng = Lcg(77);
    let mut out = Vec::new();
    for round in 0..40 {
        let count = 1 + round * 7;
        let mut input: Vec<Uv> = (0..count).map(|_| [rng.range(-1.0, 1.0), rng.range(-1.0, 1.0)]).collect();
        // Repeats, and points on a few sides of a square, in some rounds.
        if round % 3 == 0 {
            let copies: Vec<Uv> = input.iter().step_by(3).copied().collect();
            input.extend(copies);
        }
        if round % 4 == 1 {
            for i in 0..=8 {
                let s = -2.0 + i as f64 * 0.5;
                input.extend([[s, -2.0], [2.0, s], [-s, 2.0]]);
            }
        }
        let mut pts = input.clone();
        convex_hull_into(&mut pts, &mut out);
        check_hull(&input, &out);
        if round % 4 == 1 {
            assert_eq!(normalised(&out), vec![[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]]);
        }
    }
}

// ---------------------------------------------------------------------------------------
// I3
// ---------------------------------------------------------------------------------------

#[test]
fn i3_in_circle_basic() {
    let (a, b, c) = ([1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]);
    assert!(in_circle(a, b, c, [0.0, 0.0]));
    assert!(in_circle(a, b, c, [0.5, -0.5]));
    assert!(!in_circle(a, b, c, [2.0, 0.0]));
    assert!(!in_circle(a, b, c, [0.0, -1.0])); // on the circle: not strictly inside
    assert!(!in_circle(a, b, c, [0.0, -1.0001]));
    assert!(in_circle(a, b, c, [0.0, -0.9999]));
}

#[test]
fn i3_far_from_origin_and_rotations_agree() {
    let off = [1.0e6, -3.0e6];
    let sh = |p: Uv| [p[0] + off[0], p[1] + off[1]];
    let (a, b, c) = (sh([1.0, 0.0]), sh([0.0, 1.0]), sh([-1.0, 0.0]));
    assert!(in_circle(a, b, c, sh([0.0, -0.999])));
    assert!(!in_circle(a, b, c, sh([0.0, -1.001])));
    // Near the circle: all three cyclic orders give the same answer, every time.
    let mut rng = Lcg(11);
    for _ in 0..2000 {
        let ang = rng.range(0.0, TAU);
        let r = 1.0 + rng.range(-1e-15, 1e-15);
        let d = sh([r * ang.cos(), r * ang.sin()]);
        let x = in_circle(a, b, c, d);
        assert_eq!(x, in_circle(b, c, a, d));
        assert_eq!(x, in_circle(c, a, b, d));
        assert_eq!(x, in_circle(a, b, c, d));
    }
}

// ---------------------------------------------------------------------------------------
// I4
// ---------------------------------------------------------------------------------------

#[test]
fn i4_squares_and_closing_points() {
    let sq = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]];
    assert_eq!(winding(&sq, [1.0, 1.0]), 1);
    assert_eq!(winding(&sq, [3.0, 1.0]), 0);
    assert_eq!(winding(&sq, [-1.0, 1.0]), 0);
    let mut cw = sq;
    cw.reverse();
    assert_eq!(winding(&cw, [1.0, 1.0]), -1);
    let closed = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0]];
    assert_eq!(winding(&closed, [1.0, 1.0]), 1);
    let closed_twice = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0], [0.0, 0.0]];
    assert_eq!(winding(&closed_twice, [1.0, 1.0]), 1);
    let twice = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]];
    assert_eq!(winding(&twice, [1.0, 1.0]), 2);
    assert_eq!(winding(&[], [0.0, 0.0]), 0);
    assert_eq!(winding(&[[1.0, 1.0]], [0.0, 0.0]), 0);
}

#[test]
fn i4_figure_eight_and_vertices() {
    let eight = [[0.0, 0.0], [2.0, 1.0], [2.0, -1.0], [0.0, 0.0], [-2.0, 1.0], [-2.0, -1.0]];
    assert_eq!(winding(&eight, [1.5, 0.0]), -1);
    assert_eq!(winding(&eight, [-1.5, 0.0]), 1);
    assert_eq!(winding(&eight, [0.0, 0.5]), 0);
    assert_eq!(winding(&eight, [3.0, 0.0]), 0);
    // Half-lines through vertices.
    let diamond = [[0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]];
    assert_eq!(winding(&diamond, [0.0, 0.0]), 1);
    assert_eq!(winding(&diamond, [-2.0, 0.0]), 0);
    assert_eq!(winding(&diamond, [0.0, 1.5]), 0);
    let notch = [[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [3.0, 1.0], [2.0, 2.0], [1.0, 1.0], [0.0, 2.0]];
    assert_eq!(winding(&notch, [0.5, 1.0]), 1);
    assert_eq!(winding(&notch, [2.0, 1.0]), 1);
    assert_eq!(winding(&notch, [-1.0, 2.0]), 0);
    assert_eq!(winding(&notch, [2.5, 1.8]), 0);
}

#[test]
fn i4_half_turn_sides_and_axis_vertices() {
    // Sides whose ends lie in opposite quarters around p.
    let tri = [[3.0, -1.0], [-1.0, 3.0], [-1.0, -1.0]];
    assert_eq!(winding(&tri, [0.0, 0.0]), 1);
    let mut rev = tri;
    rev.reverse();
    assert_eq!(winding(&rev, [0.0, 0.0]), -1);
    // A side from an axis ray to nearly the opposite direction, passing just beside p.
    let tri2 = [[1.0, 0.0], [-1.0, 0.0001], [0.0, -1.0]];
    assert_eq!(winding(&tri2, [0.0, 0.0]), 1);
    assert_eq!(winding(&tri2, [0.0, 0.001]), 0);
    // Vertices exactly on each of the four axis rays from p.
    let plus = [[2.0, 0.0], [0.0, 2.0], [-2.0, 0.0], [0.0, -2.0]];
    assert_eq!(winding(&plus, [0.0, 0.0]), 1);
    assert_eq!(winding(&plus, [0.5, 0.0]), 1);
    assert_eq!(winding(&plus, [0.0, -0.5]), 1);
    assert_eq!(winding(&plus, [3.0, 0.0]), 0);
    assert_eq!(winding(&plus, [0.0, 3.0]), 0);
}

/// Winding number from the sum of the signed angles each side subtends at p.
fn winding_by_angles(points: &[Uv], p: Uv) -> i64 {
    let mut sum = 0.0;
    for i in 0..points.len() {
        let a = points[i];
        let b = points[(i + 1) % points.len()];
        let (ax, ay) = (a[0] - p[0], a[1] - p[1]);
        let (bx, by) = (b[0] - p[0], b[1] - p[1]);
        sum += (ax * by - ay * bx).atan2(ax * bx + ay * by);
    }
    (sum / TAU).round() as i64
}

#[test]
fn i4_random_rings_match_angle_sum() {
    let mut rng = Lcg(2024);
    for round in 0..200 {
        let n = 3 + round % 12;
        let ring: Vec<Uv> = (0..n).map(|_| [rng.range(-1.0, 1.0), rng.range(-1.0, 1.0)]).collect();
        // A ring that goes round twice as well (a star polygon {5/2}).
        let star: Vec<Uv> = (0..5)
            .map(|k| {
                let a = 0.3 + k as f64 * 2.0 * TAU / 5.0;
                [a.cos(), a.sin()]
            })
            .collect();
        for _ in 0..10 {
            let p = [rng.range(-1.2, 1.2), rng.range(-1.2, 1.2)];
            assert_eq!(winding(&ring, p), winding_by_angles(&ring, p), "{ring:?} {p:?}");
            assert_eq!(winding(&star, p), winding_by_angles(&star, p), "{p:?}");
        }
    }
    let star: Vec<Uv> = (0..5)
        .map(|k| {
            let a = 0.3 + k as f64 * 2.0 * TAU / 5.0;
            [a.cos(), a.sin()]
        })
        .collect();
    assert_eq!(winding(&star, [0.0, 0.0]), 2);
}

// ---------------------------------------------------------------------------------------
// I5
// ---------------------------------------------------------------------------------------

fn sides_of(rings: &[&[Uv]]) -> Vec<(Uv, Uv)> {
    let mut s = Vec::new();
    for ring in rings {
        for i in 0..ring.len() {
            s.push((ring[i], ring[(i + 1) % ring.len()]));
        }
    }
    s
}

#[test]
fn i5_square_with_hole_and_vertices() {
    let outer: [Uv; 4] = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
    let hole: [Uv; 4] = [[1.0, 1.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0]];
    let segs = sides_of(&[&outer[..], &hole[..]]);
    let all: Vec<u32> = (0..segs.len() as u32).collect();
    assert!(inside_listed(&segs, &all, [0.5, 2.0]));
    assert!(!inside_listed(&segs, &all, [2.0, 2.0]));
    assert!(inside_listed(&segs, &all, [2.0, 3.5]));
    assert!(inside_listed(&segs, &all, [0.5, 1.0])); // through the hole's corners
    assert!(inside_listed(&segs, &all, [0.5, 3.0]));
    assert!(!inside_listed(&segs, &all, [-1.0, 1.0]));
    assert!(!inside_listed(&segs, &all, [5.0, 2.0]));
    let diamond: [Uv; 4] = [[0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]];
    let d = sides_of(&[&diamond[..]]);
    let all: Vec<u32> = (0..4).collect();
    assert!(inside_listed(&d, &all, [0.0, 0.0]));
    assert!(!inside_listed(&d, &all, [-2.0, 0.0]));
    assert!(!inside_listed(&d, &all, [-2.0, 1.0]));
    // Unlisted sides are not looked at; listing only the relevant ones is enough.
    assert!(inside_listed(&d, &[1, 2], [0.0, 0.0]));
    assert!(!inside_listed(&d, &[], [0.0, 0.0]));
}

#[test]
fn i5_matches_winding_parity_on_star() {
    let mut rng = Lcg(5);
    let n = 40;
    let star: Vec<Uv> = (0..n)
        .map(|i| {
            let a = i as f64 * TAU / n as f64;
            let r = if i % 2 == 0 { 3.0 } else { rng.range(0.5, 2.5) };
            [r * a.cos(), r * a.sin()]
        })
        .collect();
    let segs = sides_of(&[star.as_slice()]);
    let all: Vec<u32> = (0..segs.len() as u32).collect();
    for _ in 0..3000 {
        let p = [rng.range(-3.5, 3.5), rng.range(-3.5, 3.5)];
        // Candidate list: the sides whose v-range holds p.v and reaching right of p, plus
        // some others.
        let listed: Vec<u32> = (0..segs.len() as u32)
            .filter(|&i| {
                let (a, b) = segs[i as usize];
                let spans = a[1].min(b[1]) <= p[1] && p[1] <= a[1].max(b[1]) && a[0].max(b[0]) >= p[0];
                spans || i % 7 == 0
            })
            .collect();
        let expect = winding(&star, p) % 2 != 0;
        assert_eq!(inside_listed(&segs, &all, p), expect);
        assert_eq!(inside_listed(&segs, &listed, p), expect);
    }
}

/// A point given in a frame's own coordinates.
trait At {
    fn at(&self, a: f64, b: f64, c: f64) -> Point;
}

impl At for Frame {
    fn at(&self, a: f64, b: f64, c: f64) -> Point {
        self.origin() + Vector::from(self.x()) * a + Vector::from(self.y()) * b + Vector::from(self.z()) * c
    }
}
