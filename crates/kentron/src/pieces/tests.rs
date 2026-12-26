//! Tests of the documented behaviour of A1–E2, including the edge cases named in the brief.

use super::*;
use crate::geometry::curve::{Circle, Curve, Line};
use crate::geometry::curve2::{Circle2, Line2};
use crate::geometry::surface::{Cylinder, Plane, Surface};
use crate::math::{Direction, Direction2, Frame, Frame2, Point2};
use std::f64::consts::TAU;
use crate::topo::{Child, EdgeUseId, LoopId, VertexId};

// ---------------------------------------------------------------------------------------
// Small deterministic pseudo-random numbers for property tests.
// ---------------------------------------------------------------------------------------

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}

// ---------------------------------------------------------------------------------------
// A1–A4
// ---------------------------------------------------------------------------------------

/// Crossings of the ray from `p` with the closed polygon `pts` (closing segment added).
fn crossings(pts: &[Uv], p: Uv) -> usize {
    (0..pts.len()).filter(|&i| crosses_ray(pts[i], pts[(i + 1) % pts.len()], p)).count()
}

#[test]
fn a2_simple_crossings() {
    assert!(crosses_ray([1.0, -1.0], [1.0, 1.0], [0.0, 0.0]));
    assert!(crosses_ray([1.0, 1.0], [1.0, -1.0], [0.0, 0.0]), "direction of the segment does not matter");
    assert!(!crosses_ray([-1.0, -1.0], [-1.0, 1.0], [0.0, 0.0]), "segment left of the point");
    assert!(!crosses_ray([1.0, 1.0], [2.0, 3.0], [0.0, 0.0]), "segment above the ray");
    assert!(!crosses_ray([1.0, -3.0], [2.0, -1.0], [0.0, 0.0]), "segment below the ray");
    // Slanted segment: crosses the level y = 0 at x = 0.5.
    assert!(crosses_ray([0.0, -1.0], [1.0, 1.0], [0.4, 0.0]));
    assert!(!crosses_ray([0.0, -1.0], [1.0, 1.0], [0.6, 0.0]));
}

#[test]
fn a2_horizontal_segments_never_cross() {
    assert!(!crosses_ray([1.0, 0.0], [5.0, 0.0], [0.0, 0.0]));
    assert!(!crosses_ray([5.0, 0.0], [1.0, 0.0], [0.0, 0.0]));
    assert!(!crosses_ray([1.0, 2.0], [5.0, 2.0], [0.0, 2.0]));
    assert!(!crosses_level([1.0, 2.0], [5.0, 2.0], 0.0, 2.0));
}

#[test]
fn a2_shared_vertex_counted_once_when_passing_through() {
    // Polyline passing through the ray's level at vertex (2, 0): exactly one counts.
    let p = [0.0, 0.0];
    let up = crosses_ray([2.0, -1.0], [2.0, 0.0], p) as u32 + crosses_ray([2.0, 0.0], [2.0, 1.0], p) as u32;
    assert_eq!(up, 1);
    let down = crosses_ray([2.0, 1.0], [2.0, 0.0], p) as u32 + crosses_ray([2.0, 0.0], [2.0, -1.0], p) as u32;
    assert_eq!(down, 1);
    // Touching the level from above (a valley at the vertex) or below (a peak): 0 or 2.
    let valley = crosses_ray([1.0, 1.0], [2.0, 0.0], p) as u32 + crosses_ray([2.0, 0.0], [3.0, 1.0], p) as u32;
    assert_eq!(valley % 2, 0);
    let peak = crosses_ray([1.0, -1.0], [2.0, 0.0], p) as u32 + crosses_ray([2.0, 0.0], [3.0, -1.0], p) as u32;
    assert_eq!(peak % 2, 0);
}

#[test]
fn a3_is_a2_in_parts() {
    let mut g = Lcg(7);
    for _ in 0..2000 {
        let a = [g.range(-2.0, 2.0).round(), g.range(-2.0, 2.0).round()];
        let b = [g.range(-2.0, 2.0).round(), g.range(-2.0, 2.0).round()];
        let p = [g.range(-2.0, 2.0).round(), g.range(-2.0, 2.0).round()];
        assert_eq!(crosses_ray(a, b, p), crosses_level(a, b, p[0], p[1]));
    }
}

#[test]
fn a2_parity_for_rays_through_vertices() {
    // Diamond: rays at the level of its left/right corners, and a notched shape with a
    // horizontal edge on the ray's level.
    let diamond = [[0.0, 1.0], [1.0, 0.0], [2.0, 1.0], [1.0, 2.0]];
    assert_eq!(crossings(&diamond, [0.5, 1.0]) % 2, 1);
    assert_eq!(crossings(&diamond, [-0.5, 1.0]) % 2, 0);
    assert_eq!(crossings(&diamond, [2.5, 1.0]) % 2, 0);
    assert_eq!(crossings(&diamond, [1.0, 1.5]) % 2, 1);
    let notched = [[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [3.0, 2.0], [3.0, 1.0], [1.0, 1.0], [1.0, 2.0], [0.0, 2.0]];
    assert_eq!(crossings(&notched, [0.5, 1.0]) % 2, 1);
    assert_eq!(crossings(&notched, [3.5, 1.0]) % 2, 1);
    assert_eq!(crossings(&notched, [-1.0, 1.0]) % 2, 0);
    assert_eq!(crossings(&notched, [5.0, 1.0]) % 2, 0);
    assert_eq!(crossings(&notched, [2.0, 1.5]) % 2, 0);
    assert_eq!(crossings(&notched, [-1.0, 2.0]) % 2, 0);
    assert_eq!(crossings(&notched, [2.0, 0.5]) % 2, 1);
}

#[test]
fn a2_parity_matches_a_slightly_moved_point_on_a_grid() {
    // Integer-vertex polygons and integer query points (rays through many vertices): the
    // answer must equal that for a point moved by a tiny amount off every level, for which
    // no vertex lies on the ray. Points on the boundary are skipped.
    let shapes: Vec<Vec<Uv>> = vec![
        vec![[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [3.0, 2.0], [3.0, 1.0], [1.0, 1.0], [1.0, 2.0], [0.0, 2.0]],
        vec![[0.0, 0.0], [2.0, 2.0], [4.0, 0.0], [4.0, 4.0], [2.0, 3.0], [0.0, 4.0]],
        vec![[1.0, 0.0], [3.0, 1.0], [4.0, 3.0], [2.0, 4.0], [0.0, 3.0], [2.0, 2.0], [0.0, 1.0]],
    ];
    for shape in &shapes {
        for x in -1..=5 {
            for y in -1..=5 {
                let p = [x as f64, y as f64];
                let n = shape.len();
                let on_edge = (0..n).any(|i| {
                    let (a, b) = (shape[i], shape[(i + 1) % n]);
                    let cross = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
                    cross == 0.0 && p[0] >= a[0].min(b[0]) && p[0] <= a[0].max(b[0]) && p[1] >= a[1].min(b[1]) && p[1] <= a[1].max(b[1])
                });
                if on_edge {
                    continue;
                }
                let moved = [p[0], p[1] + 1e-6];
                assert_eq!(crossings(shape, p) % 2, crossings(shape, moved) % 2, "shape {shape:?} point {p:?}");
            }
        }
    }
}

#[test]
fn a1_square_and_hole() {
    let outer: Vec<Uv> = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0], [0.0, 0.0]];
    let hole: Vec<Uv> = vec![[3.0, 3.0], [7.0, 3.0], [7.0, 7.0], [3.0, 7.0], [3.0, 3.0]];
    let both = [outer.clone(), hole.clone()];
    assert!(inside_polylines(std::slice::from_ref(&outer), [5.0, 5.0]));
    assert!(!inside_polylines(&both, [5.0, 5.0]), "inside two polylines: even");
    assert!(inside_polylines(&both, [1.0, 5.0]));
    assert!(inside_polylines(&both, [8.0, 5.0]));
    assert!(!inside_polylines(&both, [11.0, 5.0]));
    assert!(!inside_polylines(&both, [-1.0, 5.0]));
    // Rays level with vertices of both polylines.
    assert!(inside_polylines(&both, [1.0, 3.0]));
    assert!(inside_polylines(&both, [1.0, 7.0]));
    assert!(!inside_polylines(&both, [-1.0, 3.0]));
    // Slices work as polylines too.
    let slices: [&[Uv]; 2] = [&outer, &hole];
    assert!(inside_polylines(&slices, [2.0, 2.0]));
    assert!(!inside_polylines::<Vec<Uv>>(&[], [2.0, 2.0]));
}

#[test]
fn a1_rays_through_vertices() {
    let diamond: Vec<Uv> = vec![[0.0, 1.0], [1.0, 0.0], [2.0, 1.0], [1.0, 2.0], [0.0, 1.0]];
    assert!(inside_polylines(&[&diamond], [0.5, 1.0]));
    assert!(inside_polylines(&[&diamond], [1.5, 1.0]));
    assert!(!inside_polylines(&[&diamond], [-0.5, 1.0]));
    assert!(!inside_polylines(&[&diamond], [2.5, 1.0]));
    let notched: Vec<Uv> = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [3.0, 2.0], [3.0, 1.0], [1.0, 1.0], [1.0, 2.0], [0.0, 2.0], [0.0, 0.0]];
    assert!(inside_polylines(&[&notched], [0.5, 1.0]));
    assert!(inside_polylines(&[&notched], [3.5, 1.0]));
    assert!(!inside_polylines(&[&notched], [-1.0, 1.0]));
    assert!(!inside_polylines(&[&notched], [2.0, 1.5]));
    assert!(inside_polylines(&[&notched], [2.0, 0.5]));
}

#[test]
fn a1_nearly_coincident_ends() {
    // A closed polyline whose last point is a hair above its first, at the level of the
    // point asked about: the gap must not be seen as a crossing pair.
    let gap_up: Vec<Uv> = vec![[2.0, 1.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0], [2.0, 0.0], [2.0, 1.0 + 1e-12]];
    let gap_down: Vec<Uv> = vec![[2.0, 1.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0], [2.0, 0.0], [2.0, 1.0 - 1e-12]];
    for shape in [&gap_up, &gap_down] {
        assert!(inside_polylines(&[shape], [1.0, 1.0]));
        assert!(!inside_polylines(&[shape], [3.0, 1.0]));
        assert!(!inside_polylines(&[shape], [-1.0, 1.0]));
    }
    // The same boundary split into two pieces whose ends nearly meet at (2, 1) and (0, 0).
    let pieces: Vec<Vec<Uv>> = vec![
        vec![[0.0, 1e-11], [2.0, 0.0], [2.0, 1.0 + 1e-12]],
        vec![[2.0, 1.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0]],
    ];
    assert!(inside_polylines(&pieces, [1.0, 1.0]));
    assert!(inside_polylines(&pieces, [1.0, 0.5]));
    assert!(!inside_polylines(&pieces, [3.0, 1.0]));
    assert!(!inside_polylines(&pieces, [-1.0, 1.0]));
    // Two touching loops (outer and a hole sharing a nearly equal corner).
    let outer: Vec<Uv> = vec![[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0]];
    let hole: Vec<Uv> = vec![[1.5, 0.5], [2.0, 1.0 + 1e-12], [1.5, 1.5], [1.5, 0.5]];
    assert!(inside_polylines(&[&outer, &hole], [1.0, 1.0]));
    assert!(!inside_polylines(&[&outer, &hole], [1.8, 1.0]));
}

#[test]
fn a1_agrees_with_exact_counting_away_from_the_boundary() {
    let mut g = Lcg(11);
    // A star-shaped polygon (an even number of corners, closed by repeating the first).
    let n = 38;
    let mut star: Vec<Uv> = (0..n)
        .map(|i| {
            let a = TAU * i as f64 / n as f64;
            let r = if i % 2 == 0 { 3.0 } else { 1.5 };
            [r * a.cos(), r * a.sin()]
        })
        .collect();
    star.push(star[0]);
    for _ in 0..3000 {
        let p = [g.range(-4.0, 4.0), g.range(-4.0, 4.0)];
        let exact = crossings(&star[..n], p) % 2 == 1;
        // Required: correct for points farther than about 1e-9 × size (size 6 here).
        if distance_to_polyline(&star, p) > 6e-9 {
            assert_eq!(inside_polylines(&[&star], p), exact, "{p:?}");
        }
    }
}

#[test]
fn a1_scale_follows_the_polylines() {
    // Requirement: points farther than about 1e-9 × size from every polyline are
    // classified correctly, whatever the units of the parameter plane.
    for &(origin, size) in &[(0.0, 1e-3), (0.0, 1.0), (0.0, 1e4), (100.0, 1e-3), (-5e3, 2.0)] {
        let o = origin;
        let s = size;
        let square: Vec<Uv> = vec![[o, o], [o + s, o], [o + s, o + s], [o, o + s], [o, o]];
        let d = 3e-9 * s; // just beyond the required distance
        // Just inside / outside each side, also level with the corners.
        assert!(inside_polylines(&[&square], [o + s / 2.0, o + s - d]), "below top, size {s}");
        assert!(!inside_polylines(&[&square], [o + s / 2.0, o + s + d]), "above top, size {s}");
        assert!(inside_polylines(&[&square], [o + s / 2.0, o + d]), "above bottom, size {s}");
        assert!(!inside_polylines(&[&square], [o + s / 2.0, o - d]), "below bottom, size {s}");
        assert!(inside_polylines(&[&square], [o + s - d, o + s / 2.0]), "left of right side, size {s}");
        assert!(!inside_polylines(&[&square], [o + s + d, o + s / 2.0]), "right of right side, size {s}");
        assert!(inside_polylines(&[&square], [o + d, o + s / 2.0]), "right of left side, size {s}");
        assert!(!inside_polylines(&[&square], [o - d, o + s / 2.0]), "left of left side, size {s}");
        assert!(!inside_polylines(&[&square], [o - s, o + s]), "level with a corner, size {s}");
        // Nearly coincident ends (a gap of 1e-12 × size) level with the point asked about.
        let gap: Vec<Uv> = vec![[o + s, o + s / 2.0], [o + s, o + s], [o, o + s], [o, o], [o + s, o], [o + s, o + s / 2.0 + 1e-12 * s]];
        assert!(inside_polylines(&[&gap], [o + s / 2.0, o + s / 2.0]), "gap, size {s}");
        assert!(!inside_polylines(&[&gap], [o - s / 2.0, o + s / 2.0]), "gap, outside, size {s}");
    }
}

#[test]
fn a4_candidates_and_nan() {
    let square: Vec<(Uv, Uv)> = vec![
        ([0.0, 0.0], [4.0, 0.0]),
        ([4.0, 0.0], [4.0, 4.0]),
        ([4.0, 4.0], [0.0, 4.0]),
        ([0.0, 4.0], [0.0, 0.0]),
    ];
    let all = [0, 1, 2, 3];
    assert!(inside_segments(&square, &all, [2.0, 2.0]));
    assert!(!inside_segments(&square, &all, [5.0, 2.0]));
    assert!(!inside_segments(&square, &all, [-1.0, 2.0]));
    // Rays through vertices: level with the bottom and top corners.
    assert!(!inside_segments(&square, &all, [-1.0, 0.0]));
    assert!(!inside_segments(&square, &all, [-1.0, 4.0]));
    // Only the right side can be crossed from inside; listing just it is enough.
    assert!(inside_segments(&square, &[1], [2.0, 2.0]));
    assert!(!inside_segments(&square, &[], [2.0, 2.0]));
    // NaN segments never count, out-of-range indices are ignored.
    let mut with_nan = square.clone();
    with_nan.push(([3.0, f64::NAN], [3.0, 3.0]));
    with_nan.push(([f64::NAN, 1.0], [3.0, 3.0]));
    with_nan.push(([3.0, 1.0], [3.0, f64::NAN]));
    with_nan.push(([3.0, 1.0], [f64::NAN, 3.0]));
    assert!(inside_segments(&with_nan, &[0, 1, 2, 3, 4, 5, 6, 7, 99], [2.0, 2.0]));
    // A loop with a hole, all segments listed.
    let mut holed = square.clone();
    holed.extend([
        ([1.0, 1.0], [3.0, 1.0]),
        ([3.0, 1.0], [3.0, 3.0]),
        ([3.0, 3.0], [1.0, 3.0]),
        ([1.0, 3.0], [1.0, 1.0]),
    ]);
    let all8: Vec<usize> = (0..8).collect();
    assert!(!inside_segments(&holed, &all8, [2.0, 2.0]));
    assert!(inside_segments(&holed, &all8, [0.5, 1.0]));
    assert!(inside_segments(&holed, &all8, [0.5, 3.0]));
}

// ---------------------------------------------------------------------------------------
// A5
// ---------------------------------------------------------------------------------------

fn pt(x: f64, y: f64, z: f64) -> Point {
    Point::new(x, y, z)
}

fn gap_of(a: Point, b: Point, c: Point, d: Point) -> (f64, f64, f64) {
    let (e, f, s, r) = closest_on_segments(a, b, c, d);
    assert!(s.is_finite() && r.is_finite());
    assert!((0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&r), "s = {s}, r = {r}");
    assert_eq!((e, f), (b - a, d - c));
    ((a + e * s).distance(c + f * r), s, r)
}

fn brute_gap(a: Point, b: Point, c: Point, d: Point) -> f64 {
    let n = 400;
    let mut best = f64::INFINITY;
    for i in 0..=n {
        let p = a + (b - a) * (i as f64 / n as f64);
        // The closest point of c–d to p, exactly.
        let f = d - c;
        let ff = f.dot(f);
        let r = if ff > 0.0 { ((p - c).dot(f) / ff).clamp(0.0, 1.0) } else { 0.0 };
        best = best.min(p.distance(c + f * r));
    }
    best
}

#[test]
fn a5_skew_segments() {
    let (g, s, r) = gap_of(pt(-1.0, 0.0, 0.0), pt(1.0, 0.0, 0.0), pt(0.0, -1.0, 1.0), pt(0.0, 1.0, 1.0));
    assert!((g - 1.0).abs() < 1e-12);
    assert!((s - 0.5).abs() < 1e-12 && (r - 0.5).abs() < 1e-12);
    // Closest at an end of one segment.
    let (g, s, _) = gap_of(pt(2.0, 0.0, 0.0), pt(3.0, 0.0, 0.0), pt(0.0, -1.0, 1.0), pt(0.0, 1.0, 1.0));
    assert!((g - 5f64.sqrt()).abs() < 1e-12);
    assert_eq!(s, 0.0);
}

#[test]
fn a5_degenerate_segments() {
    // Point and point.
    let (g, _, _) = gap_of(pt(1.0, 1.0, 1.0), pt(1.0, 1.0, 1.0), pt(4.0, 5.0, 1.0), pt(4.0, 5.0, 1.0));
    assert!((g - 5.0).abs() < 1e-12);
    // Point and segment, both ways round.
    let (g, _, r) = gap_of(pt(0.5, 1.0, 0.0), pt(0.5, 1.0, 0.0), pt(0.0, 0.0, 0.0), pt(1.0, 0.0, 0.0));
    assert!((g - 1.0).abs() < 1e-12 && (r - 0.5).abs() < 1e-12);
    let (g, s, _) = gap_of(pt(0.0, 0.0, 0.0), pt(1.0, 0.0, 0.0), pt(2.0, 1.0, 0.0), pt(2.0, 1.0, 0.0));
    assert!((g - 2f64.sqrt()).abs() < 1e-12 && s == 1.0);
}

#[test]
fn a5_parallel_segments() {
    // Overlapping parallel segments one unit apart: any pair over the overlap, gap 1.
    let (g, s, r) = gap_of(pt(0.0, 0.0, 0.0), pt(2.0, 0.0, 0.0), pt(1.0, 1.0, 0.0), pt(3.0, 1.0, 0.0));
    assert!((g - 1.0).abs() < 1e-12, "{g} {s} {r}");
    // Disjoint collinear ones: gap between the near ends.
    let (g, s, r) = gap_of(pt(0.0, 0.0, 0.0), pt(1.0, 0.0, 0.0), pt(3.0, 0.0, 0.0), pt(5.0, 0.0, 0.0));
    assert!((g - 2.0).abs() < 1e-12 && s == 1.0 && r == 0.0);
    // Anti-parallel.
    let (g, _, _) = gap_of(pt(0.0, 0.0, 0.0), pt(2.0, 0.0, 0.0), pt(3.0, 0.5, 0.0), pt(1.5, 0.5, 0.0));
    assert!((g - 0.5).abs() < 1e-12);
    // Nearly parallel.
    let (g, _, _) = gap_of(pt(0.0, 0.0, 0.0), pt(1.0, 0.0, 0.0), pt(0.0, 1.0, 0.0), pt(1.0, 1.0 + 1e-13, 0.0));
    assert!((g - 1.0).abs() < 1e-9);
}

#[test]
fn a5_matches_brute_force() {
    let mut g = Lcg(3);
    for _ in 0..400 {
        let mut p = || pt(g.range(-2.0, 2.0), g.range(-2.0, 2.0), g.range(-2.0, 2.0));
        let (a, b, c, d) = (p(), p(), p(), p());
        let (gap, _, _) = gap_of(a, b, c, d);
        let brute = brute_gap(a, b, c, d);
        assert!(gap <= brute + 1e-12, "{gap} > {brute}");
        assert!(gap >= brute - 0.02, "brute force sampling is coarse, but not that coarse");
    }
}

#[test]
fn a5_no_nan_for_large_or_tiny_finite_inputs() {
    let big = 1e300;
    let (_, _, s, r) = closest_on_segments(pt(-big, 0.0, 0.0), pt(big, 0.0, 0.0), pt(0.0, -big, 1.0), pt(0.0, big, 1.0));
    assert!(s.is_finite() && r.is_finite());
    let tiny = 1e-300;
    let (_, _, s, r) = closest_on_segments(pt(0.0, 0.0, 0.0), pt(tiny, 0.0, 0.0), pt(0.0, tiny, 0.0), pt(tiny, tiny, 0.0));
    assert!(s.is_finite() && r.is_finite());
}

// ---------------------------------------------------------------------------------------
// B1–B3
// ---------------------------------------------------------------------------------------

/// The basis function N_{i,p}(t) straight from the recurrence (reference for the tests).
fn reference(k: &[f64], i: usize, p: usize, t: f64) -> f64 {
    if p == 0 {
        return if k[i] <= t && t < k[i + 1] { 1.0 } else { 0.0 };
    }
    let mut v = 0.0;
    if k[i + p] > k[i] {
        v += (t - k[i]) / (k[i + p] - k[i]) * reference(k, i, p - 1, t);
    }
    if k[i + p + 1] > k[i + 1] {
        v += (k[i + p + 1] - t) / (k[i + p + 1] - k[i + 1]) * reference(k, i + 1, p - 1, t);
    }
    v
}

/// The span of `t` (last one for the end of the range).
fn span_of(k: &[f64], p: usize, t: f64) -> usize {
    let last = k.len() - p - 2;
    let mut s = p;
    while s < last && k[s + 1] <= t {
        s += 1;
    }
    s
}

const CLAMPED: [f64; 12] = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0];

#[test]
fn b1_values_sum_to_one_and_match_reference() {
    let k = &CLAMPED;
    let p = 3;
    for step in 0..=80 {
        let t = 4.0 * step as f64 / 80.0;
        let span = span_of(k, p, t);
        let (v, d) = basis_and_first::<6>(k, 0, span, t, p, false);
        let sum: f64 = v.iter().sum();
        assert!((sum - 1.0).abs() < 1e-14, "t = {t}: sum {sum}");
        assert!(v.iter().all(|x| *x >= -1e-15));
        assert_eq!(&v[p + 1..], &[0.0; 2]);
        assert_eq!(d, [0.0; 6]);
        if t < 4.0 {
            for (j, value) in v.iter().enumerate().take(p + 1) {
                assert!((value - reference(k, span - p + j, p, t)).abs() < 1e-14);
            }
        }
    }
}

/// Finite-difference check of first and second derivatives (B1, B2, B3 agree).
fn check_derivatives(k: &[f64], p: usize, ts: &[f64]) {
    let h = 1e-5;
    for &t in ts {
        let span = span_of(k, p, t);
        let (_, d) = basis_and_first::<8>(k, 0, span, t, p, true);
        let [v2, d2, s2] = basis_to_second::<8>(k, 0, span, t, p);
        let all = basis_derivatives(k, span, t, p, p);
        let (vp, dp) = basis_and_first::<8>(k, 0, span, t + h, p, true);
        let (vm, dm) = basis_and_first::<8>(k, 0, span, t - h, p, true);
        let d_sum: f64 = d.iter().sum();
        assert!(d_sum.abs() < 1e-10, "derivatives sum to 0");
        for j in 0..=p {
            let fd = (vp[j] - vm[j]) / (2.0 * h);
            assert!((d[j] - fd).abs() < 1e-5 * (1.0 + fd.abs()), "first derivative p={p} t={t} j={j}: {} vs {fd}", d[j]);
            assert!((d2[j] - d[j]).abs() < 1e-12);
            assert!((all[0][j] - v2[j]).abs() < 1e-14);
            assert!((all[1][j] - d[j]).abs() < 1e-11);
            let fd2 = (dp[j] - dm[j]) / (2.0 * h);
            if p >= 2 {
                assert!((s2[j] - fd2).abs() < 1e-4 * (1.0 + fd2.abs()), "second derivative p={p} t={t} j={j}: {} vs {fd2}", s2[j]);
                assert!((all[2][j] - s2[j]).abs() < 1e-10);
            } else {
                assert_eq!(s2[j], 0.0);
            }
        }
        // Higher orders of B3 by finite differences of the order below.
        for m in 3..=p {
            let up = basis_derivatives(k, span, t + h, p, m);
            let down = basis_derivatives(k, span, t - h, p, m);
            for j in 0..=p {
                let fd = (up[m - 1][j] - down[m - 1][j]) / (2.0 * h);
                assert!((all[m][j] - fd).abs() < 1e-4 * (1.0 + fd.abs()), "order {m} p={p} t={t} j={j}");
            }
        }
    }
}

#[test]
fn b_derivatives_match_finite_differences() {
    check_derivatives(&CLAMPED, 3, &[0.3, 0.7, 1.5, 2.5, 3.2, 3.9]);
    let uniform: Vec<f64> = (0..=12).map(|i| i as f64 * 0.5).collect();
    for p in 1..=4 {
        check_derivatives(&uniform, p, &[2.3, 2.6, 3.1, 3.7]);
    }
    let uneven = [0.0, 0.0, 0.0, 0.0, 0.0, 0.1, 0.5, 1.7, 1.75, 3.0, 3.0, 3.0, 3.0, 3.0];
    check_derivatives(&uneven, 4, &[0.05, 0.3, 1.0, 1.72, 2.5]);
}

#[test]
fn b_repeated_knots_and_jumps() {
    // Degree 2 with an interior knot of multiplicity 3 (a jump at 1) and one of 2 at 2.
    let k = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
    let p = 2;
    for &t in &[0.0, 0.5, 0.999, 1.0, 1.5, 2.0, 2.5, 3.0] {
        let span = span_of(&k, p, t);
        let [v, d, s] = basis_to_second::<4>(&k, 0, span, t, p);
        assert!((v.iter().sum::<f64>() - 1.0).abs() < 1e-14, "t={t}");
        assert!(v.iter().chain(&d).chain(&s).all(|x| x.is_finite()));
    }
    // At the triple knot the function starting there is 1 (interpolation of the jump).
    let span = span_of(&k, p, 1.0);
    assert_eq!(span, 5);
    let (v, _) = basis_and_first::<3>(&k, 0, span, 1.0, p, true);
    assert_eq!(v, [1.0, 0.0, 0.0]);
    // Just below the jump, evaluated on the span before it.
    let (v, _) = basis_and_first::<3>(&k, 0, 2, 1.0, p, true);
    assert_eq!(v, [0.0, 0.0, 1.0]);
    check_derivatives(&k, p, &[0.3, 0.8, 1.2, 1.9, 2.4]);
}

#[test]
fn b_offset_slices_give_the_same_answers() {
    let k = &CLAMPED;
    let p = 3;
    for &t in &[0.2, 1.0, 1.5, 2.2, 3.0, 3.8] {
        let span = span_of(k, p, t);
        let first = span - p + 1;
        let (v0, d0) = basis_and_first::<5>(k, 0, span, t, p, true);
        let (v1, d1) = basis_and_first::<5>(&k[first..=span + p], first, span, t, p, true);
        assert_eq!((v0, d0), (v1, d1));
        let full = basis_to_second::<5>(k, 0, span, t, p);
        let part = basis_to_second::<5>(&k[first..=span + p], first, span, t, p);
        assert_eq!(full, part);
    }
}

#[test]
fn b_degree_zero_and_one() {
    let k = [0.0, 1.0, 2.0, 3.0];
    let (v, d) = basis_and_first::<2>(&k, 0, 1, 1.5, 0, true);
    assert_eq!((v, d), ([1.0, 0.0], [0.0, 0.0]));
    let all = basis_derivatives(&k, 1, 1.5, 0, 0);
    assert_eq!(all, vec![vec![1.0]]);
    // Degree 1: hat functions.
    let (v, d) = basis_and_first::<2>(&k, 0, 1, 1.25, 1, true);
    assert_eq!(v, [0.75, 0.25]);
    assert_eq!(d, [-1.0, 1.0]);
    let [_, _, s] = basis_to_second::<3>(&k, 0, 1, 1.25, 1);
    assert_eq!(s, [0.0; 3]);
}

#[test]
fn b3_shape_of_result() {
    let k = &CLAMPED;
    // k_6 = 2 ≤ t < k_7 = 3.
    let r = basis_derivatives(k, 6, 2.5, 3, 2);
    assert_eq!(r.len(), 3);
    assert!(r.iter().all(|row| row.len() == 4));
    // Third derivative of a cubic is constant on a span and sums to 0.
    let a = basis_derivatives(k, 6, 2.1, 3, 3);
    let b = basis_derivatives(k, 6, 2.9, 3, 3);
    for j in 0..4 {
        assert!((a[3][j] - b[3][j]).abs() < 1e-9);
    }
    assert!(a[3].iter().sum::<f64>().abs() < 1e-9);
}

// ---------------------------------------------------------------------------------------
// C1, C2
// ---------------------------------------------------------------------------------------

fn spline(degree: usize, knots: &[f64], mults: &[usize], periodic: bool) -> CurveKind {
    CurveKind::BSpline { degree, knots: knots.to_vec(), multiplicities: mults.to_vec(), periodic }
}

#[test]
fn c1_smooth_curves() {
    assert_eq!(intervals(&CurveKind::Smooth, 0.0, 5.0, Continuity::CN), vec![0.0, 5.0]);
    let off = CurveKind::Offset(Box::new(CurveKind::Smooth));
    assert_eq!(intervals(&off, -1.0, 1.0, Continuity::C3), vec![-1.0, 1.0]);
    assert!(breaks(&CurveKind::Smooth).is_empty());
    assert!(breaks(&off).is_empty());
}

#[test]
fn c1_bspline_by_continuity() {
    // Cubic; knot 1 simple (C2), knot 2 double (C1), knot 3 triple (C0), knot 4 quadruple
    // (a jump), ends 0 and 5.
    let c = spline(3, &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0], &[4, 1, 2, 3, 4, 4], false);
    assert_eq!(intervals(&c, 0.0, 5.0, Continuity::C0), vec![0.0, 4.0, 5.0]);
    assert_eq!(intervals(&c, 0.0, 5.0, Continuity::G1), vec![0.0, 3.0, 4.0, 5.0]);
    assert_eq!(intervals(&c, 0.0, 5.0, Continuity::C1), vec![0.0, 3.0, 4.0, 5.0]);
    assert_eq!(intervals(&c, 0.0, 5.0, Continuity::G2), vec![0.0, 2.0, 3.0, 4.0, 5.0]);
    assert_eq!(intervals(&c, 0.0, 5.0, Continuity::C2), vec![0.0, 2.0, 3.0, 4.0, 5.0]);
    assert_eq!(intervals(&c, 0.0, 5.0, Continuity::C3), vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0]);
    assert_eq!(intervals(&c, 0.0, 5.0, Continuity::CN), vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0]);
    // Part of the range, and beyond the knots (smooth extension: the ends are not breaks).
    assert_eq!(intervals(&c, 1.5, 3.5, Continuity::C3), vec![1.5, 2.0, 3.0, 3.5]);
    assert_eq!(intervals(&c, -2.0, 7.0, Continuity::C3), vec![-2.0, 1.0, 2.0, 3.0, 4.0, 7.0]);
    assert_eq!(intervals(&c, 2.2, 2.8, Continuity::CN), vec![2.2, 2.8]);
    assert_eq!(breaks(&c), vec![1.0, 2.0, 3.0, 4.0]);
}

#[test]
fn c1_not_listed_twice_near_the_ends() {
    let c = spline(3, &[0.0, 1.0, 2.0, 3.0], &[4, 1, 1, 4], false);
    assert_eq!(intervals(&c, 1.0, 3.0, Continuity::C3), vec![1.0, 2.0, 3.0]);
    assert_eq!(intervals(&c, 1.0 - 1e-14, 2.0 + 1e-14, Continuity::C3), vec![1.0 - 1e-14, 2.0 + 1e-14]);
    assert_eq!(intervals(&c, 1.0 - 1e-9, 2.0, Continuity::C3), vec![1.0 - 1e-9, 1.0, 2.0]);
    // Relative to the knots' magnitude.
    let big = spline(3, &[0.0, 1e6, 2e6, 3e6], &[4, 1, 1, 4], false);
    assert_eq!(intervals(&big, 1e6 + 1e-7, 3e6, Continuity::C3), vec![1e6 + 1e-7, 2e6, 3e6]);
}

#[test]
fn c1_periodic_over_several_periods() {
    // Period 4, all knots simple on a cubic: C2 everywhere, so breaks for C3 only.
    let c = spline(3, &[0.0, 1.0, 2.0, 3.0, 4.0], &[1, 1, 1, 1, 1], true);
    assert_eq!(intervals(&c, 0.0, 4.0, Continuity::C2), vec![0.0, 4.0]);
    assert_eq!(intervals(&c, 0.0, 4.0, Continuity::C3), vec![0.0, 1.0, 2.0, 3.0, 4.0]);
    assert_eq!(
        intervals(&c, -2.5, 9.0, Continuity::C3),
        vec![-2.5, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]
    );
    assert_eq!(intervals(&c, 0.5, 8.0, Continuity::C3), vec![0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]);
    // The period's end knot carries the first knot's multiplicity: a C0 point at 10 + 4n.
    let d = spline(2, &[10.0, 11.0, 12.0, 14.0], &[2, 1, 2, 9], true);
    assert_eq!(intervals(&d, 0.0, 20.0, Continuity::C1), vec![0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0]);
    assert_eq!(intervals(&d, 11.5, 16.5, Continuity::C2), vec![11.5, 12.0, 14.0, 15.0, 16.0, 16.5]);
    assert_eq!(breaks(&d), vec![11.0, 12.0]);
    assert_eq!(breaks(&c), vec![1.0, 2.0, 3.0]);
}

#[test]
fn c1_offsets_are_one_order_less_smooth() {
    let basis = spline(3, &[0.0, 1.0, 2.0, 3.0], &[4, 1, 2, 4], false);
    let off = CurveKind::Offset(Box::new(basis.clone()));
    assert_eq!(intervals(&basis, 0.0, 3.0, Continuity::C2), vec![0.0, 2.0, 3.0]);
    assert_eq!(intervals(&off, 0.0, 3.0, Continuity::C2), vec![0.0, 1.0, 2.0, 3.0]);
    assert_eq!(intervals(&basis, 0.0, 3.0, Continuity::C1), vec![0.0, 3.0]);
    assert_eq!(intervals(&off, 0.0, 3.0, Continuity::C1), vec![0.0, 2.0, 3.0]);
    assert_eq!(intervals(&off, 0.0, 3.0, Continuity::C0), vec![0.0, 3.0]);
    let off2 = CurveKind::Offset(Box::new(off.clone()));
    assert_eq!(intervals(&off2, 0.0, 3.0, Continuity::C0), vec![0.0, 2.0, 3.0]);
    assert_eq!(breaks(&off), vec![1.0, 2.0]);
    assert_eq!(breaks(&off2), vec![1.0, 2.0]);
    // Offset of a periodic curve.
    let per = CurveKind::Offset(Box::new(spline(2, &[0.0, 1.0, 2.0], &[1, 1, 1], true)));
    assert_eq!(intervals(&per, 0.0, 4.0, Continuity::C0), vec![0.0, 4.0]);
    assert_eq!(intervals(&per, 0.0, 4.0, Continuity::C1), vec![0.0, 1.0, 2.0, 3.0, 4.0]);
}

// ---------------------------------------------------------------------------------------
// D1, D2
// ---------------------------------------------------------------------------------------

fn is_permutation(order: &[usize], n: usize) -> bool {
    let mut seen = vec![false; n];
    order.len() == n && order.iter().all(|&i| i < n && !std::mem::replace(&mut seen[i], true))
}

#[test]
fn d1_chains_already_in_order() {
    assert_eq!(connected_order(&[]), Vec::<usize>::new());
    assert_eq!(connected_order(&[(1, 2), (2, 3), (3, 4)]), vec![0, 1, 2]);
    assert_eq!(connected_order(&[(1, 2), (2, 3), (3, 1)]), vec![0, 1, 2]);
    assert_eq!(connected_order(&[(1, 2), (2, 3), (7, 8), (8, 9), (9, 7)]), vec![0, 1, 2, 3, 4]);
    assert_eq!(connected_order(&[(4, 4)]), vec![0]);
}

#[test]
fn d1_open_runs_start_at_their_free_end() {
    assert_eq!(connected_order(&[(3, 4), (1, 2), (2, 3)]), vec![1, 2, 0]);
    assert_eq!(connected_order(&[(2, 3), (5, 6), (1, 2)]), vec![2, 0, 1]);
    assert_eq!(connected_order(&[(10, 11), (1, 2), (11, 12), (2, 3)]), vec![0, 2, 1, 3]);
}

#[test]
fn d1_closed_runs_start_at_their_first_listed_piece() {
    assert_eq!(connected_order(&[(2, 3), (1, 2), (3, 1)]), vec![0, 2, 1]);
    assert_eq!(connected_order(&[(5, 6), (3, 1), (6, 5), (1, 3)]), vec![0, 2, 1, 3]);
}

#[test]
fn d1_always_a_permutation_and_deterministic() {
    let mut g = Lcg(5);
    for _ in 0..200 {
        let n = (g.next() * 12.0) as usize;
        let pieces: Vec<Ends> = (0..n).map(|_| ((g.next() * 6.0) as usize, (g.next() * 6.0) as usize)).collect();
        let a = connected_order(&pieces);
        assert!(is_permutation(&a, n), "{pieces:?} -> {a:?}");
        assert_eq!(a, connected_order(&pieces));
    }
}

/// D2 test data: vertex points (on a line) with tolerances.
fn places(points: &[(f64, f64)]) -> impl Fn(usize) -> (Point, f64) + '_ {
    move |id| (Point::new(points[id].0, 0.0, 0.0), points[id].1)
}

#[test]
fn d2_seam_chosen_by_uv() {
    // Cylinder face: bottom circle at vertex 0, seam 0 → 1, top circle at 1 (backwards),
    // seam back 1 → 0. Two pieces leave vertex 0 and two leave vertex 1.
    let h = 3.0;
    let bottom = ((0, 0), Some(([0.0, 0.0], [TAU, 0.0])));
    let up = ((0, 1), Some(([TAU, 0.0], [TAU, h])));
    let top = ((1, 1), Some(([TAU, h], [0.0, h])));
    let down = ((1, 0), Some(([0.0, h], [0.0, 0.0])));
    let table = [(0.0, 1e-7), (3.0, 1e-7)];
    let pos = places(&table);
    assert_eq!(travel_order(&[bottom, up, top, down], &pos), vec![0, 1, 2, 3]);
    // Shuffled: from the seam going up, the top circle (starting where it ends in uv) must
    // come next, not the seam coming down.
    assert_eq!(travel_order(&[up, down, bottom, top], &pos), vec![0, 3, 1, 2]);
    assert_eq!(travel_order(&[up, top, bottom, down], &pos), vec![0, 1, 3, 2]);
    // Without uv the input order decides between equal candidates.
    let bare: Vec<(Ends, Option<(Uv, Uv)>)> = [bottom, up, top, down].iter().map(|p| (p.0, None)).collect();
    assert_eq!(travel_order(&bare, &pos), vec![0, 1, 2, 3]);
}

#[test]
fn d2_near_vertices_meet() {
    // Vertices 1~2, 3~4, 5~0 are distinct but within tolerance.
    let table = [(0.0, 1e-6), (1.0, 1e-6), (1.0 + 5e-7, 1e-7), (2.0, 1e-7), (2.0, 1e-7), (5e-7, 1e-7)];
    let pos = places(&table);
    let a = ((0, 1), None);
    let b = ((2, 3), None);
    let c = ((4, 5), None);
    assert_eq!(travel_order(&[a, b, c], &pos), vec![0, 1, 2]);
    assert_eq!(travel_order(&[c, a, b], &pos), vec![0, 1, 2]);
    assert_eq!(travel_order(&[b, c, a], &pos), vec![0, 1, 2]);
    assert_eq!(travel_order(&[b, a, c], &pos), vec![0, 2, 1]);
    // Too far apart: 2 is 5e-7 from 1, beyond both tolerances if they are smaller.
    let far_table = [(0.0, 1e-8), (1.0, 1e-8), (1.0 + 5e-7, 1e-8), (2.0, 1e-8), (2.0, 1e-8), (5e-7, 1e-8)];
    let far = places(&far_table);
    assert_eq!(travel_order(&[b, a, c], &far), vec![0, 2, 1]);
    assert_eq!(travel_order(&[a, b, c], &far), vec![0, 1, 2]);
    assert_eq!(travel_order(&[c, b, a], &far), vec![1, 0, 2]);
}

#[test]
fn d2_exact_equality_preferred_over_nearness() {
    // From piece 0 (ending at vertex 1): piece 1 starts at vertex 7, near 1; piece 2 starts
    // at vertex 1 itself.
    let table = [(0.0, 1e-7), (1.0, 1e-6), (9.0, 1e-7), (9.0, 1e-7), (9.0, 1e-7), (9.0, 1e-7), (9.0, 1e-7), (1.0, 1e-7), (5.0, 1e-7), (7.0, 1e-7)];
    let pos = places(&table);
    let order = travel_order(&[((0, 1), None), ((7, 9), None), ((1, 8), None)], &pos);
    assert_eq!(order, vec![0, 2, 1]);
}

#[test]
fn d2_always_a_permutation() {
    let mut g = Lcg(9);
    let pts: Vec<(f64, f64)> = (0..8).map(|i| ((i / 2) as f64 + 1e-8 * (i % 2) as f64, 1e-7)).collect();
    let pos = places(&pts);
    for _ in 0..200 {
        let n = (g.next() * 10.0) as usize;
        let pieces: Vec<(Ends, Option<(Uv, Uv)>)> = (0..n)
            .map(|_| {
                let e = ((g.next() * 8.0) as usize, (g.next() * 8.0) as usize);
                let uv = if g.next() < 0.5 { None } else { Some(([g.next(), g.next()], [g.next(), g.next()])) };
                (e, uv)
            })
            .collect();
        let a = travel_order(&pieces, &pos);
        assert!(is_permutation(&a, n));
        assert_eq!(a, travel_order(&pieces, &pos));
    }
}

// ---------------------------------------------------------------------------------------
// E1, E2
// ---------------------------------------------------------------------------------------

/// Builds 2D-curve loops in a model (3D geometry: the same lines/circles at z = 0).
struct Builder {
    m: Model,
}

impl Builder {
    fn new() -> Builder {
        Builder { m: Model::new() }
    }

    fn vertex(&mut self, p: Uv) -> VertexId {
        self.m.add_vertex(Point::new(p[0], p[1], 0.0), 1e-7).unwrap()
    }

    /// A straight use from `a` to `b`. With `backwards`, the edge runs from `b` to `a` and
    /// the use travels it reversed.
    fn line_use(&mut self, va: VertexId, vb: VertexId, a: Uv, b: Uv, backwards: bool, curve: bool) -> EdgeUseId {
        let (s, e, vs, ve) = if backwards { (b, a, vb, va) } else { (a, b, va, vb) };
        let len = (e[0] - s[0]).hypot(e[1] - s[1]);
        let (dx, dy) = ((e[0] - s[0]) / len, (e[1] - s[1]) / len);
        let line = Curve::Line(Line::new(Point::new(s[0], s[1], 0.0), Direction::new(dx, dy, 0.0)));
        let edge = self.m.add_edge(vs, ve, Some(line), (0.0, len), 1e-7).unwrap();
        let c2 = curve.then(|| Curve2::Line(Line2::new(Point2::new(s[0], s[1]), Direction2::new(dx, dy))));
        self.m.add_edge_use(edge, backwards, c2).unwrap()
    }

    fn polygon(&mut self, pts: &[Uv], role: LoopRole) -> LoopId {
        self.polygon_with(pts, role, |_| false, true)
    }

    fn polygon_with(&mut self, pts: &[Uv], role: LoopRole, backwards: impl Fn(usize) -> bool, curves: bool) -> LoopId {
        let vs: Vec<VertexId> = pts.iter().map(|&p| self.vertex(p)).collect();
        let n = pts.len();
        let uses: Vec<EdgeUseId> =
            (0..n).map(|i| self.line_use(vs[i], vs[(i + 1) % n], pts[i], pts[(i + 1) % n], backwards(i), curves)).collect();
        self.m.add_loop(&uses, role).unwrap()
    }

    /// A circle about `c` of radius `r`, one closed edge, travelled clockwise if `cw`.
    fn circle(&mut self, c: Uv, r: f64, cw: bool, role: LoopRole) -> LoopId {
        let v = self.vertex([c[0] + r, c[1]]);
        let frame = Frame::new(Point::new(c[0], c[1], 0.0), Direction::Z, Direction::X);
        let edge = self.m.add_edge(v, v, Some(Curve::Circle(Circle::new(frame, r))), (0.0, TAU), 1e-7).unwrap();
        let c2 = Curve2::Circle(Circle2::new(Frame2::new(Point2::new(c[0], c[1]), Direction2::X, true), r));
        let u = self.m.add_edge_use(edge, cw, Some(c2)).unwrap();
        self.m.add_loop(&[u], role).unwrap()
    }

    fn plane_face(&mut self, loops: &[LoopId]) -> FaceId {
        self.m.add_face(Surface::Plane(Plane::from_frame(Frame::WORLD)), 1e-7, false, loops).unwrap()
    }

    fn cylinder_face(&mut self, loops: &[LoopId]) -> FaceId {
        self.m.add_face(Surface::Cylinder(Cylinder::new(Frame::WORLD, 1.0)), 1e-7, false, loops).unwrap()
    }
}

fn square(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Uv> {
    vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
}

fn reported(b: &Builder, root: impl Into<AnyId>) -> Vec<AnyId> {
    holes_outside(&b.m, Ref::to(root.into())).into_iter().map(|r| r.id).collect()
}

#[test]
fn e1_planar_faces() {
    let mut b = Builder::new();
    let o = b.polygon(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer);
    let i = b.polygon(&square(2.0, 2.0, 4.0, 4.0), LoopRole::Inner);
    let good = b.plane_face(&[o, i]);
    let o = b.polygon(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer);
    let i1 = b.polygon(&square(2.0, 2.0, 4.0, 4.0), LoopRole::Inner);
    let i2 = b.polygon(&square(12.0, 2.0, 14.0, 4.0), LoopRole::Inner);
    let bad = b.plane_face(&[o, i1, i2]);
    // A hole straddling the outer boundary is not inside either.
    let o = b.polygon(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer);
    let i = b.polygon(&square(8.0, 2.0, 12.0, 4.0), LoopRole::Inner);
    let straddling = b.plane_face(&[o, i]);
    assert!(reported(&b, good).is_empty());
    assert_eq!(reported(&b, bad), vec![AnyId::from(bad)]);
    assert_eq!(reported(&b, straddling), vec![AnyId::from(straddling)]);
    let shell = b.m.add_shell(&[Child::forward(bad), Child::forward(good), Child::backward(straddling), Child::forward(bad)]).unwrap();
    assert_eq!(reported(&b, shell), vec![AnyId::from(bad), AnyId::from(straddling)]);
}

#[test]
fn e1_touching_loops_are_inside() {
    let mut b = Builder::new();
    // A triangle with a corner on the outer boundary.
    let o = b.polygon(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer);
    let i = b.polygon(&[[0.0, 5.0], [2.0, 4.0], [2.0, 6.0]], LoopRole::Inner);
    let corner = b.plane_face(&[o, i]);
    // A square sharing part of a side with the outer loop.
    let o = b.polygon(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer);
    let i = b.polygon(&square(10.0 - 2.0, 3.0, 10.0, 5.0), LoopRole::Inner);
    let side = b.plane_face(&[o, i]);
    // A circle tangent inside a circle.
    let o = b.circle([0.0, 0.0], 5.0, false, LoopRole::Outer);
    let i = b.circle([3.0, 0.0], 2.0, true, LoopRole::Inner);
    let tangent = b.plane_face(&[o, i]);
    // A circle poking out of a circle.
    let o = b.circle([0.0, 0.0], 5.0, false, LoopRole::Outer);
    let i = b.circle([3.5, 0.0], 2.0, true, LoopRole::Inner);
    let poking = b.plane_face(&[o, i]);
    let all = b.m.add_compound(&[Ref::to(corner), Ref::to(side), Ref::to(tangent), Ref::to(poking)]).unwrap();
    assert_eq!(reported(&b, all), vec![AnyId::from(poking)]);
}

#[test]
fn e1_direction_of_travel_and_reversed_uses() {
    let mut b = Builder::new();
    // The same holes built with some edges run backwards by their uses.
    let o = b.polygon_with(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer, |i| i % 2 == 0, true);
    let i = b.polygon_with(&[[3.0, 3.0], [3.0, 6.0], [6.0, 6.0], [6.0, 3.0]], LoopRole::Inner, |i| i == 1, true);
    let good = b.plane_face(&[o, i]);
    let o = b.polygon_with(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer, |i| i % 2 == 1, true);
    let i = b.polygon_with(&[[13.0, 3.0], [13.0, 6.0], [16.0, 6.0], [16.0, 3.0]], LoopRole::Inner, |i| i == 2, true);
    let bad = b.plane_face(&[o, i]);
    let both = b.m.add_compound(&[Ref::to(good), Ref::to(bad)]).unwrap();
    assert_eq!(reported(&b, both), vec![AnyId::from(bad)]);
}

#[test]
fn e1_faces_not_judged() {
    let mut b = Builder::new();
    // No outer loop.
    let i = b.polygon(&square(12.0, 2.0, 14.0, 4.0), LoopRole::Inner);
    let no_outer = b.plane_face(&[i]);
    // Loops without 2D curves.
    let o = b.polygon_with(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer, |_| false, false);
    let i = b.polygon(&square(12.0, 2.0, 14.0, 4.0), LoopRole::Inner);
    let no_curves = b.plane_face(&[o, i]);
    let o = b.polygon(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer);
    let i = b.polygon_with(&square(12.0, 2.0, 14.0, 4.0), LoopRole::Inner, |_| false, false);
    let inner_no_curves = b.plane_face(&[o, i]);
    // No loops at all, and only an outer loop.
    let bare = b.plane_face(&[]);
    let o = b.polygon(&square(0.0, 0.0, 10.0, 10.0), LoopRole::Outer);
    let plain = b.plane_face(&[o]);
    let all = b.m.add_compound(&[Ref::to(no_outer), Ref::to(no_curves), Ref::to(inner_no_curves), Ref::to(bare), Ref::to(plain)]).unwrap();
    assert!(reported(&b, all).is_empty());
}

#[test]
fn e1_periodic_faces_and_seams() {
    let mut b = Builder::new();
    let h = 5.0;
    // A full cylinder band: bottom circle, seam up, top circle backwards, seam down: the
    // rectangle [0, 2π] × [0, h] in (u, v), with the seam used twice.
    let band = |b: &mut Builder, hole: &[Uv]| {
        let v0 = b.vertex([0.0, 0.0]);
        let v1 = b.vertex([0.0, h]);
        let seam = {
            let line = Curve::Line(Line::new(Point::new(1.0, 0.0, 0.0), Direction::Z));
            b.m.add_edge(v0, v1, Some(line), (0.0, h), 1e-7).unwrap()
        };
        let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X);
        let bottom = b.m.add_edge(v0, v0, Some(Curve::Circle(Circle::new(frame, 1.0))), (0.0, TAU), 1e-7).unwrap();
        let top_frame = Frame::new(Point::new(0.0, 0.0, h), Direction::Z, Direction::X);
        let top = b.m.add_edge(v1, v1, Some(Curve::Circle(Circle::new(top_frame, 1.0))), (0.0, TAU), 1e-7).unwrap();
        let line2 = |o: Uv, d: Direction2| Some(Curve2::Line(Line2::new(Point2::new(o[0], o[1]), d)));
        let uses = [
            b.m.add_edge_use(bottom, false, line2([0.0, 0.0], Direction2::X)).unwrap(),
            b.m.add_edge_use(seam, false, line2([TAU, 0.0], Direction2::Y)).unwrap(),
            b.m.add_edge_use(top, true, line2([0.0, h], Direction2::X)).unwrap(),
            b.m.add_edge_use(seam, true, line2([0.0, 0.0], Direction2::Y)).unwrap(),
        ];
        let outer = b.m.add_loop(&uses, LoopRole::Outer).unwrap();
        let inner = b.polygon(hole, LoopRole::Inner);
        b.cylinder_face(&[outer, inner])
    };
    let plain = band(&mut b, &square(1.0, 1.0, 2.0, 2.0));
    let shifted = band(&mut b, &square(1.0 + TAU, 1.0, 2.0 + TAU, 2.0));
    let shifted_back = band(&mut b, &square(1.0 - 2.0 * TAU, 1.0, 2.0 - 2.0 * TAU, 2.0));
    let touching_seam = band(&mut b, &[[TAU, 2.0], [TAU - 1.0, 1.0], [TAU - 1.0, 3.0]]);
    let above = band(&mut b, &square(1.0, h + 1.0, 2.0, h + 2.0));
    let above_shifted = band(&mut b, &square(1.0 + TAU, h + 1.0, 2.0 + TAU, h + 2.0));
    // The same hole on a plane is not inside after a shift: planes are not periodic.
    let o = b.polygon(&square(0.0, 0.0, TAU, h), LoopRole::Outer);
    let i = b.polygon(&square(1.0 + TAU, 1.0, 2.0 + TAU, 2.0), LoopRole::Inner);
    let flat = b.plane_face(&[o, i]);
    let shell = b
        .m
        .add_shell(&[plain, shifted, shifted_back, touching_seam, above, above_shifted, flat].map(Child::forward))
        .unwrap();
    assert_eq!(reported(&b, shell), vec![AnyId::from(above), AnyId::from(above_shifted), AnyId::from(flat)]);
}

#[test]
fn e1_stale_or_empty_shapes() {
    let mut b = Builder::new();
    let v = b.vertex([0.0, 0.0]);
    assert!(reported(&b, v).is_empty());
    let other = Model::new();
    assert!(holes_outside(&other, Ref::to(v)).is_empty(), "foreign id: nothing reported, no panic");
}

#[test]
fn e2_validity() {
    assert!(is_valid(&[]));
    assert!(is_valid(&[Severity::Warning, Severity::Warning]));
    assert!(!is_valid(&[Severity::Warning, Severity::Error]));
    assert!(!is_valid(&[Severity::Error]));
}
