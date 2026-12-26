//! Chains of lines and arcs, whose nearest points have closed forms, checked against dense sampling.

use crate::pieces::set44::{open_guide, Piece, Run, Stretch, Trouble, P3};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];

fn minus(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn distance(a: P3, b: P3) -> f64 {
    dot(minus(a, b), minus(a, b)).sqrt()
}

/// From `a` to `b` over 0..1, as `t` to the power `power`; the derivative vanishes at 0 if that is 2.
struct Line {
    a: P3,
    b: P3,
    power: i32,
}

impl Piece for Line {
    fn point(&self, t: f64) -> P3 {
        let (s, along) = (t.powi(self.power), minus(self.b, self.a));
        [self.a[0] + s * along[0], self.a[1] + s * along[1], self.a[2] + s * along[2]]
    }
    fn derivative(&self, t: f64) -> P3 {
        minus(self.b, self.a).map(|x| x * self.power as f64 * t.powi(self.power - 1))
    }
    fn nearest(&self, p: P3) -> Vec<(f64, f64)> {
        let along = minus(self.b, self.a);
        let s = dot(minus(p, self.a), along) / dot(along, along);
        if s > 0.0 && s < 1.0 {
            let t = s.powf(1.0 / self.power as f64);
            vec![(t, distance(p, self.point(t)))]
        } else {
            Vec::new()
        }
    }
}

/// A circle in the plane z = 0 by angle, over `first..last`.
struct Arc {
    centre: [f64; 2],
    radius: f64,
    first: f64,
    last: f64,
}

impl Piece for Arc {
    fn point(&self, t: f64) -> P3 {
        [self.centre[0] + self.radius * t.cos(), self.centre[1] + self.radius * t.sin(), 0.0]
    }
    fn derivative(&self, t: f64) -> P3 {
        [-self.radius * t.sin(), self.radius * t.cos(), 0.0]
    }
    fn nearest(&self, p: P3) -> Vec<(f64, f64)> {
        let (x, y) = (p[0] - self.centre[0], p[1] - self.centre[1]);
        if x == 0.0 && y == 0.0 {
            return Vec::new();
        }
        let t = self.first + (y.atan2(x) - self.first).rem_euclid(TAU);
        if t > self.first && t < self.last { vec![(t, distance(p, self.point(t)))] } else { Vec::new() }
    }
}

fn line(a: [f64; 2], b: [f64; 2]) -> Line {
    Line { a: [a[0], a[1], 0.0], b: [b[0], b[1], 0.0], power: 1 }
}

fn run(first: f64, last: f64, reversed: bool) -> Run {
    Run { first, last, reversed }
}

/// The unit square, counterclockwise from the origin.
fn square() -> [Line; 4] {
    [line([0.0, 0.0], [1.0, 0.0]), line([1.0, 0.0], [1.0, 1.0]), line([1.0, 1.0], [0.0, 1.0]), line([0.0, 1.0], [0.0, 0.0])]
}

fn open_square(start: P3, heading: P3, tolerance: f64) -> Result<Vec<Stretch>, Trouble> {
    let sides = square();
    let pieces: Vec<&dyn Piece> = sides.iter().map(|side| side as &dyn Piece).collect();
    open_guide(&pieces, &[run(0.0, 1.0, false); 4], start, heading, tolerance)
}

fn first_point(pieces: &[&dyn Piece], s: &Stretch) -> P3 {
    pieces[s.piece].point(if s.reversed { s.hi } else { s.lo })
}

fn last_point(pieces: &[&dyn Piece], s: &Stretch) -> P3 {
    pieces[s.piece].point(if s.reversed { s.lo } else { s.hi })
}

/// Every piece is covered once, and each stretch ends where the next begins, the last where the first does.
fn assert_same_chain(pieces: &[&dyn Piece], runs: &[Run], way: &[Stretch]) {
    for (i, run) in runs.iter().enumerate() {
        let mut parts: Vec<&Stretch> = way.iter().filter(|s| s.piece == i).collect();
        parts.sort_by(|a, b| a.lo.total_cmp(&b.lo));
        assert!(!parts.is_empty());
        assert!(parts.iter().all(|s| s.lo < s.hi));
        assert_eq!(parts[0].lo, run.first);
        assert_eq!(parts[parts.len() - 1].hi, run.last);
        assert!(parts.windows(2).all(|pair| pair[0].hi == pair[1].lo));
    }
    for (i, stretch) in way.iter().enumerate() {
        assert!(distance(last_point(pieces, stretch), first_point(pieces, &way[(i + 1) % way.len()])) < 1e-9);
    }
}

#[test]
fn a_side_is_cut_at_the_foot_of_the_perpendicular() {
    let along = open_square([0.25, -1.0, 0.0], X, 1e-3).unwrap();
    assert_eq!(along.iter().map(|s| s.piece).collect::<Vec<_>>(), [0, 1, 2, 3, 0]);
    assert!(along.iter().all(|s| !s.reversed));
    assert_eq!((along[0].lo, along[0].hi, along[4].lo, along[4].hi), (0.25, 1.0, 0.0, 0.25));

    let against = open_square([0.25, -1.0, 0.0], [-1.0, 0.0, 0.0], 1e-3).unwrap();
    assert_eq!(against.iter().map(|s| s.piece).collect::<Vec<_>>(), [0, 3, 2, 1, 0]);
    assert!(against.iter().all(|s| s.reversed));
    assert_eq!((against[0].lo, against[0].hi), (0.0, 0.25));
}

#[test]
fn at_a_corner_the_side_nearer_to_the_heading_leads() {
    let corner = [-0.1, -0.1, 0.0];
    let right = open_square(corner, [1.0, 0.2, 0.0], 1e-3).unwrap();
    assert_eq!((right.len(), right[0].piece, right[0].reversed), (4, 0, false));
    let up = open_square(corner, [0.2, 1.0, 0.0], 1e-3).unwrap();
    assert_eq!((up.len(), up[0].piece, up[0].reversed), (4, 3, true));
}

#[test]
fn no_sliver_is_cut_off() {
    // A bit of length 0.015 lies within 0.01 of its middle; one of 0.025 does not.
    assert_eq!(open_square([0.015, -1.0, 0.0], X, 0.01).unwrap().len(), 4);
    assert_eq!(open_square([0.985, -1.0, 0.0], X, 0.01).unwrap().len(), 4);
    assert_eq!(open_square([0.025, -1.0, 0.0], X, 0.01).unwrap().len(), 5);
    assert_eq!(open_square([1e-12, -1.0, 0.0], X, 0.0).unwrap().len(), 4);
    assert_eq!(open_square([0.4, -1.0, 0.0], X, 100.0).unwrap()[0].piece, 0);
}

#[test]
fn rounding_does_not_choose_between_places_as_near() {
    for (heading, piece) in [(X, 0), (Y, 1)] {
        for shift in [[0.0, 0.0, 0.0], [1e-9, 0.0, 0.0], [-1e-9, 1e-9, 0.0], [0.0, 1e-9, 0.0], [0.0, -1e-9, 0.0]] {
            let way = open_square([0.5 + shift[0], 0.5 + shift[1], 0.0], heading, 1e-3).unwrap();
            assert_eq!((way[0].piece, way[0].reversed), (piece, false));
        }
    }
    // Square to the chain: its own way is kept.
    for tilt in [-1e-12, 0.0, 1e-12] {
        assert!(!open_square([0.25, -1.0, 0.0], [tilt, 1.0, 0.0], 1e-3).unwrap()[0].reversed);
    }
}

#[test]
fn one_circle_run_backwards() {
    let circle = Arc { centre: [0.0, 0.0], radius: 2.0, first: 0.0, last: TAU };
    let (pieces, runs): ([&dyn Piece; 1], _) = ([&circle], [run(0.0, TAU, true)]);
    // At the top of the circle the angle grows towards -x.
    for (heading, reversed) in [(X, true), ([-1.0, 0.0, 0.0], false)] {
        let way = open_guide(&pieces, &runs, [0.0, 5.0, 3.0], heading, 1e-3).unwrap();
        assert_same_chain(&pieces, &runs, &way);
        assert_eq!((way.len(), way[0].reversed), (2, reversed));
        assert!(distance(first_point(&pieces, &way[0]), [0.0, 2.0, 0.0]) < 1e-12);
    }
    let from_centre = open_guide(&pieces, &runs, [0.0; 3], Y, 1e-3).unwrap();
    assert_eq!(from_centre, [Stretch { piece: 0, lo: 0.0, hi: TAU, reversed: false }]);
}

#[test]
fn a_vanishing_derivative_is_not_a_missing_direction() {
    let slow = Line { a: [0.0; 3], b: X, power: 2 };
    let (second, third) = (line([1.0, 0.0], [0.0, 1.0]), line([0.0, 1.0], [0.0, 0.0]));
    let pieces: [&dyn Piece; 3] = [&slow, &second, &third];
    let runs = [run(0.0, 1.0, false); 3];
    let start = [-0.1, -0.1, 0.0];
    let right = open_guide(&pieces, &runs, start, [1.0, 0.2, 0.0], 1e-3).unwrap();
    assert_eq!((right[0].piece, right[0].reversed), (0, false));
    let up = open_guide(&pieces, &runs, start, [0.2, 1.0, 0.0], 1e-3).unwrap();
    assert_eq!((up[0].piece, up[0].reversed), (2, true));
}

#[test]
fn a_stadium_from_many_starts() {
    let bottom = line([0.0, 0.0], [2.0, 0.0]);
    let right = Arc { centre: [2.0, 1.0], radius: 1.0, first: -FRAC_PI_2, last: FRAC_PI_2 };
    let top = line([0.0, 2.0], [2.0, 2.0]);
    let left = Arc { centre: [0.0, 1.0], radius: 1.0, first: FRAC_PI_2, last: 3.0 * FRAC_PI_2 };
    let pieces: [&dyn Piece; 4] = [&bottom, &right, &top, &left];
    let runs = [run(0.0, 1.0, false), run(-FRAC_PI_2, FRAC_PI_2, false), run(0.0, 1.0, true), run(FRAC_PI_2, 3.0 * FRAC_PI_2, false)];
    let tolerance = 0.02;

    // Multiples of an irrational number, less their whole parts, spread evenly over 0..1.
    let spread = |k: usize, square: f64, lo: f64, hi: f64| lo + (hi - lo) * (k as f64 * square.sqrt()).fract();
    for k in 1..=500 {
        let start = [spread(k, 2.0, -2.0, 4.0), spread(k, 3.0, -1.0, 3.0), spread(k, 5.0, -1.0, 1.0)];
        let angle = spread(k, 7.0, 0.0, 2.0 * PI);
        let heading = [angle.cos(), angle.sin(), 0.3];
        let way = open_guide(&pieces, &runs, start, heading, tolerance).unwrap();
        assert_same_chain(&pieces, &runs, &way);

        let mut least = f64::INFINITY;
        for (piece, run) in pieces.iter().zip(&runs) {
            for k in 0..=1000 {
                least = least.min(distance(start, piece.point(run.first + (run.last - run.first) * k as f64 / 1000.0)));
            }
        }
        assert!(distance(start, first_point(&pieces, &way[0])) <= least + 2.0 * tolerance + 1e-9);

        let sense = if way[0].reversed { -1.0 } else { 1.0 };
        let leaving = pieces[way[0].piece].derivative(if way[0].reversed { way[0].hi } else { way[0].lo });
        assert!(sense * dot(leaving, heading) >= -1e-6);

        for s in way.iter().filter(|s| s.lo > runs[s.piece].first || s.hi < runs[s.piece].last) {
            let samples: Vec<P3> = (0..=40).map(|k| pieces[s.piece].point(s.lo + (s.hi - s.lo) * k as f64 / 40.0)).collect();
            let widest = samples.iter().flat_map(|&a| samples.iter().map(move |&b| distance(a, b))).fold(0.0, f64::max);
            assert!(widest > 2.0 * tolerance - 1e-9, "a stretch only {widest} wide");
        }

        // Numbering the chain from another piece opens it at the same place, the same way round.
        let turned_pieces = [pieces[2], pieces[3], pieces[0], pieces[1]];
        let turned_runs = [runs[2], runs[3], runs[0], runs[1]];
        let turned = open_guide(&turned_pieces, &turned_runs, start, heading, tolerance).unwrap();
        let renumbered: Vec<Stretch> = turned.iter().map(|s| Stretch { piece: (s.piece + 2) % 4, ..*s }).collect();
        assert_eq!(renumbered, way);
    }
}

#[test]
fn troubles() {
    let start = [0.25, -1.0, 0.0];
    assert_eq!(open_guide(&[], &[], start, X, 1e-3), Err(Trouble::EmptyChain));
    assert_eq!(open_square(start, [0.0; 3], 1e-3), Err(Trouble::NoHeading));
    assert_eq!(open_square([f64::NAN, 0.0, 0.0], X, 1e-3), Err(Trouble::BadNumber));
    assert_eq!(open_square(start, [f64::INFINITY, 0.0, 0.0], 1e-3), Err(Trouble::BadNumber));
    assert_eq!(open_square(start, X, f64::NAN), Err(Trouble::BadNumber));
    assert_eq!(open_square(start, X, -1.0), Err(Trouble::BadNumber));

    let side = line([0.0, 0.0], [1.0, 0.0]);
    let dot_piece = line([0.0, 0.0], [0.0, 0.0]);
    assert_eq!(open_guide(&[&side], &[], start, X, 1e-3), Err(Trouble::CountsDiffer));
    assert_eq!(open_guide(&[&side], &[run(1.0, 0.0, false)], start, X, 1e-3), Err(Trouble::BadNumber));
    assert_eq!(open_guide(&[&side], &[run(0.0, 1.0, false)], start, X, 1e-3), Err(Trouble::NotClosed { piece: 0 }));
    assert_eq!(open_guide(&[&dot_piece], &[run(0.0, 1.0, false)], start, X, 1e-3), Err(Trouble::NoDirection));
}
