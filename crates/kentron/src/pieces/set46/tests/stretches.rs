//! Faces here are plane regions whose boundary is known exactly, so that the right stretches follow by hand or by brute force.

use crate::pieces::set46::{stretches, Curve, Edge, Faces, Known, Meeting, Setting, Side, Stretch, P3};
use std::cell::Cell;
use std::f64::consts::{PI, TAU};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

const TOLERANCE: f64 = 1e-6;

fn distance(a: P3, b: P3) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

// ---- curves ----

struct Segment {
    a: P3,
    b: P3,
}

impl Curve for Segment {
    fn range(&self) -> (f64, f64) {
        (0.0, 1.0)
    }
    fn closed(&self) -> bool {
        false
    }
    fn point(&self, t: f64) -> P3 {
        [0, 1, 2].map(|i| self.a[i] + (self.b[i] - self.a[i]) * t)
    }
    fn nearest(&self, p: P3) -> (f64, f64) {
        let whole: f64 = (0..3).map(|i| (self.b[i] - self.a[i]).powi(2)).sum();
        let along: f64 = (0..3).map(|i| (p[i] - self.a[i]) * (self.b[i] - self.a[i])).sum();
        let t = (along / whole).clamp(0.0, 1.0);
        (t, distance(p, self.point(t)))
    }
    fn bounds(&self) -> (P3, P3) {
        ([0, 1, 2].map(|i| self.a[i].min(self.b[i])), [0, 1, 2].map(|i| self.a[i].max(self.b[i])))
    }
    fn laid(&self) -> &[(f64, P3)] {
        &[]
    }
}

/// A full circle in the plane z = 0, by the angle.
struct Circle {
    centre: (f64, f64),
    radius: f64,
}

impl Curve for Circle {
    fn range(&self) -> (f64, f64) {
        (0.0, TAU)
    }
    fn closed(&self) -> bool {
        true
    }
    fn point(&self, t: f64) -> P3 {
        [self.centre.0 + self.radius * t.cos(), self.centre.1 + self.radius * t.sin(), 0.0]
    }
    fn nearest(&self, p: P3) -> (f64, f64) {
        let t = (p[1] - self.centre.1).atan2(p[0] - self.centre.0).rem_euclid(TAU);
        (t, distance(p, self.point(t)))
    }
    fn bounds(&self) -> (P3, P3) {
        let ((x, y), r) = (self.centre, self.radius);
        ([x - r, y - r, 0.0], [x + r, y + r, 0.0])
    }
    fn laid(&self) -> &[(f64, P3)] {
        &[]
    }
}

/// Any curve in the box from -10 to 10, by a formula.
struct Formula {
    range: (f64, f64),
    closed: bool,
    at: fn(f64) -> P3,
}

impl Curve for Formula {
    fn range(&self) -> (f64, f64) {
        self.range
    }
    fn closed(&self) -> bool {
        self.closed
    }
    fn point(&self, t: f64) -> P3 {
        (self.at)(t)
    }
    fn nearest(&self, p: P3) -> (f64, f64) {
        let (mut low, mut high) = self.range;
        let mut best = low;
        for _ in 0..12 {
            let step = (high - low) / 200.0;
            for i in 0..=200 {
                let t = low + step * i as f64;
                if distance(self.point(t), p) < distance(self.point(best), p) {
                    best = t;
                }
            }
            (low, high) = ((best - step).max(self.range.0), (best + step).min(self.range.1));
        }
        (best, distance(self.point(best), p))
    }
    fn bounds(&self) -> (P3, P3) {
        ([-10.0; 3], [10.0; 3])
    }
    fn laid(&self) -> &[(f64, P3)] {
        &[]
    }
}

type Shared = Arc<dyn Curve + Send>;

struct Reversed(Shared);

impl Curve for Reversed {
    fn range(&self) -> (f64, f64) {
        self.0.range()
    }
    fn closed(&self) -> bool {
        self.0.closed()
    }
    fn point(&self, t: f64) -> P3 {
        let (low, high) = self.0.range();
        self.0.point(low + high - t)
    }
    fn nearest(&self, p: P3) -> (f64, f64) {
        let ((low, high), (t, gap)) = (self.0.range(), self.0.nearest(p));
        (low + high - t, gap)
    }
    fn bounds(&self) -> (P3, P3) {
        self.0.bounds()
    }
    fn laid(&self) -> &[(f64, P3)] {
        &[]
    }
}

type Shape = Box<dyn Fn(f64) -> P3 + Send + Sync>;

/// A meeting curve of any shape within 200 of the origin, that may come with points laid along it, and counts how often it is asked for another.
struct Shaped {
    range: (f64, f64),
    closed: bool,
    at: Shape,
    laid: Vec<(f64, P3)>,
    asked: AtomicUsize,
}

impl Shaped {
    fn new(range: (f64, f64), closed: bool, at: Shape, times: Vec<f64>) -> Shaped {
        let laid = times.into_iter().map(|t| (t, at(t))).collect();
        Shaped { range, closed, at, laid, asked: AtomicUsize::new(0) }
    }
}

impl Curve for Shaped {
    fn range(&self) -> (f64, f64) {
        self.range
    }
    fn closed(&self) -> bool {
        self.closed
    }
    fn point(&self, t: f64) -> P3 {
        self.asked.fetch_add(1, Ordering::Relaxed);
        (self.at)(t)
    }
    fn nearest(&self, _: P3) -> (f64, f64) {
        unreachable!("only edges are asked for the nearest point")
    }
    fn bounds(&self) -> (P3, P3) {
        ([-200.0; 3], [200.0; 3])
    }
    fn laid(&self) -> &[(f64, P3)] {
        &self.laid
    }
}

/// `count` even steps from 0 to 1, and the corner.
fn times_with(corner: f64, count: usize) -> Vec<f64> {
    let mut times: Vec<f64> = (0..=count).map(|i| i as f64 / count as f64).chain([corner]).collect();
    times.sort_by(f64::total_cmp);
    times.dedup();
    times
}

// ---- faces ----

#[derive(Clone)]
enum Region {
    Polygon(Vec<(f64, f64)>),
    /// Inside the first circle and outside the second: centre and radius of each.
    Crescent((f64, f64), f64, (f64, f64), f64),
    /// Outside the circle, where x is positive: centre and radius.
    Corner((f64, f64), f64),
}

impl Region {
    fn contains(&self, x: f64, y: f64) -> bool {
        match self {
            Region::Polygon(corners) => {
                let mut inside = false;
                for (i, &a) in corners.iter().enumerate() {
                    let b = corners[(i + 1) % corners.len()];
                    if (a.1 > y) != (b.1 > y) && x < a.0 + (b.0 - a.0) * (y - a.1) / (b.1 - a.1) {
                        inside = !inside;
                    }
                }
                inside
            }
            Region::Crescent(c, r, d, s) => (x - c.0).hypot(y - c.1) < *r && (x - d.0).hypot(y - d.1) > *s,
            Region::Corner(c, r) => x > 0.0 && (x - c.0).hypot(y - c.1) > *r,
        }
    }

    fn gap(&self, x: f64, y: f64) -> f64 {
        match self {
            Region::Polygon(corners) => (0..corners.len())
                .map(|i| {
                    let (a, b) = (corners[i], corners[(i + 1) % corners.len()]);
                    Segment { a: [a.0, a.1, 0.0], b: [b.0, b.1, 0.0] }.nearest([x, y, 0.0]).1
                })
                .fold(f64::INFINITY, f64::min),
            Region::Corner(c, r) => ((x - c.0).hypot(y - c.1) - r).abs().min(x.abs()),
            Region::Crescent(c, r, d, s) => ((x - c.0).hypot(y - c.1) - r).abs().min(((x - d.0).hypot(y - d.1) - s).abs()),
        }
    }
}

struct Regions {
    regions: [Region; 2],
    /// The coordinates that count in each face.
    axes: [[usize; 2]; 2],
    blur: f64,
    /// Whether `fine_side` can tell.
    fine: bool,
}

impl Faces for Regions {
    fn side(&self, face: usize, _: usize, _: f64, p: P3) -> Side {
        let (x, y) = (p[self.axes[face][0]], p[self.axes[face][1]]);
        if self.regions[face].gap(x, y) <= TOLERANCE {
            Side::Boundary
        } else if self.regions[face].contains(x, y) {
            Side::Inside
        } else {
            Side::Outside
        }
    }
    fn fine_side(&self, face: usize, p: P3) -> Option<Side> {
        let (x, y) = (p[self.axes[face][0]], p[self.axes[face][1]]);
        self.fine.then(|| if self.regions[face].contains(x, y) { Side::Inside } else { Side::Outside })
    }
    fn blur(&self, _: P3) -> f64 {
        self.blur
    }
}

// ---- cases ----

#[derive(Clone)]
struct Border {
    curve: Shared,
    bounds: [bool; 2],
    lies: [bool; 2],
}

#[derive(Clone)]
struct Case {
    regions: [Region; 2],
    axes: [[usize; 2]; 2],
    known: Vec<Known>,
    edges: Vec<Border>,
    curves: Vec<Shared>,
    met: Vec<(usize, f64, usize)>,
    not_on: Vec<(usize, usize)>,
    rough: Vec<(usize, usize, f64)>,
    beside: f64,
    blur: f64,
    fine: bool,
}

fn rectangle(x0: f64, x1: f64, y0: f64, y1: f64) -> Vec<(f64, f64)> {
    vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
}

impl Case {
    fn bare(regions: [Region; 2], axes: [[usize; 2]; 2]) -> Case {
        let (known, edges, curves) = (vec![], vec![], vec![]);
        let (met, not_on, rough) = (vec![], vec![], vec![]);
        Case { regions, axes, known, edges, curves, met, not_on, rough, beside: 0.0, blur: 10.0 * TOLERANCE, fine: true }
    }

    /// Two polygons, with their corners known and their sides as edges; a side of both is one edge.
    fn polygons_in(first: Vec<(f64, f64)>, second: Vec<(f64, f64)>, axes: [[usize; 2]; 2]) -> Case {
        let mut case = Case::bare([Region::Polygon(first.clone()), Region::Polygon(second.clone())], axes);
        let mut sides: Vec<(usize, usize)> = Vec::new();
        for (face, corners) in [first, second].iter().enumerate() {
            let numbers: Vec<usize> = corners
                .iter()
                .map(|corner| {
                    let mut place = [0.0; 3];
                    place[axes[face][0]] = corner.0;
                    place[axes[face][1]] = corner.1;
                    case.vertex(place)
                })
                .collect();
            for i in 0..numbers.len() {
                let (a, b) = (numbers[i], numbers[(i + 1) % numbers.len()]);
                if let Some(old) = sides.iter().position(|&side| side == (a, b) || side == (b, a)) {
                    case.edges[old].bounds[face] = true;
                    continue;
                }
                sides.push((a, b));
                let curve = Arc::new(Segment { a: case.known[a].place, b: case.known[b].place });
                case.edges.push(Border { curve, bounds: [face == 0, face == 1], lies: [false; 2] });
            }
        }
        case
    }

    fn polygons(first: Vec<(f64, f64)>, second: Vec<(f64, f64)>) -> Case {
        Case::polygons_in(first, second, [[0, 1]; 2])
    }

    /// The number of the known point there, new or old.
    fn vertex(&mut self, place: P3) -> usize {
        if let Some(old) = self.known.iter().position(|vertex| distance(vertex.place, place) < 1e-9) {
            return old;
        }
        self.known.push(Known { place, sure: TOLERANCE, slack: TOLERANCE, merged: 0.0 });
        self.known.len() - 1
    }

    fn at(&mut self, x: f64, y: f64) -> usize {
        self.vertex([x, y, 0.0])
    }

    fn line(mut self, a: (f64, f64), b: (f64, f64)) -> Case {
        self.curves.push(Arc::new(Segment { a: [a.0, a.1, 0.0], b: [b.0, b.1, 0.0] }));
        self
    }

    fn circle(mut self, x: f64, y: f64, radius: f64) -> Case {
        self.curves.push(Arc::new(Circle { centre: (x, y), radius }));
        self
    }

    fn run(&self) -> Vec<Stretch> {
        let on: Vec<Vec<usize>> = self
            .edges
            .iter()
            .map(|edge| (0..self.known.len()).filter(|&k| edge.curve.nearest(self.known[k].place).1 < 1e-9).collect())
            .collect();
        let edges: Vec<Edge> =
            self.edges.iter().zip(&on).map(|(edge, on)| Edge { curve: &*edge.curve, on, bounds: edge.bounds, lies: edge.lies }).collect();
        let count = self.curves.len();
        let met: Vec<Vec<(f64, usize)>> = (0..count).map(|c| self.met.iter().filter(|m| m.0 == c).map(|m| (m.1, m.2)).collect()).collect();
        let not_on: Vec<Vec<usize>> = (0..count).map(|c| self.not_on.iter().filter(|n| n.0 == c).map(|n| n.1).collect()).collect();
        let rough: Vec<Vec<(usize, f64)>> = (0..count).map(|c| self.rough.iter().filter(|r| r.0 == c).map(|r| (r.1, r.2)).collect()).collect();
        let meetings: Vec<Meeting> =
            (0..count).map(|c| Meeting { curve: &*self.curves[c], met: &met[c], not_on: &not_on[c], rough: &rough[c] }).collect();
        let faces = Regions { regions: self.regions.clone(), axes: self.axes, blur: self.blur, fine: self.fine };
        let setting = Setting { tolerance: TOLERANCE, beside: self.beside };
        let found = stretches(&meetings, &faces, &self.known, &edges, setting);
        for stretch in &found {
            let (low, high) = self.curves[stretch.curve].range();
            assert!(stretch.from.0 >= low && stretch.from.0 <= high && stretch.from.0 < stretch.to.0, "{stretch:?}");
        }
        found
    }

    /// Curve and end points of each stretch.
    fn ends(&self) -> Vec<(usize, Option<usize>, Option<usize>)> {
        self.run().iter().map(|s| (s.curve, s.from.1, s.to.1)).collect()
    }
}

fn wide() -> Vec<(f64, f64)> {
    rectangle(-5.0, 5.0, -4.0, 4.0)
}

// ---- lines and circles ----

#[test]
fn line_across_two_rectangles_that_overlap_in_part() {
    let mut case = Case::polygons(rectangle(0.0, 4.0, -1.0, 1.0), rectangle(2.0, 6.0, -1.5, 1.5)).line((-1.0, 0.0), (7.0, 0.0));
    let points = [0.0, 2.0, 4.0, 6.0].map(|x| case.at(x, 0.0));
    let found = case.run();
    assert_eq!(found.len(), 1);
    assert_eq!((found[0].from.1, found[0].to.1), (Some(points[1]), Some(points[2])));
    assert!((found[0].from.0 - 3.0 / 8.0).abs() < 1e-9 && (found[0].to.0 - 5.0 / 8.0).abs() < 1e-9);
}

#[test]
fn line_through_a_comb() {
    let teeth = 12;
    let mut corners = vec![(teeth as f64, -1.0), (0.0, -1.0)];
    corners.reverse();
    for i in (0..teeth).rev() {
        let x = i as f64;
        corners.extend([(x + 0.7, -0.5), (x + 0.7, 1.0), (x + 0.2, 1.0), (x + 0.2, -0.5)]);
    }
    let mut case = Case::polygons(corners, rectangle(-1.0, 20.0, -3.0, 3.0)).line((-2.0, 0.0), (21.0, 0.0));
    case.at(-1.0, 0.0);
    case.at(20.0, 0.0);
    let expected: Vec<_> =
        (0..teeth).map(|i| (0, Some(case.at(i as f64 + 0.2, 0.0)), Some(case.at(i as f64 + 0.7, 0.0)))).collect();
    assert_eq!(case.ends(), expected);
}

#[test]
fn circle_wholly_inside() {
    let case = Case::polygons(wide(), rectangle(-3.0, 3.0, -3.0, 3.0)).circle(0.0, 0.0, 1.0);
    assert_eq!(case.run(), [Stretch { curve: 0, from: (0.0, None), to: (TAU, None) }]);
}

#[test]
fn circle_wholly_outside_one_face() {
    let case = Case::polygons(wide(), rectangle(2.0, 3.0, -3.0, 3.0)).circle(0.0, 0.0, 1.0);
    assert!(case.run().is_empty());
}

#[test]
fn circle_cut_by_a_side() {
    let mut case = Case::polygons(rectangle(-2.0, 0.5, -2.0, 2.0), wide()).circle(0.0, 0.0, 1.0);
    let height = 0.75_f64.sqrt();
    let (upper, lower) = (case.at(0.5, height), case.at(0.5, -height));
    assert_eq!(case.ends(), [(0, Some(upper), Some(lower))]);
    // The other part, over the seam.
    let mut case = Case::polygons(rectangle(0.5, 2.0, -2.0, 2.0), wide()).circle(0.0, 0.0, 1.0);
    let (upper, lower) = (case.at(0.5, height), case.at(0.5, -height));
    let found = case.run();
    assert_eq!(case.ends(), [(0, Some(lower), Some(upper))]);
    assert!((found[0].from.0 - 5.0 * PI / 3.0).abs() < 1e-9 && (found[0].to.0 - 7.0 * PI / 3.0).abs() < 1e-9);
}

#[test]
fn circle_touching_a_side_from_within() {
    let mut case = Case::polygons(rectangle(-2.0, 1.0, -2.0, 2.0), wide()).circle(0.0, 0.0, 1.0);
    assert_eq!(case.ends(), [(0, None, None)]);
    let touch = case.at(1.0, 0.0);
    assert_eq!(case.ends(), [(0, Some(touch), Some(touch))]);
}

#[test]
fn circle_with_one_known_point() {
    let mut case = Case::polygons(wide(), wide()).circle(0.0, 0.0, 1.0);
    let point = case.at(0.0, 1.0);
    let found = case.run();
    assert_eq!(case.ends(), [(0, Some(point), Some(point))]);
    assert!((found[0].from.0 - PI / 2.0).abs() < 1e-9 && (found[0].to.0 - 5.0 * PI / 2.0).abs() < 1e-9);
}

#[test]
fn figure_of_eight() {
    let mut case = Case::polygons(wide(), wide());
    case.curves.push(Arc::new(Formula { range: (0.5, 0.5 + TAU), closed: true, at: |t| [t.sin(), t.sin() * t.cos(), 0.0] }));
    let middle = case.at(0.0, 0.0);
    let found = case.run();
    assert_eq!(case.ends(), [(0, Some(middle), Some(middle)), (0, Some(middle), Some(middle))]);
    assert!((found[0].from.0 - PI).abs() < 1e-9 && (found[0].to.0 - TAU).abs() < 1e-9);
    assert!((found[1].from.0 - TAU).abs() < 1e-9 && (found[1].to.0 - 3.0 * PI).abs() < 1e-9);
}

// ---- edges already there ----

#[test]
fn line_along_a_shared_edge() {
    let case = Case::polygons(rectangle(0.0, 1.0, 0.0, 1.0), rectangle(0.0, 1.0, -1.0, 0.0)).line((-1.0, 0.0), (2.0, 0.0));
    assert!(case.run().is_empty());
}

#[test]
fn line_along_an_edge_of_one_face_only() {
    let mut case = Case::polygons(rectangle(0.0, 1.0, 0.0, 1.0), wide()).line((-1.0, 0.0), (2.0, 0.0));
    assert!(case.run().is_empty());
    // The same with a known point on the way, and with the edge lying on the other face.
    case.at(0.4, 0.0);
    assert!(case.run().is_empty());
    case.edges[0].lies[1] = true;
    assert!(case.run().is_empty());
}

#[test]
fn line_along_an_edge_inside_both_faces() {
    let mut case = Case::polygons(wide(), wide()).line((-5.0, 0.0), (5.0, 0.0));
    let ends = [-5.0, -1.0, 1.0, 5.0].map(|x| case.at(x, 0.0));
    let curve = Arc::new(Segment { a: [-1.0, 0.0, 0.0], b: [1.0, 0.0, 0.0] });
    case.edges.push(Border { curve, bounds: [false; 2], lies: [true; 2] });
    assert_eq!(case.ends(), [(0, Some(ends[0]), Some(ends[1])), (0, Some(ends[2]), Some(ends[3]))]);
}

#[test]
fn line_along_two_edges_end_to_end() {
    // The point where the edges join is off the line by more than its slack, but within the blur.
    let dented = vec![(0.0, 0.0), (0.5, -5e-6), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let case = Case::polygons(dented.clone(), dented).line((-1.0, 0.0), (2.0, 0.0));
    assert!(case.run().is_empty());
}

#[test]
fn circle_along_a_ring_of_edges() {
    // Two half circles, joined at points off the curve by more than their slack, but within the blur.
    let mut case = Case::polygons(wide(), wide()).circle(0.0, 0.0, 1.0);
    for start in [0.0, 1.0] {
        let at: fn(f64) -> P3 = |t| [(1.0 + 5e-6) * (PI * t).cos(), (1.0 + 5e-6) * (PI * t).sin(), 0.0];
        case.edges.push(Border { curve: Arc::new(Formula { range: (start, start + 1.0), closed: false, at }), bounds: [false; 2], lies: [true; 2] });
    }
    case.at(1.0 + 5e-6, 0.0);
    case.at(-1.0 - 5e-6, 0.0);
    assert!(case.run().is_empty());
}

#[test]
fn line_a_hair_beside_an_edge_through_both_its_ends() {
    let mut case = Case::polygons(rectangle(0.0, 1.0, -1.0, 1.0), wide()).line((0.0, 0.0), (1.0, 0.0));
    let (a, b) = (case.at(0.0, 0.0), case.at(1.0, 0.0));
    let bent = Formula { range: (0.0, 1.0), closed: false, at: |t| [t, -8e-5 * t * (1.0 - t), 0.0] };
    case.edges.push(Border { curve: Arc::new(bent), bounds: [true, false], lies: [false; 2] });
    assert_eq!(case.ends(), [(0, Some(a), Some(b))]);
    case.beside = 1e-4;
    assert!(case.run().is_empty());
}

#[test]
fn edge_that_only_crosses_or_touches() {
    let mut case = Case::polygons(wide(), wide()).line((-5.0, 0.0), (5.0, 0.0));
    let ends = [-5.0, 0.0, 2.0, 5.0].map(|x| case.at(x, 0.0));
    let crossing = Segment { a: [0.0, -1.0, 0.0], b: [0.0, 1.0, 0.0] };
    let touching = Circle { centre: (2.0, 1.0), radius: 1.0 };
    case.edges.push(Border { curve: Arc::new(crossing), bounds: [false; 2], lies: [true; 2] });
    case.edges.push(Border { curve: Arc::new(touching), bounds: [false; 2], lies: [true; 2] });
    let expected: Vec<_> = ends.windows(2).map(|pair| (0, Some(pair[0]), Some(pair[1]))).collect();
    assert_eq!(case.ends(), expected);
}

#[test]
fn sliver_between_two_tangent_arcs() {
    // Circles of radius 1 and 1/2 touching from within at (1, 0). At height h the gap is about h * h / 2.
    let height: f64 = 1.7e-3;
    let inner = 0.5 + (0.25 - height * height).sqrt();
    let outer = (1.0 - height * height).sqrt();
    assert!(outer - inner > TOLERANCE && outer - inner < 2.0 * TOLERANCE);
    let mut case = Case::bare([Region::Crescent((0.0, 0.0), 1.0, (0.5, 0.0), 0.5), Region::Polygon(wide())], [[0, 1]; 2]);
    for (centre, radius) in [((0.0, 0.0), 1.0), ((0.5, 0.0), 0.5)] {
        case.edges.push(Border { curve: Arc::new(Circle { centre, radius }), bounds: [true, false], lies: [false; 2] });
    }
    case.at(1.0, 0.0);
    let (a, b) = (case.at(inner, height), case.at(outer, height));
    let case = case.line((0.5, height), (2.0, height));
    assert_eq!(case.ends(), [(0, Some(a), Some(b))]);
}

#[test]
fn sliver_crossed_at_a_slant() {
    // Circles of radius 10 and 3 touching from within at (10, 0). At height h the gap is about 0.117 h * h: here 0.4 to 1.8 tolerances.
    let arc = |centre: f64, radius: f64, height: f64| (centre + (radius * radius - height * height).sqrt(), height);
    let (start, end) = (arc(7.0, 3.0, 0.0018), arc(0.0, 10.0, 0.0039));
    let (dx, dy) = (end.0 - start.0, end.1 - start.1);
    for fine in [true, false] {
        for on_other in [false, true] {
            let regions = [Region::Crescent((0.0, 0.0), 10.0, (7.0, 0.0), 3.0), Region::Polygon(rectangle(0.0, 20.0, -4.0, 4.0))];
            let mut case = Case::bare(regions, [[0, 1]; 2]);
            (case.fine, case.blur) = (fine, 4e-3);
            for (centre, radius) in [((0.0, 0.0), 10.0), ((7.0, 0.0), 3.0)] {
                case.edges.push(Border { curve: Arc::new(Circle { centre, radius }), bounds: [true, false], lies: [false, on_other] });
            }
            case.at(10.0, 0.0);
            let (a, b) = (case.at(start.0, start.1), case.at(end.0, end.1));
            let case = case.line((start.0 - dx / 2.0, start.1 - dy / 2.0), (end.0 + dx / 2.0, end.1 + dy / 2.0));
            assert_eq!(case.ends(), [(0, Some(a), Some(b))], "fine side known: {fine}, edges on the other face: {on_other}");
        }
    }
}

#[test]
fn sliver_beside_a_corner_from_one_edge_to_the_other() {
    // The reported case. Arc A runs beside the stretch and touches it at its end; at the start it is 1.2 tolerances off, and so is the corner C
    // of A and B. B leaves the stretch at once. At a part s of the length A is 1.2e-6 (1 - s)^2 away, as in the report.
    let (length, off): (f64, f64) = (0.0021, 1.2e-6);
    let radius = length * length / (2.0 * off);
    let centre = (length, -radius);
    let corner = (radius * radius - length * length).sqrt() - radius;
    let beside = vec![(-1.0, -1.0), (length, -1.0), (length, 0.0), (length, 1.0), (-1.0, 1.0)];
    let mut case = Case::bare([Region::Corner(centre, radius), Region::Polygon(beside)], [[0, 1]; 2]);
    case.blur = 1.6e-5;
    let arc_a = Circle { centre, radius };
    let edge_b = Segment { a: [0.0, corner, 0.0], b: [0.0, 1.0, 0.0] };
    let other = Segment { a: [length, 0.0, 0.0], b: [length, 1.0, 0.0] };
    case.edges.push(Border { curve: Arc::new(arc_a), bounds: [true, false], lies: [false; 2] });
    case.edges.push(Border { curve: Arc::new(edge_b), bounds: [true, false], lies: [false; 2] });
    case.edges.push(Border { curve: Arc::new(other), bounds: [false, true], lies: [false; 2] });
    for (x, y) in [(0.0, corner), (0.0, 1.0), (length + radius, -radius), (length, 1.0)] {
        case.at(x, y);
    }
    let (start, end) = (case.at(0.0, 0.0), case.at(length, 0.0));
    let forward = case.clone().line((-0.5, 0.0), (0.5, 0.0));
    assert_eq!(forward.ends(), [(0, Some(start), Some(end))]);
    let backward = case.line((0.5, 0.0), (-0.5, 0.0));
    assert_eq!(backward.ends(), [(0, Some(end), Some(start))]);
}

#[test]
fn line_along_the_boundary_of_one_face_a_little_inside_it() {
    // Two edges end to end, joined half a tolerance off the line, where the line does not pass.
    let dented = vec![(0.0, 0.0), (0.5, -5e-7), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let mut case = Case::polygons(dented, wide()).line((-1.0, 0.0), (2.0, 0.0));
    let joint = case.at(0.5, -5e-7);
    (case.known[joint].sure, case.known[joint].slack) = (1e-7, 1e-7);
    assert!(case.run().is_empty());

    // One edge, with ends that are points of the other face only.
    let mut case = Case::polygons(rectangle(0.0, 1.0, -5e-7, 1.0), rectangle(0.3, 0.7, -1.0, 1.0)).line((-1.0, 0.0), (2.0, 0.0));
    case.at(0.3, 0.0);
    case.at(0.7, 0.0);
    assert!(case.run().is_empty());
}

#[test]
fn circle_along_an_edge_that_has_none_of_its_points() {
    let square = || rectangle(-20.0, 20.0, -20.0, 20.0);
    let mut case = Case::polygons(square(), square()).circle(0.0, 0.0, 8.18);
    case.blur = 0.027;
    for i in 0..130 {
        let angle = TAU * (i as f64 + 0.3) / 130.0;
        case.at(8.18 * angle.cos(), 8.18 * angle.sin());
    }
    // From 0.005 to 0.015 outside the curve, with two points of its own.
    let edge = Circle { centre: (0.005, 0.0), radius: 8.19 };
    case.edges.push(Border { curve: Arc::new(edge), bounds: [true, false], lies: [false, true] });
    case.at(8.195, 0.0);
    case.at(-8.185, 0.0);
    assert!(case.run().is_empty());
    // If the edge is of the one face only, all are wanted.
    if let Some(edge) = case.edges.last_mut() {
        edge.lies[1] = false;
    }
    assert_eq!(case.run().len(), 130);
}

#[test]
fn line_in_the_middle_of_a_longer_edge() {
    let mut case = Case::polygons(wide(), wide()).line((-0.5, 0.0), (0.5, 0.0));
    let (a, b) = (case.at(-0.5, 0.0), case.at(0.5, 0.0));
    assert_eq!(case.ends(), [(0, Some(a), Some(b))]);
    case.at(-2.5, 5e-6);
    case.at(2.5, 5e-6);
    let edge = Segment { a: [-2.5, 5e-6, 0.0], b: [2.5, 5e-6, 0.0] };
    case.edges.push(Border { curve: Arc::new(edge), bounds: [true, false], lies: [false, true] });
    assert!(case.run().is_empty());
}

#[test]
fn short_stretch_away_from_an_edge_it_crosses() {
    // All of it is within the blur of the edge, but it does not run along.
    let mut case = Case::polygons(wide(), wide()).line((0.0, 0.0), (0.01, 0.0));
    case.blur = 0.027;
    let (a, b) = (case.at(0.0, 0.0), case.at(0.01, 0.0));
    let edge = Segment { a: [0.0, -1.0, 0.0], b: [0.0, 1.0, 0.0] };
    case.edges.push(Border { curve: Arc::new(edge), bounds: [false; 2], lies: [true; 2] });
    assert_eq!(case.ends(), [(0, Some(a), Some(b))]);
}

// ---- noisy curves ----

/// From -1 to 1, with nothing in common between one number and the next.
fn jump(t: f64) -> f64 {
    let mut bits = t.to_bits().wrapping_mul(0x9E37_79B9_7F4A_7C15);
    bits ^= bits >> 32;
    bits = bits.wrapping_mul(0xD6E8_FEB8_6659_FD93);
    bits ^= bits >> 32;
    (bits >> 11) as f64 / (1u64 << 52) as f64 - 1.0
}

/// A line 0.01 long whose points jump about by 2e-5 along it, and a hundredth of that across, but for its ends.
fn noisy_line() -> Case {
    let mut case = Case::polygons(wide(), wide());
    case.blur = 4e-3;
    let at: fn(f64) -> P3 = |t| {
        let noise = if t > 0.0 && t < 1.0 { 2e-5 } else { 0.0 };
        [0.01 * t + noise * jump(t), 0.01 * noise * jump(t + 7.0), 0.0]
    };
    case.curves.push(Arc::new(Formula { range: (0.0, 1.0), closed: false, at }));
    case
}

#[test]
fn noisy_curve_passes_each_point_once() {
    let mut case = noisy_line();
    let [a, middle, b] = [0.0, 0.004, 0.01].map(|x| case.at(x, 0.0));
    assert_eq!(case.ends(), [(0, Some(a), Some(middle)), (0, Some(middle), Some(b))]);
}

#[test]
fn noisy_curve_does_not_pass_a_point_before_its_start() {
    let mut case = noisy_line();
    let [_, middle, b] = [-1.9e-5, 0.004, 0.01].map(|x| case.at(x, 0.0));
    assert_eq!(case.ends(), [(0, Some(middle), Some(b))]);
}

#[test]
fn noisy_curve_passes_the_points_at_its_exact_ends() {
    // The reported case: the noise is great at the start, small at an eighth of the range and nothing from the middle on.
    let at: fn(f64) -> P3 = |t| {
        let noise = if t > 0.0 && t < 54.0 { 3.4e-4 * (-t / 2.0).exp() } else { 0.0 };
        let x = t / 54.0 - 1.0 + noise * jump(t);
        [x, 0.3 * (1.0 - x * x), 0.0]
    };
    let mut case = Case::polygons(wide(), wide());
    case.blur = 3.4e-2;
    let (a, b) = (case.at(-1.0 + 7e-15, 0.0), case.at(1.0 - 2e-15, 0.0));
    case.rough.push((0, a, 3.1e-5));
    case.curves.push(Arc::new(Formula { range: (0.0, 108.0), closed: false, at }));
    let found = case.run();
    assert_eq!(case.ends(), [(0, Some(a), Some(b))]);
    assert!(found[0].from.0 == 0.0 && (found[0].to.0 - 108.0).abs() < 1e-9, "{found:?}");

    // The same the other way.
    case.curves = vec![Arc::new(Reversed(case.curves[0].clone()))];
    assert_eq!(case.ends(), [(0, Some(b), Some(a))]);
}

#[test]
fn noisy_circle_goes_once_round() {
    let mut case = Case::polygons(wide(), wide());
    case.blur = 4e-3;
    let at: fn(f64) -> P3 = |t| {
        let angle = t + 4e-5 * jump(t);
        [0.5 * angle.cos(), 0.5 * angle.sin(), 0.0]
    };
    case.curves.push(Arc::new(Formula { range: (0.0, TAU), closed: true, at }));
    let point = case.at(0.5 * 1.0_f64.cos(), 0.5 * 1.0_f64.sin());
    assert_eq!(case.ends(), [(0, Some(point), Some(point))]);
}

// ---- corners and small features ----

/// A closed curve round the origin with one corner, on the x axis at the parameter `corner` of 0 to 1, where it turns by the angle `turn`.
/// The distance from the origin is a parabola in the angle: its slope jumps at the corner only. Also the corner's place.
fn drop_shape(turn: f64, corner: f64) -> (impl Fn(f64) -> P3 + Send + Sync + 'static, P3) {
    let steep = (turn / 2.0).tan();
    let radius = 1.0 / (1.0 + steep);
    let at = move |t: f64| {
        let angle = TAU * (t - corner).rem_euclid(1.0);
        let far = radius + steep * radius / TAU * angle * (TAU - angle);
        [far * angle.cos(), far * angle.sin(), 0.0]
    };
    (at, [radius, 0.0, 0.0])
}

fn assert_loops_at(case: &Case, point: usize, corner: f64, what: &str) {
    let expected: Vec<_> = (0..case.curves.len()).map(|curve| (curve, Some(point), Some(point))).collect();
    assert_eq!(case.ends(), expected, "{what}");
    for stretch in case.run() {
        let off = (stretch.from.0 - corner).rem_euclid(1.0);
        assert!(off.min(1.0 - off) < 1e-6, "{what}: {stretch:?}");
    }
}

#[test]
fn known_point_on_a_corner_of_any_angle() {
    for degrees in [5.0, 20.0, 45.0, 90.0, 120.0, 150.0, 170.0_f64] {
        for corner in (0..40).map(|i| i as f64 / 40.0).chain([1.0 / 3.0, 0.7071, 0.0312]) {
            for laid in [false, true] {
                let (at, place) = drop_shape(degrees.to_radians(), corner);
                let times = if laid { times_with(corner, 400) } else { vec![] };
                let mut case = Case::polygons(wide(), wide());
                case.blur = 0.03;
                case.curves.push(Arc::new(Shaped::new((0.0, 1.0), true, Box::new(at), times)));
                let point = case.vertex(place);
                assert_loops_at(&case, point, corner, &format!("{degrees} degrees at {corner}, laid: {laid}"));
            }
        }
    }
}

#[test]
fn cylinders_touching_from_inside() {
    // One of radius 5 about the x axis; one of radius 2 along y, about x = 0, z = 3. They touch at (0, 0, 5).
    let square = || rectangle(-20.0, 20.0, -20.0, 20.0);
    for corner in (0..200).map(|i| i as f64 / 200.0) {
        for laid in [false, true] {
            let mut case = Case::polygons(square(), square());
            case.blur = 0.03;
            for side in [1.0, -1.0] {
                let at = move |t: f64| {
                    let angle = TAU * (t - corner).rem_euclid(1.0);
                    let y = 2.0 * (angle / 2.0).sin() * (8.0 + 2.0 * angle.cos()).sqrt();
                    [2.0 * angle.sin(), side * y, 3.0 + 2.0 * angle.cos()]
                };
                let times = if laid { times_with(corner, 200) } else { vec![] };
                case.curves.push(Arc::new(Shaped::new((0.0, 1.0), true, Box::new(at), times)));
            }
            let point = case.vertex([0.0, 0.0, 5.0]);
            assert_loops_at(&case, point, corner, &format!("corner at {corner}, laid: {laid}"));
        }
    }
}

#[test]
fn cylinders_touching_from_inside_with_one_curve_straight_on() {
    // The same, as one curve that passes the touching point twice.
    let square = || rectangle(-20.0, 20.0, -20.0, 20.0);
    for start in (0..20).map(|i| i as f64 / 40.0 + 0.003) {
        for laid in [false, true] {
            let at = move |t: f64| {
                let angle = 2.0 * TAU * (t - start).rem_euclid(1.0);
                let y = 2.0 * (angle / 2.0).sin() * (8.0 + 2.0 * angle.cos()).sqrt();
                [2.0 * angle.sin(), y, 3.0 + 2.0 * angle.cos()]
            };
            let times = if laid { times_with(start, 400) } else { vec![] };
            let mut case = Case::polygons(square(), square());
            case.curves.push(Arc::new(Shaped::new((0.0, 1.0), true, Box::new(at), times)));
            let point = case.vertex([0.0, 0.0, 5.0]);
            let found = case.run();
            assert_eq!(case.ends(), [(0, Some(point), Some(point)); 2], "start {start}, laid: {laid}");
            assert!((found[0].from.0 - start).abs() < 1e-6 && (found[1].from.0 - start - 0.5).abs() < 1e-6, "{found:?}");
        }
    }
}

#[test]
fn noisy_curve_with_a_corner() {
    for corner in [0.25, 0.5, 0.613] {
        let (at, place) = drop_shape(PI / 2.0, corner);
        let laid: Vec<(f64, P3)> = times_with(corner, 400).into_iter().map(|t| (t, at(t))).collect();
        // The points jump about by some 2e-6 along the curve.
        let noisy = move |t: f64| at(t + 5e-7 * jump(t));
        let mut curve = Shaped::new((0.0, 1.0), true, Box::new(noisy), vec![]);
        curve.laid = laid;
        let mut case = Case::polygons(wide(), wide());
        case.blur = 4e-4;
        case.curves.push(Arc::new(curve));
        let point = case.vertex(place);
        assert_loops_at(&case, point, corner, &format!("corner at {corner}"));
    }
}

#[test]
fn small_bump_on_a_long_line() {
    // 100 long, with a bump half as high as it is wide; the face ends at a height of 0.3.
    let at = |t: f64| [t, 0.5 * (-((t - 37.3) / 0.35).powi(2)).exp(), 0.0];
    let mut times: Vec<f64> = (0..=20).map(|i| 5.0 * i as f64).chain((1..=52).map(|i| 36.0 + 0.05 * i as f64)).collect();
    times.sort_by(f64::total_cmp);
    let curve = Arc::new(Shaped::new((0.0, 100.0), false, Box::new(at), times));
    let mut case = Case::polygons(rectangle(0.0, 100.0, -5.0, 0.3), rectangle(-1.0, 101.0, -6.0, 6.0));
    case.curves.push(curve.clone());
    let flank = 0.35 * (5.0_f64 / 3.0).ln().sqrt();
    let points = [(0.0, 0.0), (37.3 - flank, 0.3), (37.3 + flank, 0.3), (100.0, 0.0)].map(|(x, y)| case.at(x, y));
    let found = case.run();
    let asked = curve.asked.load(Ordering::Relaxed);
    assert_eq!(case.ends(), [(0, Some(points[0]), Some(points[1])), (0, Some(points[2]), Some(points[3]))]);
    assert!((found[0].to.0 - 37.3 + flank).abs() < 1e-8 && (found[1].from.0 - 37.3 - flank).abs() < 1e-8, "{found:?}");
    assert!(asked <= 100, "{asked} points asked for, with four known points on the curve");
}

#[test]
fn shallow_cut_of_an_arc() {
    // The arc is inside the face for 0.057, at most 4e-5 from its boundary, y = 0.
    let half: f64 = 0.0285;
    let height = (100.0 - half * half).sqrt();
    let mut case = Case::polygons(rectangle(-20.0, 20.0, -20.0, 0.0), rectangle(-30.0, 30.0, -30.0, 30.0)).circle(0.0, height, 10.0);
    let (left, right) = (case.at(-half, 0.0), case.at(half, 0.0));
    for point in [left, right] {
        (case.known[point].sure, case.known[point].slack) = (5e-5, 5e-5);
    }
    assert_eq!(case.ends(), [(0, Some(left), Some(right))]);
}

// ---- which points a curve passes ----

#[test]
fn point_off_the_curve_where_it_leaves_the_face() {
    let mut case = Case::polygons(rectangle(0.0, 4.0, -1.0, 1.0), wide()).line((-1.0, 0.0), (4.9, 0.0));
    let (a, b) = (case.at(0.0, 0.0), case.at(4.0, 5e-4));
    case.known[b].slack = 1e-3;
    assert_eq!(case.ends(), [(0, Some(a), Some(b))]);
}

#[test]
fn curve_running_by_a_corner() {
    let notched = vec![(0.0, -1.0), (2.0, -1.0), (2.0, -5e-4), (2.5, -1.0), (4.0, -1.0), (4.0, 1.0), (0.0, 1.0)];
    let mut case = Case::polygons(notched, wide()).line((-1.0, 0.0), (4.9, 0.0));
    let (a, corner, b) = (case.at(0.0, 0.0), case.at(2.0, -5e-4), case.at(4.0, 0.0));
    case.known[corner].slack = 1e-3;
    assert_eq!(case.ends(), [(0, Some(a), Some(b))]);
}

#[test]
fn two_points_at_one_parameter() {
    let mut case = Case::polygons(rectangle(0.0, 4.0, -1.0, 1.0), wide()).line((-1.0, 0.0), (4.9, 0.0));
    let (a, far, near) = (case.at(0.0, 0.0), case.at(4.0, 3e-4), case.at(4.0, -1e-4));
    for point in [far, near] {
        (case.known[point].sure, case.known[point].slack) = (1e-3, 1e-3);
    }
    assert_eq!(case.ends(), [(0, Some(a), Some(near))]);
}

#[test]
fn known_point_inside_divides_unless_it_is_not_on_the_curve() {
    let mut case = Case::polygons(rectangle(0.0, 4.0, -1.0, 1.0), wide()).line((-1.0, 0.0), (4.9, 0.0));
    let [a, middle, b] = [0.0, 1.5, 4.0].map(|x| case.at(x, 0.0));
    assert_eq!(case.ends(), [(0, Some(a), Some(middle)), (0, Some(middle), Some(b))]);
    case.not_on.push((0, middle));
    assert_eq!(case.ends(), [(0, Some(a), Some(b))]);
}

#[test]
fn rough_crossing_with_two_arms_and_with_one() {
    let mut case = Case::polygons(wide(), wide()).line((-1.0, 0.0), (-0.004, 0.0));
    let [a, middle, b] = [-1.0, 0.0, 1.0].map(|x| case.at(x, 0.0));
    case.rough.push((0, middle, 0.01));
    assert!(case.run().is_empty(), "one arm only runs by");
    let mut case = case.line((0.004, 0.0), (1.0, 0.0));
    case.rough.push((1, middle, 0.01));
    assert_eq!(case.ends(), [(0, Some(a), Some(middle)), (1, Some(middle), Some(b))]);
}

#[test]
fn point_met_twice_with_a_short_way_between() {
    let mut case = Case::polygons(wide(), wide()).line((0.0, 0.0), (1.0, 0.0));
    let [a, middle, near, b] = [0.0, 0.5, 0.5004, 1.0].map(|x| case.at(x, 0.0));
    case.known[middle].merged = 1e-3;
    case.met.extend([(0, 0.4998, middle), (0, 0.5005, middle)]);
    let found = case.run();
    assert_eq!(case.ends(), [(0, Some(a), Some(middle)), (0, Some(middle), Some(b))], "{near} is within the merged place");
    assert_eq!((found[0].to.0, found[1].from.0), (0.4998, 0.5005));
}

#[test]
fn uneven_parameter() {
    let mut case = Case::polygons(rectangle(0.0, 4.0, -1.0, 1.0), rectangle(2.0, 6.0, -1.5, 1.5));
    case.curves.push(Arc::new(Formula { range: (0.0, 1.0), closed: false, at: |t| [-1.0 + 8.0 * t.powi(6), 0.0, 0.0] }));
    let points = [0.0, 2.0, 4.0, 6.0].map(|x| case.at(x, 0.0));
    let found = case.run();
    assert_eq!(case.ends(), [(0, Some(points[1]), Some(points[2]))]);
    assert!((found[0].from.0 - (3.0_f64 / 8.0).powf(1.0 / 6.0)).abs() < 1e-9);
}

#[test]
fn very_short_and_very_long_curves() {
    for scale in [1e-4, 1e4] {
        let mut case = Case::polygons(rectangle(0.0, 0.5 * scale, -scale, scale), rectangle(-scale, scale, -2.0 * scale, 2.0 * scale));
        let (a, b) = (case.at(0.0, 0.0), case.at(0.5 * scale, 0.0));
        let case = case.line((-0.3 * scale, 0.0), (0.7 * scale, 0.0));
        assert_eq!(case.ends(), [(0, Some(a), Some(b))], "scale {scale}");
    }
}

#[test]
fn two_points_at_one_parameter_far_from_the_origin() {
    let far = 1e4;
    let mut case = Case::polygons(rectangle(far, far + 4.0, far - 1.0, far + 1.0), rectangle(far - 5.0, far + 9.0, far - 5.0, far + 5.0));
    let (a, off, near) = (case.at(far, far), case.at(far + 4.0, far + 3e-4), case.at(far + 4.0, far - 1e-4));
    for point in [off, near] {
        (case.known[point].sure, case.known[point].slack) = (1e-3, 1e-3);
    }
    let case = case.line((far - 1.0, far), (far + 4.9, far));
    assert_eq!(case.ends(), [(0, Some(a), Some(near))]);
}

// ---- invariance and brute force ----

/// The stretches as curve, middle and end places, whichever way they run.
fn footprint(case: &Case) -> Vec<(usize, Vec<P3>)> {
    let mut all: Vec<(usize, Vec<P3>)> = case
        .run()
        .iter()
        .map(|s| {
            let mut ends: Vec<P3> = [s.from.1, s.to.1].iter().flatten().map(|&k| case.known[k].place).collect();
            ends.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let middle = case.curves[s.curve].point((s.from.0 + s.to.0) / 2.0);
            ends.push(middle.map(|x| (x * 1e6).round() / 1e6 + 0.0));
            (s.curve, ends)
        })
        .collect();
    all.sort_by(|a, b| a.partial_cmp(b).unwrap());
    all
}

#[test]
fn reversed_swapped_and_renumbered() {
    let mut case = Case::polygons(rectangle(-2.0, 0.5, -2.0, 2.0), rectangle(-1.5, 3.0, -1.7, 1.3)).circle(0.0, 0.0, 1.0).line((-3.0, 0.0), (4.0, 0.0));
    let height = 0.75_f64.sqrt();
    for (x, y) in [(0.5, height), (0.5, -height), (-1.0, 0.0), (1.0, 0.0), (-2.0, 0.0), (-1.5, 0.0), (0.5, 0.0), (3.0, 0.0)] {
        case.at(x, y);
    }
    let expected = footprint(&case);
    assert_eq!(expected.len(), 4);

    let mut reversed = case.clone();
    reversed.curves = case.curves.iter().map(|curve| Arc::new(Reversed(curve.clone())) as Shared).collect();
    assert_eq!(footprint(&reversed), expected);

    let mut swapped = case.clone();
    swapped.regions.swap(0, 1);
    for edge in &mut swapped.edges {
        edge.bounds.swap(0, 1);
    }
    assert_eq!(footprint(&swapped), expected);

    let mut renumbered = case.clone();
    renumbered.known.reverse();
    renumbered.known.rotate_left(3);
    renumbered.edges.reverse();
    assert_eq!(footprint(&renumbered), expected);
}

struct Dice(u64);

impl Dice {
    /// From 0 to 1, by a linear congruence.
    fn roll(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    /// A jagged polygon round a point near the x axis, which may cross the axis many times.
    fn star(&mut self) -> Vec<(f64, f64)> {
        let corners = 5 + (self.roll() * 20.0) as usize;
        let (centre, height) = (self.roll() * 2.0 - 1.0, self.roll() * 2.0 - 1.0);
        (0..corners)
            .map(|i| {
                let angle = TAU * (i as f64 + 0.8 * self.roll()) / corners as f64;
                let radius = 0.3 + 2.0 * self.roll();
                (centre + radius * angle.cos(), height + radius * angle.sin())
            })
            .collect()
    }
}

/// Where the outline crosses the x axis.
fn crossings(corners: &[(f64, f64)]) -> Vec<f64> {
    (0..corners.len())
        .map(|i| (corners[i], corners[(i + 1) % corners.len()]))
        .filter(|(a, b)| (a.1 > 0.0) != (b.1 > 0.0))
        .map(|(a, b)| a.0 - a.1 * (b.0 - a.0) / (b.1 - a.1))
        .collect()
}

#[test]
fn random_polygons_in_two_crossing_planes() {
    let mut dice = Dice(2024);
    let mut tried = 0;
    for _ in 0..400 {
        let (first, second) = (dice.star(), dice.star());
        let mut cuts = [crossings(&first), crossings(&second)].concat();
        cuts.sort_by(f64::total_cmp);
        let clear = first.iter().chain(&second).all(|corner| corner.1.abs() > 1e-3) && cuts.windows(2).all(|pair| pair[1] - pair[0] > 1e-3);
        if !clear {
            continue;
        }
        tried += 1;
        // The first in the plane z = 0, the second in y = 0: they meet in the x axis.
        let mut case = Case::polygons_in(first, second, [[0, 1], [0, 2]]).line((-6.0, 0.0), (6.0, 0.0));
        let points: Vec<usize> = cuts.iter().map(|&x| case.at(x, 0.0)).collect();
        let expected: Vec<_> = (1..cuts.len())
            .filter(|&i| {
                let middle = (cuts[i - 1] + cuts[i]) / 2.0;
                case.regions.iter().all(|region| region.contains(middle, 0.0))
            })
            .map(|i| (0, Some(points[i - 1]), Some(points[i])))
            .collect();
        assert_eq!(case.ends(), expected);
    }
    assert!(tried > 200, "only {tried} clear cases");
}

// ---- size, speed and nonsense ----

/// Teeth from x = i to i + 1/2 for each whole i, from y = 0 to 1; and all the plane.
struct EndlessComb;

impl Faces for EndlessComb {
    fn side(&self, face: usize, _: usize, _: f64, p: P3) -> Side {
        if face == 1 || p[0].rem_euclid(1.0) < 0.5 { Side::Inside } else { Side::Outside }
    }
    fn fine_side(&self, _: usize, _: P3) -> Option<Side> {
        None
    }
    fn blur(&self, _: P3) -> f64 {
        1e-5
    }
}

#[test]
fn thousands_of_points_and_edges() {
    let teeth = 1250;
    let vertex = |x: f64, y: f64| Known { place: [x, y, 0.0], sure: TOLERANCE, slack: TOLERANCE, merged: 0.0 };
    let (mut known, mut sides, mut on) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..teeth {
        let (x, k) = (i as f64, known.len());
        known.extend([vertex(x, 0.0), vertex(x, 0.5), vertex(x, 1.0), vertex(x + 0.5, 1.0), vertex(x + 0.5, 0.5), vertex(x + 0.5, 0.0)]);
        for list in [vec![k, k + 1, k + 2], vec![k + 2, k + 3], vec![k + 3, k + 4, k + 5], vec![k + 5, k]] {
            sides.push(Segment { a: known[list[0]].place, b: known[list[list.len() - 1]].place });
            on.push(list);
        }
    }
    let edges: Vec<Edge> =
        sides.iter().zip(&on).map(|(curve, on)| Edge { curve, on, bounds: [true, false], lies: [false; 2] }).collect();
    let line = Segment { a: [-1.0, 0.5, 0.0], b: [teeth as f64 + 1.0, 0.5, 0.0] };
    let meetings = [Meeting { curve: &line, met: &[], not_on: &[], rough: &[] }];
    let begin = std::time::Instant::now();
    let found = stretches(&meetings, &EndlessComb, &known, &edges, Setting { tolerance: TOLERANCE, beside: 0.0 });
    let time = begin.elapsed();
    assert_eq!(found.len(), teeth);
    for (i, stretch) in found.iter().enumerate() {
        assert_eq!((stretch.from.1, stretch.to.1), (Some(6 * i + 1), Some(6 * i + 4)));
    }
    assert!(time.as_secs_f64() < 1.0, "{time:?}");
}

thread_local! {
    static SIDES: Cell<usize> = const { Cell::new(0) };
}

struct Counted(Regions);

impl Faces for Counted {
    fn side(&self, face: usize, curve: usize, t: f64, p: P3) -> Side {
        SIDES.with(|count| count.set(count.get() + 1));
        self.0.side(face, curve, t, p)
    }
    fn fine_side(&self, face: usize, p: P3) -> Option<Side> {
        self.0.fine_side(face, p)
    }
    fn blur(&self, p: P3) -> f64 {
        self.0.blur(p)
    }
}

#[test]
fn a_common_case_asks_the_faces_little() {
    let regions = [Region::Polygon(rectangle(0.0, 4.0, -1.0, 1.0)), Region::Polygon(rectangle(2.0, 6.0, -1.5, 1.5))];
    let faces = Counted(Regions { regions, axes: [[0, 1]; 2], blur: 1e-5, fine: true });
    let known = [0.0, 2.0, 4.0, 6.0].map(|x| Known { place: [x, 0.0, 0.0], sure: TOLERANCE, slack: TOLERANCE, merged: 0.0 });
    let line = Segment { a: [-1.0, 0.0, 0.0], b: [7.0, 0.0, 0.0] };
    let meetings = [Meeting { curve: &line, met: &[], not_on: &[], rough: &[] }];
    let found = stretches(&meetings, &faces, &known, &[], Setting { tolerance: TOLERANCE, beside: 0.0 });
    assert_eq!(found.len(), 1);
    let count = SIDES.with(Cell::get);
    assert!(count <= 20, "{count} calls of side");
}

#[test]
fn nonsense_brings_no_panic() {
    let none = Case::polygons(wide(), wide());
    assert!(none.run().is_empty());

    let mut ranges = none.clone();
    for range in [(0.0, 0.0), (1.0, 0.0), (f64::NAN, 1.0), (0.0, f64::INFINITY)] {
        for closed in [false, true] {
            ranges.curves.push(Arc::new(Formula { range, closed, at: |t| [t, 0.0, 0.0] }));
        }
    }
    assert!(ranges.run().is_empty());

    let still = Formula { range: (0.0, 1.0), closed: true, at: |_| [0.0; 3] };
    let broken = Formula { range: (0.0, 1.0), closed: true, at: |t| [if t > 0.3 { f64::NAN } else { t }, 0.0, 0.0] };
    let bad = |x: f64| Known { place: [x, 0.0, 0.0], sure: x, slack: x, merged: x };
    let known = [bad(0.0), bad(f64::NAN), bad(f64::INFINITY), bad(-1.0)];
    let on = [0, 1, 2, 3, 99];
    let met = [(f64::NAN, 0), (0.5, 1), (7.0, 0), (0.1, 99), (f64::INFINITY, 2)];
    let rough = [(0, f64::NAN), (99, 1.0), (3, f64::INFINITY)];
    let curves: [&dyn Curve; 2] = [&still, &broken];
    for curve in curves {
        let meetings = [Meeting { curve, met: &met, not_on: &[99, 2], rough: &rough }];
        let edges = [Edge { curve, on: &on, bounds: [true; 2], lies: [true; 2] }];
        for tolerance in [TOLERANCE, 0.0, f64::NAN, f64::INFINITY, -1.0] {
            let regions = [Region::Polygon(wide()), Region::Polygon(wide())];
            let faces = Regions { regions, axes: [[0, 1]; 2], blur: tolerance, fine: true };
            for stretch in stretches(&meetings, &faces, &known, &edges, Setting { tolerance, beside: tolerance }) {
                assert!(stretch.from.0 < stretch.to.0);
            }
        }
    }
}
