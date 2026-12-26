use super::super::{cells, Arc, Cell, Setting, P2};
use std::f64::consts::{PI, TAU};
use std::time::Instant;

// ---------- drawing ----------

#[derive(Default, Clone)]
struct Drawing {
    lines: Vec<Vec<P2>>,
    ends: Vec<[usize; 2]>,
    leave: Vec<[P2; 2]>,
    edges: Vec<usize>,
    sags: Vec<f64>,
}

impl Drawing {
    /// Adds an arc whose curve is its polyline, with an edge number of its own; gives its number.
    fn add(&mut self, line: &[P2], from: usize, to: usize) -> usize {
        let n = line.len();
        let leave = [minus(line[1], line[0]), minus(line[n - 2], line[n - 1])];
        self.lines.push(line.to_vec());
        self.ends.push([from, to]);
        self.leave.push(leave);
        self.sags.push(0.0);
        self.edges.push(7_000_000 + self.edges.len());
        self.edges.len() - 1
    }

    /// Adds a closed polygon of straight arcs, its vertices numbered from `vertex` on.
    fn polygon(&mut self, points: &[P2], vertex: usize) {
        for i in 0..points.len() {
            let j = (i + 1) % points.len();
            self.add(&[points[i], points[j]], vertex + i, vertex + j);
        }
    }

    fn square(&mut self, center: P2, half: f64, vertex: usize) {
        let [x, y] = center;
        self.polygon(&[[x - half, y - half], [x + half, y - half], [x + half, y + half], [x - half, y + half]], vertex);
    }

    /// Adds a closed curve, counter-clockwise, with its true directions.
    fn circle(&mut self, circle: Circle, count: usize, vertex: usize) -> usize {
        let line: Vec<P2> = (0..=count).map(|i| circle.at((i % count) as f64 / count as f64)).collect();
        let arc = self.add(&line, vertex, vertex);
        let tangent = [-circle.start.sin(), circle.start.cos()];
        self.leave[arc] = [tangent, [-tangent[0], -tangent[1]]];
        self.sags[arc] = circle.radius * (1.0 - (PI / count as f64).cos());
        arc
    }

    /// The arcs, each with its own `sag` or the one given here if that is more.
    fn arcs(&self, sag: f64) -> Vec<Arc<'_>> {
        (0..self.lines.len())
            .map(|i| Arc {
                line: &self.lines[i],
                sag: if sag > self.sags[i] { sag } else { self.sags[i] },
                ends: self.ends[i],
                leave: self.leave[i],
                edge: self.edges[i],
            })
            .collect()
    }

    fn cells(&self, sag: f64, slits: bool) -> Vec<Cell> {
        cells(&self.arcs(sag), Setting { size: 1.0, slits }, None)
    }

    fn reverse(&mut self, arc: usize) {
        self.lines[arc].reverse();
        self.ends[arc].reverse();
        self.leave[arc].reverse();
    }
}

#[derive(Clone, Copy)]
struct Circle {
    center: P2,
    radius: f64,
    start: f64,
}

impl Circle {
    fn at(&self, t: f64) -> P2 {
        let angle = self.start + TAU * t;
        [self.center[0] + self.radius * angle.cos(), self.center[1] + self.radius * angle.sin()]
    }
}

fn minus(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn turned(v: P2, angle: f64) -> P2 {
    [v[0] * angle.cos() - v[1] * angle.sin(), v[0] * angle.sin() + v[1] * angle.cos()]
}

fn polygon_area(points: &[P2]) -> f64 {
    (0..points.len()).map(|i| (points[i], points[(i + 1) % points.len()])).map(|(a, b)| 0.5 * (a[0] * b[1] - a[1] * b[0])).sum()
}

fn cell_area(cell: &Cell) -> f64 {
    cell.outlines.iter().map(|o| polygon_area(o)).sum()
}

fn near(a: f64, b: f64, within: f64) {
    assert!((a - b).abs() <= within, "{a} is not {b} within {within}");
}

/// Repeatable numbers from 0 to 1 (a multiplicative congruential generator).
struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn below(&mut self, limit: usize) -> usize {
        ((self.next() * limit as f64) as usize).min(limit - 1)
    }
}

// ---------- plain figures ----------

#[test]
fn a_square_is_one_region_with_its_points() {
    let mut d = Drawing::default();
    d.square([1.0, 1.0], 1.0, 0);
    d.reverse(2);
    let found = d.cells(0.0, false);
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].loops, vec![vec![(0, true), (1, true), (2, false), (3, true)]]);
    assert_eq!(found[0].outlines, vec![vec![[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0]]]);
}

#[test]
fn nothing_comes_of_nothing() {
    assert!(Drawing::default().cells(0.0, true).is_empty());
    let mut d = Drawing::default();
    d.add(&[[0.0, 0.0], [1.0, 0.0]], 0, 1);
    assert!(d.cells(0.0, true).is_empty());
}

#[test]
fn holes_in_holes() {
    let mut d = Drawing::default();
    for depth in 0..6 {
        d.square([0.0, 0.0], 6.0 - depth as f64, 10 * depth);
    }
    let found = d.cells(0.0, false);
    assert_eq!(found.len(), 6);
    for (depth, cell) in found.iter().enumerate() {
        let half = 6.0 - depth as f64;
        let hole = if depth < 5 { half - 1.0 } else { 0.0 };
        near(cell_area(cell), 4.0 * (half * half - hole * hole), 1e-12);
        assert_eq!(cell.loops.len(), if depth < 5 { 2 } else { 1 });
        assert_eq!(cell.loops[0][0], (4 * depth, true));
        if depth < 5 {
            assert_eq!(cell.loops[1][0], (4 * depth + 4, false));
        }
    }
}

#[test]
fn several_holes_come_in_order() {
    let mut d = Drawing::default();
    d.square([3.0, 0.0], 0.5, 100);
    d.square([0.0, 0.0], 5.0, 200);
    d.square([-3.0, 0.0], 0.5, 300);
    d.square([0.0, 3.0], 0.5, 400);
    let found = d.cells(0.0, false);
    let firsts: Vec<Vec<(usize, bool)>> = found.iter().map(|c| c.loops.iter().map(|l| l[0]).collect()).collect();
    assert_eq!(
        firsts,
        vec![vec![(0, true)], vec![(4, true), (0, false), (8, false), (12, false)], vec![(8, true)], vec![(12, true)]]
    );
    near(cell_area(&found[1]), 97.0, 1e-12);
}

#[test]
fn what_is_in_a_notch_is_not_a_hole() {
    // A U of area 7, a square in each of its arms and one between them; also turned, so that every side is met slantwise.
    for tilt in [0.0, 0.4, 1.7, 3.0, 4.4] {
        let mut d = Drawing::default();
        d.polygon(&[[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [2.0, 3.0], [2.0, 1.0], [1.0, 1.0], [1.0, 3.0], [0.0, 3.0]], 0);
        d.square([0.5, 2.0], 0.2, 20);
        d.square([1.5, 2.0], 0.2, 30);
        d.square([2.5, 2.0], 0.2, 40);
        for p in d.lines.iter_mut().flatten() {
            *p = turned(*p, tilt);
        }
        for v in d.leave.iter_mut().flatten() {
            *v = turned(*v, tilt);
        }
        let found = d.cells(0.0, false);
        assert_eq!(found.len(), 4);
        let firsts: Vec<(usize, bool)> = found[0].loops.iter().map(|l| l[0]).collect();
        assert_eq!(firsts, vec![(0, true), (8, false), (16, false)]);
        near(cell_area(&found[0]), 7.0 - 2.0 * 0.16, 1e-12);
    }
}

// ---------- ends that do not meet ----------

fn gaping_square(gap: f64) -> Drawing {
    let mut d = Drawing::default();
    d.square([0.5, 0.5], 0.5, 0);
    d.lines[3][1] = [-gap * 0.6, gap * 0.8];
    d
}

#[test]
fn a_square_with_ends_a_little_apart() {
    for gap in [1e-9, 1e-7, 1e-5, 9e-4] {
        let found = gaping_square(gap).cells(0.0, false);
        assert_eq!(found.len(), 1, "gap {gap}");
        assert_eq!(found[0].loops, vec![vec![(0, true), (1, true), (2, true), (3, true)]]);
        near(cell_area(&found[0]), 1.0, 1e-3);
    }
    assert!(gaping_square(3e-3).cells(0.0, false).is_empty());
}

#[test]
fn another_vertex_nearer_than_the_right_one_is_not_meant() {
    let mut d = gaping_square(9e-4);
    // A small square of its own, with a corner in the gap.
    d.polygon(&[[-3e-4, 4e-4], [-0.2, 0.1], [-0.2, -0.1]], 50);
    let found = d.cells(0.0, false);
    assert_eq!(found.len(), 2);
    assert_eq!(found[0].loops[0].len(), 4);
    assert_eq!(found[1].loops[0].len(), 3);
}

#[test]
fn a_stray_arc_going_on_from_the_loose_end() {
    for from_later in [false, true] {
        let mut d = gaping_square(5e-4);
        let start = if from_later { d.lines[0][0] } else { d.lines[3][1] };
        // Two arcs one after the other, leading nowhere, into the square.
        d.add(&[start, [0.3, 0.4]], 0, 20);
        d.add(&[[0.3, 0.4], [0.5, 0.7]], 20, 21);
        let plain = d.cells(0.0, false);
        assert_eq!(plain.len(), 1);
        assert_eq!(plain[0].loops, vec![vec![(0, true), (1, true), (2, true), (3, true)]]);
        let with_slits = d.cells(0.0, true);
        assert_eq!(with_slits[0].loops[1..], [vec![(4, true), (4, false)], vec![(5, true), (5, false)]]);
    }
}

// ---------- tangents and near-coincidences ----------

/// A square of side 4 from the origin, cut by y = rise * (x / 4)^2, which leaves its lower side tangentially.
fn tangent_cut(rise: f64, segments: usize) -> Drawing {
    let mut d = Drawing::default();
    d.add(&[[0.0, 0.0], [4.0, 0.0]], 0, 1);
    d.add(&[[4.0, 0.0], [4.0, rise]], 1, 2);
    d.add(&[[4.0, rise], [4.0, 4.0]], 2, 3);
    d.add(&[[4.0, 4.0], [0.0, 4.0]], 3, 4);
    d.add(&[[0.0, 4.0], [0.0, 0.0]], 4, 0);
    let cut: Vec<P2> = (0..=segments).map(|i| i as f64 / segments as f64).map(|t| [4.0 * t, rise * t * t]).collect();
    let arc = d.add(&cut, 0, 2);
    d.leave[arc] = [[1.0, 0.0], [-1.0, -0.5 * rise]];
    d
}

#[test]
fn a_cut_tangent_to_the_side_it_leaves() {
    for error in [-1e-3, 0.0, 1e-3] {
        let mut d = tangent_cut(1.0, 40);
        d.leave[5][0] = turned([1.0, 0.0], error);
        d.leave[0][0] = turned([1.0, 0.0], -error);
        let found = d.cells(1e-3, false);
        assert_eq!(found.len(), 2);
        assert_eq!(found[0].loops, vec![vec![(0, true), (1, true), (5, false)]]);
        assert_eq!(found[1].loops, vec![vec![(2, true), (3, true), (4, true), (5, true)]]);
        // The area under the parabola is a third of the box around it.
        near(cell_area(&found[0]), 4.0 / 3.0, 1e-3);
        near(cell_area(&found[0]) + cell_area(&found[1]), 16.0, 1e-9);
    }
}

#[test]
fn a_tangent_cut_that_parts_by_less_than_the_lines_show() {
    let rise = 1e-4;
    let mut d = tangent_cut(rise, 7);
    // Points of the side as a curve might give them, and a wrong direction.
    d.leave[5][0] = [1.0, -1e-3];
    d.sags[5] = 1e-2;
    let exact = |arc: usize, t: f64| -> Option<P2> {
        let line = &d.lines[arc];
        if arc == 5 {
            return Some([4.0 * t, rise * t * t]);
        }
        Some([line[0][0] + (line[1][0] - line[0][0]) * t, line[0][1] + (line[1][1] - line[0][1]) * t])
    };
    let found = cells(&d.arcs(0.0), Setting { size: 1.0, slits: false }, Some(&exact));
    assert_eq!(found.len(), 2);
    assert_eq!(found[0].loops, vec![vec![(0, true), (1, true), (5, false)]]);
    assert_eq!(found[1].loops, vec![vec![(2, true), (3, true), (4, true), (5, true)]]);
}

#[test]
fn circles_from_one_vertex_told_apart_by_exact_points_only() {
    for step in [1e-3, 1e-6, 1e-8] {
        for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
            let circles: Vec<Circle> = order
                .iter()
                .map(|&i| 1.0 + step * i as f64)
                .map(|radius| Circle { center: [0.0, radius], radius, start: -0.5 * PI })
                .collect();
            let mut d = Drawing::default();
            for (circle, count) in circles.iter().zip([40, 23, 31]) {
                d.circle(*circle, count, 5);
            }
            let exact = |arc: usize, t: f64| Some(circles[arc].at(t));
            let found = cells(&d.arcs(0.0), Setting { size: 1.0, slits: false }, Some(&exact));
            let position = |size: usize| order.iter().position(|&i| i == size).unwrap();
            let (small, middle, large) = (position(0), position(1), position(2));
            let ring = |outer: usize, inner: usize| {
                let mut ring = vec![(outer, true), (inner, false)];
                ring.sort();
                vec![ring]
            };
            assert_eq!(found.len(), 3);
            for wanted in [vec![vec![(small, true)]], ring(middle, small), ring(large, middle)] {
                assert!(found.iter().any(|c| c.loops == wanted), "step {step}, order {order:?}: no {wanted:?} in {found:?}");
            }
        }
    }
}

/// A box 2 by 2, its left and right sides divided at half height, with two arcs across from one division to the other.
fn box_with_two_cuts(first: impl Fn(f64) -> f64, second: impl Fn(f64) -> f64) -> Drawing {
    let mut d = Drawing::default();
    d.polygon(&[[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [2.0, 2.0], [0.0, 2.0], [0.0, 1.0]], 0);
    let heights: [&dyn Fn(f64) -> f64; 2] = [&first, &second];
    for (height, count) in heights.into_iter().zip([20, 27]) {
        let line: Vec<P2> = (0..=count).map(|i| 2.0 * i as f64 / count as f64).map(|x| [x, 1.0 + height(x)]).collect();
        d.add(&line, 5, 2);
    }
    d
}

#[test]
fn a_sliver_with_wrong_directions_comes_out_whole() {
    for at_start in [-0.02, 0.0, 0.02] {
        for at_end in [-0.02, 0.0, 0.02] {
            let mut d = box_with_two_cuts(|_| 0.0, |x| 1e-5 * x * (2.0 - x));
            d.leave[7] = [turned([1.0, 0.0], at_start), turned([-1.0, 0.0], at_end)];
            let found = d.cells(0.0, false);
            assert_eq!(found.len(), 3);
            assert_eq!(found[0].loops, vec![vec![(0, true), (1, true), (6, false), (5, true)]]);
            assert_eq!(found[1].loops, vec![vec![(2, true), (3, true), (4, true), (7, true)]]);
            assert_eq!(found[2].loops, vec![vec![(6, true), (7, false)]]);
        }
    }
}

#[test]
fn a_sliver_that_crosses_itself_leaves_both_sides_whole() {
    for wrong in [-0.02, 0.0, 0.02] {
        let mut d = box_with_two_cuts(|x| 1e-5 * (PI * x).sin(), |x| -1.1e-5 * (PI * x).sin());
        d.leave[6][0] = turned([1.0, 0.0], wrong);
        d.leave[7][1] = turned([-1.0, 0.0], wrong);
        let found = d.cells(0.0, false);
        assert!(found.len() == 2 || found.len() == 3);
        for (cell, sides) in [(&found[0], [0, 1, 5]), (&found[1], [2, 3, 4])] {
            near(cell_area(cell), 2.0, 1e-4);
            assert_eq!(cell.loops.len(), 1);
            assert_eq!(cell.loops[0].len(), 4);
            assert!(sides.iter().all(|&s| cell.loops[0].contains(&(s, true))));
        }
        near(found.iter().map(cell_area).sum(), 4.0, 1e-9);
    }
}

#[test]
fn two_arcs_alone_make_one_region_however_thin() {
    for height in [0.3, 1e-3, 1e-7, 0.0] {
        let mut d = Drawing::default();
        d.add(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]], 0, 1);
        d.add(&[[0.0, 0.0], [1.0, height], [2.0, 0.0]], 0, 1);
        let found = d.cells(0.0, false);
        assert_eq!(found.len(), 1);
        if height > 0.0 {
            assert_eq!(found[0].loops, vec![vec![(0, true), (1, false)]]);
        }
    }
}

// ---------- details far smaller than `size` ----------

const SCALES: [f64; 6] = [1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.3];

/// Half a circle from its left point to its right one, over the top or under the bottom.
#[derive(Clone, Copy)]
struct Half {
    center: P2,
    radius: f64,
    over: bool,
}

impl Half {
    fn at(&self, t: f64) -> P2 {
        let angle = if self.over { PI * (1.0 - t) } else { PI * (1.0 + t) };
        [self.center[0] + self.radius * angle.cos(), self.center[1] + self.radius * angle.sin()]
    }
}

impl Drawing {
    /// Adds a curve given by a function, as `count` segments, its directions taken where the card says; `way` is its length.
    fn curve(&mut self, at: &dyn Fn(f64) -> P2, count: usize, way: f64, size: f64, sag: f64, ends: [usize; 2]) -> usize {
        let line: Vec<P2> = (0..=count).map(|i| at(i as f64 / count as f64)).collect();
        let arc = self.add(&line, ends[0], ends[1]);
        let part = (1e-4 * size / way).min(0.25);
        self.leave[arc] = [minus(at(part), at(0.0)), minus(at(1.0 - part), at(1.0))];
        self.sags[arc] = sag;
        arc
    }

    /// Adds a circle as an upper and a lower half between two vertices.
    fn halves(&mut self, center: P2, radius: f64, count: usize, size: f64, safety: f64, ends: [usize; 2]) {
        let sag = safety * radius * (1.0 - (0.5 * PI / count as f64).cos());
        for over in [true, false] {
            let half = Half { center, radius, over };
            self.curve(&|t| half.at(t), count, PI * radius, size, sag, ends);
        }
    }
}

#[test]
fn a_small_disc_held_by_two_arcs() {
    for size in [1.0, 1000.0] {
        for scale in SCALES {
            for (count, safety) in [(1, 1.0), (2, 1.0), (2, 4.0), (3, 2.0), (12, 1.0), (12, 10.0), (40, 100.0)] {
                for turned_round in 0..4 {
                    let (h, y, radius) = (0.5 * size, 0.027 * size, scale * size);
                    let center = [-0.013 * size, y];
                    let (left, right) = ([center[0] - radius, y], [center[0] + radius, y]);
                    let mut d = Drawing::default();
                    d.polygon(&[[-h, -h], [h, -h], [h, y], [h, h], [-h, h], [-h, y]], 0);
                    // One side strays far more than the small arcs measure.
                    d.sags[3] = 0.1 * size;
                    d.add(&[left, [-h, y]], 6, 5);
                    d.add(&[right, [h, y]], 7, 2);
                    d.halves(center, radius, count, size, safety, [6, 7]);
                    // The ends as the straight arcs have them, whatever the rounding of the sines.
                    for arc in [8, 9] {
                        d.lines[arc][0] = left;
                        d.lines[arc][count] = right;
                    }
                    let backward = [turned_round & 1 == 1, turned_round & 2 == 2];
                    for (i, arc) in [8, 9].into_iter().enumerate() {
                        if backward[i] {
                            d.reverse(arc);
                        }
                    }
                    let exact = |arc: usize, t: f64| -> Option<P2> {
                        if arc >= 8 {
                            let t = if backward[arc - 8] { 1.0 - t } else { t };
                            return Some(Half { center, radius, over: arc == 8 }.at(t));
                        }
                        let (a, b) = (d.lines[arc][0], d.lines[arc][1]);
                        Some([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t])
                    };
                    let setting = Setting { size, slits: false };
                    let arcs = d.arcs(0.0);
                    for found in [cells(&arcs, setting, None), cells(&arcs, setting, Some(&exact))] {
                        let what = format!("size {size}, scale {scale}, {count} segments, safety {safety}, turned {turned_round}");
                        let loops: Vec<_> = found.iter().map(|c| c.loops.clone()).collect();
                        let below = vec![(0, true), (1, true), (7, false), (9, backward[1]), (6, true), (5, true)];
                        let above = vec![(2, true), (3, true), (4, true), (6, false), (8, !backward[0]), (7, true)];
                        let disc = vec![(8, backward[0]), (9, !backward[1])];
                        assert_eq!(loops, vec![vec![below], vec![above], vec![disc]], "{what}");
                        near(found.iter().map(cell_area).sum(), size * size, 1e-9 * size * size);
                        if count > 1 {
                            // A regular polygon of twice as many corners.
                            let wanted = count as f64 * radius * radius * (PI / count as f64).sin();
                            near(cell_area(&found[2]), wanted, 1e-6 * wanted + 1e-15 * size * size);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_small_disc_of_two_arcs_on_its_own() {
    for size in [1.0, 1000.0] {
        for scale in SCALES {
            for (count, safety) in [(1, 1.0), (2, 1.0), (2, 4.0), (12, 1.0), (12, 10.0)] {
                let mut d = Drawing::default();
                d.square([0.0, 0.0], 0.5 * size, 0);
                d.halves([0.1 * size, 0.05 * size], scale * size, count, size, safety, [10, 11]);
                let found = cells(&d.arcs(0.0), Setting { size, slits: false }, None);
                let loops: Vec<_> = found.iter().map(|c| c.loops.clone()).collect();
                let square = vec![(0, true), (1, true), (2, true), (3, true)];
                let wanted = vec![vec![square, vec![(4, true), (5, false)]], vec![vec![(4, false), (5, true)]]];
                assert_eq!(loops, wanted, "size {size}, scale {scale}, {count} segments, safety {safety}");
            }
        }
    }
}

#[test]
fn two_small_triangles_on_one_vertex() {
    for size in [1.0, 1000.0] {
        for scale in SCALES {
            let (v, s) = ([0.03 * size, 0.07 * size], scale * size);
            let out = |angle: f64| [v[0] + s * angle.cos(), v[1] + s * angle.sin()];
            let mut d = Drawing::default();
            d.square([0.0, 0.0], 0.5 * size, 0);
            for (from, vertex) in [(0.0, 11), (0.6, 13)] {
                let (a, b) = (out(from), out(from + 0.4));
                d.add(&[v, a], 10, vertex);
                d.add(&[a, b], vertex, vertex + 1);
                d.add(&[b, v], vertex + 1, 10);
            }
            let found = cells(&d.arcs(0.0), Setting { size, slits: false }, None);
            assert_eq!(found.len(), 3, "size {size}, scale {scale}");
            assert_eq!(found[0].loops[1..], [vec![(4, false), (9, false), (8, false), (7, false), (6, false), (5, false)]]);
            assert_eq!(found[1].loops, vec![vec![(4, true), (5, true), (6, true)]]);
            assert_eq!(found[2].loops, vec![vec![(7, true), (8, true), (9, true)]]);
            let triangle = 0.5 * s * s * 0.4_f64.sin();
            near(cell_area(&found[1]), triangle, 1e-6 * triangle + 1e-15 * size * size);
            near(cell_area(&found[0]), size * size - 2.0 * triangle, 1e-12 * size * size);
        }
    }
}

#[test]
fn two_small_lenses_on_one_vertex() {
    for size in [1.0, 1000.0] {
        for scale in SCALES {
            for safety in [1.0, 5.0] {
                let (v, s) = ([0.03 * size, 0.07 * size], scale * size);
                let mut d = Drawing::default();
                d.square([0.0, 0.0], 0.5 * size, 0);
                for (angle, tip) in [(0.0, 11), (1.0, 12)] {
                    for side in [-1.0, 1.0] {
                        // A parabola a tenth as high as it is long; over a step h it strays by its second derivative times h^2 / 8.
                        let at = |t: f64| {
                            let p = turned([s * t, side * 0.4 * s * t * (1.0 - t)], angle);
                            [v[0] + p[0], v[1] + p[1]]
                        };
                        d.curve(&at, 6, s, size, safety * 0.8 * s / 36.0 / 8.0, [10, tip]);
                    }
                }
                let found = cells(&d.arcs(0.0), Setting { size, slits: false }, None);
                assert_eq!(found.len(), 3, "size {size}, scale {scale}, safety {safety}");
                assert_eq!(found[0].loops[1..], [vec![(4, false), (7, true), (6, false), (5, true)]]);
                assert_eq!(found[1].loops, vec![vec![(4, true), (5, false)]]);
                assert_eq!(found[2].loops, vec![vec![(6, true), (7, false)]]);
            }
        }
    }
}

// ---------- strays ----------

#[test]
fn strays_hanging_and_joining_two_loops() {
    let mut d = Drawing::default();
    d.square([0.0, 0.0], 3.0, 0);
    d.square([0.0, 0.0], 1.0, 10);
    let bridge = d.add(&[[-3.0, -3.0], [-2.0, -2.5], [-1.0, -1.0]], 0, 10);
    let hanging = d.add(&[[1.0, 1.0], [2.0, 2.0]], 12, 30);
    let further = d.add(&[[2.0, 2.0], [2.0, 2.5]], 30, 31);
    let within = d.add(&[[0.0, 0.0], [1.0, -1.0]], 40, 11);
    let floating = d.add(&[[-0.5, 0.5], [-0.5, 0.7]], 50, 51);
    d.add(&[[3.0, 3.0], [4.0, 4.0]], 2, 60);
    d.add(&[[8.0, 3.0], [9.0, 4.0]], 70, 71);

    let plain = d.cells(0.0, false);
    assert_eq!(plain.len(), 2);
    assert_eq!(plain[0].loops, vec![vec![(0, true), (1, true), (2, true), (3, true)], vec![(4, false), (7, false), (6, false), (5, false)]]);
    assert_eq!(plain[1].loops, vec![vec![(4, true), (5, true), (6, true), (7, true)]]);
    near(cell_area(&plain[0]), 32.0, 1e-12);

    let full = d.cells(0.0, true);
    let slit = |arc: usize| vec![(arc, true), (arc, false)];
    assert_eq!(full.len(), 2);
    assert_eq!(full[0].loops[..2], plain[0].loops[..]);
    assert_eq!(full[0].loops[2..], [slit(bridge), slit(hanging), slit(further)]);
    assert_eq!(full[1].loops[1..], [slit(within), slit(floating)]);
    assert_eq!(full[0].outlines[2], vec![[-3.0, -3.0], [-2.0, -2.5], [-1.0, -1.0], [-2.0, -2.5], [-3.0, -3.0]]);
}

// ---------- vertices and edges ----------

#[test]
fn one_vertex_at_two_places() {
    // A closed strip unrolled: its left and right sides are one edge, and each vertex is at both.
    for width in [6.0, 5e-4] {
        let mut d = Drawing::default();
        d.polygon(&[[0.0, 0.0], [width, 0.0], [width, 1.0], [0.0, 1.0]], 0);
        d.ends = vec![[8, 8], [8, 9], [9, 9], [9, 8]];
        d.edges = vec![1, 2, 3, 2];
        let found = d.cells(0.0, true);
        assert_eq!(found.len(), 1, "width {width}");
        assert_eq!(found[0].loops, vec![vec![(0, true), (1, true), (2, true), (3, true)]]);
        near(cell_area(&found[0]), width, 1e-12);
    }
}

#[test]
fn a_closed_curve_through_a_vertex_of_the_outline() {
    let mut d = Drawing::default();
    d.square([0.0, 0.0], 2.0, 0);
    // It touches the corner at (-2, -2) only.
    let circle = Circle { center: [-1.5, -1.5], radius: 0.5_f64.sqrt(), start: -0.75 * PI };
    d.lines[0] = vec![[-2.0, -2.0], [-1.0, -3.0], [2.0, -2.0]];
    d.lines[3] = vec![[-2.0, 2.0], [-3.0, -1.0], [-2.0, -2.0]];
    d.leave[0][0] = [1.0, -1.0];
    d.leave[3][1] = [-1.0, 1.0];
    d.circle(circle, 60, 0);
    let found = d.cells(2e-3, false);
    assert_eq!(found.len(), 2);
    assert_eq!(found[0].loops, vec![vec![(0, true), (1, true), (2, true), (3, true), (4, false)]]);
    assert_eq!(found[1].loops, vec![vec![(4, true)]]);
    // The outline is the square and two triangles more, each of area 2 (base 4, height 1).
    near(cell_area(&found[0]), 16.0 + 4.0 - 0.5 * PI, 5e-3);
}

#[test]
fn two_squares_sharing_a_corner_are_two_regions() {
    let mut d = Drawing::default();
    d.polygon(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], 0);
    d.polygon(&[[1.0, 1.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0]], 10);
    d.ends[4][0] = 2;
    d.ends[7][1] = 2;
    d.square([0.0, 0.0], 5.0, 20);
    let found = d.cells(0.0, false);
    assert_eq!(found.len(), 3);
    assert_eq!(found[2].loops.len(), 2);
    assert_eq!(found[2].loops[1].len(), 8);
    near(cell_area(&found[2]), 98.0, 1e-12);
}

#[test]
fn repeats_of_an_edge_stand_for_one() {
    let mut d = Drawing::default();
    d.square([0.0, 0.0], 1.0, 0);
    d.add(&[[1.0, -1.0], [0.3, -1.0], [-1.0, -1.0]], 1, 0);
    d.edges[4] = d.edges[0];
    // One more, an arc of the same edge somewhere else.
    d.add(&[[-1.0, -1.0], [0.0, -2.0], [1.0, -1.0]], 0, 1);
    d.edges[5] = d.edges[0];
    let found = d.cells(0.0, true);
    assert_eq!(found.len(), 2);
    assert_eq!(found[0].loops, vec![vec![(0, true), (1, true), (2, true), (3, true)]]);
    assert_eq!(found[1].loops, vec![vec![(0, false), (5, true)]]);
}

// ---------- holes near the outline ----------

#[test]
fn a_hole_nearer_to_the_outline_than_its_line_shows() {
    let outer = Circle { center: [0.0, 0.0], radius: 1.0, start: 0.0 };
    let wide = Circle { center: [0.0, 0.0], radius: 0.97, start: 0.1 };
    // Between the outer curve and a chord of its line, whose middle is cos(pi / 8) = 0.924 from the center.
    let angle = PI / 8.0;
    let hidden = Circle { center: [0.96 * angle.cos(), 0.96 * angle.sin()], radius: 0.02, start: 0.0 };
    for hole in [wide, hidden] {
        let circles = [outer, hole];
        let mut d = Drawing::default();
        d.circle(outer, 8, 0);
        d.circle(hole, 50, 1);
        let exact = |arc: usize, t: f64| Some(circles[arc].at(t));
        let setting = Setting { size: 1.0, slits: false };
        // Each arc with a `sag` of its own, and both with that of the coarser one.
        let (own, same) = (d.arcs(0.0), d.arcs(0.08));
        let with = |arcs: &[Arc]| [cells(arcs, setting, None), cells(arcs, setting, Some(&exact))];
        for found in with(&own).into_iter().chain(with(&same)) {
            assert_eq!(found.len(), 2);
            assert_eq!(found[0].loops, vec![vec![(0, true)], vec![(1, false)]]);
            assert_eq!(found[1].loops, vec![vec![(1, true)]]);
        }
    }
}

// ---------- many ----------

/// Splits convex polygons by the line through two points.
fn split(polygons: &[Vec<P2>], a: P2, b: P2) -> Vec<Vec<P2>> {
    let side = |p: P2| (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
    let mut result = Vec::new();
    for polygon in polygons {
        for sign in [1.0, -1.0] {
            let mut part = Vec::new();
            for i in 0..polygon.len() {
                let (p, q) = (polygon[i], polygon[(i + 1) % polygon.len()]);
                let (s, t) = (sign * side(p), sign * side(q));
                if s >= 0.0 {
                    part.push(p);
                }
                if (s > 0.0 && t < 0.0) || (s < 0.0 && t > 0.0) {
                    let k = s / (s - t);
                    part.push([p[0] + (q[0] - p[0]) * k, p[1] + (q[1] - p[1]) * k]);
                }
            }
            if polygon_area(&part) > 1e-13 {
                result.push(part);
            }
        }
    }
    result
}

#[test]
fn random_divisions_of_a_rectangle_by_lines() {
    let mut random = Random(20);
    let corners: [P2; 4] = [[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]];
    for round in 0..200 {
        let chords: Vec<[(usize, f64); 2]> = (0..1 + random.below(12))
            .map(|_| {
                let side = random.below(4);
                let other = (side + 1 + random.below(3)) % 4;
                [(side, 0.02 + 0.96 * random.next()), (other, 0.02 + 0.96 * random.next())]
            })
            .collect();
        let on_side = |(side, t): (usize, f64)| {
            let (a, b) = (corners[side], corners[(side + 1) % 4]);
            [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]
        };
        // For each straight line, what is on it: fraction, point, vertex.
        let mut along: Vec<Vec<(f64, P2, usize)>> = Vec::new();
        for side in 0..4 {
            along.push(vec![(0.0, corners[side], side), (1.0, corners[(side + 1) % 4], (side + 1) % 4)]);
        }
        let mut polygons = vec![corners.to_vec()];
        for (i, chord) in chords.iter().enumerate() {
            let (a, b) = (on_side(chord[0]), on_side(chord[1]));
            polygons = split(&polygons, a, b);
            for (which, point) in [(0, a), (1, b)] {
                along[chord[which].0].push((chord[which].1, point, 10 + 2 * i + which));
            }
            let mut here = vec![(0.0, a, 10 + 2 * i), (1.0, b, 11 + 2 * i)];
            for (j, other) in chords[..i].iter().enumerate() {
                let (c, e) = (on_side(other[0]), on_side(other[1]));
                let (u, v, w) = (minus(b, a), minus(e, c), minus(c, a));
                let bottom = u[0] * v[1] - u[1] * v[0];
                let (s, t) = ((w[0] * v[1] - w[1] * v[0]) / bottom, (w[0] * u[1] - w[1] * u[0]) / bottom);
                if s > 0.0 && s < 1.0 && t > 0.0 && t < 1.0 {
                    let point = [a[0] + u[0] * s, a[1] + u[1] * s];
                    let vertex = usize::MAX - 100 * i - j;
                    here.push((s, point, vertex));
                    along[4 + j].push((t, point, vertex));
                }
            }
            along.push(here);
        }
        let mut pieces = Vec::new();
        for mut points in along {
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
            pieces.extend(points.windows(2).map(|w| (w[0], w[1])));
        }
        // In any order, run any way, and turned.
        let mut d = Drawing::default();
        while !pieces.is_empty() {
            let (p, q) = pieces.swap_remove(random.below(pieces.len()));
            let (p, q) = if random.next() < 0.5 { (p, q) } else { (q, p) };
            let tilt = 0.1 * round as f64;
            d.add(&[turned(p.1, tilt), turned(q.1, tilt)], p.2, q.2);
        }
        let found = d.cells(0.0, true);
        let mut areas: Vec<f64> = found.iter().map(cell_area).collect();
        let mut wanted: Vec<f64> = polygons.iter().map(|p| polygon_area(p)).collect();
        areas.sort_by(f64::total_cmp);
        wanted.sort_by(f64::total_cmp);
        assert_eq!(areas.len(), wanted.len(), "round {round}");
        for (a, w) in areas.iter().zip(&wanted) {
            near(*a, *w, 1e-10);
        }
        near(areas.iter().sum(), 6.0, 1e-10);
        assert!(found.iter().all(|c| c.loops.len() == 1));
        // Every arc is run once each way, but for the rectangle's own sides.
        let mut runs: Vec<(usize, bool)> = found.iter().flat_map(|c| c.loops.concat()).collect();
        let total = runs.len();
        runs.sort();
        runs.dedup();
        assert_eq!(runs.len(), total);
    }
}

#[test]
fn two_thousand_holes_in_under_a_second() {
    let mut d = Drawing::default();
    d.polygon(&[[0.0, 0.0], [50.0, 0.0], [50.0, 40.0], [0.0, 40.0]], 0);
    for i in 0..2000 {
        let center = [(i % 50) as f64 + 0.5, (i / 50) as f64 + 0.5];
        d.circle(Circle { center, radius: 0.4, start: i as f64 }, 24, 100 + i);
    }
    let start = Instant::now();
    let found = d.cells(4e-3, false);
    let taken = start.elapsed().as_secs_f64();
    assert_eq!(found.len(), 2001);
    assert_eq!(found[0].loops.len(), 2001);
    // A regular polygon of n corners has area n/2 r^2 sin(2 pi / n).
    let hole = 12.0 * 0.16 * (TAU / 24.0).sin();
    near(cell_area(&found[0]), 2000.0 * (1.0 - hole), 1e-8);
    assert!(taken < 1.0, "took {taken} s");
}

#[test]
fn many_holes_in_an_outline_of_many_points() {
    let mut d = Drawing::default();
    d.circle(Circle { center: [0.0, 0.0], radius: 100.0, start: 0.3 }, 40_000, 0);
    for i in 0..2000 {
        d.square([2.0 * (i % 50) as f64 - 49.0, 2.0 * (i / 50) as f64 - 39.0], 0.5, 10 + 4 * i);
    }
    let start = Instant::now();
    let found = d.cells(0.0, false);
    let taken = start.elapsed().as_secs_f64();
    assert_eq!(found.len(), 2001);
    assert_eq!(found[0].loops.len(), 2001);
    near(cell_area(&found[0]), 20_000.0 * 1e4 * (TAU / 40_000.0).sin() - 2000.0, 1e-6);
    assert!(taken < 2.0, "took {taken} s");
}

#[test]
fn circles_whose_sag_is_far_too_large() {
    // So large that the polylines alone could not tell which way round a loop is.
    for safety in [1.0, 10.0, 100.0, 1000.0] {
        let mut d = Drawing::default();
        d.square([0.0, 0.0], 5.0, 0);
        for i in 0..3 {
            let arc = d.circle(Circle { center: [3.0 * i as f64 - 3.0, 0.5], radius: 1.0, start: 1.0 }, 60, 10 + i);
            d.sags[arc] *= safety;
        }
        d.reverse(5);
        let found = d.cells(0.0, false);
        assert_eq!(found.len(), 4, "safety {safety}");
        assert_eq!(found[0].loops[1..], [vec![(4, false)], vec![(5, true)], vec![(6, false)]]);
        for (cell, wanted) in found[1..].iter().zip([(4, true), (5, false), (6, true)]) {
            assert_eq!(cell.loops, vec![vec![wanted]]);
        }
    }
}

/// Prints how long typical calls take; to see it, run with `--nocapture`, and with `--release` for it to mean anything.
#[test]
fn timings() {
    // (a) A block's face with a slot of two arcs and two round holes, 8 arcs in all.
    let mut block = Drawing::default();
    block.square([0.0, 0.0], 50.0, 0);
    block.halves([-20.0, 0.0], 8.0, 45, 100.0, 1.0, [10, 11]);
    block.circle(Circle { center: [10.0, 10.0], radius: 6.0, start: 0.0 }, 90, 12);
    block.circle(Circle { center: [25.0, -20.0], radius: 10.0, start: 0.0 }, 180, 13);
    // (b) A plate with 400 holes.
    let mut plate = Drawing::default();
    plate.square([100.0, 100.0], 100.0, 0);
    for i in 0..400 {
        let center = [10.0 * (i % 20) as f64 + 5.0, 10.0 * (i / 20) as f64 + 5.0];
        plate.circle(Circle { center, radius: 3.0, start: 0.0 }, [90, 120, 180][i % 3], 10 + i);
    }
    for (name, drawing, size, calls, wanted) in [("(a) 8 arcs", &block, 100.0, 2000, 4), ("(b) 404 arcs", &plate, 200.0, 20, 401)] {
        let arcs = drawing.arcs(0.0);
        let points: usize = arcs.iter().map(|arc| arc.line.len()).sum();
        let mut best = f64::INFINITY;
        for _ in 0..5 {
            let start = Instant::now();
            for _ in 0..calls {
                let found = cells(std::hint::black_box(&arcs), Setting { size, slits: false }, None);
                assert_eq!(std::hint::black_box(found).len(), wanted);
            }
            best = best.min(start.elapsed().as_secs_f64() / calls as f64);
        }
        println!("{name}, {points} points: {:.2} microseconds a call, {:.2} nanoseconds a point", best * 1e6, best * 1e9 / points as f64);
    }
}

// ---------- anything at all ----------

#[test]
fn nonsense_does_no_harm() {
    let mut random = Random(4);
    let odd = [f64::NAN, f64::INFINITY, -1e300, 1e300, 0.0, 1e-300];
    for round in 0..2000 {
        let mut d = Drawing::default();
        for _ in 0..random.below(14) {
            let mut line: Vec<P2> = (0..random.below(5)).map(|_| [random.below(4) as f64, random.below(4) as f64]).collect();
            if round % 4 == 0 && !line.is_empty() && random.next() < 0.3 {
                let i = random.below(line.len());
                line[i][random.below(2)] = odd[random.below(odd.len())];
            }
            d.lines.push(line);
            d.ends.push([random.below(4), random.below(4)]);
            d.leave.push([[random.below(3) as f64 - 1.0, random.below(3) as f64 - 1.0], [odd[random.below(odd.len())], 1.0]]);
            d.edges.push(random.below(6));
            d.sags.push([0.0, 0.01, 1.0, -1.0, f64::NAN][random.below(5)]);
        }
        let exact = |arc: usize, t: f64| if arc % 3 == 0 { None } else { Some([t, odd[arc % odd.len()]]) };
        for size in [1.0, 2000.0, f64::NAN] {
            for sag in [0.0, 0.1, f64::INFINITY] {
                let setting = Setting { size, slits: true };
                let first = cells(&d.arcs(sag), setting, None);
                assert_eq!(first.len(), cells(&d.arcs(sag), setting, None).len());
                cells(&d.arcs(sag), setting, Some(&exact));
            }
        }
    }
}
