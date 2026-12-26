//! Card 1: which edge of one outline belongs to which edge of the next in a loft.
//!
//! Neighbouring outlines are related by a `Pairing`, a one-to-one map between their points that keeps the order round. Vertices
//! are carried along these maps through all outlines, and a carried vertex that lands close to a vertex already there joins it.

use super::vector::{cross, dot, length, minus, plane_axes, plus, times, unit, vector_area};
use super::{LINEAR, P3};
use std::f64::consts::{PI, TAU};

/// A chain of edges in space.
pub trait Outline {
    /// Number of edges, at least 1; edge i ends where edge i + 1 starts.
    fn edges(&self) -> usize;
    /// The point at fraction s of an edge, 0 ≤ s ≤ 1.
    fn point(&self, edge: usize, s: f64) -> P3;
    /// Whether the last edge ends where the first starts.
    fn closed(&self) -> bool;
}

/// How one outline is split and run so that its edges correspond to those of the others.
#[derive(Clone, Debug, PartialEq)]
pub struct Matched {
    /// New vertices: (edge, fraction strictly between 0 and 1), in order along the outline as given.
    pub splits: Vec<(usize, f64)>,
    /// Whether the outline is then run backwards: its last edge, after splitting, becomes edge 0, each run from end to start.
    pub reversed: bool,
    /// Which edge, numbered after splitting and reversing, comes first.
    pub start: usize,
}

/// A carried vertex joins an existing one if they are, on the mean of the two outlines, nearer than this share of the length.
const JOIN: f64 = 0.01;
/// A split leaves at least this share of the outline's length on either side (and at least two `LINEAR`).
const LEAST_EDGE: f64 = 1e-4;
/// A vertex where the direction turns by more than this many radians is a corner.
const CORNER: f64 = 0.1;
/// Where the direction at an end of an edge is taken, as a fraction of the edge.
const END_STEP: f64 = 1e-4;
/// The share of the whole circle that an open outline takes up; the rest is an edge that is not there, from its end to its start.
const OPEN_SPAN: f64 = 0.5;

/// Splits, senses and starts that give all outlines equally many edges, the i-th of each belonging together.
///
/// Outlines whose edges pair off in order, straight with straight and curved with curved, are matched edge to edge; others with
/// equally many corners corner to corner; the rest, and circles and ellipses, point to point as seen from their middles. With
/// `looped`, the last outline is the first one again and gets the first one's answer. `None` when outlines are open and closed
/// mixed, have no size or enclose no area, or no matching was found.
pub fn correspond(outlines: &[&dyn Outline], looped: bool) -> Option<Vec<Matched>> {
    let distinct = if looped { outlines.len().max(2) - 1 } else { outlines.len() };
    if distinct <= 1 {
        let as_it_is = Matched { splits: Vec::new(), reversed: false, start: 0 };
        return Some(vec![as_it_is; outlines.len()]);
    }
    if outlines.iter().any(|outline| outline.closed() != outlines[0].closed()) {
        return None;
    }
    let mut traced = vec![Traced::new(outlines[0], false)?];
    let mut pairings = Vec::new();
    let mut rows = vec![traced[0].vertices()];
    for outline in &outlines[1..distinct] {
        let (next, pairing) = least_twisted(&traced[traced.len() - 1], *outline)?;
        traced.push(next);
        pairings.push(pairing);
        rows = with_next_outline(&traced, &pairings, &rows)?;
    }
    let mut result = Vec::with_capacity(outlines.len());
    for (outline, row) in traced.iter().zip(&rows) {
        result.push(outline.matched(&outline.spaced(row)?));
    }
    if looped {
        result.push(result[0].clone());
    }
    Some(result)
}

/// A place on an outline: `at` is its position by length, the whole circle being 1. A place that is a vertex says which.
#[derive(Clone, Copy, Debug)]
struct Place {
    at: f64,
    edge: usize,
    s: f64,
    vertex: Option<usize>,
}

/// An outline run in a chosen sense, sampled evenly in each edge's parameter. Edges are numbered in that sense.
struct Traced<'a> {
    outline: &'a dyn Outline,
    reversed: bool,
    edges: usize,
    per_edge: usize,
    /// The samples, both ends included, and their positions by length.
    points: Vec<P3>,
    at: Vec<f64>,
    length: f64,
    /// The vertices where the direction turns; for an open outline without its ends.
    corners: Vec<usize>,
    /// Which edges are straight.
    straight: Vec<bool>,
    /// The middle from which the outline is looked at, the direction from which it runs counter-clockwise (zero if open), the
    /// mean distance from the middle, and whether it is a circle.
    middle: P3,
    normal: P3,
    radius: f64,
    round: bool,
}

impl<'a> Traced<'a> {
    fn new(outline: &'a dyn Outline, reversed: bool) -> Option<Traced<'a>> {
        let edges = outline.edges();
        if edges == 0 {
            return None;
        }
        // Multiples of 8 keep the samples of symmetric curves symmetric.
        let per_edge = (512 / edges / 8 * 8).clamp(8, 256);
        let mut result = Traced {
            outline,
            reversed,
            edges,
            per_edge,
            points: Vec::with_capacity(edges * per_edge + 1),
            at: Vec::with_capacity(edges * per_edge + 1),
            length: 0.0,
            corners: Vec::new(),
            straight: Vec::new(),
            middle: [0.0; 3],
            normal: [0.0; 3],
            radius: 0.0,
            round: false,
        };
        for k in 0..edges * per_edge {
            result.points.push(result.point(k / per_edge, (k % per_edge) as f64 / per_edge as f64));
        }
        result.points.push(result.point(edges - 1, 1.0));
        if !result.points.iter().flatten().all(|x| x.is_finite()) {
            return None;
        }
        let mut walked = vec![0.0];
        for pair in result.points.windows(2) {
            result.length += length(minus(pair[1], pair[0]));
            walked.push(result.length);
        }
        if result.length <= LINEAR || !result.length.is_finite() {
            return None;
        }
        let span = result.span();
        result.at = walked.iter().map(|w| w / result.length * span).collect();
        result.corners = result.find_corners();
        result.straight = result.points[..edges * per_edge + 1].windows(per_edge + 1).step_by(per_edge).map(is_straight).collect();
        if outline.closed() {
            result.look_from_inside()?;
        } else {
            result.middle = mean(&result.points);
        }
        Some(result)
    }

    fn closed(&self) -> bool {
        self.outline.closed()
    }

    fn span(&self) -> f64 {
        if self.closed() {
            1.0
        } else {
            OPEN_SPAN
        }
    }

    fn point(&self, edge: usize, s: f64) -> P3 {
        if self.reversed {
            self.outline.point(self.edges - 1 - edge, 1.0 - s)
        } else {
            self.outline.point(edge, s)
        }
    }

    fn point_at(&self, place: &Place) -> P3 {
        self.point(place.edge, place.s)
    }

    /// The vertices in order; an open outline's last end counts as one.
    fn vertices(&self) -> Vec<Place> {
        let mut result: Vec<Place> =
            (0..self.edges).map(|edge| Place { at: self.at[edge * self.per_edge], edge, s: 0.0, vertex: Some(edge) }).collect();
        if !self.closed() {
            result.push(Place { at: self.span(), edge: self.edges - 1, s: 1.0, vertex: Some(self.edges) });
        }
        result
    }

    /// The place at a position by length.
    fn locate(&self, at: f64) -> Place {
        let at = fraction(at).min(self.span());
        let k = self.at.partition_point(|a| *a <= at).clamp(1, self.at.len() - 1) - 1;
        let step = self.at[k + 1] - self.at[k];
        let share = if step > 0.0 { ((at - self.at[k]) / step).clamp(0.0, 1.0) } else { 0.0 };
        Place { at, edge: k / self.per_edge, s: ((k % self.per_edge) as f64 + share) / self.per_edge as f64, vertex: None }
    }

    /// The place at fraction s of an edge.
    fn place(&self, edge: usize, s: f64) -> Place {
        let steps = s * self.per_edge as f64;
        let k = (steps as usize).min(self.per_edge - 1);
        let (from, to) = (self.at[edge * self.per_edge + k], self.at[edge * self.per_edge + k + 1]);
        Place { at: from + (steps - k as f64) * (to - from), edge, s, vertex: None }
    }

    fn find_corners(&self) -> Vec<usize> {
        let is_short = |edge: usize| {
            let share = self.at[(edge + 1) * self.per_edge] - self.at[edge * self.per_edge];
            share / self.span() * self.length <= LINEAR
        };
        let turns = |vertex: &usize| {
            // Vertices joined by edges without length are one corner, counted at the first of them.
            let before = (*vertex + self.edges - 1) % self.edges;
            let ahead = (0..self.edges).map(|k| *vertex + k).take_while(|edge| self.closed() || *edge < self.edges);
            let Some(after) = ahead.map(|edge| edge % self.edges).find(|edge| !is_short(*edge)) else { return false };
            if is_short(before) {
                return false;
            }
            let arriving = minus(self.point(before, 1.0), self.point(before, 1.0 - END_STEP));
            let leaving = minus(self.point(after, END_STEP), self.point(after, 0.0));
            length(cross(arriving, leaving)).atan2(dot(arriving, leaving)) > CORNER
        };
        let first = if self.closed() { 0 } else { 1 };
        (first..self.edges).filter(turns).collect()
    }

    /// For a circle or an ellipse: axes that squeeze it to a circle, so that angles in them do not depend on its width and height.
    fn squeezed_axes(&self, axes: [P3; 2]) -> Option<[P3; 2]> {
        const SLACK: f64 = 1e-3;
        if !self.corners.is_empty() || self.straight.contains(&true) {
            return None;
        }
        // The form q₀ x² + q₁ x y + q₂ y² that is nearest to 1 at the samples, in the sense of least squares.
        let terms = |p: &P3| {
            let sight = times(minus(*p, self.middle), 1.0 / self.radius);
            let (x, y) = (dot(sight, axes[0]), dot(sight, axes[1]));
            [x * x, x * y, y * y]
        };
        let samples = &self.points[..self.points.len() - 1];
        let (mut columns, mut sum) = ([[0.0; 3]; 3], [0.0; 3]);
        for v in samples.iter().map(terms) {
            sum = plus(sum, v);
            for (column, share) in columns.iter_mut().zip(v) {
                *column = plus(*column, times(v, share));
            }
        }
        let minors = [cross(columns[1], columns[2]), cross(columns[2], columns[0]), cross(columns[0], columns[1])];
        let form = minors.map(|minor| dot(sum, minor) / dot(columns[0], minors[0]));
        let root = (form[0] * form[2] - 0.25 * form[1] * form[1]).sqrt();
        // Comparisons that also fail for numbers that are not finite.
        let is_ellipse = root > 0.0 && form[0] > 0.0 && samples.iter().all(|p| (dot(terms(p), form) - 1.0).abs() <= SLACK);
        // Up to a factor, the square root of the form's matrix M is M + √(det M).
        let mixed = |x: f64, y: f64| plus(times(axes[0], x), times(axes[1], y));
        is_ellipse.then(|| [mixed(form[0] + root, 0.5 * form[1]), mixed(0.5 * form[1], form[2] + root)])
    }

    /// Finds the normal and the middle of a closed outline.
    fn look_from_inside(&mut self) -> Option<()> {
        let samples = &self.points[..self.points.len() - 1];
        let area = vector_area(samples);
        if length(area) <= 1e-9 * self.length * self.length {
            return None;
        }
        self.normal = unit(area);
        if let Some((centre, radius)) = circle_through(samples, self.normal) {
            (self.middle, self.radius, self.round) = (centre, radius, true);
            return Some(());
        }
        let centroid = area_centroid(samples, self.normal);
        self.middle = if Bearings::new(samples, &self.at, centroid, plane_axes(self.normal)).is_some_and(|b| b.exact) {
            centroid
        } else {
            most_open_place(samples, self.normal)?
        };
        self.radius = samples.iter().map(|p| length(minus(*p, self.middle))).sum::<f64>() / samples.len() as f64;
        Some(())
    }

    fn bearings(&self, middle: P3, axes: [P3; 2]) -> Option<Bearings> {
        Bearings::new(&self.points[..self.points.len() - 1], &self.at, middle, axes)
    }

    /// The places with those that are not vertices moved, if need be, so that no edge between them is too short.
    fn spaced(&self, row: &[Place]) -> Option<Vec<Place>> {
        let least = self.span() * LEAST_EDGE.max(2.0 * LINEAR / self.length);
        let mut result = row.to_vec();
        for i in 0..row.len() {
            let Some(vertex) = row[i].vertex.filter(|v| *v < self.edges) else { continue };
            let between: Vec<usize> = (1..row.len()).map(|k| (i + k) % row.len()).take_while(|k| row[*k].vertex.is_none()).collect();
            if between.is_empty() {
                continue;
            }
            let start = row[i].at;
            let width = self.at[(vertex + 1) * self.per_edge] - start;
            if (between.len() + 1) as f64 * least > width * (1.0 + 1e-9) {
                return None;
            }
            // Offsets from the edge's start; a place just before it counts as just before, not as a round later.
            let given: Vec<f64> = between.iter().map(|k| half_turn(row[*k].at - start - 0.5 * width) + 0.5 * width).collect();
            let mut offsets = given.clone();
            if given.windows(2).any(|pair| pair[1] < pair[0] - least) {
                offsets = (1..=given.len()).map(|k| width * k as f64 / (given.len() + 1) as f64).collect();
            }
            for k in 0..offsets.len() {
                offsets[k] = offsets[k].max(if k == 0 { least } else { offsets[k - 1] + least });
            }
            for k in (0..offsets.len()).rev() {
                offsets[k] = offsets[k].min(if k + 1 == offsets.len() { width - least } else { offsets[k + 1] - least });
            }
            for (k, index) in between.iter().enumerate() {
                if offsets[k] != given[k] || row[*index].edge != vertex {
                    result[*index] = self.locate(start + offsets[k]);
                }
            }
        }
        Some(result)
    }

    /// The answer for this outline, given its places in order from the common start.
    fn matched(&self, row: &[Place]) -> Matched {
        let first_vertex = row.iter().position(|place| place.vertex == Some(0)).unwrap_or(0);
        let mut splits: Vec<(usize, f64)> = row.iter().filter(|place| place.vertex.is_none()).map(|place| (place.edge, place.s)).collect();
        if self.reversed {
            splits.iter_mut().for_each(|(edge, s)| (*edge, *s) = (self.edges - 1 - *edge, 1.0 - *s));
        }
        splits.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
        Matched { splits, reversed: self.reversed, start: (row.len() - first_vertex) % row.len() }
    }
}

/// Whether the samples of an edge lie on the line between its ends, but for a hundred-thousandth of its length.
fn is_straight(samples: &[P3]) -> bool {
    let whole = minus(samples[samples.len() - 1], samples[0]);
    let along = unit(whole);
    let slack = LINEAR.max(1e-5 * length(whole));
    samples.iter().map(|p| minus(*p, samples[0])).all(|v| length(minus(v, times(along, dot(v, along)))) <= slack)
}

/// The part of a position beyond whole rounds, in [0, 1).
fn fraction(x: f64) -> f64 {
    let rest = x - x.floor();
    if rest < 1.0 {
        rest
    } else {
        0.0
    }
}

/// A difference of positions taken the short way round, in [-1/2, 1/2).
fn half_turn(x: f64) -> f64 {
    fraction(x + 0.5) - 0.5
}

fn mean(points: &[P3]) -> P3 {
    times(points.iter().fold([0.0; 3], |sum, p| plus(sum, *p)), 1.0 / points.len() as f64)
}

/// Centroid of the area inside a closed polygon.
fn area_centroid(polygon: &[P3], normal: P3) -> P3 {
    let origin = polygon[0];
    let (mut sum, mut total) = ([0.0; 3], 0.0);
    for pair in polygon.windows(2) {
        let (p, q) = (minus(pair[0], origin), minus(pair[1], origin));
        let part = dot(cross(p, q), normal);
        sum = plus(sum, times(plus(p, q), part / 3.0));
        total += part;
    }
    plus(origin, times(sum, 1.0 / total))
}

/// Centre and radius, if the points lie on a circle square to `normal`.
fn circle_through(points: &[P3], normal: P3) -> Option<(P3, f64)> {
    let origin = points[0];
    let (p, q) = (minus(points[points.len() / 3], origin), minus(points[2 * points.len() / 3], origin));
    // The centre c, seen from the origin, has c·p = p·p/2 and c·q = q·q/2 and lies in their plane.
    let across = cross(p, q);
    let scale = 2.0 * dot(across, across);
    if scale <= 0.0 {
        return None;
    }
    let from_origin = times(cross(minus(times(q, dot(p, p)), times(p, dot(q, q))), across), 1.0 / scale);
    let centre = plus(origin, from_origin);
    let radius = length(from_origin);
    let slack = 1e-7 * radius;
    let on_it = |r: P3| (length(r) - radius).abs() <= slack && dot(r, normal).abs() <= slack;
    points.iter().all(|x| on_it(minus(*x, centre))).then_some((centre, radius))
}

/// For an outline that hides parts of itself from its centroid: of the middles of its chords, one from which it is seen turning
/// back the least. `None` if the outline does not go once round any of them.
fn most_open_place(samples: &[P3], normal: P3) -> Option<P3> {
    let coarse = |count: usize| -> Vec<P3> { (0..count).map(|k| samples[k * samples.len() / count]).collect() };
    let (ends, watched) = (coarse(24), coarse(samples.len().min(192)));
    let axes = plane_axes(normal);
    let mut best: Option<(f64, P3)> = None;
    for (i, p) in ends.iter().enumerate() {
        for q in &ends[i + 1..] {
            let place = times(plus(*p, *q), 0.5);
            let angles: Vec<f64> = watched.iter().map(|x| angle_seen(*x, place, axes)).collect();
            let (mut total, mut swept, mut largest) = (0.0, 0.0, 0.0f64);
            for (k, angle) in angles.iter().enumerate() {
                let step = TAU * half_turn((angles[(k + 1) % angles.len()] - angle) / TAU);
                total += step;
                swept += step.abs();
                largest = largest.max(step.abs());
            }
            // From a place on the outline itself, or next to it, the angle leaps as the outline passes.
            if (total - TAU).abs() < 1e-6 && largest < 0.5 * PI && best.map_or(true, |(least, _)| swept < least * (1.0 - 1e-9)) {
                best = Some((swept, place));
            }
        }
    }
    best.map(|(_, place)| place)
}

fn angle_seen(point: P3, from: P3, axes: [P3; 2]) -> f64 {
    let sight = minus(point, from);
    dot(sight, axes[1]).atan2(dot(sight, axes[0]))
}

/// The direction in which each point of a closed outline is seen from a middle, as an angle that grows all along the outline.
struct Bearings {
    middle: P3,
    axes: [P3; 2],
    /// One for each sample, growing by a full turn from first to last.
    angles: Vec<f64>,
    /// Whether these are the true angles; for an outline that turns back on itself they are evened out so as to grow.
    exact: bool,
}

impl Bearings {
    /// `None` if the outline does not go round the middle once.
    fn new(samples: &[P3], at: &[f64], middle: P3, axes: [P3; 2]) -> Option<Bearings> {
        let mut angles = Vec::with_capacity(samples.len() + 1);
        let mut angle = angle_seen(samples[0], middle, axes);
        angles.push(angle);
        for k in 1..=samples.len() {
            let seen = angle_seen(samples[k % samples.len()], middle, axes);
            angle += TAU * half_turn((seen - angle) / TAU);
            angles.push(angle);
        }
        if (angle - angles[0] - TAU).abs() > 1e-6 {
            return None;
        }
        let last = samples.len();
        angles[last] = angles[0] + TAU;
        let exact = angles.windows(2).all(|pair| pair[1] > pair[0]);
        if !exact {
            angles = evened_out(&angles, at);
        }
        Some(Bearings { middle, axes, angles, exact })
    }

    fn angle_of(&self, outline: &Traced, place: &Place) -> f64 {
        if self.exact {
            return angle_seen(outline.point_at(place), self.middle, self.axes);
        }
        let steps = place.s * outline.per_edge as f64;
        let k = (steps as usize).min(outline.per_edge - 1);
        let (from, to) = (self.angles[place.edge * outline.per_edge + k], self.angles[place.edge * outline.per_edge + k + 1]);
        from + (steps - k as f64) * (to - from)
    }

    fn place_at(&self, outline: &Traced, angle: f64) -> Place {
        let wanted = self.angles[0] + TAU * fraction((angle - self.angles[0]) / TAU);
        let k = self.angles.partition_point(|a| *a <= wanted).clamp(1, self.angles.len() - 1) - 1;
        let edge = k / outline.per_edge;
        let s_of = |steps: f64| ((k % outline.per_edge) as f64 + steps) / outline.per_edge as f64;
        if !self.exact {
            let step = self.angles[k + 1] - self.angles[k];
            return outline.place(edge, s_of(if step > 0.0 { (wanted - self.angles[k]) / step } else { 0.0 }));
        }
        let miss = |s: f64| TAU * half_turn((angle_seen(outline.point(edge, s), self.middle, self.axes) - wanted) / TAU);
        outline.place(edge, root(miss, s_of(0.0), s_of(1.0)))
    }
}

/// Where a function that grows from at most 0 at `low` to at least 0 at `high` vanishes.
fn root(value: impl Fn(f64) -> f64, mut low: f64, mut high: f64) -> f64 {
    const CLOSE: f64 = 1e-15;
    let (mut below, mut above) = (value(low), value(high));
    if below >= -CLOSE {
        return low;
    }
    if above <= CLOSE {
        return high;
    }
    for step in 0..120 {
        // Straight-line guesses, with a halving now and then so that both ends close in.
        let straight = low + (high - low) * (below / (below - above));
        let middle = 0.5 * (low + high);
        let guess = if step % 3 < 2 && low < straight && straight < high { straight } else { middle };
        let found = value(guess);
        if found.abs() <= CLOSE || high - low <= f64::EPSILON * high {
            return guess;
        }
        if found < 0.0 {
            (low, below) = (guess, found);
        } else {
            (high, above) = (guess, found);
        }
    }
    0.5 * (low + high)
}

/// Growing angles that follow the given ones: halfway between the highest so far and the lowest to come, with some of the length
/// walked mixed in so that stretches seen turning back get their share.
fn evened_out(angles: &[f64], at: &[f64]) -> Vec<f64> {
    const LENGTH_SHARE: f64 = 0.2;
    let last = angles.len() - 1;
    // The outline goes round and round: a round earlier all angles are a full turn less, a round later a full turn more.
    let mut highest = angles.iter().copied().fold(f64::MIN, f64::max) - TAU;
    let mut result: Vec<f64> = Vec::with_capacity(angles.len());
    for angle in angles {
        highest = highest.max(*angle);
        result.push(0.5 * highest);
    }
    let mut lowest = angles.iter().copied().fold(f64::MAX, f64::min) + TAU;
    for k in (0..=last).rev() {
        lowest = lowest.min(angles[k]);
        result[k] += 0.5 * lowest;
    }
    // The even walk is set off so that it runs ahead of the angles as much as behind.
    let lead: f64 = (0..last)
        .map(|k| (at[k + 1] - at[k]) * 0.5 * (result[k] - TAU * at[k] + result[k + 1] - TAU * at[k + 1]))
        .sum();
    for (angle, walked) in result.iter_mut().zip(at) {
        *angle = (1.0 - LENGTH_SHARE) * *angle + LENGTH_SHARE * (TAU * walked + lead);
    }
    result[last] = result[0] + TAU;
    result
}

/// A one-to-one map, keeping the order round, between the places of two neighbouring outlines.
enum Pairing {
    /// Matching positions by length, with even steps between them.
    Marks(Vec<f64>, Vec<f64>),
    /// Points seen in the same direction from the two middles.
    Facing(Bearings, Bearings),
}

impl Pairing {
    /// `None` if there is no such map.
    fn new(a: &Traced, b: &Traced) -> Option<Pairing> {
        let equal_corners = a.corners.len() == b.corners.len();
        if !a.closed() {
            if a.straight == b.straight && (!equal_corners || a.corners == b.corners) {
                let ends = |outline: &Traced| -> Vec<f64> { outline.vertices().iter().map(|vertex| vertex.at).collect() };
                return Some(Pairing::Marks(ends(a), ends(b)));
            }
            let marks = |outline: &Traced| -> Vec<f64> {
                let corners = outline.corners.iter().filter(|_| equal_corners).map(|v| outline.at[v * outline.per_edge]);
                std::iter::once(0.0).chain(corners).chain([OPEN_SPAN]).collect()
            };
            return Some(Pairing::Marks(marks(a), marks(b)));
        }
        let agreement = 1.0 + dot(a.normal, b.normal);
        if agreement < 1e-6 {
            return None;
        }
        // The second frame is the first one tilted from one plane to the other by the smallest turn.
        let a_axes = plane_axes(a.normal);
        let between = plus(a.normal, b.normal);
        let tilted = minus(a_axes[0], times(between, dot(a_axes[0], b.normal) / agreement));
        let b_x = unit(minus(tilted, times(b.normal, dot(tilted, b.normal))));
        let b_axes = [b_x, cross(b.normal, b_x)];
        let facing = |a_seen: [P3; 2], b_seen: [P3; 2]| -> Option<Pairing> {
            Some(Pairing::Facing(a.bearings(a.middle, a_seen)?, b.bearings(b.middle, b_seen)?))
        };
        if let (Some(a_squeezed), Some(b_squeezed)) = (a.squeezed_axes(a_axes), b.squeezed_axes(b_axes)) {
            // Two circles or ellipses. Their vertices correspond if they do so once both are squeezed to circles.
            let plain = facing(a_axes, b_axes)?;
            if !plain.joins_all(a, b) {
                if let Some(squeezed) = facing(a_squeezed, b_squeezed).filter(|pairing| pairing.joins_all(a, b)) {
                    return Some(squeezed);
                }
            }
            return Some(plain);
        }
        let marks = |outline: &Traced, vertices: &[usize], shift: usize| -> Vec<f64> {
            (0..vertices.len()).map(|k| outline.at[vertices[(k + shift) % vertices.len()] * outline.per_edge]).collect()
        };
        if let Some(shift) = edge_shift(a, b, a_axes, b_axes) {
            let all: Vec<usize> = (0..a.edges).collect();
            return Some(Pairing::Marks(marks(a, &all, 0), marks(b, &all, shift)));
        }
        if equal_corners && !a.corners.is_empty() {
            let shifts: Vec<usize> = (0..a.corners.len()).collect();
            let shift = best_shift(&Polygon::new(a, &a.corners, a_axes), &Polygon::new(b, &b.corners, b_axes), &shifts)?;
            return Some(Pairing::Marks(marks(a, &a.corners, 0), marks(b, &b.corners, shift)));
        }
        // The nearest point of a circle is the one seen from its centre, so a circle is matched from there if it is well inside.
        let under_centre = |circle: &Traced, other: &Traced| {
            let share = dot(minus(other.middle, circle.middle), other.normal) / dot(between, other.normal);
            plus(circle.middle, times(between, share))
        };
        if a.round != b.round {
            let (a_middle, b_middle) = if a.round { (a.middle, under_centre(a, b)) } else { (under_centre(b, a), b.middle) };
            let near = length(minus(a_middle, a.middle)) <= 0.5 * a.radius && length(minus(b_middle, b.middle)) <= 0.5 * b.radius;
            if let (true, Some(from_a), Some(from_b)) = (near, a.bearings(a_middle, a_axes), b.bearings(b_middle, b_axes)) {
                if from_a.exact && from_b.exact {
                    return Some(Pairing::Facing(from_a, from_b));
                }
            }
        }
        facing(a_axes, b_axes)
    }

    /// Whether two closed outlines have equally many vertices and each joins one of the other's.
    fn joins_all(&self, a: &Traced, b: &Traced) -> bool {
        if a.edges != b.edges {
            return false;
        }
        let (places, vertices) = (a.vertices(), b.vertices());
        let images: Vec<Place> = places.iter().map(|place| self.onto(a, b, place)).collect();
        let origins: Vec<Place> = vertices.iter().map(|vertex| self.back(a, b, vertex)).collect();
        joined_vertices(&places, &images, &vertices, &origins, true).iter().all(Option::is_some)
    }

    /// The place on `b` that belongs to a place on `a`.
    fn onto(&self, a: &Traced, b: &Traced, place: &Place) -> Place {
        match self {
            Pairing::Marks(from, to) => b.locate(between_marks(from, to, place.at)),
            Pairing::Facing(from, to) => to.place_at(b, from.angle_of(a, place)),
        }
    }

    /// The place on `a` that belongs to a place on `b`.
    fn back(&self, a: &Traced, b: &Traced, place: &Place) -> Place {
        match self {
            Pairing::Marks(to, from) => a.locate(between_marks(from, to, place.at)),
            Pairing::Facing(to, from) => to.place_at(a, from.angle_of(b, place)),
        }
    }
}

fn between_marks(from: &[f64], to: &[f64], at: f64) -> f64 {
    let passed = |k: &usize| fraction(at - from[*k]);
    let last = (0..from.len()).min_by(|i, j| passed(i).total_cmp(&passed(j))).unwrap_or(0);
    let next = (last + 1) % from.len();
    let width = |marks: &[f64]| if next == last { 1.0 } else { fraction(marks[next] - marks[last]) };
    let share = if width(from) > 0.0 { passed(&last) / width(from) } else { 0.0 };
    fraction(to[last] + share * width(to))
}

/// How many edges the second closed outline is ahead if the two have equally many that pair off in order round, straight with
/// straight and curved with curved; `None` if they do not, or only with the skin turned too far for sides to face each other.
fn edge_shift(a: &Traced, b: &Traced, a_axes: [P3; 2], b_axes: [P3; 2]) -> Option<usize> {
    /// Slots and the like, drawn long the one way and long the other, still go side to side.
    const SMOOTH_TURN: f64 = 100.0 * PI / 180.0;
    const TURN: f64 = 45.0 * PI / 180.0;
    let count = a.edges;
    if b.edges != count {
        return None;
    }
    let equal_corners = a.corners.len() == b.corners.len();
    // Corners are told apart from other vertices only where they can go to corners.
    let kinds = |outline: &Traced| -> Vec<(bool, bool)> {
        let mut kinds: Vec<(bool, bool)> = outline.straight.iter().map(|straight| (*straight, false)).collect();
        outline.corners.iter().filter(|_| equal_corners).for_each(|v| kinds[*v].1 = true);
        kinds
    };
    let (a_kinds, b_kinds) = (kinds(a), kinds(b));
    let shifts: Vec<usize> = (0..count).filter(|shift| (0..count).all(|k| a_kinds[k] == b_kinds[(k + shift) % count])).collect();
    let all: Vec<usize> = (0..count).collect();
    let (one, other) = (Polygon::new(a, &all, a_axes), Polygon::new(b, &all, b_axes));
    let shift = best_shift(&one, &other, &shifts)?;
    // The turn from one to the other on the whole: unlike proportions turn vertices both ways, which evens out.
    let (mut across, mut along) = (0.0f64, 0.0f64);
    for (k, p) in one.places.iter().enumerate() {
        let q = other.places[(k + shift) % count];
        let size = p[0].hypot(p[1]) * q[0].hypot(q[1]);
        if size > 0.0 {
            across += (p[0] * q[1] - p[1] * q[0]) / size;
            along += (p[0] * q[0] + p[1] * q[1]) / size;
        }
    }
    let is_smooth = a.corners.is_empty() && b.corners.is_empty() && a.straight.contains(&true);
    (across.atan2(along).abs() <= if is_smooth { SMOOTH_TURN } else { TURN }).then_some(shift)
}

/// Some vertices of a closed outline in its own plane, from its middle and in units of its size, and the directions from each to
/// the next.
struct Polygon {
    places: Vec<[f64; 2]>,
    sides: Vec<[f64; 2]>,
}

impl Polygon {
    fn new(outline: &Traced, vertices: &[usize], axes: [P3; 2]) -> Polygon {
        let points: Vec<P3> = vertices.iter().map(|v| outline.points[v * outline.per_edge]).collect();
        let flat = |v: P3| [dot(v, axes[0]), dot(v, axes[1])];
        let places = points.iter().map(|p| flat(times(minus(*p, outline.middle), 1.0 / outline.radius))).collect();
        let sides = (0..points.len()).map(|k| flat(unit(minus(points[(k + 1) % points.len()], points[k])))).collect();
        Polygon { places, sides }
    }
}

/// How many vertices the second polygon is ahead when the vertices and the sides between them lie most alike, out of the given
/// numbers. `None` if there are none.
fn best_shift(a: &Polygon, b: &Polygon, shifts: &[usize]) -> Option<usize> {
    let count = a.places.len();
    let square_gap = |p: [f64; 2], q: [f64; 2]| (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2);
    let unlikeness = |shift: usize| -> f64 {
        let one = |k: usize| square_gap(a.places[k], b.places[(k + shift) % count]) + square_gap(a.sides[k], b.sides[(k + shift) % count]);
        (0..count).map(one).sum()
    };
    let mut best = *shifts.first()?;
    let mut least = unlikeness(best);
    for &shift in &shifts[1..] {
        let found = unlikeness(shift);
        if found < least - 1e-9 * count as f64 {
            (best, least) = (shift, found);
        }
    }
    Some(best)
}

/// The next outline run in the sense that suits the one before, and the map between them.
fn least_twisted<'a>(before: &Traced, outline: &'a dyn Outline) -> Option<(Traced<'a>, Pairing)> {
    let as_given = Traced::new(outline, false)?;
    let sense = if before.closed() { same_way_round(before, &as_given) } else { None };
    if sense == Some(true) {
        let pairing = Pairing::new(before, &as_given)?;
        return Some((as_given, pairing));
    }
    let backwards = Traced::new(outline, true)?;
    let turned = Pairing::new(before, &backwards).map(|pairing| (backwards, pairing));
    if sense == Some(false) {
        return turned;
    }
    let straight = Pairing::new(before, &as_given).map(|pairing| (as_given, pairing));
    match (straight, turned) {
        (Some(straight), Some(turned)) => {
            let (one, other) = (twist(before, &straight.0, &straight.1), twist(before, &turned.0, &turned.1));
            let clearly_different = (one.0 - other.0).abs() > 1e-10 * (one.0 + other.0);
            let turn = if clearly_different { other.0 < one.0 } else { other.1 < one.1 * (1.0 - 1e-9) };
            Some(if turn { turned } else { straight })
        }
        (straight, turned) => straight.or(turned),
    }
}

/// Whether two closed outlines go round the same way for someone travelling from one to the other; `None` if their planes are
/// about square to each other. For planes tilted less, whichever tells more clearly decides: the way the travel pierces both
/// planes, or the angle between the planes.
fn same_way_round(a: &Traced, b: &Traced) -> Option<bool> {
    const SQUARE: f64 = 0.2;
    let agreement = dot(a.normal, b.normal);
    if agreement.abs() < SQUARE {
        return None;
    }
    let way = minus(b.middle, a.middle);
    let way = if length(way) > 1e-6 * (a.radius + b.radius) { unit(way) } else { [0.0; 3] };
    let (through_a, through_b) = (dot(way, a.normal), dot(way, b.normal));
    if through_a.abs().min(through_b.abs()) > agreement.abs() {
        Some(through_a * through_b > 0.0)
    } else {
        Some(agreement > 0.0)
    }
}

/// How far apart points that belong together are, in all: as they lie, and with the middles put together.
fn twist(a: &Traced, b: &Traced, pairing: &Pairing) -> (f64, f64) {
    const PLACES: usize = 32;
    let shift = minus(b.middle, a.middle);
    let mut sums = (0.0, 0.0);
    for k in 0..PLACES {
        let place = a.locate(a.span() * (k as f64 + 0.5) / PLACES as f64);
        let gap = minus(b.point_at(&pairing.onto(a, b, &place)), a.point_at(&place));
        sums.0 += length(gap);
        sums.1 += length(minus(gap, shift));
    }
    sums
}

/// The rows of places that belong together, one row for each outline, after the last of `traced` has joined the others. Every row
/// starts at the first outline's first vertex, and each vertex of each outline is in its row.
fn with_next_outline(traced: &[Traced], pairings: &[Pairing], rows: &[Vec<Place>]) -> Option<Vec<Vec<Place>>> {
    let newest = rows.len();
    let (before, next, pairing) = (&traced[newest - 1], &traced[newest], &pairings[newest - 1]);
    let vertices = next.vertices();
    let images: Vec<Place> = rows[newest - 1].iter().map(|place| pairing.onto(before, next, place)).collect();
    let origins: Vec<Place> = vertices.iter().map(|vertex| pairing.back(before, next, vertex)).collect();
    let partners = joined_vertices(&rows[newest - 1], &images, &vertices, &origins, next.closed());
    let slots = common_order(&images, &vertices, &partners)?;

    let mut newest_row = Vec::with_capacity(slots.len());
    for slot in &slots {
        newest_row.push(match *slot {
            Slot::Old(_, Some(vertex)) | Slot::New(vertex) => vertices[vertex],
            Slot::Old(old, None) => Place { vertex: None, ..images[old] },
        });
    }
    let mut result = vec![newest_row];
    for k in (0..newest).rev() {
        let later = &result[result.len() - 1];
        let mut row: Vec<Place> = Vec::with_capacity(slots.len());
        for (i, slot) in slots.iter().enumerate() {
            let place = match *slot {
                Slot::Old(old, _) => rows[k][old],
                Slot::New(_) => {
                    // The first slot is an old one, so there are old places on either side.
                    let ahead = (1..=slots.len()).find_map(|step| match slots[(i + step) % slots.len()] {
                        Slot::Old(old, _) => Some(rows[k][old]),
                        Slot::New(_) => None,
                    })?;
                    let wanted = pairings[k].back(&traced[k], &traced[k + 1], &later[i]);
                    let from = row[i - 1].at;
                    let whole_round = rows[k].len() == 1 && matches!(slots[i - 1], Slot::Old(..));
                    let width = if whole_round { 1.0 } else { fraction(ahead.at - from) };
                    let offset = fraction(wanted.at - from);
                    if offset > 0.0 && offset < width {
                        wanted
                    } else {
                        // Joining has moved a neighbour past it; it stays next to that neighbour.
                        let at_far_end = half_turn(wanted.at - ahead.at).abs() < half_turn(wanted.at - from).abs();
                        traced[k].locate(from + width * if at_far_end { 0.98 } else { 0.02 })
                    }
                }
            };
            row.push(place);
        }
        result.push(row);
    }
    result.reverse();
    Some(result)
}

/// One place in the common order: an old one, perhaps joined by a vertex of the newest outline, or a vertex of its own.
#[derive(Clone, Copy)]
enum Slot {
    Old(usize, Option<usize>),
    New(usize),
}

/// For each old place, the vertex of the newest outline it joins: the closest pairs first, each once, none crossing another.
fn joined_vertices(places: &[Place], images: &[Place], vertices: &[Place], origins: &[Place], closed: bool) -> Vec<Option<usize>> {
    let mut partners = vec![None; places.len()];
    let mut accepted: Vec<(usize, usize)> = Vec::new();
    let span = if closed { 1.0 } else { OPEN_SPAN };
    if !closed {
        accepted = vec![(0, 0), (places.len() - 1, vertices.len() - 1)];
    }
    let mut near: Vec<(f64, usize, usize)> = Vec::new();
    for (old, place) in places.iter().enumerate() {
        for (vertex, target) in vertices.iter().enumerate() {
            let there = half_turn(images[old].at - target.at).abs();
            if there < 2.0 * JOIN * span {
                let gap = 0.5 * (there + half_turn(place.at - origins[vertex].at).abs());
                if gap < JOIN * span {
                    near.push((gap, old, vertex));
                }
            }
        }
    }
    // Gaps that differ by rounding alone count as equal, and are then taken in order.
    near.sort_by_key(|(gap, old, vertex)| ((gap * 1e10).round() as u64, *old, *vertex));
    for (_, old, vertex) in near {
        let fits = |&(other, other_vertex): &(usize, usize)| {
            if other == old || other_vertex == vertex {
                return false;
            }
            let here = half_turn(images[old].at - images[other].at);
            let there = half_turn(vertices[vertex].at - vertices[other_vertex].at);
            here.abs() > 0.25 || is_ahead(here, old, other, places.len()) == is_ahead(there, vertex, other_vertex, vertices.len())
        };
        if accepted.iter().all(fits) {
            accepted.push((old, vertex));
        }
    }
    for (old, vertex) in accepted {
        partners[old] = Some(vertex);
    }
    partners
}

/// Whether one of two close places comes after the other; where they coincide their numbers tell.
fn is_ahead(gap: f64, index: usize, other: usize, count: usize) -> bool {
    if gap != 0.0 {
        gap > 0.0
    } else {
        (index + count - other) % count <= count / 2
    }
}

/// Old places and the vertices that joined none, in one order round, from the first old place on. `None` if the vertices cannot be
/// kept in order.
fn common_order(images: &[Place], vertices: &[Place], partners: &[Option<usize>]) -> Option<Vec<Slot>> {
    let first = partners.iter().position(Option::is_some).unwrap_or(0);
    let base = partners[first].map_or(images[first].at, |vertex| vertices[vertex].at);
    let distance = |vertex: usize| fraction(vertices[vertex].at - base);
    let nearest_ahead = (0..vertices.len()).min_by(|i, j| distance(*i).total_cmp(&distance(*j)))?;
    let first_vertex = partners[first].unwrap_or(nearest_ahead);
    let mut waiting = (0..vertices.len()).map(|k| (first_vertex + k) % vertices.len()).peekable();
    let is_joined: Vec<bool> = (0..vertices.len()).map(|vertex| partners.contains(&Some(vertex))).collect();

    let mut slots = Vec::with_capacity(images.len() + vertices.len());
    let mut reached = 0.0;
    for old in (0..images.len()).map(|k| (first + k) % images.len()) {
        if let Some(partner) = partners[old] {
            loop {
                let vertex = waiting.next()?;
                if vertex == partner {
                    break;
                }
                slots.push(Slot::New(vertex));
            }
            reached = distance(partner);
        } else {
            let offset = fraction(images[old].at - base);
            // A place that has come round to the base again lies behind everything.
            reached = if offset + 0.5 < reached { 1.0 } else { offset };
            while let Some(vertex) = waiting.next_if(|vertex| !is_joined[*vertex] && distance(*vertex) < reached) {
                slots.push(Slot::New(vertex));
            }
        }
        slots.push(Slot::Old(old, partners[old]));
    }
    for vertex in waiting {
        slots.push(Slot::New(vertex));
    }
    let start = slots.iter().position(|slot| matches!(slot, Slot::Old(0, _)))?;
    slots.rotate_left(start);
    Some(slots)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    /// A polygon, or an ellipse with vertices at given angles, in the plane of two axes through a centre.
    #[derive(Clone)]
    struct Shape {
        corners: Vec<[f64; 2]>,
        radii: Option<[f64; 2]>,
        closed: bool,
        frame: [P3; 3],
    }

    const FLAT: [P3; 3] = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];

    impl Outline for Shape {
        fn edges(&self) -> usize {
            self.corners.len() - if self.closed { 0 } else { 1 }
        }
        fn closed(&self) -> bool {
            self.closed
        }
        fn point(&self, edge: usize, s: f64) -> P3 {
            let (a, b) = (self.corners[edge], self.corners[(edge + 1) % self.corners.len()]);
            let flat = match self.radii {
                None => [a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])],
                Some(radii) => {
                    let end = if edge + 1 == self.corners.len() { b[0] + TAU } else { b[0] };
                    let (sin, cos) = (a[0] + s * (end - a[0])).sin_cos();
                    [radii[0] * cos, radii[1] * sin]
                }
            };
            plus(self.frame[0], plus(times(self.frame[1], flat[0]), times(self.frame[2], flat[1])))
        }
    }

    impl Shape {
        fn at(mut self, offset: P3) -> Shape {
            self.frame[0] = plus(self.frame[0], offset);
            self
        }
        fn drawn_backwards(mut self) -> Shape {
            assert!(self.radii.is_none());
            self.corners.reverse();
            self
        }
        fn starting_at(mut self, corner: usize) -> Shape {
            self.corners.rotate_left(corner);
            self
        }
        fn scaled(mut self, x: f64, y: f64) -> Shape {
            self.corners.iter_mut().for_each(|c| *c = [c[0] * x, c[1] * y]);
            self
        }
    }

    fn polygon(corners: &[[f64; 2]]) -> Shape {
        Shape { corners: corners.to_vec(), radii: None, closed: true, frame: FLAT }
    }

    fn regular(count: usize, turned: f64) -> Shape {
        let corner = |k: usize| {
            let (sin, cos) = (turned + TAU * k as f64 / count as f64).sin_cos();
            [cos, sin]
        };
        polygon(&(0..count).map(corner).collect::<Vec<_>>())
    }

    fn rectangle(x: f64, y: f64) -> Shape {
        polygon(&[[-x / 2.0, -y / 2.0], [x / 2.0, -y / 2.0], [x / 2.0, y / 2.0], [-x / 2.0, y / 2.0]])
    }

    fn ellipse(x: f64, y: f64, vertices: &[f64]) -> Shape {
        Shape { corners: vertices.iter().map(|a| [*a, 0.0]).collect(), radii: Some([x, y]), closed: true, frame: FLAT }
    }

    fn c_shape(arm: f64) -> Shape {
        polygon(&[[0.0, 0.0], [arm, 0.0], [arm, 1.0], [1.0, 1.0], [1.0, 3.0], [arm, 3.0], [arm, 4.0], [0.0, 4.0]])
    }

    const UP: P3 = [0.0, 0.0, 2.0];

    /// The vertices of an outline after matching, in the common order; for an open outline with its end.
    fn matched_vertices(outline: &dyn Outline, matched: &Matched) -> Vec<P3> {
        let mut places: Vec<(usize, f64)> = (0..outline.edges()).map(|edge| (edge, 0.0)).collect();
        places.extend(&matched.splits);
        places.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let mut points: Vec<P3> = places.iter().map(|(edge, s)| outline.point(*edge, *s)).collect();
        if !outline.closed() {
            points.push(outline.point(outline.edges() - 1, 1.0));
            if matched.reversed {
                points.reverse();
            }
            assert_eq!(matched.start, 0);
            return points;
        }
        if matched.reversed {
            points[1..].reverse();
        }
        points.rotate_left(matched.start);
        points
    }

    /// Checks what must hold of every answer; gives the vertices, by outline.
    fn checked(shapes: &[Shape], looped: bool) -> Vec<Vec<P3>> {
        let outlines: Vec<&dyn Outline> = shapes.iter().map(|shape| shape as &dyn Outline).collect();
        let result = correspond(&outlines, looped).expect("a matching");
        assert_eq!(result, correspond(&outlines, looped).unwrap());
        assert_eq!(result.len(), shapes.len());
        assert!(!result[0].reversed && result[0].start == 0);
        let edges = outlines[0].edges() + result[0].splits.len();
        for (outline, matched) in outlines.iter().zip(&result) {
            assert_eq!(outline.edges() + matched.splits.len(), edges);
            assert!(matched.start < edges);
            assert!(matched.splits.iter().all(|(edge, s)| *edge < outline.edges() && 0.0 < *s && *s < 1.0));
            assert!(matched.splits.windows(2).all(|pair| pair[0] < pair[1]));
        }
        if looped {
            assert_eq!(result[0], result[result.len() - 1]);
        }
        outlines.iter().zip(&result).map(|(outline, matched)| matched_vertices(*outline, matched)).collect()
    }

    /// Whether vertices that belong together lie in the same direction from the stack's z axis.
    fn assert_radial(vertices: &[Vec<P3>], tolerance: f64) {
        for (p, q) in vertices[0].iter().zip(&vertices[1]) {
            let turn = (p[0] * q[1] - p[1] * q[0]).atan2(p[0] * q[0] + p[1] * q[1]);
            assert!(turn.abs() <= tolerance, "{p:?} {q:?}");
        }
    }

    fn near(a: P3, b: P3) -> bool {
        length(minus(a, b)) < 1e-9
    }

    #[test]
    fn one_outline_is_left_alone_and_mixtures_are_refused() {
        let square = rectangle(1.0, 1.0);
        let untouched = Matched { splits: vec![], reversed: false, start: 0 };
        assert_eq!(correspond(&[&square], false), Some(vec![untouched.clone()]));
        assert_eq!(correspond(&[&square, &square], true), Some(vec![untouched.clone(), untouched]));
        let mut open = square.clone();
        open.closed = false;
        assert_eq!(correspond(&[&square, &open], false), None);
        assert_eq!(correspond(&[&square, &rectangle(1e-9, 1e-9)], false), None);
        assert_eq!(correspond(&[&square, &rectangle(f64::NAN, 1.0)], false), None);
    }

    #[test]
    fn polygons_go_to_circles_by_the_nearest_point() {
        for (shape, sides) in [(rectangle(1.0, 1.0), 4), (rectangle(0.5, 0.2), 4), (regular(6, 0.3), 6), (rectangle(3.0, 1.0), 4)] {
            for vertex in [0.0, 1.7, 3.0] {
                for tilt in [1.0, -1.0] {
                    let mut circle = ellipse(2.0, 2.0, &[vertex]).at(UP);
                    circle.frame[2][1] = tilt;
                    let vertices = checked(&[shape.clone(), circle.clone()], false);
                    assert_eq!(vertices[0].len(), sides + 1);
                    assert_radial(&vertices, 1e-12);
                    assert_radial(&checked(&[circle, shape.clone()], false), 1e-12);
                }
            }
        }
        // A vertex facing a corner, or almost, is matched with it.
        for off in [0.0, 1e-9, 1e-3, -0.02] {
            assert_eq!(checked(&[regular(6, 0.0), ellipse(2.0, 2.0, &[off]).at(UP)], false)[0].len(), 6);
        }
    }

    #[test]
    fn an_off_centre_polygon_still_goes_to_the_nearest_points() {
        let triangle = polygon(&[[-0.8, -1.0], [2.0, -1.0], [-0.8, 1.5]]);
        let vertices = checked(&[triangle, ellipse(3.0, 3.0, &[1.5]).at(UP)], false);
        assert_eq!(vertices[0].len(), 4);
        assert_radial(&vertices, 1e-12);
    }

    #[test]
    fn circles_give_cones_and_cylinders() {
        let circle = |radius: f64, vertex: f64| ellipse(radius, radius, &[vertex]);
        assert_eq!(checked(&[circle(1.0, 0.4), circle(2.0, 0.4).at(UP)], false)[0].len(), 1);
        for vertex in [0.5, 2.0, PI, 5.0] {
            let vertices = checked(&[circle(1.0, 0.0), circle(2.0, vertex).at(UP)], false);
            assert_eq!(vertices[0].len(), 2);
            assert_radial(&vertices, 1e-12);
        }
        // Moved aside, and to an ellipse.
        assert_eq!(checked(&[circle(1.0, 0.0), circle(1.0, 0.0).at([0.3, 0.1, 5.0])], false)[0].len(), 1);
        assert_eq!(checked(&[circle(1.0, 0.0), ellipse(3.0, 1.0, &[0.0]).at(UP)], false)[0].len(), 1);
        let vertices = checked(&[circle(1.0, 0.0), ellipse(3.0, 1.0, &[FRAC_PI_2]).at(UP)], false);
        assert_eq!(vertices[0].len(), 2);
        assert_radial(&vertices, 1e-9);
    }

    #[test]
    fn equal_corners_are_not_split() {
        let pairs = [
            (rectangle(1.0, 1.0), rectangle(7.0, 0.3)),
            (rectangle(9.0, 1.0), rectangle(1.0, 9.0)),
            (c_shape(3.0), c_shape(3.0).at([4.0, -7.0, 0.0])),
            (c_shape(3.0), c_shape(9.0)),
            (c_shape(1.5), c_shape(6.0).scaled(0.4, 0.4)),
        ];
        for (a, b) in pairs {
            let count = a.corners.len();
            for start in 0..count {
                for backwards in [false, true] {
                    let mut other = b.clone().at(UP).starting_at(start);
                    if backwards {
                        other = other.drawn_backwards();
                    }
                    let vertices = checked(&[a.clone(), other], false);
                    let expected: Vec<P3> = (0..count).map(|k| b.clone().at(UP).point(k, 0.0)).collect();
                    assert_eq!(vertices[1].len(), count);
                    assert!(vertices[1].iter().zip(&expected).all(|(p, q)| near(*p, *q)), "{:?}", vertices[1]);
                }
            }
        }
    }

    #[test]
    fn turned_regular_polygons_go_corner_to_corner() {
        for count in [3, 4, 6, 9, 40, 90] {
            for share in [-0.49, -0.2, 0.0, 0.3, 0.49] {
                let turned = share * TAU / count as f64;
                let vertices = checked(&[regular(count, 0.2), regular(count, 0.2 + turned).starting_at(2).at(UP)], false);
                assert_eq!(vertices[0].len(), count);
                assert_radial(&vertices, turned.abs() + 1e-12);
            }
        }
    }

    #[test]
    fn an_extra_vertex_on_a_side_keeps_the_strips_flat() {
        let more = polygon(&[[-1.0, -1.0], [0.4, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]).at(UP);
        let vertices = checked(&[rectangle(1.0, 1.0), more], false);
        assert_eq!(vertices[0].len(), 5);
        assert_radial(&vertices, 1e-12);
    }

    #[test]
    fn unlike_corners_and_non_convex_shapes_are_matched() {
        let star = polygon(&(0..10).map(|k| {
            let (sin, cos) = (k as f64 * PI / 5.0).sin_cos();
            if k % 2 == 0 { [cos, sin] } else { [0.4 * cos, 0.4 * sin] }
        }).collect::<Vec<_>>());
        let vertices = checked(&[star, ellipse(2.0, 2.0, &[0.3]).at(UP)], false);
        assert_eq!(vertices[0].len(), 11);
        assert_radial(&vertices, 1e-12);
        assert_radial(&checked(&[rectangle(1.0, 1.0), regular(6, 0.0).at(UP)], false), 1e-12);
        let vertices = checked(&[c_shape(4.0), ellipse(3.0, 3.0, &[0.0]).at([2.0, 2.0, 5.0])], false);
        assert!((8..=9).contains(&vertices[0].len()));
        assert!((8..=12).contains(&checked(&[rectangle(4.0, 4.0), c_shape(4.0).at(UP)], false)[0].len()));
    }

    #[test]
    fn three_outlines_share_their_vertices() {
        let circle = ellipse(1.0, 1.0, &[0.0]).at(UP);
        let vertices = checked(&[rectangle(1.0, 1.0), circle.clone(), rectangle(2.0, 2.0).at([0.0, 0.0, 4.0])], false);
        assert_eq!(vertices[0].len(), 5);
        assert_radial(&vertices, 1e-12);
        assert_radial(&vertices[1..], 1e-12);
        let vertices = checked(&[circle, rectangle(1.0, 1.0).at([0.0, 0.0, 4.0]), regular(3, 0.5).at([0.0, 0.0, 6.0])], false);
        assert_eq!(vertices[0].len(), 8);
        assert_radial(&vertices, 1e-12);
        assert_radial(&vertices[1..], 1e-12);
    }

    #[test]
    fn all_run_the_same_way_seen_along_the_stack() {
        // Sections of a quarter bend in two steps, and in one; the second is drawn either way.
        let section = |angle: f64, sign: f64| {
            let (sin, cos) = angle.sin_cos();
            let mut shape = rectangle(1.0, 0.6);
            shape.frame = [[5.0 * cos, 5.0 * sin, 0.0], [cos, sin, 0.0], [0.0, 0.0, sign]];
            shape
        };
        for angle in [0.3, 0.8, FRAC_PI_2, 1.9] {
            for sign in [1.0, -1.0] {
                let vertices = checked(&[section(0.0, 1.0), section(angle, sign)], false);
                assert_eq!(vertices[0].len(), 4);
                for (p, q) in vertices[0].iter().zip(&vertices[1]) {
                    assert!((p[0].hypot(p[1]) - q[0].hypot(q[1])).abs() < 1e-9 && (p[2] - q[2]).abs() < 1e-9, "{angle} {sign}");
                }
            }
        }
        // In one plane, one inside the other.
        let vertices = checked(&[rectangle(1.0, 1.0), rectangle(3.0, 3.0).drawn_backwards()], false);
        assert_radial(&vertices, 1e-12);
    }

    #[test]
    fn a_ring_ends_as_it_began() {
        let section = |k: usize| {
            let (sin, cos) = (TAU * k as f64 / 6.0).sin_cos();
            let mut shape = if k % 2 == 0 { rectangle(1.0, 1.0) } else { ellipse(0.7, 0.7, &[1.0]) };
            shape.frame = [[5.0 * cos, 5.0 * sin, 0.0], [cos, sin, 0.0], [0.0, 0.0, 1.0]];
            shape
        };
        let ring: Vec<Shape> = [0, 1, 2, 3, 4, 5, 0].into_iter().map(section).collect();
        assert_eq!(checked(&ring, true)[0].len(), 5);
    }

    #[test]
    fn open_outlines_go_end_to_end() {
        let bent = |height: f64| {
            let mut shape = polygon(&[[0.0, 0.0], [2.0, 0.0], [3.0, height]]);
            shape.closed = false;
            shape
        };
        for other in [bent(4.0).at(UP), bent(4.0).drawn_backwards().at(UP)] {
            let vertices = checked(&[bent(1.0), other], false);
            assert_eq!(vertices[0].len(), 3);
            assert!(near(vertices[1][0], UP) && near(vertices[1][2], [3.0, 4.0, 2.0]));
        }
        let mut straight = polygon(&[[3.0, 0.0], [0.0, 0.0]]).at([0.0, 0.0, 3.0]);
        straight.closed = false;
        let vertices = checked(&[bent(1.0), straight], false);
        assert_eq!(vertices[0].len(), 3);
        assert!(near(vertices[1][0], [0.0, 0.0, 3.0]));
    }

    #[test]
    fn place_and_unit_of_length_do_not_matter() {
        let shapes = |scale: f64, moved: bool| {
            let mut pair = [regular(5, 0.2), ellipse(2.0, 1.5, &[1.0]).at(UP)];
            for shape in &mut pair {
                for v in &mut shape.frame {
                    if moved {
                        let (sin, cos) = 1.2f64.sin_cos();
                        *v = [cos * v[0] - sin * v[2], v[1], sin * v[0] + cos * v[2]];
                    }
                    *v = times(*v, scale);
                }
                if moved {
                    shape.frame[0] = plus(shape.frame[0], times([30.0, -10.0, 4.0], scale));
                }
            }
            let outlines: [&dyn Outline; 2] = [&pair[0], &pair[1]];
            correspond(&outlines, false).unwrap()
        };
        let plain = shapes(1.0, false);
        for (scale, moved) in [(1000.0, false), (0.01, true), (1.0, true)] {
            for (a, b) in plain.iter().zip(shapes(scale, moved)) {
                assert_eq!((a.start, a.reversed, a.splits.len()), (b.start, b.reversed, b.splits.len()));
                assert!(a.splits.iter().zip(&b.splits).all(|(p, q)| p.0 == q.0 && (p.1 - q.1).abs() < 1e-9));
            }
        }
    }

    /// A rectangle with rounded corners: a side, an arc, a side and so on, counter-clockwise from the lower left.
    struct Rounded {
        size: [f64; 2],
        rounding: f64,
        height: f64,
    }

    impl Outline for Rounded {
        fn edges(&self) -> usize {
            8
        }
        fn closed(&self) -> bool {
            true
        }
        fn point(&self, edge: usize, s: f64) -> P3 {
            let [x, y] = self.size.map(|size| size / 2.0 - self.rounding);
            let centres = [[x, -y], [x, y], [-x, y], [-x, -y]];
            let (corner, on_arc) = (edge / 2, edge % 2 == 1);
            let (from, to) = (centres[(corner + 3) % 4], centres[corner]);
            let along = if on_arc { 1.0 } else { s };
            let (sin, cos) = (FRAC_PI_2 * (corner as f64 - 1.0 + if on_arc { s } else { 0.0 })).sin_cos();
            let place = |k: usize, outward: f64| from[k] + along * (to[k] - from[k]) + self.rounding * outward;
            [place(0, cos), place(1, sin), self.height]
        }
    }

    #[test]
    fn rounded_rectangles_are_matched() {
        let rounded = Rounded { size: [4.0, 2.0], rounding: 0.5, height: 2.0 };
        // Each corner of a plain rectangle faces a place on an arc, whose ends are plainly apart from it.
        let plain = rectangle(4.0, 2.0);
        let result = correspond(&[&plain, &rounded], false).expect("a matching");
        let vertices = [matched_vertices(&plain, &result[0]), matched_vertices(&rounded, &result[1])];
        assert_eq!((vertices[0].len(), vertices[1].len()), (12, 12));
        assert_radial(&vertices, 1e-9);
        // Another rounded one goes side to side, whatever its proportions.
        for size in [[8.0, 4.0], [3.0, 5.0], [1.0, 20.0], [30.0, 1.0]] {
            for rounding in [0.05, 0.2, 0.45] {
                assert_edge_to_edge(&rounded, &Rounded { size, rounding, height: 5.0 });
            }
        }
    }

    /// Checks that two outlines drawn alike are not split, and that each edge goes to the one of the same number.
    fn assert_edge_to_edge(a: &dyn Outline, b: &dyn Outline) {
        let untouched = Matched { splits: vec![], reversed: false, start: 0 };
        assert_eq!(correspond(&[a, b], false), Some(vec![untouched.clone(), untouched]));
    }

    /// Straight lines and arcs through given points, each edge turning by its angle.
    struct Arcs {
        points: Vec<[f64; 2]>,
        turns: Vec<f64>,
        height: f64,
        closed: bool,
    }

    impl Outline for Arcs {
        fn edges(&self) -> usize {
            self.turns.len()
        }
        fn closed(&self) -> bool {
            self.closed
        }
        fn point(&self, edge: usize, s: f64) -> P3 {
            let (p, q, turn) = (self.points[edge], self.points[(edge + 1) % self.points.len()], self.turns[edge]);
            let (x, y) = (q[0] - p[0], q[1] - p[1]);
            if turn == 0.0 {
                return [p[0] + s * x, p[1] + s * y, self.height];
            }
            // The centre lies to the left of the chord's middle.
            let left = 0.5 / (0.5 * turn).tan();
            let centre = [p[0] + 0.5 * x - left * y, p[1] + 0.5 * y + left * x];
            let (sin, cos) = (s * turn).sin_cos();
            let arm = [p[0] - centre[0], p[1] - centre[1]];
            [centre[0] + cos * arm[0] - sin * arm[1], centre[1] + sin * arm[0] + cos * arm[1], self.height]
        }
    }

    #[test]
    fn sides_go_to_sides_and_roundings_to_roundings() {
        let slot = |x: f64, r: f64, height: f64| Arcs {
            points: vec![[-x, -r], [x, -r], [x, r], [-x, r]],
            turns: vec![0.0, PI, 0.0, PI],
            height,
            closed: true,
        };
        for (x, r) in [(2.0, 1.0), (5.0, 0.3), (0.2, 1.5)] {
            assert_edge_to_edge(&slot(2.0, 0.5, 0.0), &slot(x, r, 3.0));
        }
        // A rectangle with its two upper corners rounded, and one further out all round; open, the same without its bottom.
        let half_rounded = |x: f64, y: f64, r: f64, height: f64, closed: bool| {
            let mut points = vec![[x, -y], [x, y - r], [x - r, y], [r - x, y], [-x, y - r], [-x, -y]];
            let mut turns = vec![0.0, FRAC_PI_2, 0.0, FRAC_PI_2, 0.0];
            if closed {
                turns.push(0.0);
            } else {
                points.iter_mut().for_each(|p| p[0] += 1.0);
            }
            Arcs { points, turns, height, closed }
        };
        for closed in [true, false] {
            for (x, y, r) in [(3.5, 2.5, 1.0), (2.5, 1.5, 0.0001), (3.0, 9.0, 0.5), (9.0, 1.0, 0.9)] {
                assert_edge_to_edge(&half_rounded(3.0, 2.0, 0.5, 0.0, closed), &half_rounded(x, y, r, 2.0, closed));
            }
        }
    }

    #[test]
    fn circles_and_ellipses_that_start_alike_are_not_split() {
        // The three outlines of CadQuery's test: moved aside in the same plane, then tilted by 15 degrees.
        let tilt = 15.0 * PI / 180.0;
        let mut tilted = ellipse(1.0, 1.0, &[0.0]).at([0.0, 0.0, 4.0]);
        tilted.frame[2] = [0.0, tilt.cos(), tilt.sin()];
        let shapes = [ellipse(1.0, 1.0, &[0.0]), ellipse(1.5, 1.0, &[0.0]).at([0.0, 1.0, 0.0]), tilted.clone()];
        assert_eq!(checked(&shapes, false)[0].len(), 1);
        for start in [0.0, 0.6, FRAC_PI_2, 2.5, 4.0] {
            let turned = |x: f64, y: f64| ellipse(x, y, &[start]);
            let mut leaning = turned(1.0, 1.0).at([0.0, 0.0, 4.0]);
            leaning.frame = tilted.frame;
            let wide = turned(3.0, 1.0).at([0.7, -0.4, 2.0]);
            assert_eq!(checked(&[turned(1.0, 1.0), wide, leaning, turned(0.5, 2.0).at([0.0, 0.0, 7.0])], false)[0].len(), 1);
        }
        // Clearly apart they are split as before.
        assert_eq!(checked(&[ellipse(1.0, 1.0, &[0.0]), ellipse(1.5, 1.0, &[0.6]).at([0.0, 1.0, 2.0])], false)[0].len(), 2);
        let quarters = |first: f64| [0.0, 1.0, 2.0, 3.0].map(|k| first + k * FRAC_PI_2);
        assert_eq!(checked(&[ellipse(1.0, 1.0, &quarters(0.0)), ellipse(2.0, 2.0, &quarters(0.7)).at(UP)], false)[0].len(), 8);
        assert_eq!(checked(&[ellipse(1.0, 1.0, &quarters(0.7)), ellipse(3.0, 1.0, &quarters(0.7)).at(UP)], false)[0].len(), 4);
    }

    #[test]
    fn ten_outlines_of_ten_edges_take_well_under_a_second() {
        let vertices: Vec<f64> = (0..10).map(|k| 0.3 + TAU * k as f64 / 10.0).collect();
        let shape = |k: usize| if k % 2 == 0 { regular(10, 0.0) } else { ellipse(1.0, 1.0, &vertices) };
        let shapes: Vec<Shape> = (0..10).map(|k| shape(k).at([0.0, 0.0, k as f64])).collect();
        let outlines: Vec<&dyn Outline> = shapes.iter().map(|shape| shape as &dyn Outline).collect();
        let started = std::time::Instant::now();
        let result = correspond(&outlines, false).expect("a matching");
        let taken = started.elapsed().as_millis();
        assert_eq!(result[0].splits.len(), 10);
        // A build without optimisation is allowed ten times as long.
        assert!(taken < if cfg!(debug_assertions) { 1000 } else { 100 }, "{taken} ms");
    }

    #[test]
    fn splits_leave_no_tiny_edges() {
        // The circle has two vertices so close together that only one can join the corner they face.
        let circle = ellipse(2.0, 2.0, &[-0.001, 0.001, 2.0]).at(UP);
        let vertices = checked(&[regular(6, 0.0), circle], false);
        for (k, p) in vertices[0].iter().enumerate() {
            let next = vertices[0][(k + 1) % vertices[0].len()];
            assert!(length(minus(next, *p)) > 0.9 * LEAST_EDGE * 6.0);
        }
    }
}
