//! What cards 4 and 5 need to know of a profile: its centre, its shape, and its point nearest to another.

use crate::pieces::set37::search::lowest;
use crate::pieces::set37::vector::{add, cross, distance, dot, finite, length, scale, sub, unit};
use crate::pieces::set37::{LINEAR, P3};

/// A profile's edges: point at t, and the range of t. Its vertices (all it has, for a profile that is a single point).
pub struct Profile<'a> {
    pub edges: &'a [(&'a dyn Fn(f64) -> P3, (f64, f64))],
    pub vertices: &'a [P3],
}

/// How far a profile extends, to the errors of drawings.
pub(crate) enum Shape {
    Dot,
    /// Along a unit direction.
    Straight(P3),
    /// Square to a unit normal.
    Flat(P3),
    Spatial,
}

/// Points of an edge in the order of its parameter, close enough together to show its course; or a vertex.
struct Trace {
    edge: Option<usize>,
    points: Vec<(f64, P3)>,
}

pub(crate) struct Outline {
    traces: Vec<Trace>,
    /// The centre of mass of the edges by their length, or the mean of the vertices.
    pub(crate) centre: P3,
    /// Largest distance from the centre.
    pub(crate) radius: f64,
}

impl Outline {
    /// None for a profile without any point.
    pub(crate) fn new(profile: &Profile) -> Option<Outline> {
        let mut traces = Vec::new();
        let mut mass = 0.0;
        let mut moment = [0.0; 3];
        let mut base = None;
        for (index, &(edge, (from, to))) in profile.edges.iter().enumerate() {
            let Some(walk) = Walk::along(edge, from, to) else {
                continue;
            };
            let base = *base.get_or_insert(walk.origin);
            mass += walk.length;
            moment = add(moment, add(walk.moment, scale(sub(walk.origin, base), walk.length)));
            traces.push(Trace { edge: Some(index), points: walk.points });
        }
        if traces.is_empty() {
            traces.extend(profile.vertices.iter().filter(|v| finite(**v)).map(|&v| Trace { edge: None, points: vec![(0.0, v)] }));
        }
        let first = traces.first()?.points[0].1;
        let centre = if mass > 0.0 {
            add(base?, scale(moment, 1.0 / mass))
        } else {
            let sum = traces.iter().fold([0.0; 3], |sum, t| add(sum, sub(t.points[0].1, first)));
            add(first, scale(sum, 1.0 / traces.len() as f64))
        };
        let mut outline = Outline { traces, centre, radius: 0.0 };
        outline.radius = outline.points().map(|p| distance(p, centre)).fold(0.0, f64::max);
        Some(outline)
    }

    fn points(&self) -> impl Iterator<Item = P3> + '_ {
        self.traces.iter().flat_map(|t| t.points.iter().map(|&(_, p)| p))
    }

    fn farthest_from(&self, from: P3) -> P3 {
        self.points().fold((from, 0.0), |best, p| if distance(p, from) > best.1 { (p, distance(p, from)) } else { best }).0
    }

    pub(crate) fn shape(&self) -> Shape {
        let tolerance = (5.0 * LINEAR).max(1e-5 * self.radius);
        if self.radius <= 5.0 * LINEAR {
            return Shape::Dot;
        }
        let one_end = self.farthest_from(self.centre);
        let Some(along) = unit(sub(self.farthest_from(one_end), one_end)) else {
            return Shape::Dot;
        };
        if self.points().all(|p| length(cross(sub(p, one_end), along)) <= tolerance) {
            return Shape::Straight(along);
        }
        match self.normal() {
            Some(normal) if self.points().all(|p| dot(sub(p, self.centre), normal).abs() <= tolerance) => Shape::Flat(normal),
            _ => Shape::Spatial,
        }
    }

    /// Normal of the plane that fits best, exact for an outline that lies in one. The first of its coordinates that is
    /// not small is positive.
    fn normal(&self) -> Option<P3> {
        // Second moments about the centre, for a radius of 1. The adjugate of such a matrix of rank two is a multiple of
        // normal ⊗ normal, and its rows are the cross products of the matrix's rows.
        let mut rows = [[0.0; 3]; 3];
        let mut gather = |p: P3, weight: f64| {
            let q = scale(sub(p, self.centre), 1.0 / self.radius);
            for (row, &c) in rows.iter_mut().zip(&q) {
                *row = add(*row, scale(q, c * weight));
            }
        };
        for trace in &self.traces {
            if trace.edge.is_none() {
                gather(trace.points[0].1, 1.0);
            }
            for pair in trace.points.windows(2) {
                let (p, q) = (pair[0].1, pair[1].1);
                gather(scale(add(p, q), 0.5), distance(p, q) / self.radius);
            }
        }
        let candidates = [cross(rows[1], rows[2]), cross(rows[2], rows[0]), cross(rows[0], rows[1])];
        let longest = candidates.into_iter().fold([0.0; 3], |best, c| if length(c) > length(best) { c } else { best });
        let normal = unit(longest)?;
        let leading = normal.into_iter().find(|c| c.abs() > 0.5)?;
        Some(scale(normal, leading.signum()))
    }

    /// The point of the profile nearest to `at`, if it is nearer than `within`, and its distance.
    pub(crate) fn nearest(&self, profile: &Profile, at: P3, within: f64) -> Option<(P3, f64)> {
        let mut best: Option<(P3, f64)> = None;
        let mut bound = within;
        for p in self.points() {
            let d = distance(p, at);
            if d < bound {
                (best, bound) = (Some((p, d)), d);
            }
        }
        for trace in &self.traces {
            let Some(index) = trace.edge else {
                continue;
            };
            let edge = profile.edges[index].0;
            let points = &trace.points;
            for (i, &(_, p)) in points.iter().enumerate() {
                let (before, after) = (points[i.max(1) - 1], points[(i + 1).min(points.len() - 1)]);
                let d = distance(p, at);
                let gap = distance(p, before.1).max(distance(p, after.1));
                if d > distance(before.1, at) || d > distance(after.1, at) || d - 1.1 * gap >= bound {
                    continue;
                }
                let (t, d) = lowest(&|t| distance(edge(t), at), before.0, after.0);
                if d < bound {
                    (best, bound) = (Some((edge(t), d)), d);
                }
            }
        }
        best
    }
}

/// An edge walked from end to end: its length, and its first moment about its origin.
struct Walk<'a> {
    edge: &'a dyn Fn(f64) -> P3,
    origin: P3,
    size: f64,
    points: Vec<(f64, P3)>,
    length: f64,
    moment: P3,
}

/// Four steps of equal parameter.
type Five = [(f64, P3); 5];

impl<'a> Walk<'a> {
    fn along(edge: &'a dyn Fn(f64) -> P3, from: f64, to: f64) -> Option<Walk<'a>> {
        if !from.is_finite() || !(to - from).is_finite() {
            return None;
        }
        // Uneven parts, so that a periodic edge does not show the same place each time.
        let stops = [0.0, 0.23, 0.5, 0.78, 1.0].map(|x| if x == 1.0 { to } else { from + (to - from) * x });
        let mut parts: Vec<Five> = Vec::new();
        for pair in stops.windows(2) {
            parts.push(std::array::from_fn(|i| {
                let t = if i == 4 { pair[1] } else { pair[0] + (pair[1] - pair[0]) * i as f64 / 4.0 };
                (t, edge(t))
            }));
        }
        let origin = parts.iter().flatten().map(|&(_, p)| p).find(|&p| finite(p))?;
        let size = parts.iter().flatten().map(|&(_, p)| distance(p, origin)).fold(0.0, f64::max);
        let mut walk = Walk { edge, origin, size, points: Vec::new(), length: 0.0, moment: [0.0; 3] };
        for part in &parts {
            walk.part(part, 40);
        }
        let end = parts[3][4];
        if finite(end.1) {
            walk.points.push(end);
        }
        if walk.points.is_empty() {
            walk.points.push((from, origin));
        }
        Some(walk)
    }

    /// Adds a part, divided until chords tell its length and moment. Parts that are not finite are left out.
    fn part(&mut self, five: &Five, depth: u32) {
        const MOST_POINTS: usize = 20_000;
        if !five.iter().all(|&(_, p)| finite(p)) {
            return;
        }
        // Length and moment of the chords that skip `stride − 1` points. Their errors are series in stride², whose
        // first two terms are eliminated.
        let chords = |stride: usize| {
            let mut sum = [0.0; 4];
            for i in (0..4).step_by(stride) {
                let (p, q) = (sub(five[i].1, self.origin), sub(five[i + stride].1, self.origin));
                let chord = distance(p, q);
                let middle = scale(add(p, q), 0.5);
                for (total, value) in sum.iter_mut().zip([1.0, middle[0], middle[1], middle[2]]) {
                    *total += chord * value;
                }
            }
            sum
        };
        let (one, two, four) = (chords(4), chords(2), chords(1));
        let coarse: [f64; 4] = std::array::from_fn(|i| (4.0 * two[i] - one[i]) / 3.0);
        let fine: [f64; 4] = std::array::from_fn(|i| (4.0 * four[i] - two[i]) / 3.0);
        let finest: [f64; 4] = std::array::from_fn(|i| (16.0 * fine[i] - coarse[i]) / 15.0);

        // The points halfway between the five.
        let between: [(f64, P3); 4] = std::array::from_fn(|i| {
            let t = 0.5 * (five[i].0 + five[i + 1].0);
            (t, (self.edge)(t))
        });
        // A sum of the five points, counted from either end.
        let blend = |weights: [f64; 5], from_end: bool| {
            (0..5).fold([0.0; 3], |sum, i| {
                let p = five[if from_end { 4 - i } else { i }].1;
                add(sum, scale(sub(p, self.origin), weights[i]))
            })
        };

        let allowed = 1e-10 * self.size + 64.0 * f64::EPSILON * length(five[0].1);
        let agreed = (0..4).all(|i| (fine[i] - coarse[i]).abs() <= allowed * if i == 0 { 1.0 } else { self.size });
        // Beyond a kink just after one of the five points, all chords miss the same length and agree. But the points halfway
        // are then off the polynomial of degree 4 through the five, by about as much as is missed.
        const FIRST_GAP: [f64; 5] = [35.0 / 128.0, 140.0 / 128.0, -70.0 / 128.0, 28.0 / 128.0, -5.0 / 128.0];
        const SECOND_GAP: [f64; 5] = [-5.0 / 128.0, 60.0 / 128.0, 90.0 / 128.0, -20.0 / 128.0, 3.0 / 128.0];
        let smooth = [(FIRST_GAP, false), (SECOND_GAP, false), (SECOND_GAP, true), (FIRST_GAP, true)]
            .into_iter()
            .zip(&between)
            .all(|((weights, from_end), &(_, p))| distance(blend(weights, from_end), sub(p, self.origin)) <= allowed);
        // At a cusp the points are smooth but the length is not. The derivatives of that polynomial at the two ends, each
        // taken into the part, point against each other where the edge runs on, and alike where it turns back.
        const INWARDS: [f64; 5] = [-25.0, 48.0, -36.0, 16.0, -3.0];
        let onwards = dot(blend(INWARDS, false), blend(INWARDS, true)) <= 0.0 || four[0] <= allowed;

        if (agreed && smooth && onwards) || depth == 0 || self.points.len() > MOST_POINTS {
            self.points.extend_from_slice(&five[..4]);
            self.length += finest[0].max(0.0);
            self.moment = add(self.moment, [finest[1], finest[2], finest[3]]);
            return;
        }
        for half in [0, 2] {
            let nodes: Five = std::array::from_fn(|i| {
                let known = half + i / 2;
                if i % 2 == 0 {
                    five[known]
                } else {
                    between[known]
                }
            });
            self.part(&nodes, depth - 1);
        }
    }
}
