//! The order in which arcs leave a place, counter-clockwise.
//!
//! A `half` is an arc run one way: twice the arc's number, plus one if run from its end. It leaves the place it starts at.

use super::curve::{gap, turn, Curve, Foot};
use super::join::{Tolerance, SAME_WAY};
use super::super::{Arc, Exact, P2};
use std::f64::consts::TAU;

/// Directions nearer each other than this, and what they may be off by, are not trusted if there is anything better.
const DOUBTFUL_TURN: f64 = 0.5;
/// Directions further apart than this are trusted whatever they may be off by.
const CERTAIN_TURN: f64 = 1.5;

/// The place of an arc among those that run beside it all the way between the same two places.
#[derive(Clone, Copy)]
struct Lane {
    bundle: usize,
    /// Whether it runs against the first arc of the bundle.
    against: bool,
    /// Counted from the right, seen along that first arc.
    rank: usize,
}

pub struct Figure<'a> {
    pub arcs: &'a [Arc<'a>],
    pub curves: Vec<Curve<'a>>,
    pub tolerance: Tolerance,
    pub exact: Option<Exact<'a>>,
    pub nodes: Vec<[usize; 2]>,
    pub places: Vec<P2>,
    /// Area to the left of each arc and of the straight way back: of its polyline, or if it is in a bundle, as near as can be told of
    /// its curve, and always agreeing with the order in the bundle.
    areas: Vec<f64>,
    lanes: Vec<Option<Lane>>,
}

/// Puts an item where it belongs in an ordered list; cheap if that is last. Any answers from `before` are safe.
fn insert(list: &mut Vec<usize>, item: usize, mut before: impl FnMut(usize, usize) -> bool) {
    let Some(&last) = list.last() else {
        list.push(item);
        return;
    };
    if !before(item, last) {
        list.push(item);
        return;
    }
    let (mut low, mut high) = (0, list.len() - 1);
    while low < high {
        let middle = (low + high) / 2;
        if before(item, list[middle]) {
            high = middle;
        } else {
            low = middle + 1;
        }
    }
    list.insert(low, item);
}

impl<'a> Figure<'a> {
    pub fn new(
        arcs: &'a [Arc<'a>],
        curves: Vec<Curve<'a>>,
        kept: &[bool],
        tolerance: Tolerance,
        exact: Option<Exact<'a>>,
        (nodes, places): (Vec<[usize; 2]>, Vec<P2>),
    ) -> Self {
        let count = arcs.len();
        let mut figure = Figure { arcs, curves, tolerance, exact, nodes, places, areas: vec![0.0; count], lanes: vec![None; count] };
        for a in (0..count).filter(|&a| kept[a]) {
            let [p, q] = figure.nodes[a];
            figure.areas[a] = figure.curves[a].chord_area(figure.places[p], figure.places[q]);
        }
        figure.find_bundles(kept);
        figure
    }

    /// Area to the left of an arc and of the straight way back; if `closely`, of its curve and not only of its polyline.
    pub fn area(&self, arc: usize, closely: bool) -> f64 {
        let strayed = if closely && self.lanes[arc].is_none() { self.curves[arc].strayed_area() } else { 0.0 };
        self.areas[arc] + strayed
    }

    /// The most that looking closely can change that area by.
    pub fn area_doubt(&self, arc: usize) -> f64 {
        if self.lanes[arc].is_none() { self.curves[arc].strayed_area_limit() } else { 0.0 }
    }

    /// The point of its line that a half begins at.
    pub fn start(&self, half: usize) -> P2 {
        let line = self.arcs[half / 2].line;
        if half % 2 == 0 { line[0] } else { line[line.len() - 1] }
    }

    fn true_point(&self, arc: usize, t: f64) -> Option<P2> {
        self.exact.and_then(|exact| exact(arc, t)).filter(|p| p[0].is_finite() && p[1].is_finite())
    }

    /// How far left of an arc a point is, from true points of the arc if there are any.
    pub fn true_offset(&self, arc: usize, p: P2, foot: &Foot) -> Option<f64> {
        self.exact?;
        self.curves[arc].true_offset(p, foot, &|t| self.true_point(arc, t))
    }

    /// The most that any of some arcs may stray from its line.
    pub fn widest_sag(&self, arcs: &[usize]) -> f64 {
        arcs.iter().map(|&a| self.curves[a].sag).fold(0.0, f64::max)
    }

    /// How far the ends of an arc's line are from the places they were joined to.
    fn drawn_out(&self, arc: usize) -> f64 {
        let line = self.arcs[arc].line;
        let [p, q] = self.nodes[arc];
        gap(line[0], self.places[p]).max(gap(line[line.len() - 1], self.places[q]))
    }

    fn find_bundles(&mut self, kept: &[bool]) {
        let mut keyed: Vec<(usize, usize, usize)> = (0..kept.len())
            .filter(|&a| kept[a])
            .map(|a| (self.nodes[a][0].min(self.nodes[a][1]), self.nodes[a][0].max(self.nodes[a][1]), a))
            .collect();
        keyed.sort_unstable();
        let mut first = 0;
        while first < keyed.len() {
            let same = keyed[first..].iter().take_while(|k| (k.0, k.1) == (keyed[first].0, keyed[first].1)).count();
            let candidates = if same > 1 { &keyed[first..first + same] } else { &[] };
            let mut bundles: Vec<Vec<usize>> = Vec::new();
            for &(_, _, arc) in candidates {
                match bundles.iter().position(|b| self.runs_beside(arc, b[0])) {
                    Some(i) => bundles[i].push(arc),
                    None => bundles.push(vec![arc]),
                }
            }
            for bundle in bundles.iter().filter(|b| b.len() > 1) {
                self.order_bundle(bundle);
            }
            first += same;
        }
    }

    /// Whether two arcs between the same places are so near each other all along that only the whole of them tells which is where.
    fn runs_beside(&self, a: usize, b: usize) -> bool {
        let (one, two) = (&self.curves[a], &self.curves[b]);
        let shorter = one.length().min(two.length());
        // A `sag` that is large for the arcs themselves does not make the two sides of a small loop one.
        let strayed = (one.sag + two.sag).min(0.1 * shorter);
        let noise = strayed + 2.0 * self.tolerance.near + 2.0 * (self.drawn_out(a) + self.drawn_out(b));
        one.keeps_near(two, noise.max(0.005 * shorter)) && one.spread_of_ends(two, self.runs_against(a, b)) <= SAME_WAY
    }

    fn runs_against(&self, a: usize, b: usize) -> bool {
        let (p, q) = (self.nodes[a], self.nodes[b]);
        if p[0] != p[1] {
            return p[0] != q[0];
        }
        let at = |arc: usize, part: f64| self.curves[arc].at(self.curves[arc].length() * part);
        let (early, late) = (at(a, 0.25), at(a, 0.75));
        gap(early, at(b, 0.75)) + gap(late, at(b, 0.25)) < gap(early, at(b, 0.25)) + gap(late, at(b, 0.75))
    }

    fn order_bundle(&mut self, bundle: &[usize]) {
        let first = bundle[0];
        let against: Vec<bool> = bundle.iter().map(|&a| self.runs_against(a, first)).collect();
        // The further right an arc runs, the more there is to its left.
        let signed = |(&a, &turned): (&usize, &bool)| if turned { -self.area(a, true) } else { self.area(a, true) };
        let mut areas: Vec<f64> = bundle.iter().zip(&against).map(signed).collect();
        let mut order: Vec<usize> = Vec::new();
        for i in 0..bundle.len() {
            insert(&mut order, i, |i, j| {
                let (one, two) = (&self.curves[bundle[i]], &self.curves[bundle[j]]);
                let doubt = one.sag * one.length() + two.sag * two.length();
                if (areas[i] - areas[j]).abs() <= doubt {
                    if let Some(left) = self.true_lead(bundle[i], bundle[j]) {
                        return (left < 0.0) != against[j];
                    }
                }
                areas[i] > areas[j]
            });
        }
        let extent = self.curves[first].length();
        for (rank, &i) in order.iter().enumerate() {
            if rank > 0 {
                let most = areas[order[rank - 1]] - 1e-12 * extent * extent;
                areas[i] = areas[i].min(most);
            }
            self.areas[bundle[i]] = if against[i] { -areas[i] } else { areas[i] };
            self.lanes[bundle[i]] = Some(Lane { bundle: first, against: against[i], rank });
        }
    }

    /// How far arc `a` is to the left of arc `b` beside it, in sum over a few true points; `None` if that shows nothing.
    fn true_lead(&self, a: usize, b: usize) -> Option<f64> {
        let mut sum = 0.0;
        for t in [0.25, 0.5, 0.75] {
            let p = self.true_point(a, t)?;
            let foot = self.curves[b].foot(p, 0.0, f64::INFINITY);
            sum += self.true_offset(b, p, &foot)?;
        }
        Some(sum).filter(|&s| s != 0.0)
    }

    fn angle(&self, half: usize) -> f64 {
        let way = self.curves[half / 2].heading(half % 2).way;
        way[1].atan2(way[0])
    }

    fn along_half(&self, half: usize, distance: f64) -> P2 {
        let curve = &self.curves[half / 2];
        curve.at(if half % 2 == 0 { distance } else { curve.length() - distance })
    }

    /// The nearest place to `p` on the polyline of a half, between two distances from where it leaves.
    fn foot_on_half(&self, half: usize, p: P2, from: f64, to: f64) -> Foot {
        let curve = &self.curves[half / 2];
        if half % 2 == 0 { curve.foot(p, from, to) } else { curve.foot(p, curve.length() - to, curve.length() - from) }
    }

    /// How far the polyline of `a` is to the left of that of `b` where, going out, they first are clearly apart; `None` if they never are.
    fn parting(&self, a: usize, b: usize, limit: f64) -> Option<f64> {
        let strayed = self.curves[a / 2].sag + self.curves[b / 2].sag;
        let clear = strayed + self.tolerance.near + gap(self.along_half(a, 0.0), self.along_half(b, 0.0));
        let mut distance = 2.0 * clear;
        loop {
            distance = distance.min(limit);
            let p = self.along_half(a, distance);
            let foot = self.foot_on_half(b, p, 0.5 * distance, 1.5 * distance + clear);
            let left = self.curves[b / 2].chord_offset(p, &foot);
            if left.abs() > clear {
                return Some(if b % 2 == 0 { left } else { -left });
            }
            if !(distance < limit) {
                return None;
            }
            distance *= 1.25;
        }
    }

    /// How far `a`, the shorter one, is to the left of `b` where they are furthest apart, though never by more than the polylines can show.
    fn slight_parting(&self, a: usize, b: usize, limit: f64) -> f64 {
        let curve = &self.curves[a / 2];
        let mut most = 0.0_f64;
        for step in 1..=4 {
            let distance = limit * step as f64 / 4.0;
            let from_start = if a % 2 == 0 { distance } else { curve.length() - distance };
            let truly = self.true_point(a / 2, from_start / curve.length());
            let p = truly.unwrap_or_else(|| curve.vertex_near(from_start));
            let reach = if a / 2 == b / 2 { limit } else { 2.0 * limit + self.tolerance.near };
            let foot = self.foot_on_half(b, p, 0.0, reach);
            let known = if truly.is_some() { self.true_offset(b / 2, p, &foot) } else { None };
            let left = known.unwrap_or_else(|| self.curves[b / 2].guessed_offset(p, &foot));
            if left.abs() > most.abs() {
                most = if b % 2 == 0 { left } else { -left };
            }
        }
        most
    }

    /// Whether half `a` comes before half `b`, counter-clockwise, given that they leave less than half a turn apart.
    fn is_before(&self, a: usize, b: usize) -> bool {
        if let (Some(one), Some(two)) = (self.lanes[a / 2], self.lanes[b / 2]) {
            let from_far_end = |half: usize, lane: Lane| (half % 2 == 1) != lane.against;
            if a / 2 != b / 2 && one.bundle == two.bundle && from_far_end(a, one) == from_far_end(b, two) {
                return (one.rank < two.rank) != from_far_end(a, one);
            }
        }
        let (from, to) = (self.curves[a / 2].heading(a % 2), self.curves[b / 2].heading(b % 2));
        let turn = turn(from.way, to.way);
        let error = from.error + to.error;
        if turn.abs() > (DOUBTFUL_TURN + error).min(CERTAIN_TURN) {
            return turn > 0.0;
        }
        let (long_a, long_b) = (self.curves[a / 2].length(), self.curves[b / 2].length());
        let limit = if a / 2 == b / 2 { 0.5 * long_a } else { long_a.min(long_b) };
        if let Some(left) = self.parting(a, b, limit) {
            return left < 0.0;
        }
        if turn.abs() > error {
            return turn > 0.0;
        }
        let left = if long_a <= long_b { self.slight_parting(a, b, limit) } else { -self.slight_parting(b, a, limit) };
        if left != 0.0 {
            left < 0.0
        } else if turn != 0.0 {
            turn > 0.0
        } else {
            a < b
        }
    }

    /// Puts the halves that leave one place in counter-clockwise order.
    pub fn sort_around(&self, halves: &mut Vec<usize>) {
        if halves.len() < 3 {
            return;
        }
        let mut turned: Vec<(f64, usize)> = halves.iter().map(|&h| (self.angle(h), h)).collect();
        turned.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        // The widest gap is where the circle is cut open, so that arcs close to each other stay on one side of the cut.
        let mut cut = (0, turned[0].0 + TAU - turned[turned.len() - 1].0);
        for i in 1..turned.len() {
            let width = turned[i].0 - turned[i - 1].0;
            if width > cut.1 {
                cut = (i, width);
            }
        }
        turned.rotate_left(cut.0);
        let start = turned[0].0;
        let from_cut = |angle: f64| (angle - start).rem_euclid(TAU);
        let mut order: Vec<usize> = Vec::with_capacity(turned.len());
        for &(_, half) in &turned {
            insert(&mut order, half, |a, b| {
                // About half a turn apart, which of the two comes first is known from the cut only.
                let (x, y) = (from_cut(self.angle(a)), from_cut(self.angle(b)));
                if (x - y).abs() > CERTAIN_TURN { x < y } else { self.is_before(a, b) }
            });
        }
        // Whatever the rest says, a bundle must be in the same order at both its ends.
        let mut slots: Vec<(usize, bool, usize)> = Vec::new();
        for (slot, &half) in order.iter().enumerate() {
            if let Some(lane) = self.lanes[half / 2] {
                slots.push((lane.bundle, (half % 2 == 1) != lane.against, slot));
            }
        }
        slots.sort_unstable();
        let mut first = 0;
        while first < slots.len() {
            let (bundle, far_end, _) = slots[first];
            let same = slots[first..].iter().take_while(|s| (s.0, s.1) == (bundle, far_end)).count();
            let mut members: Vec<usize> = slots[first..first + same].iter().map(|s| order[s.2]).collect();
            members.sort_by_key(|&h| self.lanes[h / 2].map_or(0, |lane| lane.rank));
            if far_end {
                members.reverse();
            }
            for (s, half) in slots[first..first + same].iter().zip(members) {
                order[s.2] = half;
            }
            first += same;
        }
        *halves = order;
    }
}
