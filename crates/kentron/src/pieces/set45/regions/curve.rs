//! One arc as a measured polyline: places along it, the nearest place to a point, and which side of the true curve a point is on.

use super::super::{Arc, P2};
use std::cell::OnceCell;

pub fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

pub fn dot(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// Positive where `b` is to the left of `a`.
pub fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

/// The length of `v`. The square root alone is much faster than `hypot`, and as good where the squares are far from the limits of `f64`.
pub fn length_of(v: P2) -> f64 {
    let square = dot(v, v);
    if square > 1e-280 && square < 1e280 { square.sqrt() } else { v[0].hypot(v[1]) }
}

pub fn gap(a: P2, b: P2) -> f64 {
    length_of(sub(a, b))
}

/// The direction of `v` with length 1, or zero if it has none.
pub fn unit(v: P2) -> P2 {
    let length = length_of(v);
    if length > 0.0 && length.is_finite() {
        [v[0] / length, v[1] / length]
    } else {
        [0.0, 0.0]
    }
}

/// The angle to turn by from one direction to another, counter-clockwise, at most half a turn either way.
pub fn turn(from: P2, to: P2) -> f64 {
    cross(from, to).atan2(dot(from, to))
}

fn finite(p: P2) -> bool {
    p[0].is_finite() && p[1].is_finite()
}

/// The place on a polyline nearest to some point.
#[derive(Clone, Copy)]
pub struct Foot {
    pub segment: usize,
    /// Fraction of the segment, 0 to 1.
    pub part: f64,
    pub distance: f64,
}

/// The direction an arc leaves one of its ends in.
#[derive(Clone, Copy)]
pub struct Heading {
    pub way: P2,
    /// How far off it may be, in radians; infinite if it is only that of the polyline.
    pub error: f64,
}

pub struct Curve<'a> {
    pub line: &'a [P2],
    /// How far the curve may stray from the polyline, with something added since the estimate may be exceeded.
    pub sag: f64,
    /// The directions given at its ends, of length 1, or zero.
    leave: [P2; 2],
    /// How far along the arc those were taken, if the arc is long enough.
    taken_at: f64,
    /// Length of the polyline from its start to each point, measured when first asked for: most arcs never need it.
    reach: OnceCell<Vec<f64>>,
    pub low: P2,
    pub high: P2,
    /// Whether there is a curve at all: two points or more, all finite, not all the same.
    pub usable: bool,
}

impl<'a> Curve<'a> {
    pub fn new(arc: &Arc<'a>, size: f64) -> Self {
        let line = arc.line;
        let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut all_finite = true;
        for &p in line {
            all_finite &= finite(p);
            for axis in 0..2 {
                low[axis] = if p[axis] < low[axis] { p[axis] } else { low[axis] };
                high[axis] = if p[axis] > high[axis] { p[axis] } else { high[axis] };
            }
        }
        let sag = if arc.sag.is_finite() { 1.25 * arc.sag.max(0.0) } else { 0.0 };
        let usable = line.len() >= 2 && all_finite && low != high;
        Curve { line, sag, leave: arc.leave.map(unit), taken_at: 1e-4 * size, reach: OnceCell::new(), low, high, usable }
    }

    fn reach(&self) -> &[f64] {
        self.reach.get_or_init(|| {
            let mut total = 0.0;
            let steps = self.line.windows(2).map(|w| {
                total += gap(w[0], w[1]);
                total
            });
            std::iter::once(0.0).chain(steps).collect()
        })
    }

    /// The direction the arc leaves its start in (`end` 0) or its end (`end` 1).
    pub fn heading(&self, end: usize) -> Heading {
        let count = self.line.len();
        let (point, next) = if end == 0 { (self.line[0], self.line[1]) } else { (self.line[count - 1], self.line[count - 2]) };
        let way = self.leave[end];
        if way != [0.0, 0.0] {
            // It is a chord of the curve, so it is off by half of what the curve bends on that way. A curve that strays
            // by `sag` from a chord bends by about 8 `sag` / chord^2 for each unit of length. Over a quarter of an arc that
            // goes round once it is off by an eighth of a turn; more is not reckoned with.
            let chord = gap(point, next);
            let bend = if chord > 0.0 { 8.0 * self.sag / (chord * chord) } else { 0.0 };
            return Heading { way, error: 2e-3 + (0.5 * bend * self.taken_at.min(0.25 * self.length())).min(0.8) };
        }
        let other = if end == 0 { self.line.iter().find(|&&p| p != point) } else { self.line.iter().rev().find(|&&p| p != point) };
        Heading { way: unit(sub(*other.unwrap_or(&next), point)), error: f64::INFINITY }
    }

    pub fn length(&self) -> f64 {
        self.reach().last().copied().unwrap_or(0.0)
    }

    fn segment_at(&self, distance: f64) -> usize {
        let after = self.reach().partition_point(|&r| r <= distance);
        after.saturating_sub(1).min(self.line.len().saturating_sub(2))
    }

    /// The point of the polyline this far along it.
    pub fn at(&self, distance: f64) -> P2 {
        let k = self.segment_at(distance);
        let (a, b) = (self.line[k], self.line[k + 1]);
        let step = self.reach()[k + 1] - self.reach()[k];
        let part = if step > 0.0 { ((distance - self.reach()[k]) / step).clamp(0.0, 1.0) } else { 0.0 };
        [a[0] + (b[0] - a[0]) * part, a[1] + (b[1] - a[1]) * part]
    }

    /// The given point of the polyline that begins the segment this far along it.
    pub fn vertex_near(&self, distance: f64) -> P2 {
        let k = self.segment_at(distance);
        if distance - self.reach()[k] > self.reach()[k + 1] - distance { self.line[k + 1] } else { self.line[k] }
    }

    pub fn along(&self, foot: &Foot) -> f64 {
        let k = foot.segment;
        self.reach()[k] + foot.part * (self.reach()[k + 1] - self.reach()[k])
    }

    pub fn foot_on(&self, segment: usize, p: P2) -> Foot {
        let (a, b) = (self.line[segment], self.line[segment + 1]);
        let (way, to) = (sub(b, a), sub(p, a));
        let square = dot(way, way);
        let part = if square > 0.0 { (dot(way, to) / square).clamp(0.0, 1.0) } else { 0.0 };
        Foot { segment, part, distance: gap(p, [a[0] + way[0] * part, a[1] + way[1] * part]) }
    }

    /// The nearest place to `p` on the segments that touch the stretch between two distances along the polyline.
    pub fn foot(&self, p: P2, from: f64, to: f64) -> Foot {
        let first = self.segment_at(from);
        let mut best = self.foot_on(first, p);
        for k in first + 1..self.line.len() - 1 {
            if self.reach()[k] > to {
                break;
            }
            let next = self.foot_on(k, p);
            if next.distance < best.distance {
                best = next;
            }
        }
        best
    }

    /// Whether a foot is at the very start or end of the arc.
    pub fn at_an_end(&self, foot: &Foot) -> bool {
        (foot.segment == 0 && foot.part <= 0.0) || (foot.segment + 2 == self.line.len() && foot.part >= 1.0)
    }

    fn way(&self, segment: usize) -> P2 {
        unit(sub(self.line[segment + 1], self.line[segment]))
    }

    /// The direction of the polyline at a foot; at a corner, midway between its two segments.
    fn tangent(&self, foot: &Foot) -> P2 {
        let k = foot.segment;
        let here = self.way(k);
        let beside = if foot.part <= 0.0 && k > 0 {
            self.way(k - 1)
        } else if foot.part >= 1.0 && k + 2 < self.line.len() {
            self.way(k + 1)
        } else {
            return here;
        };
        let sum = unit([here[0] + beside[0], here[1] + beside[1]]);
        if sum == [0.0, 0.0] { here } else { sum }
    }

    /// How far left of the polyline `p` is, across its direction at the foot.
    pub fn chord_offset(&self, p: P2, foot: &Foot) -> f64 {
        let k = foot.segment;
        let (a, b) = (self.line[k], self.line[k + 1]);
        let q = [a[0] + (b[0] - a[0]) * foot.part, a[1] + (b[1] - a[1]) * foot.part];
        cross(self.tangent(foot), sub(p, q))
    }

    /// A guess at how far the curve strays to the right of the middle of a segment, from how the polyline turns at its two ends,
    /// or, if the segment is all there is, from the directions given.
    fn bulge(&self, segment: usize) -> f64 {
        let step = |k: usize| self.reach()[k + 1] - self.reach()[k];
        let sag = self.sag;
        if self.line.len() == 2 {
            let (way, [start, end]) = (self.way(0), self.leave);
            let height = (turn(start, way) + turn(way, [-end[0], -end[1]])) * step(0) / 8.0;
            return if height.is_finite() { height.clamp(-sag, sag) } else { 0.0 };
        }
        let (mut bend, mut joints) = (0.0, 0.0);
        for joint in [segment, segment + 1] {
            if joint == 0 || joint + 1 >= self.line.len() {
                continue;
            }
            let (before, after) = (self.way(joint - 1), self.way(joint));
            let span = step(joint - 1) + step(joint);
            if span > 0.0 {
                bend += 2.0 * turn(before, after) / span;
                joints += 1.0;
            }
        }
        if joints == 0.0 {
            return 0.0;
        }
        let height = bend / joints * step(segment) * step(segment) / 8.0;
        if height.is_finite() { height.clamp(-sag, sag) } else { 0.0 }
    }

    /// How far left of the curve `p` seems to be, the straying of the curve from its polyline guessed.
    pub fn guessed_offset(&self, p: P2, foot: &Foot) -> f64 {
        self.chord_offset(p, foot) + 4.0 * foot.part * (1.0 - foot.part) * self.bulge(foot.segment)
    }

    /// How far left of the curve `p` is, measured across the polyline's direction at the foot, from true points of the curve:
    /// `place` gives them by fraction of the parameter range. `None` if they cannot be had.
    pub fn true_offset(&self, p: P2, foot: &Foot, place: &dyn Fn(f64) -> Option<P2>) -> Option<f64> {
        let tangent = self.tangent(foot);
        let (total, goal) = (self.length(), self.along(foot));
        if tangent == [0.0, 0.0] || !total.is_finite() {
            return None;
        }
        let k = foot.segment;
        let close = 0.5 * (self.reach()[k + 1] - self.reach()[k]) + 2.0 * foot.distance;
        let rounding = 1e-15 * (total + p[0].abs() + p[1].abs());
        // How far a curve point lies beyond `p` rises along the curve; its zero is sought between two parameters.
        let (mut low, mut high) = ((0.0, -goal), (1.0, total - goal));
        let mut found = None;
        let mut last_was_low = None;
        for _ in 0..60 {
            let mut t = low.0 - low.1 * (high.0 - low.0) / (high.1 - low.1);
            if !(t > low.0 && t < high.0) {
                t = 0.5 * (low.0 + high.0);
            }
            let q = place(t).filter(|&q| finite(q))?;
            let near = gap(q, p) <= close;
            let beyond = if near { dot(sub(q, p), tangent) } else { self.along(&self.foot(q, 0.0, total)) - goal };
            if near {
                let offset = cross(tangent, sub(p, q));
                found = Some(offset);
                if beyond.abs() <= rounding.max(0.01 * offset.abs()) {
                    break;
                }
            }
            // The end that stays put twice counts for half, so that both close in.
            if beyond < 0.0 {
                low = (t, beyond);
                if last_was_low == Some(true) {
                    high.1 *= 0.5;
                }
                last_was_low = Some(true);
            } else {
                high = (t, beyond);
                if last_was_low == Some(false) {
                    low.1 *= 0.5;
                }
                last_was_low = Some(false);
            }
            if high.0 - low.0 <= 1e-16 {
                break;
            }
        }
        found
    }

    /// The area to the left of the polyline and of the straight way back, the polyline first drawn out to begin at `from` and end at `to`.
    pub fn chord_area(&self, from: P2, to: P2) -> f64 {
        let mut twice = 0.0;
        let mut last = [0.0, 0.0];
        for &p in self.line {
            let next = sub(p, from);
            twice += cross(last, next);
            last = next;
        }
        0.5 * (twice + cross(last, sub(to, from)))
    }

    /// A guess at the area between the polyline and the curve, to be added to that beside the polyline.
    pub fn strayed_area(&self) -> f64 {
        let strayed: f64 = (0..self.line.len() - 1).map(|k| self.bulge(k) * (self.reach()[k + 1] - self.reach()[k])).sum();
        strayed * 2.0 / 3.0
    }

    /// More than `strayed_area` can be either way, found without looking at the points: no segment is longer than the box around all.
    pub fn strayed_area_limit(&self) -> f64 {
        self.sag * self.line.len() as f64 * gap(self.low, self.high)
    }

    /// The most that the directions of two arcs differ by at their ends, the other one run backwards if `against`.
    pub fn spread_of_ends(&self, other: &Curve, against: bool) -> f64 {
        let at = |end: usize| turn(self.heading(end).way, other.heading(if against { 1 - end } else { end }).way).abs();
        at(0).max(at(1))
    }

    pub fn knows_headings(&self) -> bool {
        self.leave.iter().all(|&way| way != [0.0, 0.0])
    }

    /// Whether two arcs keep within a distance of each other all along, whichever way each is run.
    pub fn keeps_near(&self, other: &Curve, within: f64) -> bool {
        let boxes_agree = (0..2).all(|i| (self.low[i] - other.low[i]).abs() <= within && (self.high[i] - other.high[i]).abs() <= within);
        let follows = |one: &Curve, two: &Curve| {
            (0..=12).all(|i| two.foot(one.at(one.length() * i as f64 / 12.0), 0.0, two.length()).distance <= within)
        };
        boxes_agree && follows(self, other) && follows(other, self)
    }
}
