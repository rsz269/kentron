//! A curve seen as a run of nearly straight spans: where it comes near a point, and how far along it a parameter is.

use super::{Curve, P3};
use std::cell::RefCell;
use std::collections::HashMap;

const FIRST_SPANS: usize = 16;
const MOST_SPANS: usize = 4096;
const MOST_HALVINGS: u32 = 20;
/// A span is straight enough when it bulges from its chord by less than this part of its length.
const STRAIGHT: f64 = 1.0 / 16.0;
/// Where a span is looked at to judge its bulge. The looks by its ends show a sharp turn that would hide there.
const PROBES: [f64; 3] = [0.27, 0.02, 0.98];
/// A turn still nearer to an end of the span takes the curve past its chord by less than this part of its length.
const HIDDEN: f64 = 0.03;
const BLOCK: usize = 16;

pub(crate) fn distance(a: P3, b: P3) -> f64 {
    let (x, y, z) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    (x * x + y * y + z * z).sqrt()
}

pub(crate) fn is_finite(p: P3) -> bool {
    p.iter().all(|x| x.is_finite())
}

/// Whether `p` is farther than `reach` outside the box, by one coordinate at least.
pub(crate) fn beyond_box(p: P3, low: P3, high: P3, reach: f64) -> bool {
    (0..3).any(|i| p[i] < low[i] - reach || p[i] > high[i] + reach)
}

fn distance_to_chord(p: P3, a: P3, b: P3) -> f64 {
    let (mut along, mut whole) = (0.0, 0.0);
    for i in 0..3 {
        along += (p[i] - a[i]) * (b[i] - a[i]);
        whole += (b[i] - a[i]) * (b[i] - a[i]);
    }
    let share = if whole > 0.0 { (along / whole).clamp(0.0, 1.0) } else { 0.0 };
    distance(p, [a[0] + (b[0] - a[0]) * share, a[1] + (b[1] - a[1]) * share, a[2] + (b[2] - a[2]) * share])
}

/// The greatest bulge of an arc from `a` to `b` judged by one point of it, wherever on the arc that is; and the length of the way over that point.
fn bulge_by(p: P3, a: P3, b: P3) -> (f64, f64) {
    let (before, after) = (distance(a, p), distance(p, b));
    let length = before + after;
    let evenness = 4.0 * (before / length) * (after / length);
    let bulge = if evenness > 1e-6 { distance_to_chord(p, a, b) / evenness } else { f64::INFINITY };
    (bulge, length)
}

/// How far a curve's points jump about near `t`, however close the parameters: 0 if that is nothing beside the tolerance.
/// The parameters looked at are so close that the curve itself, whatever its shape, goes nowhere between them.
fn noise_at(curve: &dyn Curve, (first, last): (f64, f64), t: f64, tolerance: f64) -> f64 {
    let step = ((last - first) * 1e-14).max(4.0 * f64::EPSILON * t.abs());
    let places = [1.0, -2.0, 5.0, -10.0].map(|count: f64| {
        let there = t + count * step;
        let outside = there <= first || there >= last;
        curve.point(if outside && !curve.closed() { t - count * step } else { there })
    });
    let mut noise = 0.0_f64;
    for (i, &p) in places.iter().enumerate() {
        for &q in &places[i + 1..] {
            noise = noise.max(distance(p, q));
        }
    }
    if noise.is_finite() && noise > 0.1 * tolerance { noise } else { 0.0 }
}

struct Span {
    start: f64,
    end: f64,
    from: P3,
    to: P3,
    /// How far the curve may be from the chord.
    margin: f64,
    /// How far it may go past the ends of the chord.
    overshoot: f64,
    /// Length of the curve before this span.
    along: f64,
}

impl Span {
    fn chord(&self) -> f64 {
        let chord = distance(self.from, self.to);
        if chord.is_finite() { chord } else { 0.0 }
    }

    fn may_come_within(&self, reach: f64, q: P3) -> bool {
        distance_to_chord(q, self.from, self.to) <= reach + self.margin
            || distance(q, self.from).min(distance(q, self.to)) <= reach + self.overshoot
    }
}

pub(crate) struct Trace<'a> {
    curve: &'a dyn Curve,
    pub closed: bool,
    pub first: f64,
    pub last: f64,
    pub length: f64,
    tolerance: f64,
    spans: Vec<Span>,
    /// A box round every `BLOCK` spans.
    blocks: Vec<(P3, P3)>,
    /// Whether the spans are those between the points the curve came with. Then `point` is dear, and what it gave is kept in `asked`.
    laid: bool,
    asked: RefCell<HashMap<u64, P3>>,
}

impl<'a> Trace<'a> {
    /// `None` for a range that is empty or not finite.
    pub fn new(curve: &'a dyn Curve, tolerance: f64) -> Option<Trace<'a>> {
        let (first, last) = curve.range();
        let width = last - first;
        if !(first.is_finite() && last.is_finite() && width.is_finite() && width > 0.0) {
            return None;
        }
        let points = curve.laid();
        let whole = points.len() > 1 && points[0].0 == first && points[points.len() - 1].0 == last;
        let laid = whole && points.windows(2).all(|pair| pair[0].0 < pair[1].0) && points.iter().all(|point| is_finite(point.1));
        let mut spans = if laid { spans_between(points, curve.closed()) } else { spans_by_halving(curve, tolerance) };
        let mut length = 0.0;
        for span in &mut spans {
            span.along = length;
            length += span.chord();
        }
        let blocks = spans.chunks(BLOCK).map(box_round).collect();
        let asked = RefCell::new(HashMap::new());
        Some(Trace { curve, closed: curve.closed(), first, last, length, tolerance, spans, blocks, laid, asked })
    }

    /// How far the curve's points jump about where it comes within about `reach` of `q`: 0 if that is nothing beside the tolerance.
    pub fn noise_by(&self, q: P3, reach: f64) -> f64 {
        // The noise may hide that the curve comes so near; it is far less than this.
        let reach = reach + (self.length * 1e-3).max(self.tolerance * 100.0);
        let mut noise = 0.0_f64;
        // Of each run of spans near the point, the nearest.
        let mut nearest: Option<(f64, &Span)> = None;
        let mut last_near = 0;
        for (number, (spans, &(low, high))) in self.spans.chunks(BLOCK).zip(&self.blocks).enumerate() {
            if beyond_box(q, low, high, reach) {
                continue;
            }
            for (i, span) in spans.iter().enumerate() {
                if !span.may_come_within(reach, q) {
                    continue;
                }
                let place = number * BLOCK + i;
                let gap = distance_to_chord(q, span.from, span.to);
                nearest = match nearest {
                    Some((least, old)) if place == last_near + 1 => Some(if gap < least { (gap, span) } else { (least, old) }),
                    Some((_, old)) => {
                        noise = noise.max(self.noise_on(old, q));
                        Some((gap, span))
                    }
                    None => Some((gap, span)),
                };
                last_near = place;
            }
        }
        nearest.map_or(noise, |(_, span)| noise.max(self.noise_on(span, q)))
    }

    /// The noise on a span, by `q`.
    fn noise_on(&self, span: &Span, q: P3) -> f64 {
        let (before, after) = (distance(q, span.from), distance(q, span.to));
        let t = if self.laid {
            if before < after { span.start } else { span.end }
        } else {
            let share = if before + after > 0.0 { before / (before + after) } else { 0.5 };
            span.start + (span.end - span.start) * share
        };
        noise_at(self.curve, (self.first, self.last), t, self.tolerance)
    }

    /// Where a noisy curve comes nearest to `q`, about the parameter `t`, and how near: by the straight line that fits best many of its points there,
    /// up to the next corner. The ends of an open curve are exact, so if it is nearest there, the distance is that of its end.
    pub fn steadied(&self, q: P3, t: f64, noise: f64) -> (f64, f64) {
        let samples = if self.laid { 33 } else { 129 };
        let clip = |t: f64| if self.closed { t } else { t.clamp(self.first, self.last) };
        let mut t = t;
        let mut off = distance(self.point(t), q);
        for _ in 0..4 {
            t = self.into_range(t);
            let p = self.point(t);
            let mut window = self.period() / 16.0;
            if self.laid {
                let span = &self.spans[self.span_at(t)];
                let guess = (span.end - span.start) * 20.0 * noise / span.chord();
                window = window.min(if guess > 0.0 { guess } else { window });
            }
            for _ in 0..60 {
                if [-1.0_f64, -0.5, 0.5, 1.0].iter().all(|&side| distance(self.point(clip(t + side * window)), p) <= 25.0 * noise) {
                    break;
                }
                window *= 0.5;
            }
            let (corner_before, corner_after) = self.corners_about(t, noise);
            let (low, high) = (clip(t - window).max(corner_before), clip(t + window).min(corner_after));
            // The line is `mean + slope * u`, with `u` from -1/2 to 1/2 over the window.
            let (mut mean, mut slope, mut squares) = ([0.0; 3], [0.0; 3], 0.0);
            for i in 0..samples {
                let u = i as f64 / (samples - 1) as f64 - 0.5;
                let p = self.point(clip(low + (high - low) * (u + 0.5)));
                for k in 0..3 {
                    mean[k] += p[k] / samples as f64;
                    slope[k] += p[k] * u;
                }
                squares += u * u;
            }
            let slope = slope.map(|x: f64| x / squares);
            let speed = distance(slope, [0.0; 3]);
            let foot = (0..3).map(|k| (q[k] - mean[k]) * slope[k]).sum::<f64>() / (speed * speed);
            if !foot.is_finite() {
                break;
            }
            let kept = foot.clamp(-0.5, 0.5);
            let across = distance(q, [0, 1, 2].map(|k| mean[k] + slope[k] * foot));
            let beyond = (foot - kept).abs() * speed;
            if (foot < kept && low == corner_before) || (foot > kept && high == corner_after) {
                // The place of a corner along the curve is no better known than the noise allows.
                t = if foot < kept { low } else { high };
                off = across.hypot((beyond - noise).max(0.0));
                break;
            }
            off = across.hypot(beyond);
            t = clip(low + (high - low) * (kept + 0.5));
            if !self.closed && (t <= self.first || t >= self.last) {
                off = distance(self.point(t), q);
                break;
            }
            if kept == foot {
                break;
            }
        }
        (self.into_range(t), off)
    }

    /// The parameters of the nearest corners before and after `t`, as far as noise is felt; infinite if there is none, or none is told.
    fn corners_about(&self, t: f64, noise: f64) -> (f64, f64) {
        let (mut before, mut after) = (f64::NEG_INFINITY, f64::INFINITY);
        if !self.laid {
            return (before, after);
        }
        let (count, felt) = (self.spans.len(), 30.0 * noise);
        let here = self.span_at(t);
        let p = self.point(t);

        let (mut k, mut shift, mut gone) = (here, 0.0, distance(self.spans[here].from, p));
        for _ in 0..count {
            if gone > felt {
                break;
            }
            if self.turns_before(k, noise) {
                before = self.spans[k].start + shift;
                break;
            }
            if k == 0 {
                if !self.closed {
                    break;
                }
                k = count;
                shift -= self.period();
            }
            k -= 1;
            gone += self.spans[k].chord();
        }

        (k, shift, gone) = (here, 0.0, distance(self.spans[here].to, p));
        for _ in 0..count {
            if gone > felt {
                break;
            }
            k += 1;
            if k == count {
                if !self.closed {
                    break;
                }
                k = 0;
                shift += self.period();
            }
            if self.turns_before(k, noise) {
                after = self.spans[k].start + shift;
                break;
            }
            gone += self.spans[k].chord();
        }
        (before, after)
    }

    /// Whether the curve changes its direction, by more than noise, where the `k`-th span begins.
    fn turns_before(&self, k: usize, noise: f64) -> bool {
        if k == 0 && !self.closed {
            return false;
        }
        let (old, new) = (&self.spans[if k == 0 { self.spans.len() - 1 } else { k - 1 }], &self.spans[k]);
        old.chord() > 10.0 * noise && new.chord() > 10.0 * noise && turn(old, new) > 0.05
    }

    pub fn period(&self) -> f64 {
        self.last - self.first
    }

    pub fn point(&self, t: f64) -> P3 {
        let t = if self.closed { t } else { t.clamp(self.first, self.last) };
        if !self.laid {
            return self.curve.point(t);
        }
        *self.asked.borrow_mut().entry(t.to_bits()).or_insert_with(|| self.curve.point(t))
    }

    /// The parameter brought into the range: round a closed curve, to the nearer end of an open one.
    pub fn into_range(&self, t: f64) -> f64 {
        if !self.closed {
            return t.clamp(self.first, self.last);
        }
        let t = if t >= self.first && t < self.last { t } else { self.first + (t - self.first).rem_euclid(self.period()) };
        if t < self.last { t } else { self.first }
    }

    /// The number of the span that `t` is on.
    fn span_at(&self, t: f64) -> usize {
        self.spans.partition_point(|span| span.end < t).min(self.spans.len() - 1)
    }

    /// Length of the curve from its start to `t`, which may be up to a period past the end of a closed one.
    pub fn along(&self, t: f64) -> f64 {
        let (turn, t) = if self.closed && t > self.last { (self.length, t - self.period()) } else { (0.0, t) };
        let span = &self.spans[self.span_at(t)];
        turn + span.along + if t == span.end { span.chord() } else { distance(span.from, self.point(t)) }
    }

    /// The parameter about the given share of the way from `a` to `b`, by length.
    pub fn between(&self, a: f64, b: f64, share: f64) -> f64 {
        let (begin, end) = (self.along(a), self.along(b));
        let goal = begin + (end - begin) * share;
        // The nearest parameters known to be before and after it, with the length up to there.
        let (mut low, mut high) = ((a, begin), (b, end));
        let (turn, shift) = if self.closed && goal > self.length { (self.length, self.period()) } else { (0.0, 0.0) };
        let on = self.spans.partition_point(|span| turn + span.along <= goal).saturating_sub(1);
        let span = &self.spans[on];
        for (t, along) in [(span.start + shift, turn + span.along), (span.end + shift, turn + span.along + span.chord())] {
            if t > low.0 && t < high.0 {
                if along <= goal {
                    low = (t, along);
                } else {
                    high = (t, along);
                }
            }
        }
        let mut t = a + (b - a) * share;
        let rounds = if self.laid { 10 } else { 40 };
        for round in 0..rounds {
            let part = (goal - low.1) / (high.1 - low.1);
            let part = if round % 2 == 0 && part > 0.0 && part < 1.0 { part } else { 0.5 };
            t = low.0 + (high.0 - low.0) * part;
            let along = self.along(t);
            if (along - goal).abs() <= 0.02 * (end - begin).abs() {
                break;
            }
            if along < goal {
                low = (t, along);
            } else {
                high = (t, along);
            }
        }
        t
    }

    /// Parameters from `a` to `b` where the curve is nearest to `q` among those of the same span, with the distance, if that is within `reach`.
    pub fn approaches(&self, q: P3, reach: f64, a: f64, b: f64) -> Vec<(f64, f64)> {
        let mut found = Vec::new();
        let turns = if self.closed && b > self.last { 2 } else { 1 };
        for turn in 0..turns {
            let shift = turn as f64 * self.period();
            for (spans, &(low, high)) in self.spans.chunks(BLOCK).zip(&self.blocks) {
                if beyond_box(q, low, high, reach) {
                    continue;
                }
                for span in spans {
                    let (start, end) = ((span.start + shift).max(a), (span.end + shift).min(b));
                    if start <= end && span.may_come_within(reach, q) {
                        let (t, gap) = if self.laid {
                            let from = if start == span.start + shift { span.from } else { self.point(start) };
                            let to = if end == span.end + shift { span.to } else { self.point(end) };
                            self.least_by_feet(q, reach, (start, from), (end, to))
                        } else {
                            self.least(q, start, end)
                        };
                        if gap <= reach {
                            found.push((t, gap));
                        }
                    }
                }
            }
        }
        found
    }

    /// The nearest of the `approaches`.
    pub fn closest(&self, q: P3, reach: f64, a: f64, b: f64) -> Option<(f64, f64)> {
        self.approaches(q, reach, a, b).into_iter().min_by(|x, y| x.1.total_cmp(&y.1))
    }

    /// Whether the curve keeps within `radius` of `q` all the way from `a` to `b`.
    pub fn stays_within(&self, q: P3, radius: f64, a: f64, b: f64) -> bool {
        let near = |p: P3| distance(p, q) <= radius;
        let turns = if self.closed { 2 } else { 1 };
        [0.25, 0.5, 0.75].iter().all(|share| near(self.point(a + (b - a) * share)))
            && (0..turns).all(|turn| {
                let shift = turn as f64 * self.period();
                self.spans.iter().all(|span| {
                    let t = span.start + shift;
                    t <= a || t >= b || near(span.from)
                })
            })
    }

    /// The nearest place to `q` on a gently bent part of the curve between two of its points, asking for few others: from the foot of the
    /// perpendicular on the line through two points of it to the next. Where that is farther than `reach`, a rough answer will do.
    fn least_by_feet(&self, q: P3, reach: f64, start: (f64, P3), end: (f64, P3)) -> (f64, f64) {
        let fine = 1e-4 * self.tolerance;
        let gap = |place: (f64, P3)| distance(place.1, q);
        let (mut old, mut new) = (start, end);
        let mut best = if gap(end) < gap(start) { end } else { start };
        // The place is between `low` and `high`; an end of the span is ruled out once a place is known to lie between.
        let (mut low, mut high) = (start.0, end.0);
        let (mut past_start, mut before_end) = (false, false);
        let (mut looked_by_end, mut last_step, mut noise) = (false, f64::INFINITY, 0.0);
        for round in 0..60 {
            let (mut ahead, mut whole) = (0.0, 0.0);
            for i in 0..3 {
                ahead += (q[i] - new.1[i]) * (new.1[i] - old.1[i]);
                whole += (new.1[i] - old.1[i]) * (new.1[i] - old.1[i]);
            }
            let share = ahead / whole;
            let step = share.abs() * whole.sqrt();
            if !(step > fine) {
                break;
            }
            // Noise keeps the steps from getting shorter.
            if round == 6 {
                noise = noise_at(self.curve, (self.first, self.last), self.into_range(new.0), self.tolerance);
            }
            if round >= 6 && step <= 4.0 * noise {
                break;
            }
            if round >= 2 && gap(new) > 4.0 * reach && step < 0.1 * gap(new) {
                break;
            }
            // Where the parameter is very uneven, halving gets on faster.
            let slow = round >= 4 && step > 0.25 * last_step;
            last_step = step;
            let goal = new.0 + share * (new.0 - old.0);
            if goal > new.0 {
                (low, past_start) = (new.0, true);
            } else {
                (high, before_end) = (new.0, true);
            }
            let middle = low + (high - low) * 0.5;
            let mut t = if goal <= low && !past_start {
                low
            } else if goal >= high && !before_end {
                high
            } else if slow || goal <= low || goal >= high {
                middle
            } else {
                goal
            };
            if t == new.0 {
                if t != start.0 && t != end.0 {
                    break;
                }
                // Nearest at an end, by the chord. The curve may lead away from the end otherwise than its chord does.
                if looked_by_end || gap(new) <= fine || gap(new) > 2.0 * reach {
                    break;
                }
                looked_by_end = true;
                (low, high) = (start.0, end.0);
                (past_start, before_end) = (false, false);
                t = new.0 + (old.0 - new.0) / 64.0;
            }
            let there = if t == start.0 {
                start
            } else if t == end.0 {
                end
            } else {
                (t, self.point(t))
            };
            (old, new) = (new, there);
            if gap(new) < gap(best) {
                best = new;
            }
        }
        // Beside a curve the distance hardly tells where along it one is; the last foot does.
        let place = if gap(new) <= gap(best) + 1e-3 * self.tolerance { new } else { best };
        (place.0, gap(place))
    }

    /// The nearest place to `q` between `low` and `high`, by golden section; the ends win a tie, so that they come out exactly.
    fn least(&self, q: P3, low: f64, high: f64) -> (f64, f64) {
        const GOLDEN: f64 = 0.618_033_988_749_894_9;
        let gap = |t: f64| distance(self.point(t), q);
        let (mut a, mut b) = (low, high);
        let (mut left, mut right) = (b - GOLDEN * (b - a), a + GOLDEN * (b - a));
        let (mut at_left, mut at_right) = (gap(left), gap(right));
        for _ in 0..75 {
            if b - a <= 1e-15 * (a.abs() + b.abs()) {
                break;
            }
            if at_left <= at_right {
                b = right;
                (right, at_right) = (left, at_left);
                left = b - GOLDEN * (b - a);
                at_left = gap(left);
            } else {
                a = left;
                (left, at_left) = (right, at_right);
                right = a + GOLDEN * (b - a);
                at_right = gap(right);
            }
        }
        let mut best = (low, gap(low));
        for (t, d) in [(high, gap(high)), (left, at_left), (right, at_right)] {
            if d < best.1 {
                best = (t, d);
            }
        }
        self.square_up(q, best, low, high)
    }

    /// The nearest place set right by the foot of the perpendicular. Beside a curve the distance hardly changes along it, so that comparing
    /// distances leaves the place uncertain by far more than the numbers' own error.
    fn square_up(&self, q: P3, (t, off): (f64, f64), low: f64, high: f64) -> (f64, f64) {
        let window = (high - low) * 1e-4;
        let (before, after) = ((t - window).max(low), (t + window).min(high));
        let (p, from, to) = (self.point(t), self.point(before), self.point(after));
        let (mut ahead, mut whole) = (0.0, 0.0);
        for i in 0..3 {
            ahead += (q[i] - p[i]) * (to[i] - from[i]);
            whole += (to[i] - from[i]) * (to[i] - from[i]);
        }
        let step = ahead / whole * (after - before);
        if step.abs() <= window {
            let better = (t + step).clamp(low, high);
            let gap = distance(self.point(better), q);
            // On a noisy curve, or by a corner, the step may lead away.
            if gap <= off + 1e-3 * self.tolerance {
                return (better, gap);
            }
        }
        (t, off)
    }
}

/// The spans of a curve that bends evenly, but for corners: halved until each is nearly straight. Their `along` is left at 0.
fn spans_by_halving(curve: &dyn Curve, tolerance: f64) -> Vec<Span> {
    let (first, last) = curve.range();
    let mut spans: Vec<Span> = Vec::with_capacity(FIRST_SPANS);
    let mut pending = Vec::new();
    let (mut start, mut from) = (first, curve.point(first));
    for i in 1..=FIRST_SPANS {
        let end = if i == FIRST_SPANS { last } else { first + (last - first) * (i as f64 / FIRST_SPANS as f64) };
        let to = curve.point(end);
        pending.push((start, from, end, to, 0));
        while let Some((a, at_a, b, at_b, halvings)) = pending.pop() {
            let middle = a + (b - a) * 0.5;
            let at_middle = curve.point(middle);
            let (mut bulge, mut way) = bulge_by(at_middle, at_a, at_b);
            for share in PROBES {
                let (other_bulge, other_way) = bulge_by(curve.point(a + (b - a) * share), at_a, at_b);
                (bulge, way) = (bulge.max(other_bulge), way.max(other_way));
            }
            let splits = way > tolerance && bulge > way * STRAIGHT;
            if splits && halvings < MOST_HALVINGS && spans.len() < MOST_SPANS && a < middle && middle < b {
                // A bulge that is only noise would not go away by halving.
                let noise = noise_at(curve, (first, last), middle, tolerance);
                if bulge > 8.0 * noise && way > 64.0 * noise {
                    pending.push((middle, at_middle, b, at_b, halvings + 1));
                    pending.push((a, at_a, middle, at_middle, halvings + 1));
                    continue;
                }
            }
            let margin = 2.0 * bulge.min(way);
            spans.push(Span { start: a, end: b, from: at_a, to: at_b, margin, overshoot: HIDDEN * way, along: 0.0 });
        }
        (start, from) = (end, to);
    }
    spans
}

/// The spans between points that a curve came with. Their `along` is left at 0.
fn spans_between(points: &[(f64, P3)], closed: bool) -> Vec<Span> {
    let mut spans: Vec<Span> = points
        .windows(2)
        .map(|pair| Span { start: pair[0].0, end: pair[1].0, from: pair[0].1, to: pair[1].1, margin: 0.0, overshoot: 0.0, along: 0.0 })
        .collect();
    let count = spans.len();
    for i in 0..count {
        // A span bends about as much as the chords turn at its ends. With nothing to go by, it may still bend by half a right angle or so.
        let mut bend = 0.5_f64;
        if i > 0 || closed {
            bend = bend.max(turn(&spans[if i == 0 { count - 1 } else { i - 1 }], &spans[i]));
        }
        if i + 1 < count || closed {
            bend = bend.max(turn(&spans[i], &spans[if i + 1 == count { 0 } else { i + 1 }]));
        }
        spans[i].margin = spans[i].chord() * bend / 4.0;
    }
    spans
}

/// How much the direction changes from one span to another: 0 for none, 2 for straight back.
fn turn(old: &Span, new: &Span) -> f64 {
    let direction = |span: &Span| [0, 1, 2].map(|i| (span.to[i] - span.from[i]) / span.chord());
    distance(direction(old), direction(new))
}

fn box_round(spans: &[Span]) -> (P3, P3) {
    let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for span in spans {
        let margin = span.margin.max(span.overshoot);
        for i in 0..3 {
            low[i] = low[i].min(span.from[i].min(span.to[i]) - margin);
            high[i] = high[i].max(span.from[i].max(span.to[i]) + margin);
        }
    }
    (low, high)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A unit circle, gone round unevenly: the angle is `2 pi t^power`. With or without points laid along it.
    struct Round {
        power: i32,
        laid: Vec<(f64, P3)>,
    }

    impl Round {
        fn new(power: i32, points: usize) -> Round {
            let mut circle = Round { power, laid: Vec::new() };
            if points > 0 {
                // Evenly spaced by the angle.
                let times = (0..=points).map(|i| (i as f64 / points as f64).powf(1.0 / power as f64));
                circle.laid = times.map(|t| (t, circle.point(t))).collect();
            }
            circle
        }
    }

    impl Curve for Round {
        fn range(&self) -> (f64, f64) {
            (0.0, 1.0)
        }
        fn closed(&self) -> bool {
            self.power == 1
        }
        fn point(&self, t: f64) -> P3 {
            let angle = std::f64::consts::TAU * t.powi(self.power);
            [angle.cos(), angle.sin(), 0.0]
        }
        fn nearest(&self, _: P3) -> (f64, f64) {
            unreachable!("the trace asks only for points")
        }
        fn bounds(&self) -> (P3, P3) {
            ([-1.0, -1.0, 0.0], [1.0, 1.0, 0.0])
        }
        fn laid(&self) -> &[(f64, P3)] {
            &self.laid
        }
    }

    #[test]
    fn length_and_middle_do_not_depend_on_the_parameter() {
        for power in [1, 2, 5, 9] {
            for points in [0, 25, 300] {
                let circle = Round::new(power, points);
                let trace = Trace::new(&circle, 1e-6).unwrap();
                assert!((trace.length / std::f64::consts::TAU - 1.0).abs() < 0.02, "power {power}: {}", trace.length);
                let half = trace.point(trace.between(0.0, 1.0, 0.5));
                assert!(distance(half, [-1.0, 0.0, 0.0]) < 0.3, "power {power}: {half:?}");
            }
        }
    }

    #[test]
    fn every_point_of_a_circle_is_found_on_it() {
        for power in [1, 2, 5, 9] {
            for points in [0, 25, 300] {
                let circle = Round::new(power, points);
                let trace = Trace::new(&circle, 1e-6).unwrap();
                for i in 1..100 {
                    let angle = std::f64::consts::TAU * i as f64 / 100.0;
                    let place = [1.001 * angle.cos(), 1.001 * angle.sin(), 0.0];
                    let (t, gap) = trace.closest(place, 0.002, 0.0, 1.0).expect("near the circle");
                    assert!((gap - 0.001).abs() < 1e-9);
                    assert!(distance(trace.point(t), [angle.cos(), angle.sin(), 0.0]) < 1e-6);
                    assert!(trace.closest(place, 0.0005, 0.0, 1.0).is_none());
                }
            }
        }
    }
}
