//! Critical parameters of the distance to a curve known only by evaluation.
//!
//! Let `g = (C − p)·C'`, half the derivative of the squared distance. The search produces a
//! list of samples of the sign of `g`, by increasing parameter, dense enough that between
//! two neighbours `g` changes sign at most once. Extrema are then exactly the sign changes
//! of that list. Samples too small to have a certain sign are left out, so a double root
//! of `g` (no extremum) and a zone where `g` is rounding noise need no special handling,
//! and a corner is a sign change between the two one-sided samples at the break.
//!
//! Density is decided on a model: on an interval, `g` and `g'` at both ends and the integral
//! of `g` (from the squared distances) determine a quartic. Its miss at the middle of the
//! interval estimates the error of the models of the two halves. A half is finished when its
//! model, with that error allowed for, shows `g` to have one sign, or to be monotone, or to
//! turn just once (then the turning point is looked for); otherwise it is split again. The
//! coefficients of the model are kept in Bernstein form, where one sign of all the
//! coefficients proves one sign of the polynomial.

use super::conics::Root;
use super::root::crossing;
use super::vector::{add, dot, largest, norm, sub};
use super::{CurveView, P3, PARAMETRIC};

/// The search ran out of steps.
#[derive(Debug)]
pub struct NotConverged;

const EPS: f64 = f64::EPSILON;
/// Pieces the whole domain is at least cut into to begin with.
const FIRST_PIECES: usize = 32;
/// How far an unbounded curve is searched.
const REACH: f64 = 1e6;
/// Evaluations after which the search gives up.
const MAX_EVALUATIONS: usize = 2_000_000;

/// The stretch of parameters to search.
pub struct Range {
    pub lo: f64,
    pub hi: f64,
    pub open_lo: bool,
    pub open_hi: bool,
    /// The curve's period, if any.
    pub period: Option<f64>,
    /// `hi` is `lo` one period on: the two are the same point of the curve.
    pub cyclic: bool,
}

pub struct Outcome {
    /// The range really searched (open ends replaced).
    pub lo: f64,
    pub hi: f64,
    /// `None` when the distance does not vary.
    pub roots: Option<Vec<Root>>,
}

#[derive(Clone, Copy)]
struct Node {
    t: f64,
    /// `C − p`, `C'`, `C''`.
    q: P3,
    v: P3,
    a: P3,
    speed: f64,
    size: f64,
    /// `g`, `g'` and what rounding may have done to them.
    g: f64,
    d: f64,
    g_noise: f64,
    d_noise: f64,
}

impl Node {
    fn sign(&self) -> f64 {
        if self.g.abs() > self.g_noise {
            self.g.signum()
        } else {
            0.0
        }
    }
}

struct Search<'a> {
    curve: &'a dyn CurveView,
    p: P3,
    evaluations: usize,
    samples: Vec<Node>,
}

pub fn search(curve: &dyn CurveView, p: P3, range: &Range) -> Result<Outcome, NotConverged> {
    let mut s = Search { curve, p, evaluations: 0, samples: Vec::with_capacity(256) };

    let (mut lo, mut hi) = (range.lo, range.hi);
    let (open_lo, open_hi) = (range.open_lo, range.open_hi);
    let anchor = if !open_lo {
        lo
    } else if !open_hi {
        hi
    } else {
        0.0
    };
    if open_lo {
        lo = s.reach(anchor, -1.0)?;
    }
    if open_hi {
        hi = s.reach(anchor, 1.0)?;
    }

    let edges = s.edges(lo, hi, anchor, range);
    s.sample(&edges)?;

    let strong: Vec<Node> = s.samples.iter().copied().filter(|n| n.sign() != 0.0).collect();
    let (Some(&head), Some(&tail)) = (strong.first(), strong.last()) else {
        return Ok(Outcome { lo, hi, roots: None });
    };
    let mut roots = Vec::new();
    for pair in strong.windows(2) {
        if pair[0].sign() != pair[1].sign() {
            roots.push(s.root_between(&pair[0], &pair[1])?);
        }
    }
    if range.cyclic {
        if tail.sign() != head.sign() {
            let mut before = tail;
            before.t -= hi - lo;
            roots.push(s.root_between(&before, &head)?);
        }
    } else {
        // A zero of g at a bounded end, or just beyond it, has no sign change inside.
        let (first, last) = (s.samples[0], s.samples[s.samples.len() - 1]);
        if !open_lo && zero_at_end(&first, &roots) && first.d.signum() == head.sign() {
            roots.push((lo, first.d > 0.0));
        }
        if !open_hi && zero_at_end(&last, &roots) && last.d.signum() != tail.sign() {
            roots.push((hi, last.d > 0.0));
        }
    }
    Ok(Outcome { lo, hi, roots: Some(roots) })
}

/// Whether `g`, continued with its slope, vanishes within PARAMETRIC of `end`, and no root
/// was found there already.
fn zero_at_end(end: &Node, roots: &[Root]) -> bool {
    end.g.abs() <= end.d.abs() * PARAMETRIC + end.g_noise
        && end.d.abs() > end.d_noise
        && roots.iter().all(|r| (r.0 - end.t).abs() > PARAMETRIC)
}

/// Bernstein coefficients on `[0, 1]` of the quartic `h·g`.
fn model(a: &Node, b: &Node) -> [f64; 5] {
    let h = b.t - a.t;
    let (c0, c4) = (h * a.g, h * b.g);
    let c1 = c0 + 0.25 * h * h * a.d;
    let c3 = c4 - 0.25 * h * h * b.d;
    // Half the difference of the squared distances, as a product so that little cancels;
    // the integral of a polynomial in Bernstein form is the mean of its coefficients.
    let integral = 0.5 * dot(sub(b.q, a.q), add(a.q, b.q));
    [c0, c1, 5.0 * integral - (c0 + c1 + c3 + c4), c3, c4]
}

/// 1 or −1 if all of `xs` are beyond `margin` on that side, else 0.
fn common_sign(xs: &[f64], margin: f64) -> f64 {
    if xs.iter().all(|&x| x > margin) {
        1.0
    } else if xs.iter().all(|&x| x < -margin) {
        -1.0
    } else {
        0.0
    }
}

/// Whether the samples see all of the curve's movement between them: the chord must agree
/// with the integral of the velocity as the ends give it. Guards against samples in step
/// with a curve that repeats (whole turns of a helix).
fn resolved(a: &Node, b: &Node) -> bool {
    let h = b.t - a.t;
    let mut miss = [0.0; 3];
    for i in 0..3 {
        let expected = 0.5 * h * (a.v[i] + b.v[i]) - h * h / 12.0 * (b.a[i] - a.a[i]);
        miss[i] = b.q[i] - a.q[i] - expected;
    }
    norm(miss) <= 0.05 * h * a.speed.max(b.speed) + 64.0 * EPS * a.size.max(b.size)
}

impl Search<'_> {
    fn node(&mut self, t: f64) -> Result<Node, NotConverged> {
        self.evaluations += 1;
        if self.evaluations > MAX_EVALUATIONS {
            return Err(NotConverged);
        }
        let (c, v, a) = self.curve.d2(t);
        let q = sub(c, self.p);
        let speed = norm(v);
        let size = largest(c) + largest(self.p);
        let g = dot(q, v);
        let d = dot(v, v) + dot(q, a);
        let node = Node {
            t,
            q,
            v,
            a,
            speed,
            size,
            g,
            d,
            g_noise: EPS * (32.0 * size * speed + 4.0 * t.abs() * d.abs()),
            d_noise: 32.0 * EPS * (size * norm(a) + speed * speed),
        };
        if dot(q, q).is_finite() && g.is_finite() && d.is_finite() && node.g_noise.is_finite() && node.d_noise.is_finite() {
            Ok(node)
        } else {
            Err(NotConverged)
        }
    }

    /// The node at `t` as the curve is on one side of it (`offset` signed, tiny).
    fn node_beside(&mut self, t: f64, offset: f64) -> Result<Node, NotConverged> {
        let mut node = self.node(t + offset)?;
        node.t = t;
        Ok(node)
    }

    /// The far end of an open range: REACH away, or less where the curve overflows there.
    fn reach(&mut self, anchor: f64, direction: f64) -> Result<f64, NotConverged> {
        let mut distance = REACH;
        for _ in 0..60 {
            let t = anchor + direction * distance;
            if self.node(t).is_ok() {
                return Ok(t);
            }
            distance *= 0.5;
        }
        Err(NotConverged)
    }

    /// The parameters the search is first cut at, and whether the curve may be less smooth
    /// there.
    fn edges(&self, lo: f64, hi: f64, anchor: f64, range: &Range) -> Vec<(f64, bool)> {
        let mut inner: Vec<(f64, bool)> = Vec::new();
        let mut breaks = self.curve.breaks();
        if let Some(period) = range.period {
            // The curve's own seam may be a corner too.
            breaks.push(self.curve.domain().0);
            for b in breaks {
                let turns = ((lo - b) / period).floor();
                for k in 0..3 {
                    inner.push((b + (turns + k as f64) * period, true));
                }
            }
        } else {
            inner.extend(breaks.into_iter().map(|b| (b, true)));
        }
        // An open range is long; look closer near where it starts.
        let mut decade = 1.0;
        while (range.open_lo || range.open_hi) && decade < REACH {
            inner.push((anchor - decade, false));
            inner.push((anchor + decade, false));
            decade *= 10.0;
        }
        let gap = 0.5 * PARAMETRIC;
        inner.retain(|e| e.0 > lo + gap && e.0 < hi - gap);
        inner.sort_by(|x, y| x.0.total_cmp(&y.0));

        let mut edges = vec![(lo, range.cyclic)];
        for edge in inner {
            let top = edges.len() - 1;
            if top > 0 && edge.0 - edges[top].0 <= gap {
                edges[top].1 |= edge.1;
            } else {
                edges.push(edge);
            }
        }
        edges.push((hi, range.cyclic));
        edges
    }

    fn sample(&mut self, edges: &[(f64, bool)]) -> Result<(), NotConverged> {
        let stretches = edges.len() - 1;
        let pieces = FIRST_PIECES.div_ceil(stretches).max(2);
        let mut carried: Option<Node> = None;
        for pair in edges.windows(2) {
            let ((from, from_break), (to, to_break)) = (pair[0], pair[1]);
            let length = to - from;
            let beside = |t: f64| 1e-14 * length + 4.0 * EPS * t.abs();
            let mut previous = match carried {
                Some(node) => node,
                None => {
                    let offset = if from_break { beside(from) } else { 0.0 };
                    let node = self.node_beside(from, offset)?;
                    self.samples.push(node);
                    node
                }
            };
            for i in 1..=pieces {
                let node = if i < pieces {
                    self.node(from + length * (i as f64 / pieces as f64))?
                } else {
                    let offset = if to_break { -beside(to) } else { 0.0 };
                    self.node_beside(to, offset)?
                };
                self.explore(&previous, &node, 0)?;
                self.samples.push(node);
                previous = node;
            }
            carried = if to_break { None } else { Some(previous) };
        }
        Ok(())
    }

    /// Adds the samples needed strictly between `a` and `b`.
    fn explore(&mut self, a: &Node, b: &Node, depth: u32) -> Result<(), NotConverged> {
        let h = b.t - a.t;
        let m = self.node(a.t + 0.5 * h)?;
        let c = model(a, b);
        let value = (c[0] + 4.0 * c[1] + 6.0 * c[2] + 4.0 * c[3] + c[4]) / 16.0;
        let slope = 0.5 * (c[4] - c[0]) + (c[3] - c[1]);
        // If g is a quintic the value agrees whatever the error, only the slope tells:
        // the error is then k·x²(1−x)²(x−½), at most 0.143 times its slope at ½. A half's
        // model is some 32 times better than the whole's; a factor 8 is counted on.
        let miss = 2.0 * (value - h * m.g).abs() + 0.25 * (slope - h * h * m.d).abs();
        self.finish_half(a, &m, miss / 8.0, depth)?;
        self.samples.push(m);
        self.finish_half(&m, b, miss / 8.0, depth)
    }

    fn finish_half(&mut self, a: &Node, b: &Node, error: f64, depth: u32) -> Result<(), NotConverged> {
        let h = b.t - a.t;
        if resolved(a, b) {
            let c = model(a, b);
            let noise = h * a.g_noise.max(b.g_noise);
            let unsure = error + noise;
            if common_sign(&c, unsure) != 0.0 {
                return Ok(());
            }
            let rise = [c[1] - c[0], c[2] - c[1], c[3] - c[2], c[4] - c[3]];
            let slope_noise = h * h * a.d_noise.max(b.d_noise);
            if common_sign(&rise, 0.25 * (8.0 * unsure + slope_noise)) != 0.0 {
                return Ok(());
            }
            let bend = [rise[1] - rise[0], rise[2] - rise[1], rise[3] - rise[2]];
            let side = common_sign(&bend, 64.0 / 12.0 * unsure);
            if side != 0.0 {
                return self.look_at_turn(a, b, side);
            }
            // Nothing but noise: no use in looking closer. The allowance grows with depth
            // so that a curve noisier than assumed does not send the search astray.
            let patience = 4.0 * noise * f64::from((depth + 1) * (depth + 1));
            if error <= patience && c.iter().all(|x| x.abs() <= patience) {
                return Ok(());
            }
        }
        let finest = (0.125 * PARAMETRIC).max(32.0 * EPS * a.t.abs().max(b.t.abs()));
        if h <= finest {
            return Ok(());
        }
        self.explore(a, b, depth + 1)
    }

    /// `g·side` is convex between `a` and `b`. If it dips below zero between ends that are
    /// not below zero, adds a sample from the dip.
    fn look_at_turn(&mut self, a: &Node, b: &Node, side: f64) -> Result<(), NotConverged> {
        let below = |n: &Node| n.g * side < -n.g_noise;
        if below(a) || below(b) || a.d * side >= 0.0 || b.d * side <= 0.0 {
            return Ok(());
        }
        let (mut lo, mut hi) = (*a, *b);
        for round in 0..60 {
            let width = hi.t - lo.t;
            let (g1, g2) = (lo.g * side, hi.g * side);
            let (d1, d2) = (lo.d * side, hi.d * side);
            // A convex function lies above its tangents, so above where the two meet.
            let meet = (g1 - g2 + d2 * width) / (d2 - d1);
            if g1 + d1 * meet >= -lo.g_noise.max(hi.g_noise) || width <= 1e-3 * PARAMETRIC {
                return Ok(());
            }
            let part = if round % 3 == 2 { 0.5 } else { (-d1 / (d2 - d1)).clamp(0.02, 0.98) };
            let m = self.node(lo.t + part * width)?;
            if below(&m) {
                self.samples.push(m);
                return Ok(());
            }
            if m.d * side < 0.0 {
                lo = m;
            } else {
                hi = m;
            }
        }
        Ok(())
    }

    /// The zero of `g` between two samples of opposite sign.
    fn root_between(&mut self, a: &Node, b: &Node) -> Result<Root, NotConverged> {
        let is_minimum = a.g < 0.0;
        if b.t <= a.t {
            return Ok((b.t, is_minimum));
        }
        let up = if is_minimum { 1.0 } else { -1.0 };
        let start = a.t + (b.t - a.t) * (a.g.abs() / (a.g.abs() + b.g.abs()));
        let mut failed = None;
        let t = crossing(a.t, b.t, start, |t| match self.node(t) {
            Ok(n) => (up * n.g, up * n.d, n.g_noise / 16.0),
            Err(failure) => {
                failed = Some(failure);
                (0.0, 1.0, 0.0)
            }
        });
        match failed {
            Some(failure) => Err(failure),
            None => Ok((t, is_minimum)),
        }
    }
}
