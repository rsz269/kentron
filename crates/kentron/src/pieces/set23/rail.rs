//! A guide cut by moving planes: finding the meetings of a plane with it, and following one
//! meeting as the plane moves.
//!
//! With the plane through `p` square to the unit vector `d`, the *height* of guide parameter
//! `u` is `(G(u) − p) · d`; a meeting is a zero of the height, and it is *rising* where the
//! height goes from negative to positive with `u`. While a meeting moves continuously
//! without meeting another it keeps its sense, so when the plane has moved a little the
//! sign of the height at the old parameter says on which side the meeting has gone, and the
//! first zero that way is it. Where a meeting ends (two of opposite sense merge, or an open
//! guide ends), the first zero found that way does not come closer as the plane's move is
//! made smaller: that is how a loss is told from a fast move.

use super::measure::{breaks, resolution, settle};
use super::vector::{dot, norm, sub, unit};
use super::{Path, P3};

/// What is kept of a guide between calls.
pub(crate) struct Mesh {
    /// Parameters over the whole range, corners among them, between which the guide turns
    /// little.
    pub knots: Vec<f64>,
    /// Size of the configuration (set by the owner), the measure for tolerances.
    pub size: f64,
}

const CELLS: usize = 24;
const MESH_DEPTH: u32 = 12;
/// Cosine of the turn allowed between neighbouring samples in a cell (0.12 radians).
const LITTLE_TURN: f64 = 0.9928;

impl Mesh {
    pub(crate) fn new(guide: &dyn Path) -> Mesh {
        let ends = breaks(guide);
        let mut knots = vec![ends[0]];
        for w in ends.windows(2) {
            let at = |i: usize| if i == CELLS { w[1] } else { w[0] + (w[1] - w[0]) * i as f64 / CELLS as f64 };
            let mut pending: Vec<(f64, f64, u32)> = (0..CELLS).rev().map(|i| (at(i), at(i + 1), 0)).collect();
            while let Some((a, b, depth)) = pending.pop() {
                if depth < MESH_DEPTH && turns(guide, a, b, depth) {
                    let m = 0.5 * (a + b);
                    pending.push((m, b, depth + 1));
                    pending.push((a, m, depth + 1));
                } else {
                    knots.push(b);
                }
            }
        }
        Mesh { knots, size: 0.0 }
    }
}

/// Whether the guide turns too much between `a` and `b`. The samples are unevenly spaced so
/// that a periodic guide does not show the same direction at all of them.
fn turns(guide: &dyn Path, a: f64, b: f64, depth: u32) -> bool {
    let mut before: Option<P3> = None;
    for x in [1e-6, 0.21, 0.47, 0.78, 1.0 - 1e-6] {
        match unit(guide.d2(a + x * (b - a)).1) {
            None => return depth < 6,
            Some(d) => {
                if let Some(e) = before {
                    if dot(d, e) < LITTLE_TURN {
                        return true;
                    }
                }
                before = Some(d);
            }
        }
    }
    false
}

#[derive(Clone, Copy)]
pub(crate) struct Meeting {
    pub u: f64,
    pub rising: bool,
}

/// A followed meeting at spine parameter `t`. On a closed guide `u` runs on past the range's
/// ends.
#[derive(Clone, Copy)]
pub(crate) struct Node {
    pub t: f64,
    pub u: f64,
    pub heading: P3,
    pub rising: bool,
}

/// A plane for each value of a parameter: point and unit normal.
pub(crate) type Planes<'a> = &'a dyn Fn(f64) -> (P3, P3);

pub(crate) struct Rail<'a> {
    guide: &'a dyn Path,
    mesh: &'a Mesh,
    first: f64,
    last: f64,
    closed: bool,
}

impl<'a> Rail<'a> {
    pub(crate) fn new(guide: &'a dyn Path, mesh: &'a Mesh) -> Rail<'a> {
        let (first, last) = guide.range();
        Rail { guide, mesh, first, last, closed: guide.closed() }
    }

    /// The parameter within the guide's range that stands for `u`.
    fn within(&self, u: f64) -> f64 {
        if u >= self.first && u <= self.last {
            u
        } else if self.closed {
            (self.first + (u - self.first).rem_euclid(self.last - self.first)).min(self.last)
        } else {
            u.max(self.first).min(self.last)
        }
    }

    pub(crate) fn point(&self, u: f64) -> P3 {
        self.guide.d2(self.within(u)).0
    }

    /// Height over the plane, and its rate with `u`.
    fn height(&self, p: P3, d: P3, u: f64) -> (f64, f64) {
        let (g, v, _) = self.guide.d2(self.within(u));
        (dot(sub(g, p), d), dot(v, d))
    }

    /// Heights under this count as none, at an open guide's ends and where a plane touches.
    fn slack(&self) -> f64 {
        1e-9 * self.mesh.size
    }

    fn floor(&self) -> f64 {
        resolution(self.first, self.last)
    }

    /// How far from `u` a meeting may be sought in one move of the plane: about a cell.
    fn window(&self, u: f64, forward: bool) -> f64 {
        let k = &self.mesh.knots;
        let cells = k.len() - 1;
        let w = self.within(u);
        let i = k.partition_point(|x| *x <= w).max(1).min(cells) - 1;
        let j = match (forward, self.closed) {
            (true, true) => (i + 1) % cells,
            (true, false) => (i + 1).min(cells - 1),
            (false, true) => (i + cells - 1) % cells,
            (false, false) => i.saturating_sub(1),
        };
        (k[i + 1] - k[i]).max(k[j + 1] - k[j])
    }

    /// The zero, of the given sense, that a meeting at `from` has moved to for this plane;
    /// None where there is none within the window.
    fn moved(&self, p: P3, d: P3, from: f64, rising: bool) -> Option<f64> {
        let sense = if rising { 1.0 } else { -1.0 };
        let eval = |u: f64| {
            let (h, r) = self.height(p, d, u);
            (sense * h, sense * r)
        };
        let (start, rate) = eval(from);
        if start == 0.0 {
            return Some(from);
        }
        let forward = start < 0.0;
        let way = if forward { 1.0 } else { -1.0 };
        let window = self.window(from, forward);
        let mut limit = from + way * window;
        if !self.closed {
            limit = limit.max(self.first).min(self.last);
        }
        let least = (1e-12 * window).max(4.0 * self.floor());
        let mut stride = if rate > 0.0 { 1.25 * start.abs() / rate } else { window / 256.0 };
        stride = stride.min(window / 4.0).max(least);

        let (mut here, mut value) = (from, start);
        while here != limit {
            let mut next = here + way * stride;
            if way * (limit - next) <= 0.0 {
                next = limit;
            }
            let (v, _) = eval(next);
            if v == 0.0 {
                return Some(next);
            }
            if (v < 0.0) != forward {
                let (below, above) = if forward { (here, next) } else { (next, here) };
                return Some(settle(&eval, below, above, self.floor()));
            }
            here = next;
            value = v;
            stride *= 2.0;
        }
        let at_end = !self.closed && (here == self.first || here == self.last);
        if at_end && value.abs() <= self.slack() {
            return Some(here);
        }
        None
    }

    /// The meeting of `from` carried over to the plane `(p, d)` at `t` in one go; None where
    /// the plane has turned too much for that or the meeting is not found. A reversal of the
    /// direction (a cusp of the spine) leaves the plane as it was, and is accepted over
    /// distances up to `cusp`.
    pub(crate) fn hop(&self, plane: (P3, P3), from: &Node, t: f64, cusp: f64) -> Option<Node> {
        let (p, d) = plane;
        let agree = dot(d, from.heading);
        let rising = if agree > 0.97 {
            from.rising
        } else if agree < -0.97 && (t - from.t).abs() <= cusp {
            !from.rising
        } else {
            return None;
        };
        let u = self.moved(p, d, from.u, rising)?;
        Some(Node { t, u, heading: d, rising })
    }

    /// Follows the meeting `start` as the planes run from `start.t` to `to`, in steps of at
    /// most `stride`. Gives the nodes passed, `start` first, and whether it got to `to`.
    pub(crate) fn follow(&self, planes: Planes, start: Node, to: f64, stride: f64, cusp: f64) -> (Vec<Node>, bool) {
        let mut nodes = vec![start];
        let mut at = start;
        let least = (1e-13 * (to - start.t)).max(4.0 * resolution(start.t, to));
        let mut step = stride;
        while at.t < to {
            let target = if at.t + step >= to - least { to } else { at.t + step };
            let middle = 0.5 * (at.t + target);
            let pair = self
                .hop(planes(middle), &at, middle, cusp)
                .and_then(|m| self.hop(planes(target), &m, target, cusp).map(|e| (m, e)))
                .filter(|(m, e)| self.steady(at.u, m.u, e.u));
            match pair {
                Some((m, e)) => {
                    nodes.push(m);
                    nodes.push(e);
                    at = e;
                    step = (2.0 * step).min(stride);
                }
                None => {
                    if target - at.t <= least {
                        return (nodes, false);
                    }
                    step = 0.5 * (target - at.t);
                }
            }
        }
        (nodes, true)
    }

    /// Whether two moves over equal halves of a step look like continuous motion: a jump
    /// falls into one half whole, however small the step.
    fn steady(&self, a: f64, m: f64, b: f64) -> bool {
        let (x, y) = ((m - a).abs(), (b - m).abs());
        x.max(y) <= 0.9 * (x + y) || x + y <= 1e-9 * self.window(a, b >= a)
    }

    /// All meetings with a plane: those where the height changes sign (or is zero at a
    /// knot), and those that only just are (the plane touching the guide, or passing by an
    /// open guide's end, within the slack).
    fn meetings(&self, p: P3, d: P3) -> (Vec<Meeting>, Vec<Meeting>) {
        let (mut sure, mut slight) = (Vec::new(), Vec::new());
        let slack = self.slack();
        let k = &self.mesh.knots;
        let last_cell = k.len() - 2;
        let eval = |u: f64| self.height(p, d, u);
        let mut hb = eval(k[0]).0;
        for (i, w) in k.windows(2).enumerate() {
            let (a, b) = (w[0], w[1]);
            let ha = hb;
            hb = eval(b).0;
            let inset = 1e-6 * (b - a);
            let (ra, rb) = (eval(a + inset).1, eval(b - inset).1);
            if ha == 0.0 {
                sure.push(Meeting { u: a, rising: ra > 0.0 });
            } else if ha.abs() <= slack {
                let end = i == 0 && !self.closed;
                slight.push(Meeting { u: a, rising: !end || ra > 0.0 });
            }
            if i == last_cell {
                if hb == 0.0 {
                    sure.push(Meeting { u: b, rising: rb > 0.0 });
                } else if hb.abs() <= slack {
                    slight.push(Meeting { u: b, rising: self.closed || rb > 0.0 });
                }
            }
            if ha == 0.0 || hb == 0.0 {
                continue;
            }
            if (ha < 0.0) != (hb < 0.0) {
                sure.push(self.between(p, d, a, b, ha < 0.0));
                continue;
            }
            // Same side at both ends; a dip towards the plane between them may reach it.
            let side = if ha > 0.0 { 1.0 } else { -1.0 };
            if !(side * ra < 0.0 && side * rb > 0.0) {
                continue;
            }
            let (mut x, mut y) = (a, b);
            for _ in 0..60 {
                let m = 0.5 * (x + y);
                let (h, r) = eval(m);
                if side * h < 0.0 {
                    sure.push(self.between(p, d, a, m, ha < 0.0));
                    sure.push(self.between(p, d, m, b, h < 0.0));
                    break;
                }
                if side * r < 0.0 {
                    x = m;
                } else {
                    y = m;
                }
                if y - x <= self.floor() {
                    if h.abs() <= slack {
                        slight.push(Meeting { u: m, rising: true });
                    }
                    break;
                }
            }
        }
        (sure, slight)
    }

    /// The meeting between `a < b` where the height has opposite signs.
    fn between(&self, p: P3, d: P3, a: f64, b: f64, rising: bool) -> Meeting {
        let sense = if rising { 1.0 } else { -1.0 };
        let eval = |u: f64| {
            let (h, r) = self.height(p, d, u);
            (sense * h, sense * r)
        };
        let (below, above) = if rising { (a, b) } else { (b, a) };
        Meeting { u: settle(&eval, below, above, self.floor()), rising }
    }

    /// Whether the plane properly meets the guide.
    pub(crate) fn meets(&self, p: P3, d: P3) -> bool {
        !self.meetings(p, d).0.is_empty()
    }

    /// The meeting nearest the point `to`; of equally near ones, the first along the guide.
    pub(crate) fn nearest(&self, p: P3, d: P3, to: P3) -> Option<Meeting> {
        let (sure, slight) = self.meetings(p, d);
        let best = |list: &[Meeting]| {
            let mut found: Option<(Meeting, f64)> = None;
            for m in list {
                let far = norm(sub(self.point(m.u), to));
                if found.is_none_or(|(_, f)| far < f - self.slack()) {
                    found = Some((*m, far));
                }
            }
            found
        };
        match (best(&sure), best(&slight)) {
            // A slight one is often a sure one's neighbour, less exactly placed.
            (Some((m, f)), Some((n, g))) => Some(if g < f - 1e3 * self.slack() { n } else { m }),
            (Some((m, _)), None) | (None, Some((m, _))) => Some(m),
            (None, None) => None,
        }
    }
}
