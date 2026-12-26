//! E1: all the extrema of the distance between two curves.
//!
//! Lines and circles in special position have closed forms. A line against anything else
//! reduces to one equation in the other curve's parameter. The rest is a search over pairs
//! of curve pieces: pairs that cannot hold an extremum are dropped, pairs that can hold one
//! at most are solved by Newton's method, the others are cut in four.

use super::vector::{cross, dot, mul, norm, sub};
use super::{CurveView, Extrema, Extremum, Form, P3};
use crate::tolerance::UNBOUNDED;
use std::f64::consts::{PI, TAU};

const EPS: f64 = f64::EPSILON;
/// How far outside a range (relative to it) a solution still counts as lying at its end.
const SLACK: f64 = 1e-11;
/// Sine of the angle under which directions are parallel.
const PARALLEL: f64 = 1e-12;

pub fn run(a: &dyn CurveView, form_a: &Form, b: &dyn CurveView, form_b: &Form) -> Extrema {
    match (*form_a, *form_b) {
        (Form::Line { origin: o1, direction: d1 }, Form::Line { origin: o2, direction: d2 }) => line_line(a, o1, d1, b, o2, d2),
        (Form::Line { origin, direction }, Form::Circle { .. }) => line_circle(a, origin, direction, b, form_b),
        (Form::Circle { .. }, Form::Line { origin, direction }) => flip(line_circle(b, origin, direction, a, form_a)),
        (Form::Circle { .. }, Form::Circle { .. }) => circle_circle(a, form_a, b, form_b),
        (Form::Line { origin, direction }, Form::Other) => line_curve(a, origin, direction, b),
        (Form::Other, Form::Line { origin, direction }) => flip(line_curve(b, origin, direction, a)),
        _ => search(a, b),
    }
}

fn flip(found: Extrema) -> Extrema {
    match found {
        Extrema::Isolated(mut list) => {
            for e in &mut list {
                *e = Extremum { distance: e.distance, t1: e.t2, p1: e.p2, t2: e.t1, p2: e.p1 };
            }
            order(&mut list);
            Extrema::Isolated(list)
        }
        parallel => parallel,
    }
}

fn order(list: &mut [Extremum]) {
    list.sort_by(|x, y| x.distance.total_cmp(&y.distance).then(x.t1.total_cmp(&y.t1)).then(x.t2.total_cmp(&y.t2)));
}

// ----- Ranges and results ----------------------------------------------------------------

/// A parameter range, with the length by which differences in it are judged.
#[derive(Clone, Copy)]
struct Window {
    lo: f64,
    hi: f64,
    span: f64,
}

impl Window {
    /// `natural` bounds the length to judge by, for ranges far larger than what matters.
    fn new(curve: &dyn CurveView, natural: f64) -> Window {
        let (lo, hi) = curve.range();
        let (lo, hi) = (lo.max(-UNBOUNDED), hi.min(UNBOUNDED));
        Window { lo, hi, span: (hi - lo).min(natural) }
    }

    fn clamp(&self, t: f64) -> f64 {
        t.max(self.lo).min(self.hi)
    }

    fn slack(&self, t: f64) -> f64 {
        SLACK * self.span + 8.0 * EPS * t.abs()
    }

    /// `t` if in the range, or the end it is only by rounding outside of.
    fn admit(&self, t: f64) -> Option<f64> {
        let inside = self.clamp(t);
        ((t - inside).abs() <= self.slack(t)).then_some(inside)
    }

    fn is_empty(&self) -> bool {
        self.hi <= self.lo
    }
}

/// A solution: parameters on both curves.
#[derive(Clone, Copy)]
struct Root {
    x: [f64; 2],
    /// How well it is determined: ratio of the eigenvalues of the scaled second derivatives.
    ratio: f64,
    /// Curves tangent to each other at distance 0.
    touch: bool,
}

impl Root {
    fn sure(x: [f64; 2]) -> Root {
        Root { x, ratio: 1.0, touch: false }
    }

    /// The distance (relative to the spans) under which another solution is this one again.
    fn radius(&self) -> f64 {
        (64.0 * EPS / self.ratio).clamp(1e-9, 1e-4)
    }
}

/// Removes repetitions, evaluates and sorts. `closed` curves have their two ends identified.
fn conclude(a: &dyn CurveView, b: &dyn CurveView, mut roots: Vec<Root>, win: [Window; 2], closed: [bool; 2]) -> Extrema {
    for r in &mut roots {
        for k in 0..2 {
            if closed[k] && win[k].hi - r.x[k] <= 1e-12 * win[k].span {
                r.x[k] = win[k].lo;
            }
        }
    }
    roots.sort_by(|p, q| {
        q.touch.cmp(&p.touch).then(q.ratio.total_cmp(&p.ratio)).then(p.x[0].total_cmp(&q.x[0])).then(p.x[1].total_cmp(&q.x[1]))
    });
    let mut kept: Vec<Root> = Vec::new();
    for r in roots {
        let again = kept.iter().any(|k| {
            let near = r.radius().max(k.radius());
            (0..2).all(|i| {
                let apart = (r.x[i] - k.x[i]).abs();
                let apart = if closed[i] { apart.min((win[i].hi - win[i].lo - apart).abs()) } else { apart };
                apart <= near * win[i].span
            })
        });
        if !again {
            kept.push(r);
        }
    }
    let mut list: Vec<Extremum> = kept
        .iter()
        .map(|r| {
            let (p1, p2) = (a.d2(r.x[0]).0, b.d2(r.x[1]).0);
            Extremum { distance: norm(sub(p1, p2)), t1: r.x[0], p1, t2: r.x[1], p2 }
        })
        .collect();
    order(&mut list);
    Extrema::Isolated(list)
}

// ----- Closed forms ----------------------------------------------------------------------

fn line_line(a: &dyn CurveView, o1: P3, d1: P3, b: &dyn CurveView, o2: P3, d2: P3) -> Extrema {
    let w = sub(o2, o1);
    let n = cross(d1, d2);
    let far = norm(w) + 1e-4 * (norm(o1) + norm(o2));
    if norm(n) > PARALLEL * norm(d1) * norm(d2) {
        // o1 + s d1 - o2 - t d2 is along n; crossing with d2 or d1 leaves one unknown.
        let nn = dot(n, n);
        let s = dot(cross(w, d2), n) / nn;
        let t = dot(cross(w, d1), n) / nn;
        let win = [Window::new(a, far + s.abs()), Window::new(b, far + t.abs())];
        let roots = match (win[0].admit(s), win[1].admit(t)) {
            (Some(s), Some(t)) => vec![Root::sure([s, t])],
            _ => vec![],
        };
        return conclude(a, b, roots, win, [false; 2]);
    }

    // Parallel: the foot on the first line of the second's point t is at `start + rate t`.
    let dd = dot(d1, d1);
    let start = dot(w, d1) / dd;
    let rate = dot(d2, d1) / dd;
    let distance = norm(sub(w, mul(d1, start)));
    let win = [Window::new(a, f64::INFINITY), Window::new(b, f64::INFINITY)];
    let (e0, e1) = (start + rate * win[1].lo, start + rate * win[1].hi);
    let from = win[0].lo.max(e0.min(e1));
    let to = win[0].hi.min(e0.max(e1));
    let unit = win[0].span.min((e1 - e0).abs());
    let unit = if unit < 0.01 * UNBOUNDED { unit } else { far + 1.0 };
    let slack = SLACK * unit + 8.0 * EPS * from.abs().min(to.abs());
    if to - from > slack {
        Extrema::Parallel { distance }
    } else if to - from >= -slack {
        // End to end: one pair only.
        let s = win[0].clamp(0.5 * (from + to));
        let t = win[1].clamp((s - start) / rate);
        conclude(a, b, vec![Root::sure([s, t])], win, [false; 2])
    } else {
        Extrema::Isolated(vec![])
    }
}

/// The parameter in the range of a circle for an angle; a full circle's seam is its start.
fn on_turn(angle: f64, win: &Window) -> Option<f64> {
    let slack = 1e-12 * win.span + 8.0 * EPS * win.lo.abs().max(win.hi.abs());
    let t = win.lo + (angle - win.lo).rem_euclid(TAU);
    if t - TAU >= win.lo - slack {
        Some(win.lo)
    } else if t <= win.hi + slack {
        Some(t.min(win.hi))
    } else {
        None
    }
}

fn full_turn(win: &Window) -> bool {
    win.hi - win.lo >= TAU - 1e-9
}

fn line_circle(line: &dyn CurveView, origin: P3, direction: P3, circle: &dyn CurveView, form: &Form) -> Extrema {
    let Form::Circle { center, x, y, normal, radius } = *form else {
        return line_curve(line, origin, direction, circle);
    };
    let size = norm(direction);
    let d = mul(direction, 1.0 / size);
    let w = sub(center, origin);
    let along = dot(w, d);
    let rounding = 8.0 * EPS * (norm(center) + norm(origin) + norm(w));
    let win = [Window::new(line, (radius + norm(w)) / size), Window::new(circle, f64::INFINITY)];

    if norm(cross(d, normal)) <= PARALLEL && norm(sub(w, mul(d, along))) <= 1e-12 * radius + rounding {
        return match win[0].admit(along / size) {
            Some(_) => Extrema::Parallel { distance: radius },
            None => Extrema::Isolated(vec![]),
        };
    }
    if dot(d, normal).abs() > PARALLEL {
        return line_curve(line, origin, direction, circle);
    }

    // The line is parallel to the circle's plane. Seen from above, the segment is square to
    // both when it is along the radius square to the line, or when it vanishes: where the
    // line passes over the circle.
    let e = cross(normal, d);
    let offset = -dot(w, e);
    let toward = dot(e, y).atan2(dot(e, x));
    let mut angles = vec![toward, toward + PI];
    if radius - offset.abs() > 8.0 * EPS * (radius + offset.abs()) + rounding {
        let half = ((radius - offset) * (radius + offset)).sqrt().atan2(offset);
        angles.push(toward + half);
        angles.push(toward - half);
    }
    let mut roots = Vec::new();
    for angle in angles {
        let (sin, cos) = angle.sin_cos();
        let foot = (along + radius * (cos * dot(x, d) + sin * dot(y, d))) / size;
        if let (Some(s), Some(t)) = (win[0].admit(foot), on_turn(angle, &win[1])) {
            roots.push(Root::sure([s, t]));
        }
    }
    let closed = [false, full_turn(&win[1])];
    conclude(line, circle, roots, win, closed)
}

fn circle_circle(a: &dyn CurveView, form_a: &Form, b: &dyn CurveView, form_b: &Form) -> Extrema {
    let (
        Form::Circle { center: c1, x: x1, y: y1, normal: n1, radius: r1 },
        Form::Circle { center: c2, x: x2, y: y2, normal: n2, radius: r2 },
    ) = (*form_a, *form_b)
    else {
        return search(a, b);
    };
    if norm(cross(n1, n2)) > PARALLEL {
        return search(a, b);
    }
    let win = [Window::new(a, f64::INFINITY), Window::new(b, f64::INFINITY)];
    let closed = [full_turn(&win[0]), full_turn(&win[1])];
    let w = sub(c2, c1);
    let height = dot(w, n1);
    let flat = sub(w, mul(n1, height));
    let d = norm(flat);
    let rounding = 8.0 * EPS * (norm(c1) + norm(c2) + r1 + r2);
    let mut roots = Vec::new();

    if d <= 1e-12 * (r1 + r2) + rounding {
        // One axis. Radii at one angle, or at opposite ones, face each other all along the
        // stretch common to both arcs.
        let sense = if dot(cross(x1, y1), cross(x2, y2)) >= 0.0 { 1.0 } else { -1.0 };
        let zero = dot(x1, y2).atan2(dot(x1, x2));
        for (turn, distance) in [(0.0, height.hypot(r1 - r2)), (PI, height.hypot(r1 + r2))] {
            if !roots.is_empty() {
                // Arcs facing each other only end to end: that is their nearest pair.
                break;
            }
            // The second arc as angles on the first circle.
            let e0 = sense * (win[1].lo - zero - turn);
            let e1 = sense * (win[1].hi - zero - turn);
            let length = win[1].hi - win[1].lo;
            let base = win[0].lo + (e0.min(e1) - win[0].lo).rem_euclid(TAU) - TAU;
            let slack = SLACK * win[0].span.min(length) + 16.0 * EPS * win[0].hi.abs().max(TAU);
            for lap in 0..3 {
                let from = win[0].lo.max(base + TAU * lap as f64);
                let to = win[0].hi.min(base + TAU * lap as f64 + length);
                if to - from > slack {
                    return Extrema::Parallel { distance };
                }
                if to - from >= -slack {
                    let s = win[0].clamp(0.5 * (from + to));
                    let near = on_turn(zero + turn + sense * s, &win[1]);
                    // At the ends the slack may be a little larger than `on_turn` allows.
                    let t = near.unwrap_or(if (s - (base + TAU * lap as f64)).abs() < 1e-6 {
                        if sense > 0.0 { win[1].lo } else { win[1].hi }
                    } else if sense > 0.0 {
                        win[1].hi
                    } else {
                        win[1].lo
                    });
                    roots.push(Root::sure([s, t]));
                }
            }
        }
        return conclude(a, b, roots, win, closed);
    }

    // Parallel planes. Seen from above, the segment is along the line of the centres, or
    // vanishes where the circles cross.
    let e = mul(flat, 1.0 / d);
    let angle1 = |v: P3| dot(v, y1).atan2(dot(v, x1));
    let angle2 = |v: P3| dot(v, y2).atan2(dot(v, x2));
    let mut pairs = Vec::new();
    for u in [e, mul(e, -1.0)] {
        for v in [e, mul(e, -1.0)] {
            pairs.push((angle1(u), angle2(v)));
        }
    }
    let apart = r1 + r2 - d;
    let nested = d - (r1 - r2).abs();
    if apart > rounding + 8.0 * EPS * d && nested > rounding + 8.0 * EPS * d {
        let forth = 0.5 * (d + (r1 - r2) * (r1 + r2) / d);
        let aside = (apart * (r1 + r2 + d) * nested * (d + (r1 - r2).abs())).sqrt() / (2.0 * d);
        let f = cross(n1, e);
        for side in [aside, -aside] {
            let v1 = [0, 1, 2].map(|i| e[i] * forth + f[i] * side);
            let v2 = [0, 1, 2].map(|i| e[i] * (forth - d) + f[i] * side);
            pairs.push((angle1(v1), angle2(v2)));
        }
    }
    for (p, q) in pairs {
        if let (Some(s), Some(t)) = (on_turn(p, &win[0]), on_turn(q, &win[1])) {
            roots.push(Root::sure([s, t]));
        }
    }
    conclude(a, b, roots, win, closed)
}

// ----- Pieces of a curve -----------------------------------------------------------------

#[derive(Clone, Copy)]
struct Sample {
    t: f64,
    p: P3,
    d: P3,
    dd: P3,
}

impl Sample {
    fn of(curve: &dyn CurveView, t: f64) -> Sample {
        let (p, d, dd) = curve.d2(t);
        Sample { t, p, d, dd }
    }
}

/// A stretch of a curve, known at its ends and middle.
#[derive(Clone, Copy)]
struct Piece {
    a: Sample,
    m: Sample,
    b: Sample,
    /// Half its length in the parameter.
    h: f64,
    /// How far points and first derivatives stray from those in the middle.
    reach: f64,
    swing: f64,
    /// The first derivative does not follow from the second: a corner is likely inside.
    rough: bool,
    kids: Option<usize>,
}

impl Piece {
    fn new(a: Sample, m: Sample, b: Sample) -> Piece {
        let h = 0.5 * (b.t - a.t);
        let reach = norm(sub(a.p, m.p)).max(norm(sub(b.p, m.p)));
        let swing = norm(sub(a.d, m.d)).max(norm(sub(b.d, m.d)));
        // Simpson's rule for the change of the first derivative.
        let astray = [0, 1, 2].map(|i| b.d[i] - a.d[i] - h / 3.0 * (a.dd[i] + 4.0 * m.dd[i] + b.dd[i]));
        let rough = norm(astray) > 0.5 * swing + 1e-9 * norm(m.d);
        Piece { a, m, b, h, reach: 1.1 * reach, swing: 1.2 * swing, rough, kids: None }
    }

    /// Whether the middle is far from where the ends' points and tangents lead to expect it.
    fn surprising(&self) -> bool {
        let astray = [0, 1, 2].map(|i| self.m.p[i] - 0.5 * (self.a.p[i] + self.b.p[i]) - 0.25 * self.h * (self.a.d[i] - self.b.d[i]));
        norm(astray) > 0.05 * self.reach || self.swing > 0.7 * norm(self.m.d)
    }
}

/// The pieces of one curve, cut further on demand; each cut is evaluated once.
struct Tree<'a> {
    curve: &'a dyn CurveView,
    pieces: Vec<Piece>,
    roots: Vec<usize>,
}

impl<'a> Tree<'a> {
    fn new(curve: &'a dyn CurveView, win: &Window) -> Tree<'a> {
        const FIRST: usize = 20;
        const MOST: usize = 120;
        let at = |i: usize| {
            let t = if i == 2 * FIRST { win.hi } else { win.lo + (win.hi - win.lo) * (i as f64 / (2 * FIRST) as f64) };
            Sample::of(curve, t)
        };
        let samples: Vec<Sample> = (0..=2 * FIRST).map(at).collect();
        let pieces = (0..FIRST).map(|i| Piece::new(samples[2 * i], samples[2 * i + 1], samples[2 * i + 2])).collect();
        let mut tree = Tree { curve, pieces, roots: Vec::new() };
        // Breadth first, so that the allowance is shared fairly.
        let mut level: Vec<usize> = (0..FIRST).collect();
        for _ in 0..5 {
            let mut next = Vec::new();
            for i in level {
                if tree.pieces[i].surprising() && tree.roots.len() + next.len() < MOST {
                    let k = tree.kids(i);
                    next.push(k);
                    next.push(k + 1);
                } else {
                    tree.roots.push(i);
                }
            }
            level = next;
        }
        tree.roots.extend(level);
        tree
    }

    /// The two halves of a piece: the index of the first, the second following it.
    fn kids(&mut self, i: usize) -> usize {
        if let Some(k) = self.pieces[i].kids {
            return k;
        }
        let Piece { a, m, b, .. } = self.pieces[i];
        let left = Sample::of(self.curve, 0.5 * (a.t + m.t));
        let right = Sample::of(self.curve, 0.5 * (m.t + b.t));
        let k = self.pieces.len();
        self.pieces.push(Piece::new(a, left, m));
        self.pieces.push(Piece::new(m, right, b));
        self.pieces[i].kids = Some(k);
        k
    }

    /// The largest value of a quantity over the samples taken so far.
    fn most(&self, f: impl Fn(&Sample) -> f64) -> f64 {
        self.pieces.iter().flat_map(|p| [f(&p.a), f(&p.m), f(&p.b)]).fold(0.0, f64::max)
    }

    fn is_closed(&self, win: &Window) -> bool {
        let start = Sample::of(self.curve, win.lo).p;
        let end = Sample::of(self.curve, win.hi).p;
        norm(sub(start, end)) <= 1e-9 * self.most(|s| norm(sub(s.p, start)))
    }
}

// ----- Solving for one pair --------------------------------------------------------------

/// Half the squared distance as a function of both parameters, these counted in spans.
struct Duel<'a> {
    curves: [&'a dyn CurveView; 2],
    win: [Window; 2],
    /// The size of the configuration, and the error to expect in lengths.
    extent: f64,
    fuzz: f64,
}

struct Local {
    one: Sample,
    two: Sample,
    gap: P3,
    /// First and second derivatives (11, 12, 22).
    f: [f64; 2],
    h: [f64; 3],
    /// The error to expect in `f`.
    noise: f64,
}

struct Axes {
    big: f64,
    small: f64,
    along_big: [f64; 2],
    along_small: [f64; 2],
}

/// Eigenvalues (the larger in magnitude first) and eigenvectors of a symmetric matrix.
fn axes(h: [f64; 3]) -> Option<Axes> {
    let mean = 0.5 * (h[0] + h[2]);
    let half = 0.5 * (h[0] - h[2]);
    let radius = half.hypot(h[1]);
    let big = if mean >= 0.0 { mean + radius } else { mean - radius };
    if big == 0.0 || !big.is_finite() {
        return None;
    }
    let small = (h[0] * h[2] - h[1] * h[1]) / big;
    let (sin, cos) = (0.5 * h[1].atan2(half)).sin_cos();
    let (upper, lower) = ([cos, sin], [-sin, cos]);
    let (along_big, along_small) = if mean >= 0.0 { (upper, lower) } else { (lower, upper) };
    Some(Axes { big, small, along_big, along_small })
}

fn second_derivatives(one: &Sample, two: &Sample) -> [f64; 3] {
    let gap = sub(one.p, two.p);
    [dot(one.d, one.d) + dot(gap, one.dd), -dot(one.d, two.d), dot(two.d, two.d) - dot(gap, two.dd)]
}

impl Duel<'_> {
    fn local(&self, x: [f64; 2]) -> Local {
        let one = Sample::of(self.curves[0], x[0]);
        let two = Sample::of(self.curves[1], x[1]);
        let gap = sub(one.p, two.p);
        let [r, q] = [self.win[0].span, self.win[1].span];
        let h = second_derivatives(&one, &two);
        Local {
            f: [r * dot(gap, one.d), -q * dot(gap, two.d)],
            h: [r * r * h[0], r * q * h[1], q * q * h[2]],
            noise: self.fuzz * (r * norm(one.d) + q * norm(two.d)),
            one,
            two,
            gap,
        }
    }

    fn moved(&self, x: [f64; 2], step: [f64; 2]) -> [f64; 2] {
        [0, 1].map(|i| self.win[i].clamp(x[i] + step[i] * self.win[i].span))
    }

    /// Newton's method for a stationary pair. Directions in which the second derivative
    /// vanishes are left alone, so that it also lands on a continuum of solutions.
    fn descend(&self, start: [f64; 2]) -> Option<Root> {
        let mut x = start;
        let mut before = f64::INFINITY;
        for round in 0..60 {
            let l = self.local(x);
            let ax = axes(l.h)?;
            let ratio = (ax.small / ax.big).abs();
            let on_big = ax.along_big[0] * l.f[0] + ax.along_big[1] * l.f[1];
            let on_small = ax.along_small[0] * l.f[0] + ax.along_small[1] * l.f[1];
            let go_big = -on_big / ax.big;
            let (go_small, ignored) = if ratio > 1e-13 { (-on_small / ax.small, 0.0) } else { (0.0, on_small.abs()) };
            let length = go_big.hypot(go_small);
            if !length.is_finite() {
                return None;
            }
            let short = if length > 0.1 { 0.1 / length } else { 1.0 };
            let step = [0, 1].map(|i| short * (go_big * ax.along_big[i] + go_small * ax.along_small[i]));
            let next = self.moved(x, step);

            // The step size that rounding alone may cause.
            let blur = (64.0 * EPS / ratio).max(l.noise / ax.small.abs()).clamp(1e-12, 3e-6);
            let pinned = next == x;
            let done = length <= 1e-14
                || (pinned && length <= SLACK.max(blur))
                || (length <= blur && length >= 0.5 * before && (ratio > 1e-6 || round > 40));
            if done {
                if ignored > l.noise {
                    return None;
                }
                if ratio < 1e-6 {
                    if let Some(root) = self.touch(next) {
                        return Some(root);
                    }
                }
                return Some(Root { x: next, ratio, touch: false });
            }
            if pinned || (round > 12 && length > 1e-2) {
                return None;
            }
            if round == 8 {
                if let Some(root) = self.touch(x) {
                    return Some(root);
                }
            }
            before = length;
            x = next;
        }
        None
    }

    /// The point near `start` where the curves are tangent to each other, if there is one.
    /// The equations of `descend` have a triple solution there; "no gap, and parallel
    /// tangents" has a simple one. More equations than unknowns, but all solvable at once:
    /// least squares (Gauss-Newton) converges as fast as Newton's method.
    fn touch(&self, start: [f64; 2]) -> Option<Root> {
        if self.extent <= 0.0 {
            return None;
        }
        let mut x = start;
        for round in 0..16 {
            let l = self.local(x);
            let speeds = norm(l.one.d) * norm(l.two.d);
            if speeds <= 0.0 {
                return None;
            }
            let turn = mul(cross(l.one.d, l.two.d), 1.0 / speeds);
            let gap = mul(l.gap, 1.0 / self.extent);
            if round == 0 && (norm(gap) > 0.05 || norm(turn) > 0.3) {
                return None;
            }
            let [r, q] = [self.win[0].span, self.win[1].span];
            let one = (mul(l.one.d, r / self.extent), mul(cross(l.one.dd, l.two.d), r / speeds));
            let two = (mul(l.two.d, -q / self.extent), mul(cross(l.one.d, l.two.dd), q / speeds));
            let m11 = dot(one.0, one.0) + dot(one.1, one.1);
            let m12 = dot(one.0, two.0) + dot(one.1, two.1);
            let m22 = dot(two.0, two.0) + dot(two.1, two.1);
            let v1 = -dot(one.0, gap) - dot(one.1, turn);
            let v2 = -dot(two.0, gap) - dot(two.1, turn);
            let det = m11 * m22 - m12 * m12;
            if det <= 1e-14 * m11 * m22 {
                return None;
            }
            let step = [(m22 * v1 - m12 * v2) / det, (m11 * v2 - m12 * v1) / det];
            let length = step[0].hypot(step[1]);
            if !length.is_finite() || length > 0.2 {
                return None;
            }
            x = self.moved(x, step);
            if length <= 1e-15 {
                break;
            }
        }
        if (0..2).any(|i| (x[i] - start[i]).abs() > 0.05 * self.win[i].span) {
            return None;
        }
        let l = self.local(x);
        let turn = norm(cross(l.one.d, l.two.d)) / (norm(l.one.d) * norm(l.two.d));
        (norm(l.gap) <= self.fuzz && turn <= 1e-7).then_some(Root { x, ratio: 1.0, touch: true })
    }

    /// Whether solutions go on from an ill-determined one, to at least 1% of the spans.
    fn goes_on(&self, x: [f64; 2]) -> bool {
        let Some(ax) = axes(self.local(x).h) else {
            return false;
        };
        let v = ax.along_small;
        let lead = if v[0].abs() >= v[1].abs() { 0 } else { 1 };
        let other = 1 - lead;
        [1.0, -1.0].iter().any(|side| {
            [2e-3, 5e-3, 1e-2].iter().all(|reach| {
                let mut step = [0.0; 2];
                step[lead] = side * reach;
                step[other] = side * reach * v[other] / v[lead];
                if self.win[lead].admit(x[lead] + step[lead] * self.win[lead].span).is_none() {
                    return false;
                }
                let mut y = self.moved(x, step);
                for _ in 0..12 {
                    let l = self.local(y);
                    let own = l.h[2 * other];
                    if own == 0.0 {
                        break;
                    }
                    let mut fix = [0.0; 2];
                    fix[other] = -l.f[other] / own;
                    y = self.moved(y, fix);
                    if fix[other].abs() <= 1e-15 {
                        break;
                    }
                }
                let l = self.local(y);
                l.f[0].abs() <= 2.0 * l.noise && l.f[1].abs() <= 2.0 * l.noise
            })
        })
    }
}

/// The error to expect in lengths, for a configuration of size `extent` with coordinates up
/// to `far`.
fn fuzz(extent: f64, far: f64) -> f64 {
    1e-13 * extent + 4e-15 * far
}

// ----- A line and a curve ----------------------------------------------------------------

/// For a point B(t) of the curve, only its foot on the line can face it; the segment is then
/// square to the curve where `g(t) = (B - foot) · B'` vanishes.
fn line_curve(line: &dyn CurveView, origin: P3, direction: P3, curve: &dyn CurveView) -> Extrema {
    let cwin = Window::new(curve, f64::INFINITY);
    if cwin.is_empty() {
        return Extrema::Isolated(vec![]);
    }
    let mut tree = Tree::new(curve, &cwin);
    let dd = dot(direction, direction);
    let foot = |s: &Sample| dot(sub(s.p, origin), direction) / dd;
    let square = |v: P3| sub(v, mul(direction, dot(v, direction) / dd));
    let off = |s: &Sample| square(sub(s.p, origin));
    let equation = |s: &Sample| {
        let (gap, across) = (off(s), square(s.d));
        (dot(gap, s.d), dot(across, across) + dot(gap, s.dd))
    };

    let start = tree.pieces[0].a.p;
    let extent = tree.most(|s| norm(sub(s.p, start))) + tree.most(|s| norm(off(s)));
    let far = norm(origin) + tree.most(|s| norm(s.p).max(norm(sub(s.p, origin))));
    let speed = tree.most(|s| norm(s.d));
    let win = [Window::new(line, extent / dd.sqrt()), cwin];
    let duel = Duel { curves: [line, curve], win, extent, fuzz: fuzz(extent, far) };
    let noise = duel.fuzz * speed;
    let closed = [false, tree.is_closed(&cwin)];

    let mut roots: Vec<Root> = Vec::new();
    let mut add = |s: &Sample, ratio: f64| {
        let at = foot(s);
        if norm(off(s)) <= 1e-5 * extent {
            // Perhaps a tangency, which `g` alone locates badly.
            if let Some(root) = duel.touch([win[0].clamp(at), s.t]) {
                roots.push(root);
                return;
            }
        }
        if let Some(at) = win[0].admit(at) {
            roots.push(Root { x: [at, s.t], ratio, touch: false });
        }
    };

    // The least distance kept over a whole stretch.
    let mut stretch: Option<f64> = None;
    const DEEPEST: u32 = 26;
    let mut stack: Vec<(usize, u32)> = tree.roots.iter().rev().map(|&i| (i, 0)).collect();
    while let Some((i, depth)) = stack.pop() {
        let piece = tree.pieces[i];
        let [(ga, sa), (gm, sm), (gb, sb)] = [equation(&piece.a), equation(&piece.m), equation(&piece.b)];

        if ga.abs().max(gm.abs()).max(gb.abs()) <= noise {
            if piece.h < 1e-3 * cwin.span {
                add(&piece.m, 1e-12);
                continue;
            }
            let k = tree.kids(i);
            if [k, k + 1].iter().all(|&k| equation(&tree.pieces[k].m).0.abs() <= noise) {
                // The curve keeps its distance here; it faces the line where the feet are
                // within the line's range.
                let (e0, e1) = (foot(&piece.a), foot(&piece.b));
                let from = win[0].lo.max(e0.min(e1));
                let to = win[0].hi.min(e0.max(e1));
                if to - from > win[0].slack(from) {
                    let distance = norm(off(&piece.m));
                    stretch = Some(stretch.map_or(distance, |least: f64| least.min(distance)));
                    continue;
                }
                add(&piece.a, 1.0);
                add(&piece.b, 1.0);
                continue;
            }
        }

        let gap = norm(off(&piece.m));
        if gm.abs() > gap * piece.swing + piece.reach * (norm(piece.m.d) + piece.swing) {
            continue;
        }
        if !piece.rough {
            let vary = 1.5 * (sa - sm).abs().max((sb - sm).abs());
            if gm.abs() > 1.01 * (sm.abs() + vary) * piece.h {
                continue;
            }
            if vary < sm.abs() {
                // Monotonic: the ends tell.
                let mut lost = false;
                if ga == 0.0 {
                    add(&piece.a, 1.0);
                } else if gb == 0.0 {
                    add(&piece.b, 1.0);
                } else if (ga > 0.0) != (gb > 0.0) {
                    let t = settle(&|t| equation(&Sample::of(curve, t)), piece.a.t, piece.b.t, gb > 0.0);
                    let s = Sample::of(curve, t);
                    let (g, slope) = equation(&s);
                    if g.abs() <= noise || g.abs() <= SLACK * cwin.span * slope.abs() {
                        add(&s, 1.0);
                    } else {
                        lost = true;
                    }
                } else if piece.a.t == cwin.lo && ga.abs() <= SLACK * cwin.span * sa.abs() {
                    add(&piece.a, 1.0);
                } else if piece.b.t == cwin.hi && gb.abs() <= SLACK * cwin.span * sb.abs() {
                    add(&piece.b, 1.0);
                }
                if !lost {
                    continue;
                }
            }
        }
        if depth >= DEEPEST {
            if gm.abs() <= 4.0 * noise {
                add(&piece.m, 1e-12);
            }
            continue;
        }
        let k = tree.kids(i);
        stack.push((k + 1, depth + 1));
        stack.push((k, depth + 1));
    }
    if let Some(distance) = stretch {
        return Extrema::Parallel { distance };
    }
    conclude(line, curve, roots, win, closed)
}

/// The zero of a function (given with its slope) between `lo` and `hi`, where its signs
/// differ: Newton steps while they stay between and at least halve the value, else halving.
fn settle(f: &dyn Fn(f64) -> (f64, f64), mut lo: f64, mut hi: f64, rising: bool) -> f64 {
    let mut x = 0.5 * (lo + hi);
    let mut last = f64::INFINITY;
    for _ in 0..120 {
        let (value, slope) = f(x);
        if value == 0.0 {
            break;
        }
        if (value > 0.0) == rising {
            hi = x;
        } else {
            lo = x;
        }
        let guess = x - value / slope;
        let next = if value.abs() <= 0.5 * last && guess > lo && guess < hi { guess } else { 0.5 * (lo + hi) };
        last = value.abs();
        let close = 2.0 * EPS * x.abs();
        if (next - x).abs() <= close || hi - lo <= close {
            break;
        }
        x = next;
    }
    x
}

// ----- Any two curves --------------------------------------------------------------------

enum Verdict {
    /// No extremum in this pair of pieces.
    Empty,
    /// One at most, and if so near these parameters.
    Single([f64; 2]),
    Unclear,
}

/// The derivatives being F in the middle and H + E (|E| ≤ V over the pair of pieces) between
/// there and a solution at x: `F + (H + E) x = 0`, so `x = -H⁻¹F - H⁻¹E x`. The last term is
/// bounded by the pieces' sizes. V is estimated from the corners.
fn judge(one: &Piece, two: &Piece) -> Verdict {
    let gap = sub(one.m.p, two.m.p);
    let f = [dot(gap, one.m.d), -dot(gap, two.m.d)];
    let away = norm(gap);
    let reach = one.reach + two.reach;
    if f[0].abs() > away * one.swing + reach * (norm(one.m.d) + one.swing) || f[1].abs() > away * two.swing + reach * (norm(two.m.d) + two.swing) {
        return Verdict::Empty;
    }
    if one.rough || two.rough {
        return Verdict::Unclear;
    }

    let h = second_derivatives(&one.m, &two.m);
    let mut v = [0.0f64; 3];
    for p in [&one.a, &one.b] {
        for q in [&two.a, &two.b] {
            let corner = second_derivatives(p, q);
            for k in 0..3 {
                v[k] = v[k].max(1.5 * (corner[k] - h[k]).abs());
            }
        }
    }
    let size = [one.h, two.h];
    if f[0].abs() > 1.01 * ((h[0].abs() + v[0]) * size[0] + (h[1].abs() + v[1]) * size[1])
        || f[1].abs() > 1.01 * ((h[1].abs() + v[1]) * size[0] + (h[2].abs() + v[2]) * size[1])
    {
        return Verdict::Empty;
    }

    let det = h[0] * h[2] - h[1] * h[1];
    if det == 0.0 {
        return Verdict::Unclear;
    }
    let inverse = [h[2] / det, -h[1] / det, h[0] / det];
    let center = [-(inverse[0] * f[0] + inverse[1] * f[1]), -(inverse[1] * f[0] + inverse[2] * f[1])];
    let error = [v[0] * size[0] + v[1] * size[1], v[1] * size[0] + v[2] * size[1]];
    let blur = [
        inverse[0].abs() * error[0] + inverse[1].abs() * error[1],
        inverse[1].abs() * error[0] + inverse[2].abs() * error[1],
    ];
    if (0..2).any(|i| center[i].abs() - blur[i] > 1.01 * size[i]) {
        return Verdict::Empty;
    }
    if (0..2).all(|i| blur[i] < 0.8 * size[i]) {
        let at = |i: usize, t: f64| t + center[i].max(-size[i]).min(size[i]);
        return Verdict::Single([at(0, one.m.t), at(1, two.m.t)]);
    }
    Verdict::Unclear
}

fn search(a: &dyn CurveView, b: &dyn CurveView) -> Extrema {
    let win = [Window::new(a, f64::INFINITY), Window::new(b, f64::INFINITY)];
    if win[0].is_empty() || win[1].is_empty() {
        return Extrema::Isolated(vec![]);
    }
    let mut ta = Tree::new(a, &win[0]);
    let mut tb = Tree::new(b, &win[1]);
    let start = ta.pieces[0].a.p;
    let extent = ta.most(|s| norm(sub(s.p, start))).max(tb.most(|s| norm(sub(s.p, start))));
    let far = ta.most(|s| norm(s.p)).max(tb.most(|s| norm(s.p)));
    let duel = Duel { curves: [a, b], win, extent, fuzz: fuzz(extent, far) };
    let closed = [ta.is_closed(&win[0]), tb.is_closed(&win[1])];

    const DEEPEST: u32 = 12;
    const MOST: usize = 60_000;
    let mut roots: Vec<Root> = Vec::new();
    let mut stack: Vec<(usize, usize, u32)> = Vec::new();
    for &i in &ta.roots {
        for &j in &tb.roots {
            stack.push((i, j, 0));
        }
    }
    let mut seen = 0;
    // The least distance kept over a whole stretch, once one is found.
    let mut stretch: Option<f64> = None;
    while let Some((i, j, depth)) = stack.pop() {
        seen += 1;
        if seen > MOST {
            break;
        }
        let (one, two) = (&ta.pieces[i], &tb.pieces[j]);
        if stretch.is_some_and(|least| norm(sub(one.m.p, two.m.p)) >= least - 1e-9 * extent) {
            // From here on only a stretch at a lesser distance matters.
            continue;
        }
        let middle = [one.m.t, two.m.t];
        let size = [one.h, two.h];
        let within = |x: [f64; 2], times: f64| (0..2).all(|k| (x[k] - middle[k]).abs() <= times * size[k]);
        match judge(one, two) {
            Verdict::Empty => continue,
            Verdict::Single(guess) => {
                if let Some(root) = duel.descend(guess) {
                    roots.push(root);
                    if within(root.x, 2.0) {
                        continue;
                    }
                }
            }
            Verdict::Unclear => {
                // Close to a tangency found already there is nothing else to separate.
                if depth >= 7 && roots.iter().any(|r| r.touch && within(r.x, 6.0)) {
                    continue;
                }
                if depth >= 2 && depth % 2 == 0 {
                    if let Some(root) = duel.descend(middle) {
                        if !root.touch && root.ratio < 1e-9 && duel.goes_on(root.x) {
                            let distance = norm(duel.local(root.x).gap);
                            stretch = Some(stretch.map_or(distance, |least| least.min(distance)));
                            continue;
                        }
                        roots.push(root);
                    }
                }
            }
        }
        if depth >= DEEPEST {
            continue;
        }
        let (p, q) = (ta.kids(i), tb.kids(j));
        for (k, l) in [(p, q), (p + 1, q), (p, q + 1), (p + 1, q + 1)] {
            stack.push((k, l, depth + 1));
        }
    }
    if let Some(distance) = stretch {
        return Extrema::Parallel { distance };
    }
    conclude(a, b, roots, win, closed)
}
