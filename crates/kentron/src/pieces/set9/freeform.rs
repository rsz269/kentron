//! Lines against free-form surfaces known only by `point` and `derivatives`.
//!
//! Preparation cuts the parameter box into leaves on which the surface is *gentle*: `S_u`
//! and `S_v` stay near their means, relative to their own lengths and to the angle between
//! them. The map from a gentle leaf to its mean tangent plane is then one-to-one, so over
//! that plane the leaf is the graph of a height. Along a line, "height of the line above
//! the leaf" is a smooth function `g(t)` of one variable whose zeros are exactly the
//! meetings, however shallow the line:
//!
//! - a line steeper than all the leaf's tangent planes has a monotone `g`: one Newton solve;
//! - otherwise the zeros of `g` are separated by the extrema of `g`, which are found from
//!   `g'`; two zeros close together lie on either side of an extremum of the other sign.
//!
//! Leaves that never become gentle (poles, creases, collapsed edges) shrink until they are
//! thinner than the accuracy asked for, and are then treated as a piece of curve.

use super::boxtree::{Bounds, Layers, Probe};
use super::vec3::{add, along, cross, dot, finite, largest, len, mul, sub, Heading};
use super::{Hit, LineSurface, NotReady, P2, P3};

/// Cells per direction to begin with.
const START: usize = 8;
/// Samples per direction in a cell.
const SIDE: usize = 5;
const COUNT: usize = SIDE * SIDE;
/// Allowed relative spread of the derivatives over a gentle leaf (below 1 keeps the map to
/// the tangent plane one-to-one).
const GENTLE: f64 = 0.5;
/// Beyond about this many leaves, cells are no longer split.
const LEAF_CAP: usize = 8000;
const DEPTH_CAP: usize = 90;
/// Meetings nearer than this times the size are one.
const SAME: f64 = 1e-9;

#[derive(Clone, Copy)]
struct Rect {
    lo: P2,
    hi: P2,
}

impl Rect {
    fn width(&self, k: usize) -> f64 {
        self.hi[k] - self.lo[k]
    }

    fn at(&self, a: f64, b: f64) -> P2 {
        [
            (self.lo[0] + a * self.width(0)).min(self.hi[0]),
            (self.lo[1] + b * self.width(1)).min(self.hi[1]),
        ]
    }

    /// Whether `uv` is inside, allowing `slack[k]` beyond each side.
    fn holds(&self, uv: P2, slack: P2) -> bool {
        (0..2).all(|k| uv[k] >= self.lo[k] - slack[k] && uv[k] <= self.hi[k] + slack[k])
    }

    /// The two halves across direction `k`; `None` when it is too narrow to halve.
    fn halves(&self, k: usize) -> Option<(Rect, Rect)> {
        let m = 0.5 * self.lo[k] + 0.5 * self.hi[k];
        if !(m > self.lo[k] && m < self.hi[k]) {
            return None;
        }
        let (mut a, mut b) = (*self, *self);
        a.hi[k] = m;
        b.lo[k] = m;
        Some((a, b))
    }
}

/// Mean tangent plane of a gentle leaf, with a slanted box around the leaf. The rows of
/// `dual` measure, for an offset from `at`: the first-order change of u, of v, and the
/// height along the unit normal (`dual[2]`).
struct Frame {
    at: P3,
    uv: P2,
    dual: [P3; 3],
    lo: P3,
    hi: P3,
    /// Bound for the sine of the angle between the normals and `dual[2]`.
    cone: f64,
    radius: f64,
    /// Lengths of the mean derivatives.
    speed: P2,
}

enum Shape {
    Gentle(Box<Frame>),
    /// Thinner than the accuracy across `1 - axis`: a curve along `axis`.
    Thread { axis: usize, thick: f64 },
    /// Neither, when the budget of leaves ran out: searched from many starts.
    Rough,
}

struct Leaf {
    rect: Rect,
    shape: Shape,
}

pub(crate) struct FreeForm {
    /// Everything inside is relative to this point.
    center: P3,
    size: f64,
    /// Largest coordinate, for rounding.
    extent: f64,
    /// Width below which a cell is a thread.
    floor: f64,
    rect: Rect,
    leaves: Vec<Leaf>,
    boxes: Layers,
}

struct Samples {
    p: [P3; COUNT],
    /// `S_u` and `S_v`.
    d: [[P3; COUNT]; 2],
}

/// Index of the sample `i` steps along `axis` in line number `j`.
fn slot(axis: usize, i: usize, j: usize) -> usize {
    if axis == 0 {
        i + SIDE * j
    } else {
        j + SIDE * i
    }
}

/// The point relative to `center`, and the derivatives; harmless values where the surface
/// gives none (a singular normal of an offset, say).
fn evaluate(surface: &dyn LineSurface, center: P3, uv: P2) -> (P3, [P3; 2]) {
    let p = sub(surface.point(uv), center);
    let (su, sv) = surface.derivatives(uv);
    let clean = |a: P3| if finite(a) { a } else { [0.0; 3] };
    (clean(p), [clean(su), clean(sv)])
}

impl Samples {
    fn take(surface: &dyn LineSurface, center: P3, rect: &Rect) -> Samples {
        let mut s = Samples { p: [[0.0; 3]; COUNT], d: [[[0.0; 3]; COUNT]; 2] };
        let step = 1.0 / (SIDE - 1) as f64;
        for j in 0..SIDE {
            for i in 0..SIDE {
                let (p, d) = evaluate(surface, center, rect.at(i as f64 * step, j as f64 * step));
                let k = slot(0, i, j);
                s.p[k] = p;
                s.d[0][k] = d[0];
                s.d[1][k] = d[1];
            }
        }
        s
    }

    /// Range of `row · p` over the cell. Between neighbouring samples a smooth function
    /// leaves its chord by about (change of slope)·(step)/8; `safety` times that is added.
    fn range(&self, row: P3, rect: &Rect, safety: f64) -> (f64, f64) {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for p in &self.p {
            let x = dot(row, *p);
            lo = lo.min(x);
            hi = hi.max(x);
        }
        let mut extra = 0.0;
        for axis in 0..2 {
            let step = rect.width(axis) / (SIDE - 1) as f64;
            let mut bend: f64 = 0.0;
            for j in 0..SIDE {
                for i in 1..SIDE {
                    let a = self.d[axis][slot(axis, i - 1, j)];
                    let b = self.d[axis][slot(axis, i, j)];
                    bend = bend.max(dot(row, sub(b, a)).abs());
                }
            }
            extra += safety * bend * step / 8.0;
        }
        (lo - extra, hi + extra)
    }

    fn bounds(&self, rect: &Rect, safety: f64, pad: f64) -> Bounds {
        let mut b = Bounds { lo: [0.0; 3], hi: [0.0; 3] };
        for k in 0..3 {
            let mut row = [0.0; 3];
            row[k] = 1.0;
            let (lo, hi) = self.range(row, rect, safety);
            b.lo[k] = lo - pad;
            b.hi[k] = hi + pad;
        }
        b
    }

    /// Largest change of derivative `which` along `axis`.
    fn swing(&self, which: usize, axis: usize) -> f64 {
        let mut most: f64 = 0.0;
        for j in 0..SIDE {
            let first = self.d[which][slot(axis, 0, j)];
            for i in 1..SIDE {
                most = most.max(len(sub(self.d[which][slot(axis, i, j)], first)));
            }
        }
        most
    }
}

enum Verdict {
    Done(Shape),
    Split(usize),
}

fn judge(s: &Samples, rect: &Rect, floor: f64, pad: f64) -> Verdict {
    let mut mean = [[0.0; 3]; 2];
    let mut top = [0.0f64; 2];
    for w in 0..2 {
        for d in &s.d[w] {
            mean[w] = add(mean[w], *d);
            top[w] = top[w].max(len(*d));
        }
        mean[w] = mul(1.0 / COUNT as f64, mean[w]);
    }
    let speed = [len(mean[0]), len(mean[1])];
    if speed[0] > 0.0 && speed[1] > 0.0 {
        let mut off = [0.0f64; 2];
        for w in 0..2 {
            for d in &s.d[w] {
                off[w] = off[w].max(len(sub(*d, mean[w])) / speed[w]);
            }
        }
        // Smallest singular value of the two unit columns.
        let cosine = (dot(mean[0], mean[1]) / speed[0] / speed[1]).abs();
        let spread = (1.0 - cosine).max(0.0).sqrt();
        if spread > 1e-7 && off[0].hypot(off[1]) <= GENTLE * spread {
            if let Some(frame) = frame(s, rect, mean, speed, pad) {
                return Verdict::Done(Shape::Gentle(Box::new(frame)));
            }
        }
    }

    let length = [top[0] * rect.width(0), top[1] * rect.width(1)];
    let longer = if length[0] >= length[1] { 0 } else { 1 };
    if length[1 - longer] <= floor {
        if length[longer] <= floor || s.swing(longer, longer) <= GENTLE * top[longer] {
            return Verdict::Done(Shape::Thread { axis: longer, thick: length[1 - longer] });
        }
        return Verdict::Split(longer);
    }
    let folded = (0..COUNT).all(|k| {
        let (a, b) = (s.d[0][k], s.d[1][k]);
        len(cross(a, b)) <= 1e-9 * len(a) * len(b)
    });
    if folded {
        return Verdict::Done(Shape::Rough);
    }
    // Both lengths are positive here, so both of `top` are.
    let change = |axis: usize| s.swing(0, axis) / top[0] + s.swing(1, axis) / top[1];
    let (cu, cv) = (change(0), change(1));
    Verdict::Split(if cu > cv {
        0
    } else if cv > cu {
        1
    } else {
        longer
    })
}

fn frame(s: &Samples, rect: &Rect, mean: [P3; 2], speed: P2, pad: f64) -> Option<Frame> {
    let normal = cross(mean[0], mean[1]);
    let area = len(normal);
    if area.is_nan() || area <= 0.0 {
        return None;
    }
    let unit = mul(1.0 / area, normal);
    let dual = [
        mul(1.0 / area, cross(mean[1], unit)),
        mul(1.0 / area, cross(unit, mean[0])),
        unit,
    ];
    if !dual.iter().all(|r| finite(*r)) {
        return None;
    }
    let at = s.p[COUNT / 2];
    let (mut lo, mut hi) = ([0.0; 3], [0.0; 3]);
    for k in 0..3 {
        let (a, b) = s.range(dual[k], rect, 2.0);
        let zero = dot(dual[k], at);
        let margin = 0.02 * (b - a) + pad * len(dual[k]);
        lo[k] = a - zero - margin;
        hi[k] = b - zero + margin;
    }
    let (mut tilt, mut radius) = (0.0f64, 0.0f64);
    for k in 0..COUNT {
        let n = cross(s.d[0][k], s.d[1][k]);
        let l = len(n);
        tilt = tilt.max(if l > 0.0 { len(cross(n, unit)) / l } else { 1.0 });
        radius = radius.max(len(sub(s.p[k], at)));
    }
    Some(Frame {
        at,
        uv: rect.at(0.5, 0.5),
        dual,
        lo,
        hi,
        cone: 1.25 * tilt + 0.02,
        radius,
        speed,
    })
}

/// Size (diagonal of the box of 9 × 9 points), the middle of that box, and the longest
/// polyline of points in each direction.
pub(crate) fn measure(surface: &dyn LineSurface) -> Option<(f64, P3, P2)> {
    const M: usize = 9;
    let (u0, u1, v0, v1) = surface.bounds();
    let rect = Rect { lo: [u0, v0], hi: [u1, v1] };
    let mut grid = [[[0.0; 3]; M]; M];
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for (j, row) in grid.iter_mut().enumerate() {
        for (i, p) in row.iter_mut().enumerate() {
            *p = surface.point(rect.at(i as f64 / 8.0, j as f64 / 8.0));
            if !finite(*p) {
                return None;
            }
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
    }
    let mut longest = [0.0f64; 2];
    for a in 0..M {
        let (mut along_u, mut along_v) = (0.0, 0.0);
        for b in 1..M {
            along_u += len(sub(grid[a][b], grid[a][b - 1]));
            along_v += len(sub(grid[b][a], grid[b - 1][a]));
        }
        longest = [longest[0].max(along_u), longest[1].max(along_v)];
    }
    Some((len(sub(hi, lo)), mul(0.5, add(lo, hi)), longest))
}

impl FreeForm {
    pub fn new(surface: &dyn LineSurface) -> Result<FreeForm, NotReady> {
        let (u0, u1, v0, v1) = surface.bounds();
        let rect = Rect { lo: [u0, v0], hi: [u1, v1] };
        let usable = [u0, u1, v0, v1].iter().all(|x| x.is_finite()) && u1 > u0 && v1 > v0;
        if !usable {
            return Err(NotReady);
        }
        let (size, center, longest) = measure(surface).ok_or(NotReady)?;
        if !(size > 0.0 && size.is_finite()) || longest.iter().any(|l| *l < 1e-7 * size) {
            return Err(NotReady);
        }
        let extent = largest(center) + size;
        let floor = (2.5e-10 * size).max(4.0 * f64::EPSILON * extent);
        let pad = (1e-10 * size).max(4.0 * f64::EPSILON * extent);

        let mut cells = Vec::with_capacity(START * START);
        let part = 1.0 / START as f64;
        for j in 0..START {
            for i in 0..START {
                cells.push(Rect {
                    lo: rect.at(i as f64 * part, j as f64 * part),
                    hi: rect.at((i + 1) as f64 * part, (j + 1) as f64 * part),
                });
            }
        }
        let mut leaves = Vec::new();
        let mut boxes = Vec::new();
        // Level by level, so that a budget running out leaves the smallest cells unfinished.
        for depth in 0..=DEPTH_CAP {
            let mut next = Vec::new();
            for (done, cell) in cells.iter().enumerate() {
                let samples = Samples::take(surface, center, cell);
                let shape = match judge(&samples, cell, floor, pad) {
                    Verdict::Done(shape) => shape,
                    Verdict::Split(axis) => {
                        let count = leaves.len() + next.len() + (cells.len() - done);
                        let parts = if depth < DEPTH_CAP && count < LEAF_CAP {
                            cell.halves(axis)
                        } else {
                            None
                        };
                        if let Some((a, b)) = parts {
                            next.push(a);
                            next.push(b);
                            continue;
                        }
                        Shape::Rough
                    }
                };
                let safety = if let Shape::Gentle(_) = shape { 2.0 } else { 4.0 };
                let slack = if let Shape::Thread { .. } = shape { pad + 2.0 * floor } else { pad };
                boxes.push(samples.bounds(cell, safety, slack));
                leaves.push(Leaf { rect: *cell, shape });
            }
            if next.is_empty() {
                break;
            }
            cells = next;
        }
        let boxes = Layers::new(&boxes);
        Ok(FreeForm { center, size, extent, floor, rect, leaves, boxes })
    }

    pub fn hits(
        &self,
        surface: &dyn LineSurface,
        origin: P3,
        heading: &Heading,
        w_min: f64,
        w_max: f64,
    ) -> Vec<Hit> {
        // Lengths are counted from the line's point nearest the surface's middle.
        let dir = heading.unit;
        let start = sub(origin, self.center);
        let shift = -dot(start, dir);
        let base = along(start, shift, dir);
        if !finite(base) || !shift.is_finite() {
            return Vec::new();
        }
        let same = SAME * self.size;
        let from = heading.length(w_min) - shift - same;
        let to = heading.length(w_max) - shift + same;
        let mut reached = Vec::new();
        self.boxes.collect(&Probe::new(base, dir), from, to, &mut reached);
        if reached.is_empty() {
            return Vec::new();
        }

        let mut search = Search {
            surface,
            form: self,
            base,
            dir,
            noise: 2.0 * f64::EPSILON * (self.extent + largest(start)),
            found: Vec::new(),
            group: 0,
        };
        for id in reached {
            search.leaf(&self.leaves[id]);
        }
        let mut found = search.found;
        found.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.group.cmp(&b.group)));

        let edge = [SAME * self.rect.width(0), SAME * self.rect.width(1)];
        let mut kept: Vec<Raw> = Vec::new();
        for raw in found {
            if !(raw.t >= from && raw.t <= to) || !self.rect.holds(raw.uv, edge) {
                continue;
            }
            if let Some(last) = kept.last_mut() {
                let gap = raw.t - last.t;
                // Two leaves may give one shallow meeting with differing rounding.
                let twin = raw.group != last.group && gap <= raw.blur.max(last.blur);
                if gap <= same || twin {
                    if raw.blur < last.blur {
                        *last = raw;
                    }
                    continue;
                }
            }
            kept.push(raw);
        }
        kept.iter()
            .map(|raw| Hit {
                w: heading.parameter(raw.t + shift).max(w_min).min(w_max),
                uv: raw.uv,
            })
            .collect()
    }
}

/// A meeting before duplicates are merged.
#[derive(Clone, Copy)]
struct Raw {
    t: f64,
    uv: P2,
    /// How far rounding may move `t`.
    blur: f64,
    /// Which solve gave it.
    group: usize,
}

/// The line `base + s·dir`, `dir` a unit vector.
#[derive(Clone, Copy)]
struct Line {
    base: P3,
    dir: P3,
}

/// Where a [`Line`] meets a leaf's (extended) surface.
struct Meeting {
    s: f64,
    uv: P2,
    /// Unit normal.
    normal: P3,
}

/// The height `g` of the line over a leaf at `t`, and its slope.
#[derive(Clone, Copy)]
struct Height {
    t: f64,
    g: f64,
    slope: f64,
    uv: P2,
    /// Sine of the angle between line and tangent plane.
    sine: f64,
}

/// A solve that did not settle.
struct Lost;

struct Search<'a> {
    surface: &'a dyn LineSurface,
    form: &'a FreeForm,
    base: P3,
    dir: P3,
    /// Rounding of points, as a length.
    noise: f64,
    found: Vec<Raw>,
    group: usize,
}

impl<'a> Search<'a> {
    fn leaf(&mut self, leaf: &Leaf) {
        self.group += 1;
        match &leaf.shape {
            Shape::Thread { axis, thick } => self.thread(&leaf.rect, *axis, *thick),
            Shape::Rough => self.scatter(&leaf.rect),
            Shape::Gentle(frame) => {
                let (from, to) = match self.clip(frame) {
                    Some(stretch) => stretch,
                    None => return,
                };
                if self.steep(&leaf.rect, frame, from, to) {
                    return;
                }
                let before = self.found.len();
                if self.shallow(&leaf.rect, frame, from, to).is_err() {
                    self.found.truncate(before);
                    self.scatter(&leaf.rect);
                }
            }
        }
    }

    /// The stretch of the line within the leaf's slanted box.
    fn clip(&self, frame: &Frame) -> Option<(f64, f64)> {
        let (mut from, mut to) = (f64::NEG_INFINITY, f64::INFINITY);
        let offset = sub(self.base, frame.at);
        for k in 0..3 {
            let here = dot(frame.dual[k], offset);
            let rate = dot(frame.dual[k], self.dir);
            if rate == 0.0 {
                if here < frame.lo[k] || here > frame.hi[k] {
                    return None;
                }
                continue;
            }
            let (a, b) = ((frame.lo[k] - here) / rate, (frame.hi[k] - here) / rate);
            from = from.max(a.min(b));
            to = to.min(a.max(b));
        }
        if from <= to && from.is_finite() && to.is_finite() {
            Some((from, to))
        } else {
            None
        }
    }

    /// First-order parameters of the line's point at `t`.
    fn guess(&self, frame: &Frame, t: f64) -> P2 {
        let offset = sub(along(self.base, t, self.dir), frame.at);
        [
            frame.uv[0] + dot(frame.dual[0], offset),
            frame.uv[1] + dot(frame.dual[1], offset),
        ]
    }

    /// The surface over `rect`, continued beyond its sides with continuous tangent planes:
    /// linear in each direction from the side, plus the twist term. The surface itself is
    /// never evaluated outside `rect`.
    fn extended(&self, rect: &Rect, uv: P2) -> (P3, [P3; 2]) {
        let mut near = uv;
        let mut over = [0.0; 2];
        for k in 0..2 {
            near[k] = uv[k].max(rect.lo[k]).min(rect.hi[k]);
            over[k] = uv[k] - near[k];
        }
        let (mut p, mut d) = evaluate(self.surface, self.form.center, near);
        if over == [0.0, 0.0] {
            return (p, d);
        }
        p = add(p, add(mul(over[0], d[0]), mul(over[1], d[1])));
        if (0..2).any(|k| over[k].abs() > 1e-6 * rect.width(k)) {
            // Twist S_uv from S_u at a second v, inwards.
            let inward = if near[1] > 0.5 * (rect.lo[1] + rect.hi[1]) { -1.0 } else { 1.0 };
            let mut other = near;
            other[1] += inward * 1e-4 * rect.width(1);
            let step = other[1] - near[1];
            if step != 0.0 {
                let (_, e) = evaluate(self.surface, self.form.center, other);
                let twist = mul(1.0 / step, sub(e[0], d[0]));
                p = add(p, mul(over[0] * over[1], twist));
                d[0] = add(d[0], mul(over[1], twist));
                d[1] = add(d[1], mul(over[0], twist));
            }
        }
        (p, d)
    }

    /// Newton's method for `surface(uv) = base + s·dir`: the line is met with the tangent
    /// plane, and the step within that plane is resolved along `S_u` and `S_v` (Cramer's
    /// rule). Settled once a step is shorter than `stop`.
    fn meet(&self, rect: &Rect, line: Line, uv: P2, s: f64, stop: f64, tries: usize) -> Option<Meeting> {
        let Line { base, dir } = line;
        let (mut uv, mut s) = (uv, s);
        for _ in 0..tries {
            let (p, [su, sv]) = self.extended(rect, uv);
            let normal = cross(su, sv);
            let area = len(normal);
            if area.is_nan() || area <= 0.0 {
                return None;
            }
            let unit = mul(1.0 / area, normal);
            let facing = dot(unit, dir);
            if facing.abs() < 1e-13 {
                return None;
            }
            let gap = sub(p, along(base, s, dir));
            let ds = dot(unit, gap) / facing;
            let slide = sub(mul(ds, dir), gap);
            let du = dot(cross(slide, sv), unit) / area;
            let dv = dot(cross(su, slide), unit) / area;
            let stride = (du.abs() / rect.width(0)).max(dv.abs() / rect.width(1));
            let part = if stride > 2.0 { 2.0 / stride } else { 1.0 };
            uv = [uv[0] + part * du, uv[1] + part * dv];
            s += part * ds;
            if !(uv[0].is_finite() && uv[1].is_finite() && s.is_finite()) {
                return None;
            }
            if part == 1.0 && len(slide) <= stop {
                return Some(Meeting { s, uv, normal: unit });
            }
        }
        None
    }

    /// Keeps a meeting if it is the leaf's own (sides included, with room for rounding).
    fn keep(&mut self, rect: &Rect, speed: P2, t: f64, uv: P2, sine: f64) {
        let blur = (4.0 * self.noise / sine.max(1e-12)).min(1e-6 * self.form.size);
        let room = |k: usize| {
            let width = rect.width(k);
            1e-8 * width + (blur / speed[k]).min(1e-3 * width)
        };
        let slack = [room(0), room(1)];
        if rect.holds(uv, slack) {
            self.found.push(Raw { t, uv, blur, group: self.group });
        }
    }

    /// The single meeting of a line steeper than every tangent plane of the leaf. `false`
    /// if the line is not, or the solve does not settle.
    fn steep(&mut self, rect: &Rect, frame: &Frame, from: f64, to: f64) -> bool {
        let rise = dot(self.dir, frame.dual[2]);
        if rise.abs() <= frame.cone {
            return false;
        }
        let middle = 0.5 * (frame.lo[2] + frame.hi[2]);
        let level = (middle - dot(frame.dual[2], sub(self.base, frame.at))) / rise;
        let t = level.max(from).min(to);
        let stop = (1e-9 * frame.radius).max(4.0 * self.noise / rise.abs());
        let line = Line { base: self.base, dir: self.dir };
        match self.meet(rect, line, self.guess(frame, t), t, stop, 12) {
            Some(m) => {
                self.keep(rect, frame.speed, m.s, m.uv, dot(m.normal, self.dir).abs());
                true
            }
            None => false,
        }
    }

    /// Height of the line over the leaf at `t`. Moving along the line, the foot on the
    /// surface moves in the tangent plane, so the slope is `dir·N / n·N`.
    fn height(&self, rect: &Rect, frame: &Frame, t: f64) -> Result<Height, Lost> {
        let up = frame.dual[2];
        let stop = (1e-9 * frame.radius).max(4.0 * self.noise);
        let plumb = Line { base: along(self.base, t, self.dir), dir: up };
        let m = self.meet(rect, plumb, self.guess(frame, t), 0.0, stop, 25).ok_or(Lost)?;
        let across = dot(m.normal, self.dir);
        Ok(Height {
            t,
            g: -m.s,
            slope: across / dot(m.normal, up),
            uv: m.uv,
            sine: across.abs(),
        })
    }

    /// All zeros of the height on `[from, to]` (a little more, so that a meeting at the
    /// leaf's side is inside).
    fn shallow(&mut self, rect: &Rect, frame: &Frame, from: f64, to: f64) -> Result<(), Lost> {
        let more = 0.05 * (to - from) + 1e-10 * self.form.size;
        let first = self.height(rect, frame, from - more)?;
        let last = self.height(rect, frame, to + more)?;
        let mut parts = vec![(first, last, 0)];
        while let Some((a, b, depth)) = parts.pop() {
            let m = self.height(rect, frame, 0.5 * (a.t + b.t))?;
            // The line lies in the surface here: no meetings (see NOTES.md).
            let flat = |h: &Height| h.g.abs() <= 100.0 * self.noise && h.slope.abs() <= 1e-8;
            if flat(&a) && flat(&m) && flat(&b) {
                continue;
            }
            // Does the cubic through the ends' values and slopes tell the middle's slope?
            let expected = 1.5 * (b.g - a.g) / (b.t - a.t) - 0.25 * (a.slope + b.slope);
            let high = a.slope.max(b.slope).max(m.slope);
            let low = a.slope.min(b.slope).min(m.slope);
            if depth < 4 && (m.slope - expected).abs() > 0.1 * (high - low) + 1e-9 {
                parts.push((m, b, depth + 1));
                parts.push((a, m, depth + 1));
                continue;
            }
            for (x, y) in [(a, m), (m, b)] {
                match self.turning_twice(&x, &y) {
                    Some(t) => {
                        let v = self.height(rect, frame, t)?;
                        self.crossings(rect, frame, x, v)?;
                        self.crossings(rect, frame, v, y)?;
                    }
                    None => self.crossings(rect, frame, x, y)?,
                }
            }
        }
        Ok(())
    }

    /// If the cubic with the values and slopes of `x` and `y` has both its extrema between
    /// them, the place between the two extrema.
    fn turning_twice(&self, x: &Height, y: &Height) -> Option<f64> {
        if x.slope * y.slope <= 0.0 {
            return None;
        }
        let span = y.t - x.t;
        let centre = 1.5 * (y.g - x.g) / span - 0.25 * (x.slope + y.slope);
        // Slope at fraction f: x.slope + b f + a f², through the three slopes.
        let a = 2.0 * (x.slope + y.slope - 2.0 * centre);
        let b = 4.0 * centre - 3.0 * x.slope - y.slope;
        if a == 0.0 {
            return None;
        }
        let f = -0.5 * b / a;
        let there = x.slope + 0.5 * b * f;
        if f > 0.0 && f < 1.0 && there * x.slope < 0.0 {
            Some(x.t + f * span)
        } else {
            None
        }
    }

    /// Zeros between `x` and `y`, where the height has at most one extremum.
    fn crossings(&mut self, rect: &Rect, frame: &Frame, x: Height, y: Height) -> Result<(), Lost> {
        if y.t <= x.t {
            return Ok(());
        }
        for h in [&x, &y] {
            if h.g == 0.0 {
                self.keep(rect, frame.speed, h.t, h.uv, h.sine);
            }
        }
        // Whether the height is positive just after x and just before y.
        let left = if x.g != 0.0 { x.g > 0.0 } else { x.slope > 0.0 };
        let right = if y.g != 0.0 { y.g > 0.0 } else { y.slope < 0.0 };
        if left != right {
            let t = x.t + (y.t - x.t) * (x.g / (x.g - y.g));
            return self.pin(rect, frame, x.t, y.t, left, t);
        }
        let side = if left { 1.0 } else { -1.0 };
        if side * x.slope < 0.0 && side * y.slope > 0.0 {
            return self.dip(rect, frame, x, y, side);
        }
        Ok(())
    }

    /// The height has sign `side` at both ends and an extremum towards zero between them:
    /// find the extremum from the slope, and the two zeros if it lies beyond zero.
    fn dip(&mut self, rect: &Rect, frame: &Frame, x: Height, y: Height, side: f64) -> Result<(), Lost> {
        let near = 1e-10 * self.form.size;
        let (mut l, mut r) = (x, y);
        let mut previous = f64::INFINITY;
        for round in 0..80 {
            let width = r.t - l.t;
            let mut t = l.t + width * (l.slope / (l.slope - r.slope));
            if round % 3 == 2 || !(t > l.t && t < r.t) {
                t = l.t + 0.5 * width;
            }
            let c = self.height(rect, frame, t)?;
            let above = side * c.g;
            if above <= 0.0 {
                // The parabola with this value, slope and the bracket's curvature tells
                // where the zeros are about.
                let curve = ((r.slope - l.slope) / width).abs();
                let centre = c.t - side * c.slope / curve;
                let reach = (2.0 * c.g.abs() / curve + (c.slope / curve).powi(2)).sqrt();
                self.pin(rect, frame, x.t, c.t, side > 0.0, centre - reach)?;
                return self.pin(rect, frame, c.t, y.t, side < 0.0, centre + reach);
            }
            // Where the height is convex it stays above its tangent.
            if above > 2.0 * self.noise && above > c.slope.abs() * width {
                return Ok(());
            }
            if side * c.slope < 0.0 {
                l = c;
            } else {
                r = c;
            }
            if c.slope == 0.0 || (c.t - previous).abs() <= near || r.t - l.t <= near {
                if above <= 2.0 * self.noise {
                    // Touching, as far as rounding tells.
                    self.keep(rect, frame.speed, c.t, c.uv, c.sine);
                }
                return Ok(());
            }
            previous = c.t;
        }
        Ok(())
    }

    /// The zero between `lo` and `hi`, where the height changes sign (`positive` at `lo`):
    /// Newton steps from `t`, halving whenever they leave the bracket or dawdle.
    fn pin(&mut self, rect: &Rect, frame: &Frame, lo: f64, hi: f64, positive: bool, t: f64) -> Result<(), Lost> {
        let (mut lo, mut hi, mut t) = (lo, hi, t);
        let fine = 1e-13 * self.form.size;
        let mut round = 0;
        loop {
            if !(t > lo && t < hi) || (round >= 8 && round % 2 == 0) {
                t = 0.5 * (lo + hi);
            }
            let h = self.height(rect, frame, t)?;
            let step = if h.g == 0.0 { 0.0 } else { -h.g / h.slope };
            if h.g != 0.0 {
                if (h.g > 0.0) == positive {
                    lo = t;
                } else {
                    hi = t;
                }
            }
            let blurred = (0.25 * self.noise / h.slope.abs()).min(1e-8 * self.form.size);
            let settled = step.abs() <= fine.max(blurred);
            if settled || hi - lo <= fine || round >= 100 {
                let polished = t + step;
                let end = if polished >= lo && polished <= hi { polished } else { t };
                self.keep(rect, frame.speed, end, h.uv, h.sine);
                return Ok(());
            }
            t += step;
            round += 1;
        }
    }

    /// A cell thinner than the accuracy: a meeting where the line passes the cell's middle
    /// curve within its thickness.
    fn thread(&mut self, rect: &Rect, axis: usize, thick: f64) {
        let place = |s: f64| {
            let mut uv = rect.at(0.5, 0.5);
            uv[axis] = s;
            uv
        };
        // Offset across the line, tangent across the line, distance along it.
        let look = |s: f64| {
            let (p, d) = evaluate(self.surface, self.form.center, place(s));
            let offset = sub(p, self.base);
            let t = dot(offset, self.dir);
            let across = sub(offset, mul(t, self.dir));
            let turn = sub(d[axis], mul(dot(d[axis], self.dir), self.dir));
            (across, turn, len(d[axis]), t)
        };
        let mut best: Option<(f64, f64, f64)> = None;
        for start in [0.5, 0.0, 1.0] {
            let mut s = rect.at(start, start)[axis];
            for _ in 0..12 {
                let (across, turn, speed, _) = look(s);
                let square = dot(turn, turn);
                if square <= 1e-16 * speed * speed {
                    if speed * rect.width(axis) > 10.0 * self.form.floor {
                        // The line runs along the curve.
                        return;
                    }
                    break;
                }
                let next = (s - dot(across, turn) / square).max(rect.lo[axis]).min(rect.hi[axis]);
                if next == s {
                    break;
                }
                s = next;
            }
            let (across, _, _, t) = look(s);
            let distance = len(across);
            if best.is_none_or(|b| distance < b.0) {
                best = Some((distance, s, t));
            }
        }
        if let Some((distance, s, t)) = best {
            if distance <= thick + self.form.floor + self.noise {
                let blur = 1e-8 * self.form.size;
                self.found.push(Raw { t, uv: place(s), blur, group: self.group });
            }
        }
    }

    /// Newton from a grid of starts, for cells with no usable structure.
    fn scatter(&mut self, rect: &Rect) {
        let stop = 8.0 * self.noise + 1e-12 * self.form.size;
        for j in 0..SIDE {
            for i in 0..SIDE {
                let part = 1.0 / (SIDE - 1) as f64;
                let uv = rect.at(i as f64 * part, j as f64 * part);
                let (p, d) = evaluate(self.surface, self.form.center, uv);
                let t = dot(sub(p, self.base), self.dir);
                let line = Line { base: self.base, dir: self.dir };
                if let Some(m) = self.meet(rect, line, uv, t, stop, 40) {
                    let tiny = f64::MIN_POSITIVE;
                    let speed = [len(d[0]).max(tiny), len(d[1]).max(tiny)];
                    self.group += 1;
                    let sine = dot(m.normal, self.dir).abs();
                    self.keep(rect, speed, m.s, m.uv, sine);
                }
            }
        }
    }
}
