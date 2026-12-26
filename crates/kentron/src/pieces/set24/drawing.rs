//! H1. The hidden-line drawing.
//!
//! What hides a point changes along a curve only where, in the drawing, the curve meets the
//! drawing of a face's boundary or outline, or where, in space, it goes through a face. So:
//! 1. every edge and outline is flattened to a chain of chords;
//! 2. the places where chains meet or nearly meet (and pierce faces) are collected as marks;
//! 3. between neighbouring marks one line of sight is tested exactly, against the surfaces;
//! 4. where neighbouring tests differ, the change is closed in on by halving.
//!
//! The chords only suggest where to look; every seen/hidden answer is from the true geometry.
//!
//! Most curves are wholly seen or wholly hidden. Those are recognised first, without step 2
//! over the whole scene: seen, if no face's box lies on the viewer's side of the curve;
//! hidden, if a few faces are found that together hide it all (`wholly_hidden`).

use super::surface::{apex, gap, radial, restrict, Form};
use super::vector::*;
use super::{DrawnLine, Drawing, Frame, LineKind, Scene, Surface, LINEAR, P2, P3};
use std::f64::consts::TAU;

/// Slack around the faces' boxes.
const BOX_PAD: f64 = 1e-6;
/// Halvings of a parameter range when flattening, at most.
const MAX_DEPTH: u32 = 14;

// ---------------------------------------------------------------------------------------
// Curves
// ---------------------------------------------------------------------------------------

#[derive(Clone, Copy)]
enum Path {
    Edge { index: usize, first: f64, last: f64 },
    /// By length from `from` along the unit `dir`.
    Line { from: P3, dir: P3 },
    /// By angle.
    Circle { centre: P3, x: P3, y: P3, radius: f64 },
}

impl Path {
    fn point(&self, scene: &dyn Scene, t: f64) -> P3 {
        match *self {
            Path::Edge { index, first, last } => scene.edge_point(index, t.max(first).min(last)),
            Path::Line { from, dir } => along(from, dir, t),
            Path::Circle { centre, x, y, radius } => {
                let (sin, cos) = t.sin_cos();
                along(along(centre, x, radius * cos), y, radius * sin)
            }
        }
    }

    /// The parameter step that moves a point of an outline by `length`.
    fn step(&self, length: f64) -> f64 {
        match *self {
            Path::Circle { radius, .. } => length / radius,
            _ => length,
        }
    }
}

#[derive(Clone, Copy)]
struct Knot {
    t: f64,
    p: P3,
    /// Its place in the drawing.
    q: P2,
    /// Its height towards the viewer.
    depth: f64,
}

struct Curve {
    path: Path,
    kind: LineKind,
    /// The faces it is known to lie on.
    faces: Vec<usize>,
    drawn: bool,
    /// A closed outline, whose start means nothing.
    closed: bool,
    /// An outline of a face with its material on the axis's side.
    bulging: bool,
    knots: Vec<Knot>,
    /// The chain's box in the drawing, and those of its runs of `RUN` chords.
    flat_box: FlatBox,
    runs: Vec<FlatBox>,
    /// The curve's own box in space.
    min: P3,
    max: P3,
}

/// The way to `p` from the nearest point of the segment `a b`.
fn off_segment(p: P3, a: P3, b: P3) -> P3 {
    let ab = sub(b, a);
    let ap = sub(p, a);
    let len2 = dot(ab, ab);
    let k = if len2 > 0.0 { (dot(ap, ab) / len2).clamp(0.0, 1.0) } else { 0.0 };
    along(ap, ab, -k)
}

/// Parameters and points of a chain of chords within `limit` of the curve, and the farthest
/// the curve was seen to stray from the chords along each axis.
fn flatten(
    point: &dyn Fn(f64) -> P3,
    start: f64,
    end: f64,
    limit: f64,
) -> (Vec<(f64, P3)>, P3) {
    // Uneven places, so that a wave does not pass through all of them by symmetry; more of
    // them on the long pieces.
    const FIRST: [f64; 13] = [
        0.04, 0.11, 0.19, 0.27, 0.36, 0.43, 0.5, 0.58, 0.66, 0.73, 0.82, 0.89, 0.97,
    ];
    const EARLY: [f64; 5] = [0.17, 0.34, 0.5, 0.69, 0.86];
    const LATER: [f64; 3] = [0.27, 0.5, 0.76];
    let (p0, p1) = (point(start), point(end));
    let mut chain = vec![(start, p0)];
    let mut todo = vec![(start, p0, end, p1, 0u32)];
    let mut stray = [0.0f64; 3];
    while let Some((ta, pa, tb, pb, depth)) = todo.pop() {
        let places: &[f64] = match depth {
            0 => &FIRST,
            1 | 2 => &EARLY,
            _ => &LATER,
        };
        let mut here = stray;
        let bends = places.iter().any(|k| {
            let off = off_segment(point(ta + (tb - ta) * k), pa, pb);
            for (most, v) in here.iter_mut().zip(off) {
                *most = most.max(v.abs());
            }
            depth < MAX_DEPTH && dot(off, off) > limit * limit
        });
        if bends {
            let tm = 0.5 * (ta + tb);
            let pm = point(tm);
            todo.push((tm, pm, tb, pb, depth + 1));
            todo.push((ta, pa, tm, pm, depth + 1));
        } else {
            chain.push((tb, pb));
            stray = here;
        }
    }
    (chain, stray)
}

/// Least and greatest coordinates in the drawing.
type FlatBox = (P2, P2);

fn flat_box(knots: &[Knot]) -> FlatBox {
    let mut low = knots[0].q;
    let mut high = low;
    for knot in &knots[1..] {
        for k in 0..2 {
            low[k] = low[k].min(knot.q[k]);
            high[k] = high[k].max(knot.q[k]);
        }
    }
    (low, high)
}

/// Whether two boxes are more than `reach` apart along x or y.
fn apart(a: &FlatBox, b: &FlatBox, reach: f64) -> bool {
    (0..2).any(|k| a.0[k] - b.1[k] > reach || b.0[k] - a.1[k] > reach)
}

/// Chords in one run (see `Curve::runs`).
const RUN: usize = 8;

/// The chords of a curve's run `m`.
fn run_chords(curve: &Curve, m: usize) -> std::ops::Range<usize> {
    m * RUN..((m + 1) * RUN).min(curve.knots.len() - 1)
}

impl Curve {
    fn new(
        sight: &Sight,
        path: Path,
        kind: LineKind,
        faces: Vec<usize>,
        range: (f64, f64),
        limit: f64,
    ) -> Curve {
        let (knots, stray) = sight.trace(&path, range.0, range.1, limit);
        let (mut min, mut max) = (knots[0].p, knots[0].p);
        for knot in &knots {
            for k in 0..3 {
                min[k] = min[k].min(knot.p[k]);
                max[k] = max[k].max(knot.p[k]);
            }
        }
        // The places looked at need not be the farthest from the chords: twice as much.
        for k in 0..3 {
            min[k] -= 2.0 * stray[k];
            max[k] += 2.0 * stray[k];
        }
        let chords = knots.len() - 1;
        let runs = (0..chords)
            .step_by(RUN)
            .map(|i| flat_box(&knots[i..=(i + RUN).min(chords)]))
            .collect();
        Curve {
            path,
            kind,
            faces,
            drawn: true,
            closed: false,
            bulging: false,
            flat_box: flat_box(&knots),
            runs,
            min,
            max,
            knots,
        }
    }
}

// ---------------------------------------------------------------------------------------
// A grid over the drawing
// ---------------------------------------------------------------------------------------

struct Grid {
    corner: P2,
    cell: P2,
    n: usize,
    cells: Vec<Vec<u32>>,
}

impl Grid {
    fn new(min: P2, max: P2, n: usize) -> Grid {
        let side = |k: usize| ((max[k] - min[k]) / n as f64).max(1e-9);
        Grid { corner: min, cell: [side(0), side(1)], n, cells: vec![Vec::new(); n * n] }
    }

    /// The column (`axis` 0) or row (1) of a coordinate; those outside go to the border.
    fn slot(&self, axis: usize, value: f64) -> usize {
        // The cast sends negatives to 0.
        (((value - self.corner[axis]) / self.cell[axis]) as usize).min(self.n - 1)
    }

    fn add_box(&mut self, id: u32, min: P2, max: P2) {
        for row in self.slot(1, min[1])..=self.slot(1, max[1]) {
            for col in self.slot(0, min[0])..=self.slot(0, max[0]) {
                self.cells[row * self.n + col].push(id);
            }
        }
    }

    /// Enters a segment in the cells it passes within `pad` of, column by column.
    fn add_segment(&mut self, id: u32, a: P2, b: P2, pad: f64) {
        let (left, right) = if a[0] <= b[0] { (a, b) } else { (b, a) };
        let width = right[0] - left[0];
        for col in self.slot(0, left[0] - pad)..=self.slot(0, right[0] + pad) {
            let from = self.corner[0] + col as f64 * self.cell[0] - pad;
            let to = from + self.cell[0] + 2.0 * pad;
            let (y0, y1) = if width > pad {
                let height = |x: f64| {
                    mix2(left, right, ((x - left[0]) / width).clamp(0.0, 1.0))[1]
                };
                (height(from), height(to))
            } else {
                (left[1], right[1])
            };
            let low = self.slot(1, y0.min(y1) - pad);
            let high = self.slot(1, y0.max(y1) + pad);
            for row in low..=high {
                self.cells[row * self.n + col].push(id);
            }
        }
    }

    fn at(&self, q: P2) -> &[u32] {
        &self.cells[self.slot(1, q[1]) * self.n + self.slot(0, q[0])]
    }
}

// ---------------------------------------------------------------------------------------
// Lines of sight
// ---------------------------------------------------------------------------------------

struct Shadow {
    surface: Surface,
    form: Form,
    /// The face's box, padded.
    min: P3,
    max: P3,
    /// The box's drawing, and its greatest height towards the viewer.
    low: P2,
    high: P2,
    top: f64,
}

struct Sight<'a> {
    scene: &'a dyn Scene,
    view: Frame,
    shadows: Vec<Shadow>,
    grid: Grid,
}

fn in_box(p: P3, min: P3, max: P3) -> bool {
    (0..3).all(|k| min[k] <= p[k] && p[k] <= max[k])
}

fn place(view: &Frame, p: P3) -> P2 {
    let w = sub(p, view.origin);
    [dot(w, view.x), dot(w, view.y)]
}

fn depth(view: &Frame, p: P3) -> f64 {
    dot(sub(p, view.origin), view.z)
}

impl<'a> Sight<'a> {
    fn new(scene: &'a dyn Scene, view: &Frame) -> Sight<'a> {
        let mut shadows = Vec::with_capacity(scene.face_count());
        let mut whole = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for f in 0..scene.face_count() {
            let (min, max) = scene.face_box(f);
            let min = min.map(|v| v - BOX_PAD);
            let max = max.map(|v| v + BOX_PAD);
            let mut low = [f64::INFINITY; 2];
            let mut high = [f64::NEG_INFINITY; 2];
            let mut top = f64::NEG_INFINITY;
            for corner in 0..8usize {
                let pick = |k: usize| if corner >> k & 1 == 1 { max[k] } else { min[k] };
                let p = [pick(0), pick(1), pick(2)];
                let q = place(view, p);
                for k in 0..2 {
                    low[k] = low[k].min(q[k]);
                    high[k] = high[k].max(q[k]);
                }
                top = top.max(depth(view, p));
            }
            for k in 0..2 {
                whole.0[k] = whole.0[k].min(low[k]);
                whole.1[k] = whole.1[k].max(high[k]);
            }
            let surface = scene.surface(f);
            shadows.push(Shadow { surface, form: Form::of(&surface), min, max, low, high, top });
        }
        if shadows.is_empty() {
            whole = ([0.0; 2], [1.0; 2]);
        }
        let n = ((4.0 * shadows.len() as f64).sqrt() as usize).clamp(1, 64);
        let mut grid = Grid::new(whole.0, whole.1, n);
        for (f, s) in shadows.iter().enumerate() {
            grid.add_box(f as u32, s.low, s.high);
        }
        Sight { scene, view: *view, shadows, grid }
    }

    /// Whether face `f` hides the point `p` of `curve`, drawn at `q`.
    fn hides(&self, f: usize, curve: &Curve, p: P3, q: P2, height: f64) -> bool {
        let s = &self.shadows[f];
        if s.top <= height + LINEAR
            || (0..2).any(|k| q[k] < s.low[k] || q[k] > s.high[k])
        {
            return false;
        }
        let own = curve.faces.contains(&f);
        if own && curve.kind == LineKind::Outline {
            // A line tangent to one of these surfaces does not meet it again.
            return false;
        }
        let d = self.view.z;
        let line = restrict(&s.form, p, d);
        let hits = if own || gap(&s.form, p) <= LINEAR {
            // The crossing at the point itself does not count; another, further on, does.
            [line.other_root(), None]
        } else if let Some(miss) = line.closest_miss() {
            // Passing within LINEAR of the surface is touching it.
            let touches = gap(&s.form, along(p, d, miss)) <= LINEAR;
            [if touches { Some(miss) } else { None }, None]
        } else {
            line.roots()
        };
        hits.iter().flatten().any(|&far| {
            let hit = along(p, d, far);
            far > LINEAR
                && in_box(hit, s.min, s.max)
                && self.scene.inside(f, hit)
                && !self.still_grazing(curve, hit)
        })
    }

    /// On a bulging face the line of sight leaves an outline outside the material, but so
    /// slowly (as the square of the way) that it stays within `LINEAR` of the face for a
    /// while: a neighbour met there is met at the rim, and does not hide.
    fn still_grazing(&self, curve: &Curve, hit: P3) -> bool {
        curve.bulging
            && curve.faces.iter().any(|&f| {
                let s = &self.shadows[f];
                gap(&s.form, hit) <= 2.0 * LINEAR
                    && in_box(hit, s.min, s.max)
                    && self.scene.inside(f, hit)
            })
    }

    /// Whether face `f` can hide any of `curve`: whether its box, moved away from the viewer
    /// along the line of sight, sweeps over the curve's.
    fn reach(&self, f: usize, curve: &Curve) -> Reach {
        // `inside` allows LINEAR round the face, and touching a surface as much again.
        const AROUND: f64 = 2.0 * LINEAR - BOX_PAD;
        let s = &self.shadows[f];
        let own = curve.faces.contains(&f);
        if own && (curve.kind == LineKind::Outline || matches!(s.form, Form::Plane { .. })) {
            return Reach::Never;
        }
        // The ways along the line of sight that lead from the one box into the other.
        let (mut least, mut most) = (f64::NEG_INFINITY, f64::INFINITY);
        for k in 0..3 {
            let d = self.view.z[k];
            let near = s.min[k] - AROUND - curve.max[k];
            let far = s.max[k] + AROUND - curve.min[k];
            if d == 0.0 {
                if near > 0.0 || far < 0.0 {
                    return Reach::Never;
                }
            } else {
                let (one, two) = (near / d, far / d);
                least = least.max(one.min(two));
                most = most.min(one.max(two));
            }
        }
        if most <= LINEAR || least > most + LINEAR {
            Reach::Never
        } else if own && most <= 10.0 * LINEAR {
            Reach::Slack
        } else {
            Reach::Maybe
        }
    }

    /// Whether any face hides `p`; `near` are the faces that can hide any of the curve, and
    /// `hint` the face that hid the last point, tried first.
    fn hidden(&self, curve: &Curve, near: &[usize], p: P3, hint: &mut Option<usize>) -> bool {
        let q = place(&self.view, p);
        let height = depth(&self.view, p);
        if let Some(f) = *hint {
            if self.hides(f, curve, p, q, height) {
                return true;
            }
        }
        let hides = |f: &usize| Some(*f) != *hint && self.hides(*f, curve, p, q, height);
        let cell = self.grid.at(q);
        let found = if near.len() <= cell.len() {
            near.iter().copied().find(hides)
        } else {
            cell.iter().map(|&f| f as usize).find(hides)
        };
        if found.is_some() {
            *hint = found;
        }
        found.is_some()
    }

    /// The curve's chain, and how far it was seen to stray from it along each axis.
    fn trace(&self, path: &Path, start: f64, end: f64, limit: f64) -> (Vec<Knot>, P3) {
        let (chain, stray) = flatten(&|t| path.point(self.scene, t), start, end, limit);
        let knots = chain
            .into_iter()
            .map(|(t, p)| Knot { t, p, q: place(&self.view, p), depth: depth(&self.view, p) })
            .collect();
        (knots, stray)
    }

    fn knots(&self, path: &Path, start: f64, end: f64, limit: f64) -> Vec<Knot> {
        self.trace(path, start, end, limit).0
    }
}

/// What a face can do to a curve.
enum Reach {
    /// Hide none of it.
    Never,
    /// The curve is on the face's rim nearest the viewer: only `inside`'s slack could let
    /// the face hide a point, by a hit within some `LINEAR` of the point itself.
    Slack,
    Maybe,
}

// ---------------------------------------------------------------------------------------
// Which curves
// ---------------------------------------------------------------------------------------

/// Whether an edge is drawn: free, or its faces' normals differ somewhere along it.
fn is_sharp(scene: &dyn Scene, path: &Path, first: f64, last: f64, faces: &[usize]) -> bool {
    if faces.len() < 2 {
        return true;
    }
    if faces.iter().all(|&f| f == faces[0]) {
        return false; // a seam
    }
    const SAMPLES: usize = 32;
    // Inside the range only: at an end (a cone's apex) a face may have no normal.
    (0..SAMPLES).any(|i| {
        let t = first + (last - first) * (i as f64 + 0.5) / SAMPLES as f64;
        let p = path.point(scene, t);
        let reference = scene.normal(faces[0], p);
        faces[1..]
            .iter()
            .any(|&f| f != faces[0] && norm(sub(scene.normal(f, p), reference)) > 1e-6)
    })
}

/// The stretch of a line within a box.
fn clip_to_box(from: P3, dir: P3, min: P3, max: P3) -> Option<(f64, f64)> {
    let mut range = (f64::NEG_INFINITY, f64::INFINITY);
    for k in 0..3 {
        if dir[k].abs() < 1e-14 {
            if from[k] < min[k] || from[k] > max[k] {
                return None;
            }
        } else {
            let one = (min[k] - from[k]) / dir[k];
            let two = (max[k] - from[k]) / dir[k];
            range = (range.0.max(one.min(two)), range.1.min(one.max(two)));
        }
    }
    if range.0 < range.1 && range.0.is_finite() && range.1.is_finite() {
        Some(range)
    } else {
        None
    }
}

/// The whole curves where lines of sight along `view.z` graze a surface, with their ranges.
fn tangency(surface: &Surface, view: &Frame, min: P3, max: P3) -> Vec<(Path, f64, f64)> {
    let d = view.z;
    // Rulings: the normal at angle u is cos a·e(u) − sin a·z (a = 0 on a cylinder), square
    // to d where cos(u − φ) = tan a·(d·z)/A, d's part across the axis being A at angle φ.
    let rulings = |frame: &Frame, from_axis: f64, start: P3, half_angle: f64| {
        let (dx, dy) = (dot(d, frame.x), dot(d, frame.y));
        let across = dx.hypot(dy);
        let mut found = Vec::new();
        if across < 1e-12 {
            return found;
        }
        let cosine = half_angle.tan() * dot(d, frame.z) / across;
        if cosine.is_nan() || cosine.abs() >= 1.0 {
            return found; // at 1 the ruling is seen end on, beyond it there is none
        }
        let (sin, cos) = half_angle.sin_cos();
        for turn in [-cosine.acos(), cosine.acos()] {
            let (su, cu) = (dy.atan2(dx) + turn).sin_cos();
            let e = add(scale(frame.x, cu), scale(frame.y, su));
            let from = along(start, e, from_axis);
            let dir = add(scale(e, sin), scale(frame.z, cos));
            if let Some((a, b)) = clip_to_box(from, dir, min, max) {
                found.push((Path::Line { from, dir }, a, b));
            }
        }
        found
    };
    match surface {
        Surface::Plane { .. } => Vec::new(),
        Surface::Cylinder { frame, radius } => rulings(frame, *radius, frame.origin, 0.0),
        Surface::Cone { frame, radius, half_angle } => {
            rulings(frame, 0.0, apex(frame, *radius, *half_angle), *half_angle)
        }
        Surface::Sphere { frame, radius } => {
            let circle =
                Path::Circle { centre: frame.origin, x: view.x, y: view.y, radius: *radius };
            if *radius > 0.0 {
                vec![(circle, 0.0, TAU)]
            } else {
                Vec::new()
            }
        }
    }
}

/// Where the edges of a face cross its curves of tangency.
fn boundary_crossings(sight: &Sight, form: &Form, edges: &[&Curve]) -> Vec<P3> {
    let slope = |p: P3| restrict(form, p, sight.view.z).b;
    let mut found = Vec::new();
    for edge in edges {
        let mut next = slope(edge.knots[0].p);
        for pair in edge.knots.windows(2) {
            let (ba, bb) = (next, slope(pair[1].p));
            next = bb;
            for (b, knot) in [(ba, &pair[0]), (bb, &pair[1])] {
                if b.abs() <= 1e-9 {
                    found.push(knot.p);
                }
            }
            if (ba < 0.0) != (bb < 0.0) {
                let (mut ta, mut tb) = (pair[0].t, pair[1].t);
                for _ in 0..50 {
                    let tm = 0.5 * (ta + tb);
                    if (slope(edge.path.point(sight.scene, tm)) < 0.0) == (ba < 0.0) {
                        ta = tm;
                    } else {
                        tb = tm;
                    }
                }
                found.push(edge.path.point(sight.scene, 0.5 * (ta + tb)));
            }
        }
    }
    found
}

/// The stretches of a curve of tangency within its face, and whether that is all of a
/// circle.
fn stretches_within(
    sight: &Sight,
    f: usize,
    path: &Path,
    start: f64,
    end: f64,
    crossings: &[P3],
) -> (Vec<(f64, f64)>, bool) {
    let within = |t: f64| sight.scene.inside(f, path.point(sight.scene, t));
    const EVEN: usize = 32;
    let mut marks: Vec<f64> = (0..=EVEN)
        .map(|i| start + (end - start) * i as f64 / EVEN as f64)
        .collect();
    marks.extend(crossings.iter().map(|&p| match *path {
        Path::Circle { centre, x, y, .. } => {
            let w = sub(p, centre);
            dot(w, y).atan2(dot(w, x)).rem_euclid(TAU)
        }
        Path::Line { from, dir } => dot(sub(p, from), dir),
        Path::Edge { first, .. } => first,
    }));
    if matches!(path, Path::Line { .. }) {
        marks.push(0.0); // a cone's apex
    }
    marks.retain(|t| *t >= start && *t <= end);
    marks.sort_by(f64::total_cmp);
    marks.dedup();
    let mut samples: Vec<(f64, bool)> = Vec::with_capacity(2 * marks.len());
    for (i, &t) in marks.iter().enumerate() {
        if i > 0 {
            let mid = 0.5 * (marks[i - 1] + t);
            samples.push((mid, within(mid)));
        }
        samples.push((t, within(t)));
    }
    if matches!(path, Path::Circle { .. }) {
        match samples.iter().position(|s| !s.1) {
            None => return (vec![(start, end)], true),
            Some(i) => {
                // Start the turn outside the face, so that no stretch is split.
                let mut turned = samples[i..].to_vec();
                turned.extend(samples[..=i].iter().map(|s| (s.0 + TAU, s.1)));
                samples = turned;
            }
        }
    }
    // From an inside sample towards an outside one: the last parameter inside. A sample on
    // the boundary itself is kept as it is, not moved out by `inside`'s own slack.
    let limit = |inner: f64, outer: f64| {
        let step = path.step(4.0 * LINEAR);
        let nudged = if outer > inner { inner + step } else { inner - step };
        if (outer - inner).abs() <= step || !within(nudged) {
            return inner;
        }
        let (mut a, mut b) = (nudged, outer);
        for _ in 0..60 {
            if (b - a).abs() <= step * 0.01 {
                break;
            }
            let mid = 0.5 * (a + b);
            if within(mid) {
                a = mid;
            } else {
                b = mid;
            }
        }
        a
    };
    let mut found = Vec::new();
    let mut open: Option<f64> = None;
    for (i, &(t, is_in)) in samples.iter().enumerate() {
        match (open, is_in) {
            (None, true) => {
                open = Some(if i == 0 { t } else { limit(t, samples[i - 1].0) });
            }
            (Some(from), false) => {
                found.push((from, limit(samples[i - 1].0, t)));
                open = None;
            }
            _ => {}
        }
    }
    if let (Some(from), Some(last)) = (open, samples.last()) {
        found.push((from, last.0));
    }
    found.retain(|r| r.1 > r.0);
    (found, false)
}

/// Every edge (drawn or not: it may still bound a face that hides), then the outlines; and
/// for each face the curves (edges and outlines) that bound what it hides.
fn collect_curves(sight: &Sight, limit: f64) -> (Vec<Curve>, Vec<Vec<usize>>) {
    let scene = sight.scene;
    let mut curves = Vec::new();
    let mut edges_of: Vec<Vec<usize>> = vec![Vec::new(); scene.face_count()];
    for e in 0..scene.edge_count() {
        let (first, last) = match scene.edge_range(e) {
            Some(range) if range.0 < range.1 => range,
            _ => continue,
        };
        let faces = scene.edge_faces(e);
        let path = Path::Edge { index: e, first, last };
        for &f in &faces {
            if edges_of[f].last() != Some(&curves.len()) {
                edges_of[f].push(curves.len());
            }
        }
        let drawn = is_sharp(scene, &path, first, last, &faces);
        let curve = Curve::new(sight, path, LineKind::Sharp, faces, (first, last), limit);
        curves.push(Curve { drawn, ..curve });
    }
    let mut outlines = Vec::new();
    for (f, shadow) in sight.shadows.iter().enumerate() {
        let whole = tangency(&shadow.surface, &sight.view, shadow.min, shadow.max);
        if whole.is_empty() {
            continue;
        }
        let edges: Vec<&Curve> = edges_of[f].iter().map(|&i| &curves[i]).collect();
        let crossings = boundary_crossings(sight, &shadow.form, &edges);
        for (path, start, end) in whole {
            let (ranges, closed) = stretches_within(sight, f, &path, start, end, &crossings);
            for (from, to) in ranges {
                let middle = path.point(scene, 0.5 * (from + to));
                let outward = dot(scene.normal(f, middle), radial(&shadow.surface, middle));
                let curve =
                    Curve::new(sight, path, LineKind::Outline, vec![f], (from, to), limit);
                edges_of[f].push(curves.len() + outlines.len());
                outlines.push(Curve { closed, bulging: outward > 0.0, ..curve });
            }
        }
    }
    curves.extend(outlines);
    (curves, edges_of)
}

// ---------------------------------------------------------------------------------------
// Marks: where a curve may pass from seen to hidden
// ---------------------------------------------------------------------------------------

/// A place on a curve's chain: chord index plus the fraction along the chord. `test` asks
/// for a line of sight at the mark itself, not only between marks (at a near miss, what
/// hides may do so just there).
#[derive(Clone, Copy)]
struct Mark {
    at: f64,
    test: bool,
}

/// Marks on the chord `a` from the chord `b` in the drawing: their crossing, and wherever
/// an end of one lies within `band` of the other.
fn meet(a: (P2, P2), b: (P2, P2), band: f64, mark: &mut dyn FnMut(f64, bool)) {
    let (r, s, o) = (sub2(a.1, a.0), sub2(b.1, b.0), sub2(b.0, a.0));
    let (rr, ss) = (dot2(r, r), dot2(s, s));
    if rr.is_nan() || rr <= 0.0 {
        return;
    }
    let (len_r, len_s) = (rr.sqrt(), ss.sqrt());
    let turn = area2(r, s);
    if turn.abs() > 1e-9 * len_r * len_s {
        let on_a = area2(o, s) / turn;
        let on_b = area2(o, r) / turn;
        let (ea, eb) = (band / len_r, band / len_s);
        if on_a >= -ea && on_a <= 1.0 + ea && on_b >= -eb && on_b <= 1.0 + eb {
            mark(on_a.clamp(0.0, 1.0), false);
        }
    }
    for q in [b.0, b.1] {
        let k = (dot2(sub2(q, a.0), r) / rr).clamp(0.0, 1.0);
        if dist2(q, mix2(a.0, a.1, k)) <= band {
            mark(k, true);
        }
    }
    for (k, q) in [(0.0, a.0), (1.0, a.1)] {
        let j = if ss > 0.0 { (dot2(sub2(q, b.0), s) / ss).clamp(0.0, 1.0) } else { 0.0 };
        if dist2(q, mix2(b.0, b.1, j)) <= band {
            mark(k, true);
        }
    }
}

/// A chord with what is needed to reject a pair of them quickly.
struct Chord {
    curve: usize,
    index: usize,
    a: P2,
    b: P2,
    flat_box: FlatBox,
    /// Its least and greatest height towards the viewer.
    bottom: f64,
    top: f64,
}

impl Chord {
    fn new(curve: &Curve, c: usize, index: usize) -> Chord {
        let (a, b) = (&curve.knots[index], &curve.knots[index + 1]);
        Chord {
            curve: c,
            index,
            a: a.q,
            b: b.q,
            flat_box: flat_box(&curve.knots[index..index + 2]),
            bottom: a.depth.min(b.depth),
            top: a.depth.max(b.depth),
        }
    }
}

/// How far apart, along x or y, the boxes of chords that `meet` marks can be: each is within
/// `band` of a common point, with some room for rounding.
fn reach_of(band: f64) -> f64 {
    2.01 * band
}

/// Marks on chord `a` from chord `b`, unless they are far apart, `b` is wholly behind, or
/// they are the same or neighbours (or, with `whole`, on the same curve at all).
fn mark_from_chord(a: &Chord, b: &Chord, whole: bool, band: f64, marks: &mut Vec<Mark>) {
    if apart(&a.flat_box, &b.flat_box, reach_of(band))
        || b.top < a.bottom - band
        || (a.curve == b.curve && (whole || a.index.abs_diff(b.index) <= 1))
    {
        return;
    }
    meet((a.a, a.b), (b.a, b.b), band, &mut |k, test| {
        marks.push(Mark { at: a.index as f64 + k, test });
    });
}

/// All marks of the curves `wanted`; the other curves' lists stay empty.
fn collect_marks(sight: &Sight, curves: &[Curve], wanted: &[bool], band: f64) -> Vec<Vec<Mark>> {
    let mut marks: Vec<Vec<Mark>> = curves.iter().map(|_| Vec::new()).collect();
    if !wanted.contains(&true) {
        return marks;
    }

    // In the drawing: chords against chords.
    let mut chords: Vec<Chord> = Vec::new();
    let mut low = [f64::INFINITY; 2];
    let mut high = [f64::NEG_INFINITY; 2];
    for (c, curve) in curves.iter().enumerate() {
        chords.extend((0..curve.knots.len() - 1).map(|i| Chord::new(curve, c, i)));
        for k in 0..2 {
            low[k] = low[k].min(curve.flat_box.0[k]);
            high[k] = high[k].max(curve.flat_box.1[k]);
        }
    }
    let n = ((chords.len() as f64).sqrt() as usize).clamp(1, 128);
    let mut grid = Grid::new(low, high, n);
    for (id, chord) in chords.iter().enumerate() {
        grid.add_segment(id as u32, chord.a, chord.b, band);
    }
    for cell in &grid.cells {
        for &one in cell {
            let a = &chords[one as usize];
            if !wanted[a.curve] {
                continue;
            }
            let whole = curves[a.curve].kind == LineKind::Outline;
            for &other in cell {
                mark_from_chord(a, &chords[other as usize], whole, band, &mut marks[a.curve]);
            }
        }
    }

    // In space: chords through faces.
    for (c, curve) in curves.iter().enumerate().filter(|(c, _)| wanted[*c]) {
        for f in 0..sight.shadows.len() {
            mark_piercings(sight, curve, f, band, &mut marks[c]);
        }
    }
    marks
}

/// Marks where a curve's chords go through a face's surface, within the face's box.
fn mark_piercings(sight: &Sight, curve: &Curve, f: usize, band: f64, marks: &mut Vec<Mark>) {
    let s = &sight.shadows[f];
    if (0..3).any(|k| curve.max[k] + band < s.min[k] || curve.min[k] - band > s.max[k])
        || curve.faces.contains(&f)
    {
        return;
    }
    for (i, pair) in curve.knots.windows(2).enumerate() {
        let (a, b) = (pair[0].p, pair[1].p);
        if (0..3).any(|k| a[k].max(b[k]) + band < s.min[k] || a[k].min(b[k]) - band > s.max[k]) {
            continue;
        }
        for k in restrict(&s.form, a, sub(b, a)).roots().into_iter().flatten() {
            if (0.0..=1.0).contains(&k) {
                marks.push(Mark { at: i as f64 + k, test: false });
            }
        }
    }
}

/// Marks on curve `c` from curve `e`, by boxes round runs of chords, then chord by chord.
fn mark_from_curve(curves: &[Curve], c: usize, e: usize, band: f64, marks: &mut Vec<Mark>) {
    let (one, other) = (&curves[c], &curves[e]);
    if e == c && one.kind == LineKind::Outline {
        return;
    }
    let reach = reach_of(band);
    if apart(&one.flat_box, &other.flat_box, reach) {
        return;
    }
    for (m, run) in one.runs.iter().enumerate() {
        if apart(run, &other.flat_box, reach) {
            continue;
        }
        for (n, other_run) in other.runs.iter().enumerate() {
            if apart(run, other_run, reach) {
                continue;
            }
            for i in run_chords(one, m) {
                let a = Chord::new(one, c, i);
                for j in run_chords(other, n) {
                    mark_from_chord(&a, &Chord::new(other, e, j), false, band, marks);
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------------------
// Stretches
// ---------------------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct Stretch {
    from: f64,
    to: f64,
    hidden: bool,
}

/// The chord index and fraction of a place on a chain.
fn split_place(curve: &Curve, at: f64) -> (usize, f64) {
    let i = (at as usize).min(curve.knots.len() - 2);
    (i, (at - i as f64).clamp(0.0, 1.0))
}

fn drawn_place(curve: &Curve, at: f64) -> P2 {
    let (i, k) = split_place(curve, at);
    mix2(curve.knots[i].q, curve.knots[i + 1].q, k)
}

/// The curve's parameter at a place on its chain. An edge's parameter need not run evenly
/// along a chord, so there the fraction is looked for when the even guess is off.
fn parameter(sight: &Sight, curve: &Curve, at: f64, close: f64) -> f64 {
    let (i, k) = split_place(curve, at);
    let (a, b) = (&curve.knots[i], &curve.knots[i + 1]);
    let guess = a.t + (b.t - a.t) * k;
    if !matches!(curve.path, Path::Edge { .. }) {
        return guess;
    }
    let chord = sub(b.p, a.p);
    let len2 = dot(chord, chord);
    if len2.is_nan() || len2 <= 0.0 {
        return guess;
    }
    let ahead = |t: f64| dot(sub(curve.path.point(sight.scene, t), a.p), chord) / len2 - k;
    let near = close / len2.sqrt();
    let (mut low, mut high, mut t) = (a.t, b.t, guess);
    for _ in 0..60 {
        let error = ahead(t);
        if error.abs() <= near {
            break;
        }
        if error < 0.0 {
            low = t;
        } else {
            high = t;
        }
        t = 0.5 * (low + high);
    }
    t
}

/// Sorts a curve's marks, adds its ends and a few even places, and leaves out those too
/// close to the one before.
fn thin(curve: &Curve, mut marks: Vec<Mark>, tolerance: f64) -> Vec<Mark> {
    let end = (curve.knots.len() - 1) as f64;
    // A few even places as well, as insurance.
    marks.extend((1..8).map(|i| Mark { at: end * i as f64 / 8.0, test: false }));
    marks.sort_by(|a, b| a.at.total_cmp(&b.at));

    // Thin them out: closer than this, no stretch between them would be kept.
    let spacing = 0.25 * tolerance;
    let mut kept = vec![Mark { at: 0.0, test: false }];
    let mut last_place = curve.knots[0].q;
    for mark in marks {
        let q = drawn_place(curve, mark.at);
        if dist2(q, last_place) > spacing {
            kept.push(mark);
            last_place = q;
        }
    }
    let end_place = curve.knots[curve.knots.len() - 1].q;
    while kept.len() > 1
        && dist2(drawn_place(curve, kept[kept.len() - 1].at), end_place) <= spacing
    {
        kept.pop();
    }
    kept.push(Mark { at: end, test: false });
    kept
}

/// How near a line of sight must be to the place asked for.
fn closeness(tolerance: f64) -> f64 {
    0.1 * (0.25 * tolerance)
}

/// Where to test, from one mark up to and including the next.
fn places(from: Mark, to: Mark) -> impl Iterator<Item = f64> {
    let middle = 0.5 * (from.at + to.at);
    [Some(middle), if to.test { Some(to.at) } else { None }].into_iter().flatten()
}

/// What to do with a curve.
enum Plan {
    /// Not drawn.
    Skip,
    /// One stretch.
    Whole { hidden: bool },
    /// To be cut; `near` are the faces that may hide some of it.
    Cut { near: Vec<usize> },
}

/// Whether a few faces are found that together hide all of a curve.
///
/// What a set of faces hides of a curve changes only at the marks those faces themselves
/// make. So if, between all of these, every place tested is hidden by one of the set, all of
/// the curve is hidden, and the other faces' marks, however many, need not be known. False
/// means only that this did not succeed.
fn wholly_hidden(
    sight: &Sight,
    curves: &[Curve],
    c: usize,
    near: &[usize],
    bounds: &[Vec<usize>],
    band: f64,
    tolerance: f64,
) -> bool {
    const FEW: usize = 8;
    let curve = &curves[c];
    let end = (curve.knots.len() - 1) as f64;
    // Finds a face hiding the place, among those chosen or else as a new choice; whether
    // there is one, and whether it is new.
    let cover = |at: f64, chosen: &mut Vec<usize>| -> (bool, bool) {
        let t = parameter(sight, curve, at, closeness(tolerance));
        let p = curve.path.point(sight.scene, t);
        let (q, height) = (place(&sight.view, p), depth(&sight.view, p));
        let hider = |among: &[usize]| {
            among.iter().copied().find(|&f| sight.hides(f, curve, p, q, height))
        };
        if hider(chosen.as_slice()).is_some() {
            return (true, false);
        }
        match hider(near) {
            Some(f) => {
                chosen.push(f);
                (true, true)
            }
            None => (false, false),
        }
    };
    // A curve partly seen mostly shows it at once.
    let mut chosen = Vec::new();
    for i in 0..8 {
        if !cover(end * (i as f64 + 0.5) / 8.0, &mut chosen).0 {
            return false;
        }
    }
    let mut marks = Vec::new();
    let mut marked = 0;
    'choice: loop {
        if chosen.len() > FEW {
            return false;
        }
        for &f in &chosen[marked..] {
            if bounds[f].is_empty() {
                return false; // its boundary is not known
            }
            for &e in &bounds[f] {
                mark_from_curve(curves, c, e, band, &mut marks);
            }
            mark_piercings(sight, curve, f, band, &mut marks);
        }
        marked = chosen.len();
        for pair in thin(curve, marks.clone(), tolerance).windows(2) {
            for at in places(pair[0], pair[1]) {
                match cover(at, &mut chosen) {
                    (false, _) => return false,
                    (true, true) => continue 'choice,
                    (true, false) => {}
                }
            }
        }
        return true;
    }
}

/// Cuts a curve into seen and hidden stretches, in order along it.
fn cut(
    sight: &Sight,
    curve: &Curve,
    near: &[usize],
    marks: Vec<Mark>,
    tolerance: f64,
) -> Vec<Stretch> {
    let kept = thin(curve, marks, tolerance);
    let mut hint = None;
    let mut test =
        |t: f64| sight.hidden(curve, near, curve.path.point(sight.scene, t), &mut hint);
    let close = closeness(tolerance);
    let first = curve.knots[0].t;
    let last = curve.knots[curve.knots.len() - 1].t;

    let mut stretches: Vec<Stretch> = Vec::new();
    let mut previous = first;
    for pair in kept.windows(2) {
        for at in places(pair[0], pair[1]) {
            let t = parameter(sight, curve, at, close).max(previous);
            let hidden = test(t);
            match stretches.last_mut() {
                None => stretches.push(Stretch { from: first, to: t, hidden }),
                Some(now) if now.hidden == hidden => now.to = t,
                Some(now) => {
                    // Close in on the change, each side keeping what was tested on it.
                    let (mut a, mut b) = (previous, t);
                    for _ in 0..60 {
                        let pa = curve.path.point(sight.scene, a);
                        let pb = curve.path.point(sight.scene, b);
                        if norm(sub(pa, pb)) <= (tolerance / 64.0).max(1e-9) {
                            break;
                        }
                        let mid = 0.5 * (a + b);
                        if test(mid) == hidden {
                            b = mid;
                        } else {
                            a = mid;
                        }
                    }
                    now.to = a;
                    stretches.push(Stretch { from: b, to: t, hidden });
                }
            }
            previous = t;
        }
    }
    if let Some(now) = stretches.last_mut() {
        now.to = last;
    }
    // A closed outline's start is no cut.
    if curve.closed && stretches.len() > 1 {
        let (head, tail) = (stretches[0], stretches[stretches.len() - 1]);
        if head.hidden == tail.hidden {
            stretches.remove(0);
            if let Some(now) = stretches.last_mut() {
                now.to = head.to + TAU;
            }
        }
    }
    stretches
}

/// The length in the drawing of a chain of chords.
fn drawn_length(knots: &[Knot]) -> f64 {
    knots.windows(2).map(|w| dist2(w[0].q, w[1].q)).sum()
}

/// The least length drawn: `tolerance`, less some rounding.
fn long_enough(tolerance: f64) -> f64 {
    tolerance * (1.0 - 1e-9)
}

/// Drops the stretches shorter than `tolerance`; what they leave (a gap shorter than
/// `tolerance`) is closed when the same kind lies on both sides, or at the curve's ends.
fn tidy(stretches: Vec<Stretch>, tolerance: f64, length: &dyn Fn(f64, f64) -> f64) -> Vec<Stretch> {
    let (start, end) = match (stretches.first(), stretches.last()) {
        (Some(a), Some(b)) => (a.from, b.to),
        _ => return stretches,
    };
    let enough = long_enough(tolerance);
    let mut kept: Vec<Stretch> = Vec::with_capacity(stretches.len());
    for s in stretches {
        if length(s.from, s.to) < enough {
            continue;
        }
        match kept.last_mut() {
            Some(now) if now.hidden == s.hidden && length(now.to, s.from) < tolerance => {
                now.to = s.to;
            }
            _ => kept.push(s),
        }
    }
    if let Some(s) = kept.first_mut() {
        if length(start, s.from) < tolerance {
            s.from = start;
        }
    }
    if let Some(s) = kept.last_mut() {
        if length(s.to, end) < tolerance {
            s.to = end;
        }
    }
    kept
}

/// Draws the scene. With `shortcuts`, curves wholly seen or wholly hidden are recognised
/// without collecting all their marks; the drawing is the same without (the tests compare).
pub fn draw(scene: &dyn Scene, view: &Frame, tolerance: f64, shortcuts: bool) -> Drawing {
    let sight = Sight::new(scene, view);

    // The scene's size, for limits that rounding or cost impose on the tolerance.
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut take = |p: P3| {
        for k in 0..3 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
        }
    };
    for s in &sight.shadows {
        take(s.min);
        take(s.max);
    }
    for e in 0..scene.edge_count() {
        if let Some((first, last)) = scene.edge_range(e) {
            for i in 0..=4 {
                take(scene.edge_point(e, first + (last - first) * i as f64 / 4.0));
            }
        }
    }
    let size = norm(sub(max, min));
    if !size.is_finite() {
        return Drawing::default(); // nothing there
    }
    let coarse = (0.25 * tolerance).min(1e-3 * size).max(1e-7 * size).max(1e-9);
    let fine = (0.9 * tolerance).max(1e-12 * size).max(1e-9);
    let band = 2.0 * coarse + LINEAR;

    let (curves, bounds) = collect_curves(&sight, coarse);
    // Faces with little boundary are the cheapest to settle a curve by: tried first.
    let weight: Vec<usize> =
        bounds.iter().map(|b| b.iter().map(|&c| curves[c].knots.len()).sum()).collect();
    let plans: Vec<Plan> = (0..curves.len())
        .map(|c| {
            let curve = &curves[c];
            // An edge seen end on draws to a point.
            if !curve.drawn || drawn_length(&curve.knots) <= LINEAR {
                return Plan::Skip;
            }
            let mut near = Vec::new();
            let mut may_hide = false;
            for f in 0..sight.shadows.len() {
                match sight.reach(f, curve) {
                    Reach::Never => continue,
                    Reach::Slack => {}
                    Reach::Maybe => may_hide = true,
                }
                near.push(f);
            }
            if shortcuts {
                if !may_hide {
                    return Plan::Whole { hidden: false };
                }
                near.sort_by_key(|&f| weight[f]);
                if wholly_hidden(&sight, &curves, c, &near, &bounds, band, tolerance) {
                    return Plan::Whole { hidden: true };
                }
            }
            Plan::Cut { near }
        })
        .collect();
    let wanted: Vec<bool> = plans.iter().map(|p| matches!(p, Plan::Cut { .. })).collect();
    let marks = collect_marks(&sight, &curves, &wanted, band);

    let mut drawing = Drawing::default();
    let mut enter = |curve: &Curve, knots: &[Knot], hidden: bool| {
        let line = DrawnLine { kind: curve.kind, points: knots.iter().map(|k| k.q).collect() };
        if hidden {
            drawing.hidden.push(line);
        } else {
            drawing.visible.push(line);
        }
    };
    for ((curve, plan), marks) in curves.iter().zip(&plans).zip(marks) {
        let near = match plan {
            Plan::Skip => continue,
            Plan::Whole { hidden } => {
                let (first, last) = (curve.knots[0].t, curve.knots[curve.knots.len() - 1].t);
                let knots = sight.knots(&curve.path, first, last, fine);
                let drawn = drawn_length(&knots);
                if drawn >= long_enough(tolerance) && drawn > LINEAR {
                    enter(curve, &knots, *hidden);
                }
                continue;
            }
            Plan::Cut { near } => near,
        };
        let length = |from: f64, to: f64| {
            if to > from {
                drawn_length(&sight.knots(&curve.path, from, to, fine))
            } else {
                0.0
            }
        };
        for s in tidy(cut(&sight, curve, near, marks, tolerance), tolerance, &length) {
            let knots = sight.knots(&curve.path, s.from, s.to, fine);
            if drawn_length(&knots) > LINEAR {
                enter(curve, &knots, s.hidden);
            }
        }
    }
    drawing
}
