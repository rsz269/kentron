//! Which region of a connected part of the figure something lies in.

use super::curve::{length_of, Foot};
use super::order::Figure;
use super::super::P2;
use std::cell::{Cell, LazyCell, OnceCell};

#[derive(Clone, Copy)]
pub struct Bounds {
    pub low: P2,
    pub high: P2,
}

impl Bounds {
    pub fn around(points: impl IntoIterator<Item = P2>) -> Self {
        let mut bounds = Bounds { low: [f64::INFINITY; 2], high: [f64::NEG_INFINITY; 2] };
        for p in points {
            bounds = bounds.with(&Bounds { low: p, high: p });
        }
        bounds
    }

    fn with(&self, other: &Bounds) -> Bounds {
        Bounds {
            low: [self.low[0].min(other.low[0]), self.low[1].min(other.low[1])],
            high: [self.high[0].max(other.high[0]), self.high[1].max(other.high[1])],
        }
    }

    fn widened(&self, by: f64) -> Bounds {
        Bounds { low: self.low.map(|x| x - by), high: self.high.map(|x| x + by) }
    }

    fn distance(&self, p: P2) -> f64 {
        let outside = |i: usize| (self.low[i] - p[i]).max(p[i] - self.high[i]).max(0.0);
        length_of([outside(0), outside(1)])
    }

    fn holds(&self, other: &Bounds, slack: f64) -> bool {
        (0..2).all(|i| self.low[i] - slack <= other.low[i] && self.high[i] + slack >= other.high[i])
    }
}

struct Branch {
    bounds: Bounds,
    /// Items `first..last` of the order; the branch splits in two unless `second` is 0: the next one, and that.
    first: usize,
    last: usize,
    second: usize,
}

/// Boxes in a tree, so that a search passes by most of them.
pub struct Tree {
    boxes: Vec<Bounds>,
    order: Vec<usize>,
    branches: Vec<Branch>,
}

impl Tree {
    pub fn new(boxes: Vec<Bounds>) -> Self {
        let count = boxes.len();
        let mut tree = Tree { boxes, order: (0..count).collect(), branches: Vec::new() };
        if count > 0 {
            tree.grow(0, count);
        }
        tree
    }

    fn grow(&mut self, first: usize, last: usize) {
        let empty = Bounds::around([]);
        let bounds = self.order[first..last].iter().fold(empty, |sum, &i| sum.with(&self.boxes[i]));
        let here = self.branches.len();
        self.branches.push(Branch { bounds, first, last, second: 0 });
        if last - first <= 4 {
            return;
        }
        let axis = if bounds.high[1] - bounds.low[1] > bounds.high[0] - bounds.low[0] { 1 } else { 0 };
        let boxes = &self.boxes;
        let middle = |i: usize| 0.5 * boxes[i].low[axis] + 0.5 * boxes[i].high[axis];
        let half = (last - first) / 2;
        self.order[first..last].select_nth_unstable_by(half, |&a, &b| middle(a).total_cmp(&middle(b)).then(a.cmp(&b)));
        self.grow(first, first + half);
        self.branches[here].second = self.branches.len();
        self.grow(first + half, last);
    }

    /// Hands over every item whose box is `wanted`, which must hold for any box around a wanted one.
    fn search(&self, wanted: impl Fn(&Bounds) -> bool, mut found: impl FnMut(usize)) {
        let mut waiting = if self.branches.is_empty() { vec![] } else { vec![0] };
        while let Some(i) = waiting.pop() {
            let branch = &self.branches[i];
            if !wanted(&branch.bounds) {
                continue;
            }
            if branch.second > 0 {
                waiting.push(branch.second);
                waiting.push(i + 1);
            } else {
                self.order[branch.first..branch.last].iter().filter(|&&item| wanted(&self.boxes[item])).for_each(|&item| found(item));
            }
        }
    }
}

struct Side {
    from: P2,
    to: P2,
    arc: usize,
    /// Its segment in the arc's line; `None` where the arc is drawn out to the place it was joined to.
    segment: Option<usize>,
}

impl Side {
    /// Around all that the curve may reach there.
    fn bounds(&self, figure: &Figure) -> Bounds {
        Bounds::around([self.from, self.to]).widened(figure.curves[self.arc].sag)
    }
}

/// Hands over an arc's segments, and what it is drawn out by at its ends.
fn each_side(figure: &Figure, arc: usize, mut visit: impl FnMut(Side)) {
    let line = figure.arcs[arc].line;
    let [start, end] = figure.nodes[arc].map(|node| figure.places[node]);
    let last = line[line.len() - 1];
    if start != line[0] {
        visit(Side { from: start, to: line[0], arc, segment: None });
    }
    for (k, w) in line.windows(2).enumerate() {
        visit(Side { from: w[0], to: w[1], arc, segment: Some(k) });
    }
    if end != last {
        visit(Side { from: last, to: end, arc, segment: None });
    }
}

/// Around all of an arc's sides.
fn arc_bounds(figure: &Figure, arc: usize) -> Bounds {
    let curve = &figure.curves[arc];
    let [start, end] = figure.nodes[arc].map(|node| figure.places[node]);
    Bounds::around([curve.low, curve.high, start, end]).widened(curve.sag)
}

/// A part is searched side by side until as many sides have been looked at as this many times all it has; then a tree is worth its while.
const SCANS_BEFORE_TREE: usize = 16;

/// A loop as it was traced: the halves in turn, with what they surround on the left.
pub struct Ring {
    pub halves: Vec<usize>,
    pub area: f64,
    pub part: usize,
    /// Whether it is its part's outer rim, seen from outside.
    pub outside: bool,
}

/// Arcs connected to each other, ready to be searched.
pub struct Part<'a> {
    arcs: &'a [usize],
    /// Around all that its curves may reach.
    bounds: Bounds,
    /// How many points its arcs have, and how many have been looked at so far.
    points: usize,
    looked_at: Cell<usize>,
    tree: OnceCell<(Vec<Side>, Tree)>,
}

impl<'a> Part<'a> {
    pub fn new(figure: &Figure, arcs: &'a [usize]) -> Self {
        let bounds = arcs.iter().fold(Bounds::around([]), |sum, &arc| sum.with(&arc_bounds(figure, arc)));
        let points = arcs.iter().map(|&arc| figure.arcs[arc].line.len()).sum();
        Part { arcs, bounds, points, looked_at: Cell::new(0), tree: OnceCell::new() }
    }

    /// Hands over every side whose box is `wanted`, which must hold for any box around a wanted one.
    fn search(&self, figure: &Figure, wanted: impl Fn(&Bounds) -> bool, mut found: impl FnMut(&Side)) {
        if self.looked_at.get() > SCANS_BEFORE_TREE * self.points {
            let (sides, tree) = self.tree.get_or_init(|| {
                let mut sides = Vec::with_capacity(self.points);
                self.arcs.iter().for_each(|&arc| each_side(figure, arc, |side| sides.push(side)));
                let boxes = sides.iter().map(|side| side.bounds(figure)).collect();
                (sides, Tree::new(boxes))
            });
            tree.search(wanted, |i| found(&sides[i]));
            return;
        }
        let mut looked_at = self.looked_at.get() + self.arcs.len();
        for &arc in self.arcs {
            if wanted(&arc_bounds(figure, arc)) {
                looked_at += figure.arcs[arc].line.len();
                each_side(figure, arc, |side| {
                    if wanted(&side.bounds(figure)) {
                        found(&side);
                    }
                });
            }
        }
        self.looked_at.set(looked_at);
    }

    /// The bounded region whose polylines go around `p`.
    fn around(&self, figure: &Figure, p: P2, rings: &[Ring], left_of: &[usize]) -> Option<usize> {
        let mut turns: Vec<(usize, i32)> = Vec::new();
        let level_right = |b: &Bounds| b.low[1] <= p[1] && b.high[1] >= p[1] && b.high[0] >= p[0];
        self.search(figure, level_right, |side| {
            let upward = side.from[1] <= p[1];
            if upward == (side.to[1] <= p[1]) {
                return;
            }
            let (a, b) = if upward { (side.from, side.to) } else { (side.to, side.from) };
            // Only sides to the right of `p` count: it is to the left of them, seen upwards.
            if (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) > 0.0 {
                let turn = if upward { 1 } else { -1 };
                turns.push((left_of[2 * side.arc], turn));
                turns.push((left_of[2 * side.arc + 1], -turn));
            }
        });
        turns.sort_unstable();
        let mut best: Option<usize> = None;
        for run in turns.chunk_by(|a, b| a.0 == b.0) {
            let ring = run[0].0;
            let inside = !rings[ring].outside && run.iter().map(|t| t.1).sum::<i32>() > 0;
            if inside && best.map_or(true, |b| rings[ring].area > rings[b].area) {
                best = Some(ring);
            }
        }
        best
    }

    /// The arc that seems nearest to `p` among those that, for all their polylines and `noise` can show, may be on either side of it.
    fn doubtful(&self, figure: &Figure, p: P2, noise: f64) -> Option<Doubt> {
        let mut nearest: Option<Doubt> = None;
        self.search(
            figure,
            |b| b.distance(p) <= noise,
            |side| {
                let &Side { from, to, arc, segment } = side;
                let curve = &figure.curves[arc];
                let mut distance = distance_to(from, to, p);
                if distance - curve.sag > noise {
                    return;
                }
                let foot = segment.map(|k| curve.foot_on(k, p)).filter(|foot| !curve.at_an_end(foot));
                let left = foot.map_or(0.0, |foot| curve.guessed_offset(p, &foot));
                if foot.is_some_and(|foot| foot.part > 0.0 && foot.part < 1.0) {
                    distance = left.abs();
                }
                if nearest.as_ref().map_or(true, |n| distance < n.distance) {
                    nearest = Some(Doubt { p, distance, arc, foot, left });
                }
            },
        );
        nearest
    }

    /// The bounded region that something lies in which does not cross this part, told by a point of its curves, or if that is not sure,
    /// by more of them.
    fn region_of<F: FnOnce() -> Vec<Probe>>(
        &self,
        figure: &Figure,
        first: P2,
        probes: &LazyCell<Vec<Probe>, F>,
        rings: &[Ring],
        left_of: &[usize],
    ) -> Option<usize> {
        let near = figure.tolerance.near;
        if self.doubtful(figure, first, near).is_none() {
            return self.around(figure, first, rings, left_of);
        }
        let mut doubts = Vec::new();
        for probe in probes.iter() {
            match self.doubtful(figure, probe.point, near + probe.sag) {
                None => return self.around(figure, probe.point, rings, left_of),
                Some(doubt) if probe.on_curve => doubts.push(doubt),
                Some(_) => {}
            }
        }
        // The polylines may show any of them on the wrong side. Believed is the one furthest off, measured by what is not known there.
        let mut guesses: Vec<(f64, Option<usize>, Doubt)> = doubts
            .into_iter()
            .map(|doubt| {
                let unknown = near + figure.curves[doubt.arc].sag;
                match doubt.foot {
                    Some(_) => (doubt.left.abs() / unknown, beside(doubt.arc, doubt.left, rings, left_of), doubt),
                    None => (0.5 * doubt.distance / unknown, self.around(figure, doubt.p, rings, left_of), doubt),
                }
            })
            .collect();
        guesses.sort_by(|a, b| b.0.total_cmp(&a.0));
        guesses.truncate(3);
        for (weight, region, doubt) in &mut guesses {
            let truly = doubt.foot.and_then(|foot| figure.true_offset(doubt.arc, doubt.p, &foot));
            if let Some(left) = truly {
                *weight = left.abs() / near;
                *region = beside(doubt.arc, left, rings, left_of);
            }
        }
        guesses.sort_by(|a, b| b.0.total_cmp(&a.0));
        guesses.first().and_then(|guess| guess.1)
    }
}

/// A point so near an arc that the side it is on is not sure.
struct Doubt {
    p: P2,
    distance: f64,
    arc: usize,
    /// The nearest place on the arc, unless that is one of its ends.
    foot: Option<Foot>,
    /// How far left of the arc the point seems to be.
    left: f64,
}

/// The bounded region beside an arc, on the left if `left` is positive.
fn beside(arc: usize, left: f64, rings: &[Ring], left_of: &[usize]) -> Option<usize> {
    let ring = left_of[if left > 0.0 { 2 * arc } else { 2 * arc + 1 }];
    Some(ring).filter(|&r| !rings[r].outside)
}

fn distance_to(a: P2, b: P2, p: P2) -> f64 {
    let way = [b[0] - a[0], b[1] - a[1]];
    let square = way[0] * way[0] + way[1] * way[1];
    let part = if square > 0.0 { (((p[0] - a[0]) * way[0] + (p[1] - a[1]) * way[1]) / square).clamp(0.0, 1.0) } else { 0.0 };
    length_of([a[0] + way[0] * part - p[0], a[1] + way[1] * part - p[1]])
}

pub struct Probe {
    point: P2,
    on_curve: bool,
    /// How far from the point the curve may be.
    sag: f64,
}

/// Up to 16 of the points of a polyline, spread along it, and the middles of as many segments, from which its curve may stray by `sag`.
pub fn probes(line: &[P2], sag: f64) -> Vec<Probe> {
    let step = line.len().div_ceil(16).max(1);
    let given = line.iter().step_by(step).map(|&point| Probe { point, on_curve: true, sag: 0.0 });
    let middle = |a: P2, b: P2| [0.5 * a[0] + 0.5 * b[0], 0.5 * a[1] + 0.5 * b[1]];
    let middles = line.windows(2).step_by(step).map(|w| Probe { point: middle(w[0], w[1]), on_curve: false, sag });
    given.chain(middles).collect()
}

/// All parts of a figure with their regions.
pub struct Map<'a> {
    pub figure: &'a Figure<'a>,
    pub rings: &'a [Ring],
    /// The ring on the left of each half.
    pub left_of: &'a [usize],
    parts: Vec<Part<'a>>,
    tree: Tree,
}

impl<'a> Map<'a> {
    pub fn new(figure: &'a Figure<'a>, rings: &'a [Ring], left_of: &'a [usize], parts: Vec<Part<'a>>) -> Self {
        let tree = Tree::new(parts.iter().map(|p| p.bounds).collect());
        Map { figure, rings, left_of, parts, tree }
    }

    /// The regions, at most one of each part but `own`, that something lies in, told by its bounds and a point of its curves; more
    /// points are asked for only if that one is not sure.
    pub fn regions_around(&self, bounds: &Bounds, first: P2, more: impl FnOnce() -> Vec<Probe>, own: Option<usize>) -> Vec<usize> {
        let probes = LazyCell::new(more);
        let mut found = Vec::new();
        self.tree.search(
            |b| b.holds(bounds, self.figure.tolerance.near),
            |part| {
                if Some(part) != own {
                    found.extend(self.parts[part].region_of(self.figure, first, &probes, self.rings, self.left_of));
                }
            },
        );
        found
    }
}
