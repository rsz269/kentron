//! Card c9: the new edges along which two faces meet.

use super::boxes::Boxes;
use super::trace::{beyond_box, distance, is_finite, Trace};
use super::{Edge, Faces, Known, Meeting, Setting, Side, Stretch, P3};

/// Where along a stretch it is looked at, by length: the middle first, then unevenly, so as not to fall in step with anything regular.
static LOOKS: [f64; 5] = [0.5, 0.29, 0.73, 0.12, 0.9];
/// Looks that do where nothing speaks for inaccurate edges.
const FEW: usize = 3;

/// The stretches of the meeting curves inside both faces, where no edge runs yet: in the order of the curves, then along each.
/// Each ends at known points, or is a closed curve taken whole.
pub fn stretches(meetings: &[Meeting], faces: &dyn Faces, known: &[Known], edges: &[Edge], setting: Setting) -> Vec<Stretch> {
    let tolerance = size(setting.tolerance);
    let mut edges_at = vec![Vec::new(); known.len()];
    for (number, edge) in edges.iter().enumerate() {
        for &point in edge.on {
            if let Some(list) = edges_at.get_mut(point) {
                list.push(number);
            }
        }
    }
    let places = Boxes::new(edges.iter().map(|edge| edge.curve.bounds()).collect());
    let scene = Scene { faces, known, edges, edges_at, places, tolerance, beside: size(setting.beside) };

    let mut lines = Vec::new();
    for (number, meeting) in meetings.iter().enumerate() {
        if let Some(trace) = Trace::new(meeting.curve, tolerance) {
            let passes = passes(meeting, &trace, known);
            lines.push((Line { number, trace }, passes));
        }
    }
    let mut arms = vec![0; known.len()];
    for (line, passes) in &lines {
        for pass in passes {
            arms[pass.point] += arms_of(pass, &line.trace, tolerance);
        }
    }

    let mut found = Vec::new();
    for (line, mut passes) in lines {
        passes.retain(|pass| !pass.crossing || arms[pass.point] >= 2);
        for pass in &mut passes {
            pass.settled |= pass.crossing;
        }
        drop_merged(&mut passes, &meetings[line.number], &line.trace, known);
        let passes = one_at_each_place(passes, &line.trace, tolerance);
        let kept = scene.without_passed_by(&line, &passes);
        scene.collect(&line, &kept, kept.len() < passes.len(), &mut found);
    }
    found
}

/// A distance given by the caller, or 0 if it is no such thing.
fn size(x: f64) -> f64 {
    if x.is_finite() && x > 0.0 { x } else { 0.0 }
}

fn slack_of(vertex: &Known) -> f64 {
    size(vertex.slack).max(size(vertex.sure))
}

/// How inaccurate the edges at the vertex are: they are so only where `slack` is greater than `sure`.
fn doubt_of(vertex: &Known) -> f64 {
    if size(vertex.slack) > size(vertex.sure) { size(vertex.slack) } else { 0.0 }
}

struct Line<'a> {
    number: usize,
    trace: Trace<'a>,
}

/// A curve coming to a known point.
#[derive(Clone, Copy)]
struct Pass {
    t: f64,
    /// Length of the curve up to there.
    along: f64,
    point: usize,
    /// Distance from the curve to the point.
    off: f64,
    /// The caller said so.
    named: bool,
    /// It is certain that the curve passes the point; otherwise it may only run by.
    settled: bool,
    /// Certain only if this is a crossing: if two arms come to the point.
    crossing: bool,
}

/// All the places where the curve passes, or may pass, a known point; in no order.
fn passes(meeting: &Meeting, trace: &Trace, known: &[Known]) -> Vec<Pass> {
    let mut named = vec![Vec::new(); known.len()];
    for &(t, point) in meeting.met {
        if let Some(list) = named.get_mut(point) {
            if t.is_finite() {
                list.push(trace.into_range(t));
            }
        }
    }
    let mut roughness = vec![0.0_f64; known.len()];
    for &(point, off) in meeting.rough {
        if let Some(entry) = roughness.get_mut(point) {
            *entry = entry.max(size(off));
        }
    }
    let mut barred = vec![false; known.len()];
    for &point in meeting.not_on {
        if let Some(entry) = barred.get_mut(point) {
            *entry = true;
        }
    }

    let (low, high) = meeting.curve.bounds();
    let mut all = Vec::new();
    for (point, vertex) in known.iter().enumerate() {
        let reach = slack_of(vertex).max(roughness[point]);
        let far = named[point].is_empty() && beyond_box(vertex.place, low, high, reach);
        if far || barred[point] || !is_finite(vertex.place) {
            continue;
        }
        let noise = trace.noise_by(vertex.place, reach);
        let sure = size(vertex.sure);
        for Visit { t, off, basis } in visits(trace, vertex.place, sure, reach, noise, &named[point]) {
            let named = basis == Basis::Named;
            let settled = named || off <= sure;
            let crossing = !settled && off <= roughness[point];
            all.push(Pass { t, along: trace.along(t), point, off, named, settled, crossing });
        }
    }
    all
}

/// How it is known that a curve comes to a point; the better the greater.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
enum Basis {
    /// By the curve's points, noisy or not.
    Found,
    /// The point is at the very end of an open curve, which is exact though the curve is noisy.
    AtEnd,
    /// The caller said so.
    Named,
}

#[derive(Clone, Copy)]
struct Visit {
    t: f64,
    off: f64,
    basis: Basis,
}

/// Each time the curve comes to `place`, once. `noise` is how far the curve's points jump about there.
fn visits(trace: &Trace, place: P3, sure: f64, reach: f64, noise: f64, named: &[f64]) -> Vec<Visit> {
    let gap = |t: f64| distance(trace.point(t), place);
    let mut all: Vec<Visit> = named.iter().map(|&t| Visit { t, off: gap(t), basis: Basis::Named }).collect();
    let approaches = trace.approaches(place, reach + 4.0 * noise, trace.first, trace.last);
    all.extend(approaches.into_iter().map(|(t, off)| Visit { t: trace.into_range(t), off, basis: Basis::Found }));
    if noise > 0.0 && !trace.closed {
        let ends = [trace.first, trace.last].map(|t| Visit { t, off: gap(t), basis: Basis::AtEnd });
        all.extend(ends.into_iter().filter(|end| end.off <= sure));
    }
    all.sort_by(|a, b| a.t.total_cmp(&b.t));

    // One visit lasts for as long as the curve has not left the ball of `reach`, noise apart. Two named ones are two, unless only noise parts them.
    let same = |a: Visit, b: Visit, shift: f64| {
        if a.basis == Basis::Named && b.basis == Basis::Named {
            return noise > 0.0 && trace.stays_within(trace.point(a.t), 10.0 * noise, a.t, b.t + shift);
        }
        let radius = (reach + 10.0 * noise).max(a.off).max(b.off) * (1.0 + 1e-9);
        trace.stays_within(place, radius, a.t, b.t + shift)
    };
    let better = |a: Visit, b: Visit| if a.basis == b.basis { a.basis == Basis::Named || a.off <= b.off } else { a.basis > b.basis };
    let mut kept: Vec<Visit> = Vec::new();
    for visit in all {
        match kept.last_mut() {
            Some(last) if same(*last, visit, 0.0) => {
                if !better(*last, visit) {
                    *last = visit;
                }
            }
            _ => kept.push(visit),
        }
    }
    if trace.closed && kept.len() > 1 {
        let (first, last) = (kept[0], kept[kept.len() - 1]);
        if same(last, first, trace.period()) {
            if better(first, last) {
                kept.pop();
            } else {
                kept.remove(0);
            }
        }
    }
    if noise > 0.0 {
        for visit in kept.iter_mut().filter(|visit| visit.basis == Basis::Found) {
            (visit.t, visit.off) = trace.steadied(place, visit.t, noise);
        }
        kept.retain(|visit| visit.basis != Basis::Found || visit.off <= reach);
    }
    kept
}

/// How many arms of the curve leave the point: two where it runs through, one where it ends.
fn arms_of(pass: &Pass, trace: &Trace, tolerance: f64) -> usize {
    if trace.closed {
        return 2;
    }
    // A traced curve may overshoot the point a little: that is no arm.
    let least = pass.off.max(tolerance).min(trace.length / 2.0);
    usize::from(pass.along > 0.0 && pass.along >= least) + usize::from(pass.along < trace.length && trace.length - pass.along >= least)
}

/// Near a point named as met, round which the faces are merged, the curve passes no other.
fn drop_merged(passes: &mut Vec<Pass>, meeting: &Meeting, trace: &Trace, known: &[Known]) {
    let mut done = Vec::new();
    for &(_, point) in meeting.met {
        let Some(vertex) = known.get(point) else { continue };
        let merged = size(vertex.merged);
        if merged == 0.0 || done.contains(&point) {
            continue;
        }
        done.push(point);
        if trace.closest(vertex.place, merged, trace.first, trace.last).is_some() {
            passes.retain(|pass| pass.named || pass.point == point || distance(known[pass.point].place, vertex.place) > merged);
        }
    }
}

/// The passes in the order of the curve, with only the nearest of those at one place.
fn one_at_each_place(mut passes: Vec<Pass>, trace: &Trace, tolerance: f64) -> Vec<Pass> {
    passes.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.point.cmp(&b.point)));
    let first_is_better = |a: &Pass, b: &Pass| if a.named == b.named { a.off <= b.off } else { a.named };
    let mut kept: Vec<Pass> = Vec::new();
    for pass in passes {
        match kept.last_mut() {
            Some(last) if pass.along - last.along <= tolerance => {
                let settled = last.settled || pass.settled;
                if !first_is_better(last, &pass) {
                    *last = pass;
                }
                last.settled = settled;
            }
            _ => kept.push(pass),
        }
    }
    if trace.closed && kept.len() > 1 {
        let (first, last) = (kept[0], kept[kept.len() - 1]);
        if first.along + trace.length - last.along <= tolerance {
            let settled = first.settled || last.settled;
            if first_is_better(&first, &last) {
                kept.pop();
                kept[0].settled = settled;
            } else {
                kept.remove(0);
                if let Some(end) = kept.last_mut() {
                    end.settled = settled;
                }
            }
        }
    }
    kept
}

/// An end of a part of a curve.
#[derive(Clone, Copy)]
struct End {
    t: f64,
    along: f64,
    point: Option<usize>,
    settled: bool,
    slack: f64,
    /// How far from the faces' boundary `side` may be wrong about here.
    doubt: f64,
}

struct Scene<'a> {
    faces: &'a dyn Faces,
    known: &'a [Known],
    edges: &'a [Edge<'a>],
    /// For each known point, the edges it is on.
    edges_at: Vec<Vec<usize>>,
    /// Where the edges are, by their numbers.
    places: Boxes,
    tolerance: f64,
    beside: f64,
}

impl Scene<'_> {
    /// The end at a pass; `turn` is 1 for the same place a period later.
    fn end(&self, trace: &Trace, pass: &Pass, turn: usize) -> End {
        End {
            t: pass.t + turn as f64 * trace.period(),
            along: pass.along + turn as f64 * trace.length,
            point: Some(pass.point),
            settled: pass.settled,
            slack: slack_of(&self.known[pass.point]),
            doubt: doubt_of(&self.known[pass.point]),
        }
    }

    /// The passes, less those points the curve only runs by. A doubtful point is passed if a wanted part of the curve begins or ends there,
    /// and no nearer or certain point is there to end it.
    fn without_passed_by(&self, line: &Line, passes: &[Pass]) -> Vec<Pass> {
        let (trace, count) = (&line.trace, passes.len());
        if passes.iter().all(|pass| pass.settled) {
            return passes.to_vec();
        }
        // Between points closer than their slack nothing can be learnt from the faces: such points are judged together.
        let apart = |a: &End, b: &End| b.along - a.along > a.slack + b.slack;
        let bare = |t: f64, along: f64| End { t, along, point: None, settled: false, slack: 0.0, doubt: 0.0 };
        let start = if trace.closed {
            let wide = |i: &usize| {
                let before = if *i == 0 { self.end(trace, &passes[count - 1], 0) } else { self.end(trace, &passes[i - 1], 0) };
                apart(&before, &self.end(trace, &passes[*i], usize::from(*i == 0)))
            };
            match (0..count).find(wide) {
                Some(i) => i,
                None => return passes.iter().filter(|pass| pass.settled).copied().collect(),
            }
        } else {
            0
        };
        let end_at = |i: usize| self.end(trace, &passes[(start + i) % count], (start + i) / count);
        // Whether the part before the `i`-th pass is wanted; `count` is for the part after the last.
        let wanted_before = |i: usize| {
            let (a, b) = if trace.closed && (i == 0 || i == count) {
                // From the last pass round to the first again.
                (end_at(count - 1), self.end(trace, &passes[start], 1))
            } else if i == 0 {
                (bare(trace.first, 0.0), end_at(0))
            } else if i == count {
                (end_at(count - 1), bare(trace.last, trace.length))
            } else {
                (end_at(i - 1), end_at(i))
            };
            apart(&a, &b) && self.wanted(line, a, b, false)
        };

        let mut keep: Vec<bool> = passes.iter().map(|pass| pass.settled).collect();
        let mut group = 0;
        while group < count {
            let mut next = group + 1;
            while next < count && !apart(&end_at(next - 1), &end_at(next)) {
                next += 1;
            }
            let members = || (group..next).map(move |i| (start + i) % count);
            if !members().any(|i| passes[i].settled) && wanted_before(group) != wanted_before(next) {
                if let Some(nearest) = members().min_by(|&a, &b| passes[a].off.total_cmp(&passes[b].off)) {
                    keep[nearest] = true;
                }
            }
            group = next;
        }
        passes.iter().zip(keep).filter(|(_, keep)| *keep).map(|(pass, _)| *pass).collect()
    }

    /// Adds the stretches between the passes. `disturbed` if points that the curve runs by were left out of them.
    fn collect(&self, line: &Line, passes: &[Pass], disturbed: bool, found: &mut Vec<Stretch>) {
        let trace = &line.trace;
        let mut add = |a: End, b: End| {
            let long_enough = b.along - a.along >= self.tolerance && b.along > a.along && a.t < b.t;
            if long_enough && !self.is_merged(trace, a, b) && self.wanted(line, a, b, disturbed) {
                found.push(Stretch { curve: line.number, from: (a.t, a.point), to: (b.t, b.point) });
            }
        };
        for (i, pass) in passes.iter().enumerate() {
            if let Some(next) = passes.get(i + 1) {
                add(self.end(trace, pass, 0), self.end(trace, next, 0));
            } else if trace.closed {
                add(self.end(trace, pass, 0), self.end(trace, &passes[0], 1));
            }
        }
        if passes.is_empty() && trace.closed {
            let bare = |t, along| End { t, along, point: None, settled: true, slack: 0.0, doubt: 0.0 };
            add(bare(trace.first, 0.0), bare(trace.last, trace.length));
        }
    }

    /// Whether this goes from a point back to itself without leaving the place where the faces are merged.
    fn is_merged(&self, trace: &Trace, a: End, b: End) -> bool {
        match a.point {
            Some(point) if a.point == b.point => {
                let merged = size(self.known[point].merged);
                merged > 0.0 && trace.stays_within(self.known[point].place, merged, a.t, b.t)
            }
            _ => false,
        }
    }

    /// Whether the part of the curve from `a` to `b` is inside both faces and no edge runs there.
    fn wanted(&self, line: &Line, a: End, b: End, disturbed: bool) -> bool {
        let trace = &line.trace;
        let whole = a.point.is_none() && b.point.is_none();
        let careful = disturbed || whole || !(a.settled && b.settled) || a.doubt.max(b.doubt) > 4.0 * self.tolerance;
        let looks = if careful { &LOOKS[..] } else { &LOOKS[..FEW] };
        let places: Vec<(f64, P3)> = looks.iter().map(|&share| trace.between(a.t, b.t, share)).map(|t| (t, trace.point(t))).collect();

        let mut standing = [None; 2];
        for face in 0..2 {
            standing[face] = self.standing(line, face, &places, if careful { 2 } else { 1 });
            if standing[face] == Some(false) {
                return false;
            }
        }
        // Within the slack of its ends, `side` cannot be trusted along an inaccurate edge.
        let doubt = a.doubt.min(b.doubt).min((b.along - a.along) / 8.0);
        let crosses_sliver = |face: usize| self.crosses_sliver(line, a, b, face, (4.0 * self.tolerance).max(doubt));
        if self.doubles_edge(line, a, b) || (self.has_edge(line, a, b) && !(0..2).any(crosses_sliver)) {
            return false;
        }
        let near = (2.0 * self.tolerance).max(doubt);
        (0..2).all(|face| {
            let along_boundary = |way: Way| self.follows(line, a, b, &|edge| edge.bounds[face], &|_| near, way);
            if standing[face].is_some() {
                return doubt <= 2.0 * self.tolerance || !along_boundary(Way::ByPoints) || crosses_sliver(face);
            }
            let (inside, outside) = self.fine_standing(face, &places);
            if crosses_sliver(face) {
                inside >= outside
            } else {
                inside > 0 && outside == 0 && !along_boundary(Way::AsBoundary(face))
            }
        })
    }

    /// Whether this goes from one edge of the face to another, both keeping within `limit` of it all the way.
    fn crosses_sliver(&self, line: &Line, a: End, b: End, face: usize, limit: f64) -> bool {
        let (Some(from), Some(to)) = (a.point, b.point) else { return false };
        let start = line.trace.point(a.t);
        if from == to || !is_finite(start) {
            return false;
        }
        let gap = |edge: &Edge, point: usize| {
            if edge.on.contains(&point) { 0.0 } else { edge.curve.nearest(self.known[point].place).1 }
        };
        // Of each edge along here, how far the two ends are from it.
        let mut gaps: Vec<(f64, f64)> = Vec::new();
        for number in self.places.near(start, 2.0 * limit) {
            let edge = &self.edges[number];
            if edge.bounds[face] && self.runs_along(line, edge, a.t, b.t, &|_| limit) {
                gaps.push((gap(edge, from), gap(edge, to)));
            }
        }
        let least = 0.1 * self.tolerance;
        gaps.iter().any(|first| {
            let starts_on_first = |second: &(f64, f64)| second.0 > least && 4.0 * first.0 <= second.0;
            let ends_on_second = |second: &(f64, f64)| first.1 > least && 4.0 * second.1 <= first.1;
            gaps.iter().any(|second| starts_on_first(second) && ends_on_second(second))
        })
    }

    /// Whether most of the places are inside the face, stopping at `enough` that agree; `None` if all are on its boundary.
    fn standing(&self, line: &Line, face: usize, places: &[(f64, P3)], enough: usize) -> Option<bool> {
        let (mut inside, mut outside) = (0, 0);
        for &(t, p) in places {
            match if is_finite(p) { self.faces.side(face, line.number, t, p) } else { Side::Outside } {
                Side::Inside => inside += 1,
                Side::Outside => outside += 1,
                Side::Boundary => {}
            }
            if inside.max(outside) >= enough {
                break;
            }
        }
        if inside + outside == 0 { None } else { Some(inside > outside) }
    }

    /// For places on the boundary by `side`: how many are inside after all, as in a sliver, and how many outside.
    fn fine_standing(&self, face: usize, places: &[(f64, P3)]) -> (usize, usize) {
        let (mut inside, mut outside) = (0, 0);
        for &(_, p) in places.iter().take(FEW) {
            match self.faces.fine_side(face, p) {
                Some(Side::Outside) => outside += 1,
                Some(Side::Inside) => inside += 1,
                Some(Side::Boundary) | None => {}
            }
        }
        (inside, outside)
    }

    /// Whether this runs a hair beside a single edge that has both its ends.
    fn doubles_edge(&self, line: &Line, a: End, b: End) -> bool {
        let (Some(from), Some(to)) = (a.point, b.point) else { return false };
        self.beside > 0.0
            && self.edges_at[from].iter().any(|&number| {
                let edge = &self.edges[number];
                (0..2).any(|face| edge.bounds[face] || edge.lies[face])
                    && edge.on.contains(&to)
                    && self.runs_along(line, edge, a.t, b.t, &|_| self.beside)
            })
    }

    /// Whether both faces have an edge already where the curve runs from `a` to `b`.
    fn has_edge(&self, line: &Line, a: End, b: End) -> bool {
        let on_both = |edge: &Edge| (0..2).all(|face| edge.bounds[face] || edge.lies[face]);
        self.follows(line, a, b, &on_both, &|p| self.faces.blur(p).max(self.tolerance), Way::ByPlace)
    }

    /// Whether the curve keeps within `limit` of the edge from `a` to `b`.
    fn runs_along(&self, line: &Line, edge: &Edge, a: f64, b: f64, limit: &dyn Fn(P3) -> f64) -> bool {
        LOOKS.iter().all(|&share| {
            let p = line.trace.point(line.trace.between(a, b, share));
            is_finite(p) && edge.curve.nearest(p).1 <= limit(p)
        })
    }

    /// Whether the edge goes the same way as the curve from `a` to `b`, and does not just cross it there.
    fn keeps_pace(&self, line: &Line, edge: &Edge, a: f64, b: f64, limit: &dyn Fn(P3) -> f64) -> bool {
        let [p, q] = [0.12, 0.9].map(|share| line.trace.point(line.trace.between(a, b, share)));
        let [at_p, at_q] = [p, q].map(|place| edge.curve.point(edge.curve.nearest(place).0));
        // The curve's points may jump about by a hundredth of the limit or so.
        distance(at_p, at_q) >= 0.5 * distance(p, q) - 0.04 * limit(p)
    }

    /// Whether a known point may be on an edge bounding the face, by what is known of the face's boundary: it is among the edge's points,
    /// or among those of no edge bounding the face.
    fn may_have(&self, edge: &Edge, point: usize, face: usize) -> bool {
        edge.on.contains(&point) || !self.edges_at[point].iter().any(|&number| self.edges[number].bounds[face])
    }

    /// Whether the curve runs from `a` to `b` along one of the edges that `suits`, or several end to end.
    fn follows(&self, line: &Line, a: End, b: End, suits: &dyn Fn(&Edge) -> bool, limit: &dyn Fn(P3) -> f64, way: Way) -> bool {
        let trace = &line.trace;
        let by_place = way != Way::ByPoints;
        // Where an end is doubtful, the edge need not have it.
        let loose = !(a.settled && b.settled);
        let may_touch = |edge: &Edge, point: Option<usize>| match (way, point) {
            (Way::AsBoundary(face), Some(point)) => loose || self.may_have(edge, point, face),
            _ => true,
        };
        // To turn from one edge into another beside a corner, without going along the first, is not to run along the boundary.
        let least_step = if matches!(way, Way::AsBoundary(_)) { self.tolerance } else { 0.0 };
        let runs = |edge: &Edge, from: f64, to: f64| {
            self.runs_along(line, edge, from, to, limit) && (!by_place || self.keeps_pace(line, edge, from, to, limit))
        };
        let mut reached: Vec<usize> = a.point.into_iter().collect();
        let mut pending = vec![(a.t, a.point)];
        while let Some((t, point)) = pending.pop() {
            let here = trace.point(t);
            if !is_finite(here) {
                continue;
            }
            let reach = 2.0 * limit(here);
            let numbers = if by_place {
                self.places.near(here, reach)
            } else {
                let other = if loose && point == a.point { b.point } else { None };
                point.into_iter().chain(other).flat_map(|k| self.edges_at[k].iter().copied()).collect()
            };
            let along = trace.along(t);
            let farthest = 1.1 * (b.along - along) + reach;
            for number in numbers {
                let edge = &self.edges[number];
                if !suits(edge) || !may_touch(edge, point) {
                    continue;
                }
                let has_end = || b.point.is_some_and(|to| edge.on.contains(&to));
                let may_end = if by_place { may_touch(edge, b.point) } else { loose || has_end() };
                if may_end && b.along - along >= least_step && runs(edge, t, b.t) {
                    return true;
                }
                for &next in edge.on {
                    let Some(vertex) = self.known.get(next) else { continue };
                    let done = Some(next) == b.point || reached.contains(&next);
                    if done || !is_finite(vertex.place) || distance(vertex.place, here) > farthest {
                        continue;
                    }
                    let mut approaches = trace.approaches(vertex.place, limit(vertex.place), t, b.t);
                    approaches.reverse();
                    let goes_to = |there: f64| trace.along(there) - along >= least_step && runs(edge, t, there);
                    if let Some(&(there, _)) = approaches.iter().find(|&&(there, _)| goes_to(there)) {
                        reached.push(next);
                        pending.push((there, Some(next)));
                    }
                }
            }
        }
        false
    }
}

/// How the edges that a curve runs along are found.
#[derive(Clone, Copy, PartialEq)]
enum Way {
    /// Wherever they are: the curve may start and end anywhere along them.
    ByPlace,
    /// Only those that have the known points where the curve starts and ends.
    ByPoints,
    /// Wherever they are, but as the boundary of this face: a point of its boundary is only on the edges that have it.
    AsBoundary(usize),
}
