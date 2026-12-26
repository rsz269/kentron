//! Which arc ends are at one place, and which arcs are repeats of another.

use super::curve::{gap, Curve};
use super::super::{Arc, P2};

/// Numbers gathered into sets, each known by its lowest member.
pub struct Sets(Vec<usize>);

impl Sets {
    pub fn new(count: usize) -> Self {
        Sets((0..count).collect())
    }

    pub fn of(&mut self, mut item: usize) -> usize {
        while self.0[item] != item {
            self.0[item] = self.0[self.0[item]];
            item = self.0[item];
        }
        item
    }

    /// Makes one set of two and gives its name.
    pub fn merge(&mut self, a: usize, b: usize) -> usize {
        let (a, b) = (self.of(a), self.of(b));
        self.0[a.max(b)] = a.min(b);
        a.min(b)
    }
}

/// Arcs that leave an end in directions further apart than this do not run beside each other there.
pub const SAME_WAY: f64 = 1.0;

pub struct Tolerance {
    /// Ends nearer than this are together.
    pub near: f64,
    /// Ends that would lead nowhere may be this far from where they belong.
    pub loose: f64,
}

/// Arc ends are numbered: twice the arc, plus one for its end.
struct Ends<'a> {
    arcs: &'a [Arc<'a>],
    curves: &'a [Curve<'a>],
    /// The ends of usable arcs, by vertex, and for each vertex along the axis its places spread most on.
    sorted: Vec<usize>,
    /// Where each end is in `sorted`, and that axis.
    rank: Vec<(usize, usize)>,
    sets: Sets,
}

impl Ends<'_> {
    fn vertex(&self, end: usize) -> usize {
        self.arcs[end / 2].ends[end % 2]
    }

    fn point(&self, end: usize) -> P2 {
        let line = self.arcs[end / 2].line;
        if end % 2 == 0 { line[0] } else { line[line.len() - 1] }
    }

    fn sort_and_join_near(&mut self, near: f64) {
        let mut sorted = std::mem::take(&mut self.sorted);
        sorted.sort_by_key(|&e| (self.vertex(e), e));
        let mut first = 0;
        while first < sorted.len() {
            let vertex = self.vertex(sorted[first]);
            let count = sorted[first..].iter().take_while(|&&e| self.vertex(e) == vertex).count();
            let group = &mut sorted[first..first + count];
            let spread = |axis: usize| {
                let values = group.iter().map(|&e| self.point(e)[axis]);
                values.clone().fold(f64::NEG_INFINITY, f64::max) - values.fold(f64::INFINITY, f64::min)
            };
            let axis = if spread(1) > spread(0) { 1 } else { 0 };
            group.sort_by(|&a, &b| self.point(a)[axis].total_cmp(&self.point(b)[axis]).then(a.cmp(&b)));
            for i in 0..count {
                let here = self.point(group[i]);
                self.rank[group[i]] = (first + i, axis);
                let mut before = group[..i].iter().rev().copied().take_while(|&e| here[axis] - self.point(e)[axis] <= near);
                let other = before.find(|&e| gap(self.point(e), here) <= near);
                if let Some(other) = other {
                    self.sets.merge(other, group[i]);
                }
            }
            first += count;
        }
        self.sorted = sorted;
    }

    /// An end at the only other place that this end's vertex has within reach.
    fn only_other_place(&mut self, end: usize, kept: &[bool], reach: f64) -> Option<usize> {
        let (rank, axis) = self.rank[end];
        let (vertex, here, own) = (self.vertex(end), self.point(end), self.sets.of(end));
        let far = self.sets.of(end ^ 1);
        let length = self.curves[end / 2].length();
        let mut found: Option<usize> = None;
        for upward in [true, false] {
            let mut i = rank;
            loop {
                i = if upward { i + 1 } else { i.wrapping_sub(1) };
                let Some(&other) = self.sorted.get(i) else { break };
                let there = self.point(other);
                if self.vertex(other) != vertex || (there[axis] - here[axis]).abs() > reach {
                    break;
                }
                let (place, distance) = (self.sets.of(other), gap(here, there));
                // An arc is not closed on itself where that would undo most of it.
                let undone = place == far && distance > 0.5 * length;
                if !kept[other / 2] || place == own || distance > reach || undone {
                    continue;
                }
                match found {
                    Some(earlier) if self.sets.of(earlier) != place => return None,
                    _ => found = Some(other),
                }
            }
        }
        found
    }

    /// Joins ends that lead nowhere to where they belong. Strays are taken off from their tips inwards, so that what they hang on
    /// is seen to lead nowhere in its turn. Tells whether anything was joined.
    fn join_loose(&mut self, kept: &[bool], reach: f64) -> bool {
        // For each place how many arc ends still count there, and those ends' numbers combined: with one left, it is that end.
        let mut count = vec![0usize; self.rank.len()];
        let mut combined = vec![0usize; self.rank.len()];
        let all: Vec<usize> = (0..self.rank.len()).filter(|&e| kept[e / 2]).collect();
        for &end in &all {
            let place = self.sets.of(end);
            count[place] += 1;
            combined[place] ^= end;
        }
        let mut tips: Vec<usize> = all.into_iter().filter(|&e| count[self.sets.of(e)] == 1).collect();
        let mut any = false;
        while !tips.is_empty() {
            loop {
                let mut again = false;
                for &tip in &tips {
                    let place = self.sets.of(tip);
                    if count[place] != 1 {
                        continue;
                    }
                    if let Some(other) = self.only_other_place(combined[place], kept, reach) {
                        let target = self.sets.of(other);
                        let (sum, mix) = (count[place] + count[target], combined[place] ^ combined[target]);
                        let whole = self.sets.merge(place, target);
                        count[whole] = sum;
                        combined[whole] = mix;
                        again = true;
                    }
                }
                any |= again;
                if !again {
                    break;
                }
            }
            let mut next = Vec::new();
            for &tip in &tips {
                let place = self.sets.of(tip);
                if count[place] != 1 {
                    continue;
                }
                let far = combined[place] ^ 1;
                count[place] = 0;
                combined[place] = 0;
                let beyond = self.sets.of(far);
                count[beyond] -= 1;
                combined[beyond] ^= far;
                if count[beyond] == 1 {
                    next.push(far);
                }
            }
            tips = next;
        }
        any
    }

    /// Leaves out every arc that lies along an earlier one of the same edge, between the same places.
    fn drop_repeats(&mut self, kept: &mut [bool], tolerance: &Tolerance) {
        let mut keyed: Vec<(usize, usize, usize, usize)> = Vec::new();
        for a in (0..kept.len()).filter(|&a| kept[a]) {
            let (p, q) = (self.sets.of(2 * a), self.sets.of(2 * a + 1));
            keyed.push((self.arcs[a].edge, p.min(q), p.max(q), a));
        }
        keyed.sort_unstable();
        for i in 1..keyed.len() {
            let (edge, p, q, a) = keyed[i];
            let mut earlier = keyed[..i].iter().rev().take_while(|k| (k.0, k.1, k.2) == (edge, p, q)).filter(|k| kept[k.3]);
            let curve = &self.curves[a];
            let same = |other: &Curve| {
                let slack = curve.sag + other.sag + tolerance.near + tolerance.loose.min(0.05 * curve.length());
                // Where `sag` is as large as the arcs themselves, their directions still tell two sides of a loop from two copies.
                let told_apart = curve.knows_headings()
                    && other.knows_headings()
                    && curve.spread_of_ends(other, false).min(curve.spread_of_ends(other, true)) > SAME_WAY;
                !told_apart && curve.keeps_near(other, slack)
            };
            if earlier.any(|k| same(&self.curves[k.3])) {
                kept[a] = false;
            }
        }
    }
}

/// The place each arc's start and end is at, by number, and where each place is. Arcs that repeat another are struck from `kept`.
pub fn join(arcs: &[Arc], curves: &[Curve], kept: &mut [bool], tolerance: &Tolerance) -> (Vec<[usize; 2]>, Vec<P2>) {
    let count = 2 * arcs.len();
    let sorted = (0..count).filter(|&e| kept[e / 2]).collect();
    let mut ends = Ends { arcs, curves, sorted, rank: vec![(0, 0); count], sets: Sets::new(count) };
    ends.sort_and_join_near(tolerance.near);
    loop {
        ends.drop_repeats(kept, tolerance);
        if !ends.join_loose(kept, tolerance.loose) {
            break;
        }
    }
    let mut places = vec![[0.0; 2]; count];
    for &end in &ends.sorted {
        places[end] = ends.point(end);
    }
    let nodes = (0..arcs.len()).map(|a| [ends.sets.of(2 * a), ends.sets.of(2 * a + 1)]).collect();
    (nodes, places)
}
