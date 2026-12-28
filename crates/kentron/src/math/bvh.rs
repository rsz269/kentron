//! A bounding volume hierarchy: a binary tree of axis-aligned boxes over a set of boxes, for
//! finding those overlapping a box, containing a point or crossed by a ray, and the
//! overlapping pairs of two sets, without testing every one.

use super::{BoundingBox, Point, Vector};

/// How a [`Bvh`] is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BvhOptions {
    /// The largest number of boxes in a leaf (unless the depth limit is reached).
    pub leaf_size: usize,
    /// The largest depth of a node (the root's is 0).
    pub max_depth: usize,
}

impl Default for BvhOptions {
    fn default() -> Self {
        BvhOptions { leaf_size: 4, max_depth: 32 }
    }
}

use crate::pieces::set3::Node;

/// A tree over boxes given by index; queries return those indices.
#[derive(Debug, Clone, Default)]
pub struct Bvh {
    nodes: Vec<Node>,
    order: Vec<usize>,
    boxes: Vec<BoundingBox>,
    options: BvhOptions,
}

impl Bvh {
    /// The tree over `boxes`, split at the median of the boxes' centres along the longest
    /// side. Empty boxes are left out of every query.
    pub fn new(boxes: &[BoundingBox]) -> Self {
        Self::with_options(boxes, BvhOptions::default())
    }

    /// [`Bvh::new`] with other leaf size and depth limits.
    pub fn with_options(boxes: &[BoundingBox], options: BvhOptions) -> Self {
        let options = BvhOptions { leaf_size: options.leaf_size.max(1), ..options };
        let mut tree = Bvh { nodes: Vec::new(), order: Vec::new(), boxes: boxes.to_vec(), options };
        let mut items: Vec<usize> = (0..boxes.len()).filter(|&i| !boxes[i].is_empty()).collect();
        if !items.is_empty() {
            let centres: Vec<Point> = boxes.iter().map(Self::centre).collect();
            tree.nodes.reserve(items.len().saturating_mul(2) / options.leaf_size + 2);
            tree.nodes.push(Node { bbox: BoundingBox::EMPTY, first: 0, count: 0 });
            tree.build(0, &mut items, 0, 0, &centres);
            tree.order = items;
        }
        tree
    }

    /// The centre of a box, kept finite for boxes with infinite sides.
    fn centre(b: &BoundingBox) -> Point {
        let mid = |lo: f64, hi: f64| {
            let m = 0.5 * (lo + hi);
            if m.is_nan() { 0.0 } else { m.clamp(-1e300, 1e300) }
        };
        Point::new(mid(b.min.x, b.max.x), mid(b.min.y, b.max.y), mid(b.min.z, b.max.z))
    }

    /// Fills node `at` with `items`, the part of the final order starting at `offset`
    /// (sorted in place, in sub-slices for the children).
    fn build(&mut self, at: usize, items: &mut [usize], offset: usize, depth: usize, centres_all: &[Point]) {
        let mut bbox = BoundingBox::EMPTY;
        let mut centres = BoundingBox::EMPTY;
        for &i in items.iter() {
            bbox.add_box(&self.boxes[i]);
            centres.add_point(centres_all[i]);
        }
        self.nodes[at].bbox = bbox;
        let extent = centres.max - centres.min;
        if items.len() <= self.options.leaf_size || depth >= self.options.max_depth {
            self.nodes[at].first = offset;
            self.nodes[at].count = items.len();
            return;
        }
        let axis = if extent.x >= extent.y && extent.x >= extent.z {
            0
        } else if extent.y >= extent.z {
            1
        } else {
            2
        };
        let half = items.len() / 2;
        // Boxes all centred alike are split in halves as they come.
        if extent.length_squared() > 0.0 {
            match axis {
                0 => items.select_nth_unstable_by(half, |&a, &b| centres_all[a].x.total_cmp(&centres_all[b].x)),
                1 => items.select_nth_unstable_by(half, |&a, &b| centres_all[a].y.total_cmp(&centres_all[b].y)),
                _ => items.select_nth_unstable_by(half, |&a, &b| centres_all[a].z.total_cmp(&centres_all[b].z)),
            };
        }
        let children = self.nodes.len();
        self.nodes.push(Node { bbox: BoundingBox::EMPTY, first: 0, count: 0 });
        self.nodes.push(Node { bbox: BoundingBox::EMPTY, first: 0, count: 0 });
        self.nodes[at].first = children;
        self.nodes[at].count = 0;
        let (left, right) = items.split_at_mut(half);
        self.build(children, left, offset, depth + 1, centres_all);
        self.build(children + 1, right, offset + half, depth + 1, centres_all);
    }

    /// The number of boxes in the tree (empty boxes are left out).
    pub fn len(&self) -> usize {
        self.order.len()
    }

    pub fn is_empty(&self) -> bool {
        self.order.is_empty()
    }

    /// The number of nodes.
    pub fn node_count(&self) -> usize {
        self.nodes.len()
    }

    /// The depth of the deepest leaf (0 for a root alone or an empty tree).
    pub fn depth(&self) -> usize {
        let mut deepest = 0;
        let mut stack = if self.nodes.is_empty() { Vec::new() } else { vec![(0usize, 0usize)] };
        while let Some((n, d)) = stack.pop() {
            deepest = deepest.max(d);
            if self.nodes[n].count == 0 {
                stack.extend([(self.nodes[n].first, d + 1), (self.nodes[n].first + 1, d + 1)]);
            }
        }
        deepest
    }

    /// The number of boxes in each leaf.
    pub fn leaf_sizes(&self) -> Vec<usize> {
        self.nodes.iter().filter(|n| n.count > 0).map(|n| n.count).collect()
    }

    /// The box around every box of the tree.
    pub fn bbox(&self) -> BoundingBox {
        self.nodes.first().map_or(BoundingBox::EMPTY, |n| n.bbox)
    }

    pub fn options(&self) -> BvhOptions {
        self.options
    }

    /// The root node, if the tree is not empty.
    pub fn root(&self) -> Option<BvhNode<'_>> {
        (!self.nodes.is_empty()).then_some(BvhNode { tree: self, index: 0 })
    }

    /// The tree's cost by the surface area heuristic: the expected number of node visits and
    /// box tests for a random ray through the root's box (each node weighted by its area
    /// relative to the root's: 1 for visiting it, and 1 per box of a leaf).
    pub fn sah_cost(&self) -> f64 {
        let Some(root) = self.nodes.first() else { return 0.0 };
        let total = root.bbox.area();
        if total <= 0.0 {
            return self.nodes.len() as f64 + self.len() as f64;
        }
        self.nodes.iter().map(|n| n.bbox.area() / total * (1.0 + n.count as f64)).sum()
    }

    /// The box closest to `p` by `distance` (of a box index to `p`, never less than the
    /// distance to its box), and that distance; `None` for an empty tree.
    pub fn nearest(&self, p: Point, mut distance: impl FnMut(usize) -> f64) -> Option<(usize, f64)> {
        if self.nodes.is_empty() {
            return None;
        }
        let mut best: Option<(usize, f64)> = None;
        let mut best_sq = f64::INFINITY;
        self.visit_nearest(0, p, &mut distance, &mut best, &mut best_sq);
        best
    }

    fn visit_nearest(&self, at: usize, p: Point, distance: &mut impl FnMut(usize) -> f64, best: &mut Option<(usize, f64)>, best_sq: &mut f64) {
        let n = &self.nodes[at];
        if n.count > 0 {
            for &i in &self.order[n.first..n.first + n.count] {
                if box_dist_sq(&self.boxes[i], p) > *best_sq {
                    continue;
                }
                let d = distance(i);
                if best.is_none_or(|(_, found)| d < found) {
                    *best = Some((i, d));
                    *best_sq = d * d;
                }
            }
            return;
        }
        let (l, r) = (n.first, n.first + 1);
        let (dl, dr) = box_dist_sq_pair(&self.nodes[l].bbox, &self.nodes[r].bbox, p);
        let ((first, df), (second, ds)) = if dl <= dr { ((l, dl), (r, dr)) } else { ((r, dr), (l, dl)) };
        if df <= *best_sq {
            self.visit_nearest(first, p, distance, best, best_sq);
        }
        if ds <= *best_sq {
            self.visit_nearest(second, p, distance, best, best_sq);
        }
    }

    /// The closest pair of a box of `self` and a box of `other` by `distance` (between the
    /// two indices, never less than the distance between their boxes), and that distance;
    /// `None` if a tree is empty. Pairs of nodes are visited nearest first and skipped once
    /// no closer than the best pair found.
    pub fn closest_pair(&self, other: &Bvh, mut distance: impl FnMut(usize, usize) -> f64) -> Option<(usize, usize, f64)> {
        if self.nodes.is_empty() || other.nodes.is_empty() {
            return None;
        }
        let mut best: Option<(usize, usize, f64)> = None;
        // Pairs of nodes by increasing box distance.
        let mut queue = std::collections::BinaryHeap::new();
        let gap = |a: usize, b: usize| self.nodes[a].bbox.distance_to_box(&other.nodes[b].bbox);
        queue.push(Pending(gap(0, 0), 0, 0));
        while let Some(Pending(d, a, b)) = queue.pop() {
            if best.is_some_and(|(_, _, found)| d >= found) {
                break;
            }
            let (na, nb) = (&self.nodes[a], &other.nodes[b]);
            match (na.count > 0, nb.count > 0) {
                (true, true) => {
                    for &i in &self.order[na.first..na.first + na.count] {
                        for &j in &other.order[nb.first..nb.first + nb.count] {
                            if best.is_some_and(|(_, _, found)| self.boxes[i].distance_to_box(&other.boxes[j]) >= found) {
                                continue;
                            }
                            let d = distance(i, j);
                            if best.is_none_or(|(_, _, found)| d < found) {
                                best = Some((i, j, d));
                            }
                        }
                    }
                }
                _ => {
                    let split_a = nb.count > 0 || (na.count == 0 && (na.bbox.max - na.bbox.min).length_squared() >= (nb.bbox.max - nb.bbox.min).length_squared());
                    let pairs = if split_a { [(na.first, b), (na.first + 1, b)] } else { [(a, nb.first), (a, nb.first + 1)] };
                    for (x, y) in pairs {
                        queue.push(Pending(gap(x, y), x, y));
                    }
                }
            }
        }
        best
    }

    /// Calls `visit` with the index of every box `accept`ed, descending into the nodes whose
    /// box `enter` accepts.
    fn walk(&self, enter: impl Fn(&BoundingBox) -> bool, mut visit: impl FnMut(usize)) {
        if self.nodes.is_empty() {
            return;
        }
        // (The nodes still to visit on a stack in place, deeper ones spilled to the heap:
        // queries are many, the trees shallow.)
        let mut stack = [0usize; 64];
        let mut len = 1;
        let mut spilled: Vec<usize> = Vec::new();
        loop {
            let n = match spilled.pop() {
                Some(n) => n,
                None if len > 0 => {
                    len -= 1;
                    stack[len]
                }
                None => break,
            };
            let node = &self.nodes[n];
            if !enter(&node.bbox) {
                continue;
            }
            if node.count > 0 {
                for &i in &self.order[node.first..node.first + node.count] {
                    if enter(&self.boxes[i]) {
                        visit(i);
                    }
                }
            } else {
                for child in [node.first, node.first + 1] {
                    if len < stack.len() && spilled.is_empty() {
                        stack[len] = child;
                        len += 1;
                    } else {
                        spilled.push(child);
                    }
                }
            }
        }
    }

    /// The boxes overlapping `query` (touching counts).
    pub fn overlapping(&self, query: &BoundingBox) -> Vec<usize> {
        let mut out = Vec::new();
        if self.nodes.is_empty() || !overlap(&self.nodes[0].bbox, query) {
            return out;
        }
        let mut stack = [0usize; 64];
        let mut len = 1;
        let mut spilled: Vec<usize> = Vec::new();
        let push = |child: usize, stack: &mut [usize; 64], len: &mut usize, spilled: &mut Vec<usize>| {
            if *len < stack.len() && spilled.is_empty() {
                stack[*len] = child;
                *len += 1;
            } else {
                spilled.push(child);
            }
        };
        loop {
            let n = match spilled.pop() {
                Some(n) => n,
                None if len > 0 => {
                    len -= 1;
                    stack[len]
                }
                None => break,
            };
            let node = &self.nodes[n];
            if node.count > 0 {
                for &i in &self.order[node.first..node.first + node.count] {
                    if overlap(&self.boxes[i], query) {
                        out.push(i);
                    }
                }
            } else {
                let (l, r) = (node.first, node.first + 1);
                let (hit_l, hit_r) = overlap_pair(&self.nodes[l].bbox, &self.nodes[r].bbox, query);
                if hit_l {
                    push(l, &mut stack, &mut len, &mut spilled);
                }
                if hit_r {
                    push(r, &mut stack, &mut len, &mut spilled);
                }
            }
        }
        out
    }

    /// The boxes containing `p`.
    pub fn containing(&self, p: Point) -> Vec<usize> {
        let mut out = Vec::new();
        self.walk(|b| b.contains(p), |i| out.push(i));
        out
    }

    /// The boxes crossed by the ray from `origin` along `direction` (forward only).
    pub fn along_ray(&self, origin: Point, direction: Vector) -> Vec<usize> {
        let mut out = Vec::new();
        let inv = [1.0 / direction.x, 1.0 / direction.y, 1.0 / direction.z];
        let dir = [direction.x, direction.y, direction.z];
        let orig = [origin.x, origin.y, origin.z];
        self.walk(|b| ray_meets_inv(b, orig, dir, inv), |i| out.push(i));
        out
    }

    /// The pairs `(i, j)` of a box of `self` and a box of `other` that overlap.
    pub fn overlapping_pairs(&self, other: &Bvh) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        self.walk_pairs(other, |i, j| {
            out.push((i, j));
            false
        });
        out
    }

    /// Whether a box of `self` and a box of `other` overlap (the walk stopped at the first).
    pub fn overlaps(&self, other: &Bvh) -> bool {
        self.walk_pairs(other, |_, _| true)
    }

    /// Calls `found` on the overlapping pairs of boxes until it returns true; whether it did.
    fn walk_pairs(&self, other: &Bvh, mut found: impl FnMut(usize, usize) -> bool) -> bool {
        if self.nodes.is_empty() || other.nodes.is_empty() {
            return false;
        }
        let mut stack = [(0usize, 0usize); 64];
        let mut len = 1;
        let mut spilled: Vec<(usize, usize)> = Vec::new();
        let push = |pair: (usize, usize), stack: &mut [(usize, usize); 64], len: &mut usize, spilled: &mut Vec<(usize, usize)>| {
            if *len < stack.len() && spilled.is_empty() {
                stack[*len] = pair;
                *len += 1;
            } else {
                spilled.push(pair);
            }
        };
        loop {
            let (a, b) = match spilled.pop() {
                Some(pair) => pair,
                None if len > 0 => {
                    len -= 1;
                    stack[len]
                }
                None => break,
            };
            let (na, nb) = (&self.nodes[a], &other.nodes[b]);
            if !overlap(&na.bbox, &nb.bbox) {
                continue;
            }
            match (na.count > 0, nb.count > 0) {
                (true, true) => {
                    for &i in &self.order[na.first..na.first + na.count] {
                        for &j in &other.order[nb.first..nb.first + nb.count] {
                            if overlap(&self.boxes[i], &other.boxes[j]) && found(i, j) {
                                return true;
                            }
                        }
                    }
                }
                // Descend into the inner node (the larger one when both are).
                (false, true) => {
                    push((na.first, b), &mut stack, &mut len, &mut spilled);
                    push((na.first + 1, b), &mut stack, &mut len, &mut spilled);
                }
                (true, false) => {
                    push((a, nb.first), &mut stack, &mut len, &mut spilled);
                    push((a, nb.first + 1), &mut stack, &mut len, &mut spilled);
                }
                (false, false) => {
                    let size_sq = |n: &Node| (n.bbox.max - n.bbox.min).length_squared();
                    if size_sq(na) >= size_sq(nb) {
                        push((na.first, b), &mut stack, &mut len, &mut spilled);
                        push((na.first + 1, b), &mut stack, &mut len, &mut spilled);
                    } else {
                        push((a, nb.first), &mut stack, &mut len, &mut spilled);
                        push((a, nb.first + 1), &mut stack, &mut len, &mut spilled);
                    }
                }
            }
        }
        false
    }
}

impl Bvh {
    /// Pairs `(i, j)` of a box of this tree and one of `other` at most `reach` apart
    /// (overlapping ones included): both trees walked together, pairs of nodes farther apart
    /// passed over.
    pub fn pairs_within(&self, other: &Bvh, reach: f64) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        if self.nodes.is_empty() || other.nodes.is_empty() || reach < 0.0 {
            return out;
        }
        let reach_sq = reach * reach;
        let near = |a: &BoundingBox, b: &BoundingBox| box_dist_sq_box(a, b) <= reach_sq;
        let mut stack = [(0usize, 0usize); 64];
        let mut len = 1;
        let mut spilled: Vec<(usize, usize)> = Vec::new();
        let push = |pair: (usize, usize), stack: &mut [(usize, usize); 64], len: &mut usize, spilled: &mut Vec<(usize, usize)>| {
            if *len < stack.len() && spilled.is_empty() {
                stack[*len] = pair;
                *len += 1;
            } else {
                spilled.push(pair);
            }
        };
        loop {
            let (a, b) = match spilled.pop() {
                Some(pair) => pair,
                None if len > 0 => {
                    len -= 1;
                    stack[len]
                }
                None => break,
            };
            let (na, nb) = (&self.nodes[a], &other.nodes[b]);
            if !near(&na.bbox, &nb.bbox) {
                continue;
            }
            match (na.count > 0, nb.count > 0) {
                (true, true) => {
                    for &i in &self.order[na.first..na.first + na.count] {
                        for &j in &other.order[nb.first..nb.first + nb.count] {
                            if near(&self.boxes[i], &other.boxes[j]) {
                                out.push((i, j));
                            }
                        }
                    }
                }
                (false, true) => {
                    push((na.first, b), &mut stack, &mut len, &mut spilled);
                    push((na.first + 1, b), &mut stack, &mut len, &mut spilled);
                }
                (true, false) => {
                    push((a, nb.first), &mut stack, &mut len, &mut spilled);
                    push((a, nb.first + 1), &mut stack, &mut len, &mut spilled);
                }
                (false, false) => {
                    let size_sq = |n: &Node| (n.bbox.max - n.bbox.min).length_squared();
                    if size_sq(na) >= size_sq(nb) {
                        push((na.first, b), &mut stack, &mut len, &mut spilled);
                        push((na.first + 1, b), &mut stack, &mut len, &mut spilled);
                    } else {
                        push((a, nb.first), &mut stack, &mut len, &mut spilled);
                        push((a, nb.first + 1), &mut stack, &mut len, &mut spilled);
                    }
                }
            }
        }
        out
    }
}

/// Squared distance between two boxes (zero if they overlap).
#[inline]
fn box_dist_sq_box(a: &BoundingBox, b: &BoundingBox) -> f64 {
    let dx = (b.min.x - a.max.x).max(a.min.x - b.max.x).max(0.0);
    let dy = (b.min.y - a.max.y).max(a.min.y - b.max.y).max(0.0);
    let dz = (b.min.z - a.max.z).max(a.min.z - b.max.z).max(0.0);
    dx * dx + dy * dy + dz * dz
}

/// Tests whether sibling boxes `a` and `b` overlap `q` simultaneously in SIMD.
#[inline]
fn overlap_pair(a: &BoundingBox, b: &BoundingBox, q: &BoundingBox) -> (bool, bool) {
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is mandatory on all aarch64 targets.
        unsafe {
            use std::arch::aarch64::*;
            let qmin_x = vdupq_n_f64(q.min.x);
            let qmax_x = vdupq_n_f64(q.max.x);
            let qmin_y = vdupq_n_f64(q.min.y);
            let qmax_y = vdupq_n_f64(q.max.y);
            let qmin_z = vdupq_n_f64(q.min.z);
            let qmax_z = vdupq_n_f64(q.max.z);
            let min_x = vld1q_f64([a.min.x, b.min.x].as_ptr());
            let max_x = vld1q_f64([a.max.x, b.max.x].as_ptr());
            let min_y = vld1q_f64([a.min.y, b.min.y].as_ptr());
            let max_y = vld1q_f64([a.max.y, b.max.y].as_ptr());
            let min_z = vld1q_f64([a.min.z, b.min.z].as_ptr());
            let max_z = vld1q_f64([a.max.z, b.max.z].as_ptr());
            let ox = vandq_u64(vcleq_f64(min_x, qmax_x), vcleq_f64(qmin_x, max_x));
            let oy = vandq_u64(vcleq_f64(min_y, qmax_y), vcleq_f64(qmin_y, max_y));
            let oz = vandq_u64(vcleq_f64(min_z, qmax_z), vcleq_f64(qmin_z, max_z));
            let ok = vandq_u64(vandq_u64(ox, oy), oz);
            return (vgetq_lane_u64(ok, 0) != 0, vgetq_lane_u64(ok, 1) != 0);
        }
    }
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY: SSE2 is mandatory on all x86_64 targets.
        unsafe {
            use std::arch::x86_64::*;
            let qmin_x = _mm_set1_pd(q.min.x);
            let qmax_x = _mm_set1_pd(q.max.x);
            let qmin_y = _mm_set1_pd(q.min.y);
            let qmax_y = _mm_set1_pd(q.max.y);
            let qmin_z = _mm_set1_pd(q.min.z);
            let qmax_z = _mm_set1_pd(q.max.z);
            let min_x = _mm_set_pd(b.min.x, a.min.x);
            let max_x = _mm_set_pd(b.max.x, a.max.x);
            let min_y = _mm_set_pd(b.min.y, a.min.y);
            let max_y = _mm_set_pd(b.max.y, a.max.y);
            let min_z = _mm_set_pd(b.min.z, a.min.z);
            let max_z = _mm_set_pd(b.max.z, a.max.z);
            let ox = _mm_and_pd(_mm_cmple_pd(min_x, qmax_x), _mm_cmple_pd(qmin_x, max_x));
            let oy = _mm_and_pd(_mm_cmple_pd(min_y, qmax_y), _mm_cmple_pd(qmin_y, max_y));
            let oz = _mm_and_pd(_mm_cmple_pd(min_z, qmax_z), _mm_cmple_pd(qmin_z, max_z));
            let mask = _mm_movemask_pd(_mm_and_pd(_mm_and_pd(ox, oy), oz));
            return ((mask & 1) != 0, (mask & 2) != 0);
        }
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    (overlap(a, q), overlap(b, q))
}

/// Squared distance from `p` to `b` (zero inside, `+inf` if empty).
#[inline]
fn box_dist_sq(b: &BoundingBox, p: Point) -> f64 {
    let dx = (b.min.x - p.x).max(p.x - b.max.x).max(0.0);
    let dy = (b.min.y - p.y).max(p.y - b.max.y).max(0.0);
    let dz = (b.min.z - p.z).max(p.z - b.max.z).max(0.0);
    dx * dx + dy * dy + dz * dz
}

/// Squared distances from `p` to a pair of sibling boxes `(a, b)`, computed together in SIMD.
#[inline]
fn box_dist_sq_pair(a: &BoundingBox, b: &BoundingBox, p: Point) -> (f64, f64) {
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is mandatory on all aarch64 targets.
        unsafe {
            use std::arch::aarch64::*;
            let zero = vdupq_n_f64(0.0);
            let px = vdupq_n_f64(p.x);
            let py = vdupq_n_f64(p.y);
            let pz = vdupq_n_f64(p.z);
            let lo_x = vld1q_f64([a.min.x, b.min.x].as_ptr());
            let hi_x = vld1q_f64([a.max.x, b.max.x].as_ptr());
            let lo_y = vld1q_f64([a.min.y, b.min.y].as_ptr());
            let hi_y = vld1q_f64([a.max.y, b.max.y].as_ptr());
            let lo_z = vld1q_f64([a.min.z, b.min.z].as_ptr());
            let hi_z = vld1q_f64([a.max.z, b.max.z].as_ptr());
            let dx = vmaxq_f64(vmaxq_f64(vsubq_f64(lo_x, px), vsubq_f64(px, hi_x)), zero);
            let dy = vmaxq_f64(vmaxq_f64(vsubq_f64(lo_y, py), vsubq_f64(py, hi_y)), zero);
            let dz = vmaxq_f64(vmaxq_f64(vsubq_f64(lo_z, pz), vsubq_f64(pz, hi_z)), zero);
            let d2 = vaddq_f64(vaddq_f64(vmulq_f64(dx, dx), vmulq_f64(dy, dy)), vmulq_f64(dz, dz));
            return (vgetq_lane_f64(d2, 0), vgetq_lane_f64(d2, 1));
        }
    }
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY: SSE2 is mandatory on all x86_64 targets.
        unsafe {
            use std::arch::x86_64::*;
            let zero = _mm_setzero_pd();
            let px = _mm_set1_pd(p.x);
            let py = _mm_set1_pd(p.y);
            let pz = _mm_set1_pd(p.z);
            let lo_x = _mm_set_pd(b.min.x, a.min.x);
            let hi_x = _mm_set_pd(b.max.x, a.max.x);
            let lo_y = _mm_set_pd(b.min.y, a.min.y);
            let hi_y = _mm_set_pd(b.max.y, a.max.y);
            let lo_z = _mm_set_pd(b.min.z, a.min.z);
            let hi_z = _mm_set_pd(b.max.z, a.max.z);
            let dx = _mm_max_pd(_mm_max_pd(_mm_sub_pd(lo_x, px), _mm_sub_pd(px, hi_x)), zero);
            let dy = _mm_max_pd(_mm_max_pd(_mm_sub_pd(lo_y, py), _mm_sub_pd(py, hi_y)), zero);
            let dz = _mm_max_pd(_mm_max_pd(_mm_sub_pd(lo_z, pz), _mm_sub_pd(pz, hi_z)), zero);
            let d2 = _mm_add_pd(_mm_add_pd(_mm_mul_pd(dx, dx), _mm_mul_pd(dy, dy)), _mm_mul_pd(dz, dz));
            let mut out = [0.0f64; 2];
            _mm_storeu_pd(out.as_mut_ptr(), d2);
            return (out[0], out[1]);
        }
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    (box_dist_sq(a, p), box_dist_sq(b, p))
}

/// A pair of nodes waiting in [`Bvh::closest_pair`], the nearest first.
struct Pending(f64, usize, usize);

impl PartialEq for Pending {
    fn eq(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}

impl Eq for Pending {}

impl PartialOrd for Pending {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Pending {
    // Reversed: the heap pops the smallest distance.
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        other.0.total_cmp(&self.0)
    }
}

/// A node of a [`Bvh`], to inspect the tree.
#[derive(Debug, Clone, Copy)]
pub struct BvhNode<'a> {
    tree: &'a Bvh,
    index: usize,
}

impl<'a> BvhNode<'a> {
    /// The box around the node's boxes.
    pub fn bbox(&self) -> BoundingBox {
        self.tree.nodes[self.index].bbox
    }

    pub fn is_leaf(&self) -> bool {
        self.tree.nodes[self.index].count > 0
    }

    /// The node's two children, unless it is a leaf.
    pub fn children(&self) -> Option<(BvhNode<'a>, BvhNode<'a>)> {
        let n = &self.tree.nodes[self.index];
        (n.count == 0).then(|| (BvhNode { tree: self.tree, index: n.first }, BvhNode { tree: self.tree, index: n.first + 1 }))
    }

    /// The number of boxes below the node.
    pub fn len(&self) -> usize {
        match self.children() {
            Some((a, b)) => a.len() + b.len(),
            None => self.tree.nodes[self.index].count,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The indices of the boxes of a leaf (none for an inner node).
    pub fn boxes(&self) -> &'a [usize] {
        let n = &self.tree.nodes[self.index];
        &self.tree.order[n.first..n.first + n.count]
    }
}

fn overlap(a: &BoundingBox, b: &BoundingBox) -> bool {
    a.min.x <= b.max.x && b.min.x <= a.max.x && a.min.y <= b.max.y && b.min.y <= a.max.y && a.min.z <= b.max.z && b.min.z <= a.max.z
}

/// True if the ray meets the box (slab test).
fn ray_meets(b: &BoundingBox, origin: Point, direction: Vector) -> bool {
    let (mut t0, mut t1) = (0.0f64, f64::INFINITY);
    for (o, d, lo, hi) in [
        (origin.x, direction.x, b.min.x, b.max.x),
        (origin.y, direction.y, b.min.y, b.max.y),
        (origin.z, direction.z, b.min.z, b.max.z),
    ] {
        if d == 0.0 {
            if o < lo || o > hi {
                return false;
            }
            continue;
        }
        let (a, c) = ((lo - o) / d, (hi - o) / d);
        let (near, far) = if a <= c { (a, c) } else { (c, a) };
        t0 = t0.max(near);
        t1 = t1.min(far);
        if t0 > t1 {
            return false;
        }
    }
    true
}

#[inline]
fn ray_meets_inv(b: &BoundingBox, origin: [f64; 3], direction: [f64; 3], inv: [f64; 3]) -> bool {
    let mut t0 = 0.0f64;
    let mut t1 = f64::INFINITY;
    let mins = [b.min.x, b.min.y, b.min.z];
    let maxs = [b.max.x, b.max.y, b.max.z];
    for k in 0..3 {
        let (o, d, lo, hi) = (origin[k], direction[k], mins[k], maxs[k]);
        if d == 0.0 {
            if o < lo || o > hi {
                return false;
            }
            continue;
        }
        let (a, c) = ((lo - o) * inv[k], (hi - o) * inv[k]);
        let (near, far) = if a <= c { (a, c) } else { (c, a) };
        t0 = t0.max(near);
        t1 = t1.min(far);
        if t0 > t1 {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cube(x: f64, y: f64, z: f64, size: f64) -> BoundingBox {
        BoundingBox::new(Point::new(x, y, z), Point::new(x + size, y + size, z + size))
    }

    /// A grid of unit cubes, one every 2 units.
    fn grid(n: usize) -> Vec<BoundingBox> {
        let mut boxes = Vec::new();
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    boxes.push(cube(2.0 * i as f64, 2.0 * j as f64, 2.0 * k as f64, 1.0));
                }
            }
        }
        boxes
    }

    fn brute(boxes: &[BoundingBox], test: impl Fn(&BoundingBox) -> bool) -> Vec<usize> {
        (0..boxes.len()).filter(|&i| test(&boxes[i])).collect()
    }

    fn sorted(mut v: Vec<usize>) -> Vec<usize> {
        v.sort_unstable();
        v
    }

    #[test]
    fn queries_match_testing_every_box() {
        let boxes = grid(6);
        let tree = Bvh::new(&boxes);
        assert_eq!(tree.len(), boxes.len());
        let query = cube(2.5, 0.5, 3.5, 3.0);
        assert_eq!(sorted(tree.overlapping(&query)), brute(&boxes, |b| overlap(b, &query)));
        let p = Point::new(4.5, 6.5, 8.0);
        assert_eq!(sorted(tree.containing(p)), brute(&boxes, |b| b.contains(p)));
        let (o, d) = (Point::new(-1.0, 0.5, 0.5), Vector::new(1.0, 0.3, 0.2));
        assert_eq!(sorted(tree.along_ray(o, d)), brute(&boxes, |b| ray_meets(b, o, d)));
        // Along an axis, through one row of cubes.
        assert_eq!(tree.along_ray(Point::new(-1.0, 4.5, 6.5), Vector::new(1.0, 0.0, 0.0)).len(), 6);
    }

    #[test]
    fn pairs_match_testing_every_pair() {
        let a = grid(5);
        let b: Vec<BoundingBox> = grid(4).iter().map(|x| BoundingBox::new(x.min + Vector::new(0.7, 0.7, 0.7), x.max + Vector::new(0.7, 0.7, 0.7))).collect();
        let (ta, tb) = (Bvh::new(&a), Bvh::new(&b));
        let mut pairs = ta.overlapping_pairs(&tb);
        pairs.sort_unstable();
        let mut expected = Vec::new();
        for i in 0..a.len() {
            for j in 0..b.len() {
                if overlap(&a[i], &b[j]) {
                    expected.push((i, j));
                }
            }
        }
        assert_eq!(pairs, expected);
    }

    #[test]
    fn empty_and_unbounded_boxes() {
        let boxes = vec![BoundingBox::EMPTY, BoundingBox::WHOLE, cube(0.0, 0.0, 0.0, 1.0)];
        let tree = Bvh::new(&boxes);
        assert_eq!(tree.len(), 2);
        assert_eq!(sorted(tree.containing(Point::new(0.5, 0.5, 0.5))), vec![1, 2]);
        assert_eq!(tree.containing(Point::new(5.0, 5.0, 5.0)), vec![1]);
        assert!(Bvh::new(&[]).overlapping(&BoundingBox::WHOLE).is_empty());
    }
}
