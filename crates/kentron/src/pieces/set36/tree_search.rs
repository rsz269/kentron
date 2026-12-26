use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

/// What a tree node holds: item indices, or two child nodes.
pub enum Node {
    Items(Vec<usize>),
    Two(usize, usize),
}

/// A tree of nested boxes over numbered items.
pub trait Tree {
    fn root(&self) -> Option<usize>;
    fn node(&self, i: usize) -> Node;
}

/// A node still to be opened, ordered by what its items are at least away, then by its number.
struct Waiting {
    at_least: f64,
    node: usize,
}

impl Ord for Waiting {
    fn cmp(&self, other: &Self) -> Ordering {
        self.at_least.total_cmp(&other.at_least).then(self.node.cmp(&other.node))
    }
}

impl PartialOrd for Waiting {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Waiting {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Waiting {}

/// The item with the least `distance`, and that distance; `None` if no item has a distance that is a number.
///
/// `bound(node)` must not exceed the distance of any item below the node; NaN means nothing is known.
/// Only items of nodes whose bound is less than the final distance are measured, apart from ties.
pub fn nearest(
    nodes: &dyn Tree,
    bound: &mut dyn FnMut(usize) -> f64,
    distance: &mut dyn FnMut(usize) -> f64,
) -> Option<(usize, f64)> {
    let mut best: Option<(usize, f64)> = None;
    let mut waiting = BinaryHeap::new();
    waiting.extend(nodes.root().map(|node| Reverse(Waiting { at_least: f64::NEG_INFINITY, node })));

    while let Some(Reverse(Waiting { at_least, node })) = waiting.pop() {
        if best.is_some_and(|(_, least)| at_least >= least) {
            break;
        }
        match nodes.node(node) {
            Node::Items(items) => {
                for item in items {
                    let measured = distance(item);
                    if !measured.is_nan() && best.map_or(true, |(_, least)| measured < least) {
                        best = Some((item, measured));
                    }
                }
            }
            Node::Two(left, right) => {
                for child in [left, right] {
                    // What holds for the parent holds for the child; `max` also passes over NaN.
                    waiting.push(Reverse(Waiting { at_least: bound(child).max(at_least), node: child }));
                }
            }
        }
    }
    best
}
