use crate::pieces::set36::{nearest, Node, Tree};

/// Items are numbers on a line; every node covers a run of the sorted items.
struct Runs {
    /// (from, to, children)
    nodes: Vec<(usize, usize, Option<(usize, usize)>)>,
}

impl Runs {
    fn new(count: usize, leaf: usize) -> Self {
        let mut tree = Runs { nodes: Vec::new() };
        if count > 0 {
            tree.build(0, count, leaf);
        }
        tree
    }

    fn build(&mut self, from: usize, to: usize, leaf: usize) -> usize {
        let index = self.nodes.len();
        self.nodes.push((from, to, None));
        if to - from > leaf {
            let middle = (from + to) / 2;
            let children = (self.build(from, middle, leaf), self.build(middle, to, leaf));
            self.nodes[index].2 = Some(children);
        }
        index
    }
}

impl Tree for Runs {
    fn root(&self) -> Option<usize> {
        if self.nodes.is_empty() { None } else { Some(0) }
    }
    fn node(&self, i: usize) -> Node {
        match self.nodes[i] {
            (_, _, Some((left, right))) => Node::Two(left, right),
            (from, to, None) => Node::Items((from..to).collect()),
        }
    }
}

/// Numbers in [0, 1) from a linear congruence.
fn scattered(count: usize, seed: u64) -> Vec<f64> {
    let mut state = seed;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..count).map(|_| next()).collect()
}

#[test]
fn agrees_with_brute_force_and_measures_only_what_it_must() {
    for seed in 0..50 {
        for leaf in [1, 3] {
            let mut items = scattered(200, seed);
            items.sort_by(f64::total_cmp);
            let query = scattered(1, seed + 1000)[0] * 1.4 - 0.2;
            let tree = Runs::new(items.len(), leaf);
            let bound_of = |node: usize| {
                let (from, to, _) = tree.nodes[node];
                (items[from] - query).max(query - items[to - 1]).max(0.0)
            };
            let mut calls = 0;
            let found = nearest(&tree, &mut |node| bound_of(node), &mut |item| {
                calls += 1;
                (items[item] - query).abs()
            });
            let (item, distance) = found.unwrap();
            let least = items.iter().map(|x| (x - query).abs()).fold(f64::INFINITY, f64::min);
            assert_eq!(distance, least);
            assert_eq!((items[item] - query).abs(), least);
            // No method can do without the items of leaves whose bound is below the result; ties may add one leaf.
            let leaves = (0..tree.nodes.len()).filter(|&n| tree.nodes[n].2.is_none());
            let needed: usize = leaves.filter(|&n| bound_of(n) < least).map(|n| tree.nodes[n].1 - tree.nodes[n].0).sum();
            assert!(calls <= needed + leaf, "{calls} calls, {needed} needed");
        }
    }
}

#[test]
fn nothing_to_find() {
    assert_eq!(nearest(&Runs::new(0, 1), &mut |_| 0.0, &mut |_| 0.0), None);
    assert_eq!(nearest(&Runs::new(9, 2), &mut |_| 0.0, &mut |_| f64::NAN), None);
}

#[test]
fn distances_and_bounds_that_are_not_numbers() {
    let tree = Runs::new(9, 2);
    let distance = |item: usize| if item == 6 { 4.0 } else { f64::NAN };
    assert_eq!(nearest(&tree, &mut |_| f64::NAN, &mut |item| distance(item)), Some((6, 4.0)));
}

#[test]
fn ties_are_broken_alike_every_time() {
    let tree = Runs::new(20, 2);
    let search = || nearest(&tree, &mut |_| 1.0, &mut |_| 1.0);
    let first = search();
    assert_eq!(first.unwrap().1, 1.0);
    assert!((0..10).all(|_| search() == first));
}
