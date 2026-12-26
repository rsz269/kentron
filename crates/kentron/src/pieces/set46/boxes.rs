//! Boxes sorted by place, to find those near a point without looking at all.

use super::trace::beyond_box;
use super::P3;

/// So few boxes are looked at one by one.
const FEW: usize = 4;

pub(crate) struct Boxes {
    boxes: Vec<(P3, P3)>,
    /// The numbers of the boxes, in an order in which neighbours are near each other.
    order: Vec<usize>,
    root: Option<Group>,
}

/// A run of `order`, with a box round it all, and its two halves if it is long.
struct Group {
    low: P3,
    high: P3,
    start: usize,
    end: usize,
    halves: Option<Box<(Group, Group)>>,
}

impl Boxes {
    pub fn new(mut boxes: Vec<(P3, P3)>) -> Boxes {
        for (low, high) in &mut boxes {
            // A box that is no number in some direction has no limit there.
            for i in 0..3 {
                if low[i].is_nan() || high[i].is_nan() {
                    (low[i], high[i]) = (f64::NEG_INFINITY, f64::INFINITY);
                }
            }
        }
        let mut order: Vec<usize> = (0..boxes.len()).collect();
        let root = if boxes.is_empty() { None } else { Some(group(&boxes, &mut order, 0)) };
        Boxes { boxes, order, root }
    }

    /// The numbers of the boxes within `reach` of `p` in each coordinate, least first.
    pub fn near(&self, p: P3, reach: f64) -> Vec<usize> {
        let mut found = Vec::new();
        let mut pending: Vec<&Group> = self.root.iter().collect();
        while let Some(group) = pending.pop() {
            if beyond_box(p, group.low, group.high, reach) {
                continue;
            }
            match &group.halves {
                Some(halves) => pending.extend([&halves.0, &halves.1]),
                None => {
                    let near = |&number: &usize| !beyond_box(p, self.boxes[number].0, self.boxes[number].1, reach);
                    found.extend(self.order[group.start..group.end].iter().copied().filter(near));
                }
            }
        }
        found.sort_unstable();
        found
    }
}

/// Puts `order`, which begins at place `start` of the whole, in groups.
fn group(boxes: &[(P3, P3)], order: &mut [usize], start: usize) -> Group {
    let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &number in order.iter() {
        for i in 0..3 {
            low[i] = low[i].min(boxes[number].0[i]);
            high[i] = high[i].max(boxes[number].1[i]);
        }
    }
    let end = start + order.len();
    let halves = (order.len() > FEW).then(|| {
        let widest = (1..3).fold(0, |best, i| if high[i] - low[i] > high[best] - low[best] { i } else { best });
        let twice_centre = |number: usize| boxes[number].0[widest] + boxes[number].1[widest];
        order.sort_by(|&a, &b| twice_centre(a).total_cmp(&twice_centre(b)));
        let (left, right) = order.split_at_mut((end - start) / 2);
        let middle = start + left.len();
        Box::new((group(boxes, left, start), group(boxes, right, middle)))
    });
    Group { low, high, start, end, halves }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_the_same_as_looking_at_all() {
        let place = |i: usize| [(i * 37 % 101) as f64, (i * 53 % 89) as f64, (i * 11 % 7) as f64];
        for count in [0, 1, 4, 5, 9, 300] {
            let boxes: Vec<(P3, P3)> = (0..count).map(|i| (place(i), place(i).map(|x| x + (i % 13) as f64))).collect();
            let sorted = Boxes::new(boxes.clone());
            for i in 0..50 {
                let p = place(i * 7 + 3);
                let expected: Vec<usize> = (0..count).filter(|&k| !beyond_box(p, boxes[k].0, boxes[k].1, 2.0)).collect();
                assert_eq!(sorted.near(p, 2.0), expected);
            }
        }
    }
}
