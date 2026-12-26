//! Many axis-parallel boxes, asked which of them a line (or a stretch of it) passes
//! through. Used over a surface's leaves (A1) and over faces (A3).
//!
//! Built from the bottom up: the boxes are laid out in compact tiles of [`GROUP`], each
//! tile gets the box around it, and those boxes are laid out and grouped in the same way,
//! layer upon layer, until one group is left. A question goes through the layers from the
//! top, keeping at each the list of all boxes the line passes through.

use super::P3;

/// Boxes per group.
const GROUP: usize = 8;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Bounds {
    pub lo: P3,
    pub hi: P3,
}

impl Bounds {
    fn joined(self, other: Bounds) -> Bounds {
        let mut out = self;
        for k in 0..3 {
            out.lo[k] = out.lo[k].min(other.lo[k]);
            out.hi[k] = out.hi[k].max(other.hi[k]);
        }
        out
    }

    /// The middle along each axis; 0 where the box is unbounded there.
    fn middle(&self) -> P3 {
        let mut m = [0.0; 3];
        for k in 0..3 {
            let x = 0.5 * self.lo[k] + 0.5 * self.hi[k];
            m[k] = if x.is_finite() { x } else { 0.0 };
        }
        m
    }
}

/// A line made ready for many box tests.
pub(crate) struct Probe {
    origin: P3,
    /// Reciprocal of the direction, or `None` where the line does not move on that axis.
    inverse: [Option<f64>; 3],
}

impl Probe {
    /// `unit` is a unit vector.
    pub fn new(origin: P3, unit: P3) -> Probe {
        Probe {
            origin,
            inverse: unit.map(|x| if x.abs() < 1e-30 { None } else { Some(1.0 / x) }),
        }
    }

    /// Whether the stretch `[from, to]` of the line has a point in the box.
    fn enters(&self, b: &Bounds, from: f64, to: f64) -> bool {
        let (mut from, mut to) = (from, to);
        for k in 0..3 {
            let (below, above) = (b.lo[k] - self.origin[k], b.hi[k] - self.origin[k]);
            match self.inverse[k] {
                None => {
                    if below > 0.0 || above < 0.0 {
                        return false;
                    }
                }
                Some(inv) => {
                    let (first, second) = if inv > 0.0 {
                        (below * inv, above * inv)
                    } else {
                        (above * inv, below * inv)
                    };
                    from = from.max(first);
                    to = to.min(second);
                }
            }
        }
        from <= to
    }
}

/// A box of one layer, standing for `count` boxes of the layer below from `start` on. In
/// the bottom layer it stands for one given box, whose number is `start`.
struct Pack {
    bounds: Bounds,
    middle: P3,
    start: usize,
    count: usize,
}

pub(crate) struct Layers {
    /// From the given boxes up to a layer of at most [`GROUP`].
    layers: Vec<Vec<Pack>>,
}

impl Layers {
    pub fn new(boxes: &[Bounds]) -> Layers {
        let mut layer: Vec<Pack> = boxes
            .iter()
            .enumerate()
            .map(|(id, b)| Pack { bounds: *b, middle: b.middle(), start: id, count: 1 })
            .collect();
        let mut layers = Vec::new();
        while layer.len() > GROUP {
            lay_out(&mut layer);
            let above = layer
                .chunks(GROUP)
                .enumerate()
                .map(|(number, group)| {
                    let bounds = group[1..].iter().fold(group[0].bounds, |b, p| b.joined(p.bounds));
                    Pack { bounds, middle: bounds.middle(), start: number * GROUP, count: group.len() }
                })
                .collect();
            layers.push(std::mem::replace(&mut layer, above));
        }
        layers.push(layer);
        Layers { layers }
    }

    /// Appends to `out` the numbers of the boxes that the stretch `[from, to]` of the line
    /// passes through, each once.
    pub fn collect(&self, probe: &Probe, from: f64, to: f64, out: &mut Vec<usize>) {
        let top = self.layers.last().map_or(0, Vec::len);
        let mut met: Vec<usize> = (0..top).collect();
        for layer in self.layers.iter().rev() {
            let mut below = Vec::with_capacity(2 * GROUP);
            for at in met {
                let pack = &layer[at];
                if probe.enters(&pack.bounds, from, to) {
                    below.extend(pack.start..pack.start + pack.count);
                }
            }
            met = below;
        }
        out.append(&mut met);
    }
}

/// Orders a layer so that every [`GROUP`] boxes in a row lie close together.
///
/// The chance that a line meets a group grows with the group's girth, so groups should be
/// about as wide in every direction in which the boxes are spread at all. With `n` groups
/// over spreads `a ≥ b ≥ c` that asks for tiles of side `e = (abc/n)^(1/3)`; if `c` is
/// under that, the boxes are as good as flat and `e = (ab/n)^(1/2)`; if `b` is under that
/// too, they are in a row. The layer is cut by rank into slabs along the widest direction,
/// these into strips, and these into tiles, all of whole groups.
fn lay_out(layer: &mut [Pack]) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for pack in layer.iter() {
        for k in 0..3 {
            lo[k] = lo[k].min(pack.middle[k]);
            hi[k] = hi[k].max(pack.middle[k]);
        }
    }
    let spread = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let mut axes = [0, 1, 2];
    axes.sort_by(|i, j| spread[*j].total_cmp(&spread[*i]));
    let widest = spread[axes[0]];
    if widest <= 0.0 || !widest.is_finite() {
        // All in one place (or too far apart to measure): any order will do.
        return;
    }
    // In units of the widest spread.
    let (b, c) = (spread[axes[1]] / widest, spread[axes[2]] / widest);
    let groups = layer.len().div_ceil(GROUP) as f64;
    let (solid, flat) = ((b * c / groups).cbrt(), (b / groups).sqrt());
    let side = if c > solid {
        solid
    } else if b > flat {
        flat
    } else {
        1.0 / groups
    };
    let tiles = |width: f64| (width / side).ceil().clamp(1.0, groups) as usize;
    let strip = GROUP * tiles(c);
    let slab = strip * tiles(b);

    sort_along(layer, axes[0]);
    for slab in layer.chunks_mut(slab) {
        sort_along(slab, axes[1]);
        for strip in slab.chunks_mut(strip) {
            sort_along(strip, axes[2]);
        }
    }
}

/// Equal places are ordered by `start`, which differs for all boxes of a layer.
fn sort_along(packs: &mut [Pack], axis: usize) {
    packs.sort_unstable_by(|p, q| {
        p.middle[axis].total_cmp(&q.middle[axis]).then(p.start.cmp(&q.start))
    });
}
