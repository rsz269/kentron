//! The regions that arcs in a plane bound.

mod curve;
mod join;
mod locate;
mod order;

use super::{Arc, Cell, Exact, Setting, P2};
use curve::{cross, sub, Curve};
use join::{Sets, Tolerance};
use locate::{probes, Bounds, Map, Part, Ring};
use order::Figure;

/// Every bounded region of the plane that the arcs enclose, once, each on the left of its loops: the outer one, then its holes, then,
/// if `setting.slits` is set, the arcs in it that part nothing. In the order of the lowest arc in their outer loops.
///
/// Arcs that are no curve at all (fewer than two points, a number that is not finite, or all points the same) are passed over.
pub fn cells(arcs: &[Arc], setting: Setting, exact: Option<Exact>) -> Vec<Cell> {
    let size = if setting.size.is_finite() { setting.size.max(1.0) } else { 1.0 };
    let near = 2.0 * (1e-7 * size).max(1e-6);
    let tolerance = Tolerance { near, loose: 1e-3 * size + near };

    let curves: Vec<Curve> = arcs.iter().map(|arc| Curve::new(arc, size)).collect();
    let mut kept: Vec<bool> = curves.iter().map(|curve| curve.usable).collect();
    let joined = join::join(arcs, &curves, &mut kept, &tolerance);
    let figure = Figure::new(arcs, curves, &kept, tolerance, exact, joined);

    let (mut rings, left_of, slits) = trace(&figure, &kept);
    let parts = mark_outsides(&figure, &mut rings);
    let mut holes: Vec<Vec<usize>> = vec![Vec::new(); rings.len()];
    let mut slits_in: Vec<Vec<usize>> = vec![Vec::new(); rings.len()];
    if parts.len() > 1 || (setting.slits && !slits.is_empty()) {
        let searchable = parts.iter().map(|arcs| Part::new(&figure, arcs)).collect();
        let map = Map::new(&figure, &rings, &left_of, searchable);
        let mut around: Vec<Vec<usize>> = vec![Vec::new(); parts.len()];
        let rims: Vec<usize> = (0..rings.len()).filter(|&r| rings[r].outside).collect();
        if parts.len() > 1 {
            for &rim in &rims {
                let part = rings[rim].part;
                let halves = &rings[rim].halves;
                let more = || probes(&outline(&figure, halves), figure.widest_sag(&parts[part]));
                around[part] = map.regions_around(&outline_bounds(&figure, halves), figure.start(halves[0]), more, Some(part));
            }
        }
        // Of the regions around something, each inside the last, the innermost has the most around itself.
        let innermost = |regions: &[usize]| {
            let depth = |r: usize| around[rings[r].part].len();
            regions.iter().copied().max_by(|&a, &b| depth(a).cmp(&depth(b)).then(rings[b].area.total_cmp(&rings[a].area)))
        };
        for &rim in &rims {
            if let Some(region) = innermost(&around[rings[rim].part]) {
                holes[region].push(rim);
            }
        }
        if setting.slits {
            for &arc in &slits {
                let (line, curve) = (arcs[arc].line, &figure.curves[arc]);
                let bounds = Bounds::around([curve.low, curve.high]);
                if let Some(region) = innermost(&map.regions_around(&bounds, line[0], || probes(line, curve.sag), None)) {
                    slits_in[region].push(arc);
                }
            }
        }
    }

    let mut outer: Vec<usize> = (0..rings.len()).filter(|&r| !rings[r].outside).collect();
    outer.sort_by_key(|&r| rings[r].halves[0]);
    let mut result = Vec::with_capacity(outer.len());
    for region in outer {
        holes[region].sort_by_key(|&r| rings[r].halves[0]);
        let there_and_back: Vec<[usize; 2]> = slits_in[region].iter().map(|&arc| [2 * arc, 2 * arc + 1]).collect();
        let mut loops: Vec<&[usize]> = Vec::with_capacity(1 + holes[region].len() + there_and_back.len());
        loops.push(&rings[region].halves);
        loops.extend(holes[region].iter().map(|&r| rings[r].halves.as_slice()));
        loops.extend(there_and_back.iter().map(|slit| slit.as_slice()));
        result.push(Cell {
            outlines: loops.iter().map(|halves| outline(&figure, halves)).collect(),
            loops: loops.iter().map(|halves| halves.iter().map(|&h| (h / 2, h % 2 == 0)).collect()).collect(),
        });
    }
    result
}

/// The loops of all arcs that part something, each beginning with its lowest arc; the loop on the left of each half; and the other arcs.
fn trace(figure: &Figure, kept: &[bool]) -> (Vec<Ring>, Vec<usize>, Vec<usize>) {
    let count = 2 * kept.len();
    let mut leaving: Vec<Vec<usize>> = vec![Vec::new(); count];
    for half in (0..count).filter(|&h| kept[h / 2]) {
        leaving[figure.nodes[half / 2][half % 2]].push(half);
    }
    for halves in &mut leaving {
        figure.sort_around(halves);
    }
    let mut live = kept.to_vec();
    loop {
        // With the region on the left, the way on from an arc is the next one clockwise from it.
        let mut onward = vec![usize::MAX; count];
        for halves in &leaving {
            for (i, &half) in halves.iter().enumerate() {
                onward[half ^ 1] = halves[(i + halves.len() - 1) % halves.len()];
            }
        }
        let mut left_of = vec![usize::MAX; count];
        let mut rings = Vec::new();
        for first in 0..count {
            if !live[first / 2] || left_of[first] != usize::MAX {
                continue;
            }
            let mut halves = Vec::new();
            let mut half = first;
            while left_of[half] == usize::MAX {
                left_of[half] = rings.len();
                halves.push(half);
                half = onward[half];
            }
            rings.push(Ring { area: ring_area(figure, &halves, false), halves, part: 0, outside: false });
        }
        let idle = |half: usize| left_of[half] == left_of[half ^ 1];
        if !(0..count).any(|h| live[h / 2] && idle(h)) {
            let slits = (0..kept.len()).filter(|&a| kept[a] && !live[a]).collect();
            return (rings, left_of, slits);
        }
        for halves in &mut leaving {
            halves.retain(|&h| !idle(h));
        }
        for arc in 0..live.len() {
            live[arc] = live[arc] && !idle(2 * arc);
        }
    }
}

/// The area to the left of a loop; if `closely`, of its curves and not only of their polylines.
fn ring_area(figure: &Figure, halves: &[usize], closely: bool) -> f64 {
    let place = |half: usize| figure.places[figure.nodes[half / 2][half % 2]];
    let origin = place(halves[0]);
    let mut area = 0.0;
    for &half in halves {
        let beside = figure.area(half / 2, closely);
        area += if half % 2 == 0 { beside } else { -beside };
        area += 0.5 * cross(sub(place(half), origin), sub(place(half ^ 1), origin));
    }
    area
}

/// Finds the connected parts of the figure, marks for each the loop that runs around its outside, and gives the arcs of each.
fn mark_outsides(figure: &Figure, rings: &mut [Ring]) -> Vec<Vec<usize>> {
    let mut sets = Sets::new(figure.places.len());
    for ring in rings.iter() {
        for &half in &ring.halves {
            let [p, q] = figure.nodes[half / 2];
            sets.merge(p, q);
        }
    }
    let mut part_of = vec![usize::MAX; figure.places.len()];
    let mut parts: Vec<Vec<usize>> = Vec::new();
    // Seen from the left of its loop, all of a part's regions but the outside have an area; those of one part add up to nothing.
    let mut least: Vec<usize> = Vec::new();
    for r in 0..rings.len() {
        let place = sets.of(figure.nodes[rings[r].halves[0] / 2][0]);
        if part_of[place] == usize::MAX {
            part_of[place] = parts.len();
            parts.push(Vec::new());
            least.push(r);
        }
        let part = part_of[place];
        rings[r].part = part;
        parts[part].extend(rings[r].halves.iter().filter(|&&h| h % 2 == 0).map(|h| h / 2));
        if rings[r].area < rings[least[part]].area {
            least[part] = r;
        }
    }
    // The polylines do where no straying of the curves could make another loop the least. Elsewhere it takes a closer look.
    let doubt = |ring: &Ring| ring.halves.iter().map(|h| figure.area_doubt(h / 2)).sum::<f64>();
    let most: Vec<f64> = least.iter().map(|&r| rings[r].area + doubt(&rings[r])).collect();
    let mut sure = vec![true; parts.len()];
    for (r, ring) in rings.iter().enumerate() {
        let apart = r == least[ring.part] || ring.area - doubt(ring) > most[ring.part];
        sure[ring.part] &= apart;
    }
    for ring in rings.iter_mut().filter(|ring| !sure[ring.part]) {
        ring.area = ring_area(figure, &ring.halves, true);
    }
    for r in 0..rings.len() {
        let part = rings[r].part;
        if !sure[part] && (rings[r].area < rings[least[part]].area || (rings[r].area == rings[least[part]].area && r < least[part])) {
            least[part] = r;
        }
    }
    for r in least {
        rings[r].outside = true;
    }
    parts
}

/// The box around the points of a loop's outline.
fn outline_bounds(figure: &Figure, halves: &[usize]) -> Bounds {
    let next = halves.iter().skip(1).chain(halves.first());
    if halves.iter().zip(next).all(|(&half, &next)| figure.start(half ^ 1) == figure.start(next)) {
        // No end is left out for the start of the next arc, so the boxes of the arcs do.
        return Bounds::around(halves.iter().flat_map(|half| [figure.curves[half / 2].low, figure.curves[half / 2].high]));
    }
    Bounds::around(outline(figure, halves))
}

/// The points along a loop, those where two arcs join taken from the later one, and the first again at the end.
fn outline(figure: &Figure, halves: &[usize]) -> Vec<P2> {
    let mut points = Vec::with_capacity(1 + halves.iter().map(|half| figure.arcs[half / 2].line.len() - 1).sum::<usize>());
    for &half in halves {
        let line = figure.arcs[half / 2].line;
        let but_last = line.len() - 1;
        if half % 2 == 0 {
            points.extend_from_slice(&line[..but_last]);
        } else {
            points.extend(line.iter().rev().take(but_last));
        }
    }
    points.extend(points.first().copied());
    points
}
