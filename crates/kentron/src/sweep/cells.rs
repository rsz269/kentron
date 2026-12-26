//! Solids put together from the cells their sweeps' faces divide space into.

use crate::error::Result;
use crate::math::{Point, Point2};
use crate::topo::{AnyId, Kind, Model, Ref};

use super::shapes;

/// The cells joined: the faces two of them share are inside; faces left in pieces on one
/// surface merged. Cells sharing no faces (in a chain) stay apart: a compound of a solid
/// for each group.
pub(super) fn joined(model: &mut Model, cells: &[Ref]) -> Result<Ref> {
    // The groups of cells sharing faces.
    let mut group: Vec<usize> = (0..cells.len()).collect();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            group[i] = group[group[i]];
            i = group[i];
        }
        i
    }
    let mut owner: std::collections::HashMap<AnyId, usize> = std::collections::HashMap::new();
    for (i, &cell) in cells.iter().enumerate() {
        for face in shapes::distinct(model, &cell, Kind::Face)? {
            if let Some(&j) = owner.get(&face.id) {
                let (a, b) = (root(&mut group, i), root(&mut group, j));
                group[a] = b;
            } else {
                owner.insert(face.id, i);
            }
        }
    }
    let mut groups: Vec<Vec<Ref>> = Vec::new();
    let mut index: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for (i, &cell) in cells.iter().enumerate() {
        let r = root(&mut group, i);
        let g = *index.entry(r).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[g].push(cell);
    }
    let mut solids = Vec::with_capacity(groups.len());
    for cells in groups {
        let mut uses: std::collections::HashMap<AnyId, (Ref, usize)> = std::collections::HashMap::new();
        let mut order = Vec::new();
        for &cell in &cells {
            for face in model.refs_below(&cell, Kind::Face)? {
                let entry = uses.entry(face.id).or_insert_with(|| {
                    order.push(face.id);
                    (face, 0)
                });
                entry.1 += 1;
            }
        }
        let faces: Vec<Ref> = order.iter().map(|node| uses[node]).filter(|&(_, count)| count == 1).map(|(face, _)| face).collect();
        let shell = shapes::add_shell(model, &faces)?;
        let solid = shapes::add_solid(model, &[shell])?;
        solids.push(crate::unify::unify_same_domain_with(model, solid, crate::unify::UnifyOptions { same_surface_only: true, ..Default::default() })?);
    }
    if let [solid] = solids[..] {
        return Ok(solid);
    }
    shapes::add_compound(model, &solids)
}

/// How many times the closed polylines `loops` (each may repeat its first point at its end)
/// wind round `q`, all together.
fn winding(loops: &[&Vec<Point2>], q: Point2) -> i32 {
    // (The runs are pieces of loops: chained end to start into rings first, so that each
    // ring is closed by its own runs, not by a chord across each run.)
    let mut free: Vec<&Vec<Point2>> = loops.iter().copied().filter(|r| !r.is_empty()).collect();
    let size = free.iter().flat_map(|r| r.iter()).map(|p| p.x.abs().max(p.y.abs())).fold(1.0, f64::max);
    let meets = |a: Point2, b: Point2| (a.x - b.x).hypot(a.y - b.y) <= 1e-6 * size;
    let mut total = 0;
    while let Some(first) = free.pop() {
        let mut ring: Vec<[f64; 2]> = first.iter().map(|p| [p.x, p.y]).collect();
        let start = first[0];
        let mut end = first[first.len() - 1];
        while !meets(end, start) {
            let Some(k) = free.iter().position(|r| meets(r[0], end)) else { break };
            let next = free.remove(k);
            ring.extend(next.iter().skip(1).map(|p| [p.x, p.y]));
            end = next[next.len() - 1];
        }
        total += crate::pieces::set3::winding(&ring, [q.x, q.y]);
    }
    total as i32
}

/// A point inside `face`: just inside the middle of a side of its outer loop (in its
/// parameters).
pub(crate) fn interior_point(model: &Model, face: Ref) -> Option<Point> {
    use crate::geometry::ParametricSurface;
    let loops = crate::heal::face_loops(model, Ref { reversed: false, ..face })?;
    let polygons: Vec<Vec<Point2>> = loops.iter().map(|l| l.iter().flat_map(|u| (0..32).map(move |i| u.at(i as f64 / 32.0))).collect()).collect();
    let outer = polygons.first()?;
    let size = outer.iter().fold(0.0f64, |m, p| m.max((*p - outer[0]).length()));
    // (Closed: each loop's first point again at its end, for `winding`'s runs.)
    let closed: Vec<Vec<Point2>> = polygons.iter().map(|p| p.iter().copied().chain(std::iter::once(p[0])).collect()).collect();
    let closed_refs: Vec<&Vec<Point2>> = closed.iter().collect();
    for i in 0..outer.len() {
        let (a, b) = (outer[i], outer[(i + 1) % outer.len()]);
        let along = b - a;
        if along.length() <= 1e-12 * size {
            continue;
        }
        let k = 1e-4 * size / along.length();
        for sign in [1.0, -1.0] {
            let q = Point2::new(0.5 * (a.x + b.x) - sign * along.y * k, 0.5 * (a.y + b.y) + sign * along.x * k);
            if winding(&closed_refs, q) != 0 {
                return Some(shapes::surface_of(model, &face).ok()?.point(q.x, q.y));
            }
        }
    }
    None
}
