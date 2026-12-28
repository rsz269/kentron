//! Intersecting the operands: edges with faces, then faces with faces (section edges).

mod stretches;

use crate::hashing::FastMap as HashMap;
use std::f64::consts::{PI, TAU};

use crate::geometry::curve::{Circle, Curve, Line};
use crate::geometry::fit;
use crate::geometry::intersect::{self, QuadricCurve, QuadricIntersection};
use crate::geometry::surface::{RevolutionSurface, Surface};
use crate::geometry::ParametricCurve;
use crate::math::{Direction, Frame, Point, Vector};

use super::geom::{self, on_tol, TOL};
use super::graph::{Chords, Edge, Face, Graph, Location};

/// The sine of the angle between an edge and a surface below which the edge lies nearly
/// along it (where they meet is found only roughly along the surface).
const TANGENT_SINE: f64 = 0.05;

/// How a curve meets a surface.
#[derive(Debug)]
enum Contact {
    /// The curve lies on the surface.
    On,
    /// Parameters where it crosses or touches it.
    At(Vec<f64>),
    /// As `At`, the curve also lying along the surface over a stretch (three samples running
    /// or more within the classifying distance), crossing it there at most once.
    Along(Vec<f64>),
}

/// Whether `curve` over `[first, last]` keeps clear of `face`'s surface (over the face's
/// range, and as far past it as its edges stray): no stretch of the curve between samples
/// (grown by its length and `tolerance`) meets a box of the face's grid (each grown by the
/// grid's spacing).
fn clear_of_face(face: &super::graph::Face, curve: &Curve, first: f64, last: f64, tolerance: f64) -> bool {
    use crate::math::BoundingBox;
    let cells = face_cells(face);
    const M: usize = 32;
    let points: Vec<Point> = (0..=M).map(|k| curve.point(first + (last - first) * k as f64 / M as f64)).collect();
    points.windows(2).all(|w| {
        let mut b = BoundingBox::EMPTY;
        b.add_point(w[0]);
        b.add_point(w[1]);
        !cells.meets(&b.enlarged(w[0].distance(w[1]) + tolerance + on_tol()))
    })
}

/// Whether two faces keep clear of each other: no box of one's grid (see [`face_cells`])
/// meets a box of the other's.
fn faces_clear(a: &Face, b: &Face) -> bool {
    !face_cells(a).overlaps(face_cells(b))
}

/// The boxes of the cells of a grid over `face`'s range, each grown by the largest cell's
/// size (the surface between a cell's corners stays within that of them) and the face's
/// tolerance, indexed (made on first use).
fn face_cells(face: &Face) -> &CellPyramid {
    use crate::math::BoundingBox;
    face.cells.get_or_init(|| {
        const N: usize = 32;
        let ((u0, u1), (v0, v1)) = (face.u_range, face.v_range);
        let us: Vec<f64> = (0..=N).map(|i| u0 + (u1 - u0) * i as f64 / N as f64).collect();
        let vs: Vec<f64> = (0..=N).map(|j| v0 + (v1 - v0) * j as f64 / N as f64).collect();
        let rows = face.surface.points_on_grid(&us, &vs);
        let mut boxes = Vec::with_capacity(N * N);
        for j in 0..N {
            for i in 0..N {
                let mut b = BoundingBox::EMPTY;
                for p in [rows[j][i], rows[j][i + 1], rows[j + 1][i], rows[j + 1][i + 1]] {
                    b.add_point(p);
                }
                boxes.push(b);
            }
        }
        // (Each grown by the largest cell's size: the surface between the corners stays
        // within that of them.)
        let spacing = boxes.iter().map(|b| b.min.distance(b.max)).fold(0.0, f64::max);
        let margin = spacing + face.drift + on_tol();
        let boxes: Vec<BoundingBox> = boxes.into_iter().map(|b| b.enlarged(margin)).collect();
        CellPyramid::new(N, boxes)
    })
}

/// The boxes of a square grid's cells, row by row, and above them level by level those of
/// blocks of two by two of the level below (fewer at an odd width's end): whether one of
/// the cells meets a box, or one of another grid's, looked for only within the blocks that
/// do. (The same answers as any tree over the cells' boxes.)
pub(super) struct CellPyramid {
    /// Each level's width and boxes, the cells' first, the whole grid's last.
    levels: Vec<(usize, Vec<crate::math::BoundingBox>)>,
}

impl CellPyramid {
    fn new(width: usize, cells: Vec<crate::math::BoundingBox>) -> CellPyramid {
        use crate::math::BoundingBox;
        let mut levels = vec![(width, cells)];
        while levels.last().unwrap().0 > 1 {
            let (w, below) = levels.last().unwrap();
            let (w, up) = (*w, (*w + 1) / 2);
            let mut boxes = vec![BoundingBox::EMPTY; up * up];
            for j in 0..w {
                for i in 0..w {
                    boxes[(j / 2) * up + i / 2].add_box(&below[j * w + i]);
                }
            }
            levels.push((up, boxes));
        }
        CellPyramid { levels }
    }

    /// The blocks of `level` - 1 within block `(i, j)` of `level`.
    fn below(&self, level: usize, (i, j): (usize, usize)) -> impl Iterator<Item = (usize, usize)> {
        let w = self.levels[level - 1].0;
        (2 * j..(2 * j + 2).min(w)).flat_map(move |y| (2 * i..(2 * i + 2).min(w)).map(move |x| (x, y)))
    }

    fn at(&self, level: usize, (i, j): (usize, usize)) -> &crate::math::BoundingBox {
        let (w, boxes) = &self.levels[level];
        &boxes[j * w + i]
    }

    /// Whether a cell's box meets `query`.
    fn meets(&self, query: &crate::math::BoundingBox) -> bool {
        let mut stack = vec![(self.levels.len() - 1, (0, 0))];
        while let Some((level, block)) = stack.pop() {
            if !boxes_meet(self.at(level, block), query) {
                continue;
            }
            if level == 0 {
                return true;
            }
            stack.extend(self.below(level, block).map(|b| (level - 1, b)));
        }
        false
    }

    /// Whether a cell's box meets one of `other`'s.
    fn overlaps(&self, other: &CellPyramid) -> bool {
        let mut stack = vec![((self.levels.len() - 1, (0, 0)), (other.levels.len() - 1, (0, 0)))];
        while let Some(((la, a), (lb, b))) = stack.pop() {
            if !boxes_meet(self.at(la, a), other.at(lb, b)) {
                continue;
            }
            match (la, lb) {
                (0, 0) => return true,
                // (Down the higher of the two.)
                _ if la >= lb => stack.extend(self.below(la, a).map(|a| ((la - 1, a), (lb, b)))),
                _ => stack.extend(other.below(lb, b).map(|b| ((la, a), (lb - 1, b)))),
            }
        }
        false
    }
}

/// Whether two boxes meet (touching counts).
fn boxes_meet(a: &crate::math::BoundingBox, b: &crate::math::BoundingBox) -> bool {
    a.min.x <= b.max.x && b.min.x <= a.max.x && a.min.y <= b.max.y && b.min.y <= a.max.y && a.min.z <= b.max.z && b.min.z <= a.max.z
}

/// The signed distances found lately from points of curves to free-form surfaces (by the
/// curve's parameter's bits), with the surface, the curve and its range: a boolean operation
/// run again at the looser tolerances asks for the same ones (shared by the threads of
/// operations).
type ContactBucket = Vec<(Curve, std::sync::Arc<HashMap<u64, f64>>)>;
type ContactMap = HashMap<(crate::geometry::extrema::SurfaceKey, u64, u64), ContactBucket>;

fn contact_distances_cache() -> &'static std::sync::RwLock<ContactMap> {
    static CONTACT_DISTANCES: std::sync::OnceLock<std::sync::RwLock<ContactMap>> = std::sync::OnceLock::new();
    CONTACT_DISTANCES.get_or_init(Default::default)
}

fn surface_contact(curve: &Curve, first: f64, last: f64, surface: &Surface, tolerance: f64) -> Contact {
    if let Some(contact) = plane_contact(curve, first, last, surface)
        .or_else(|| coaxial_contact(curve, first, last, surface))
        .or_else(|| extrusion_contact(curve, first, last, surface))
        .or_else(|| line_quadric_contact(curve, first, last, surface))
        .or_else(|| helix_contact(curve, first, last, surface))
    {
        return contact;
    }
    sampled_contact(curve, first, last, surface, tolerance)
}

/// [`surface_contact`] by the signed distances at samples along the curve.
fn sampled_contact(curve: &Curve, first: f64, last: f64, surface: &Surface, tolerance: f64) -> Contact {
    // (As many as the surface's sampling has, at least: one winding round many times may be
    // crossed as often.)
    let n = if matches!(curve, Curve::Line(_)) { 32 } else { 128 }.max(geom::winding_samples(surface));
    let ts: Vec<f64> = (0..=n).map(|i| first + (last - first) * i as f64 / n as f64).collect();
    // (On a free-form surface, known by its identity, the distances found before for the same
    // curve kept: they depend on nothing else, the tolerances only on what is made of them.)
    let key = surface.shared_id().map(|_| (crate::geometry::extrema::SurfaceKey::of(surface), first.to_bits(), last.to_bits()));
    let known = key.as_ref().and_then(|key| {
        contact_distances_cache()
            .read()
            .unwrap_or_else(|p| p.into_inner())
            .get(key)
            .and_then(|bucket| bucket.iter().find(|(c, _)| c == curve).map(|(_, d)| d.clone()))
    });
    let found: std::cell::RefCell<HashMap<u64, f64>> = Default::default();
    let g = |t: f64| {
        if let Some(&d) = known.as_ref().and_then(|k| k.get(&t.to_bits())) {
            return d;
        }
        let d = geom::signed_distance(surface, curve.point(t));
        if key.is_some() {
            found.borrow_mut().insert(t.to_bits(), d);
        }
        d
    };
    let contact = contact_from(curve, first, last, surface, tolerance, n, &ts, &g);
    if let Some(key) = key {
        let found = found.into_inner();
        if !found.is_empty() {
            let mut all = known.map(|k| (*k).clone()).unwrap_or_default();
            all.extend(found);
            let mut cache = contact_distances_cache().write().unwrap_or_else(|p| p.into_inner());
            if cache.len() >= 1024 {
                cache.clear();
            }
            let bucket = cache.entry(key).or_default();
            bucket.retain(|(c, _)| c != curve);
            bucket.push((curve.clone(), std::sync::Arc::new(all)));
        }
    }
    contact
}

/// [`surface_contact`] from the distances `g` gives.
#[allow(clippy::too_many_arguments)]
fn contact_from(curve: &Curve, first: f64, last: f64, surface: &Surface, tolerance: f64, n: usize, ts: &[f64], g: &dyn Fn(f64) -> f64) -> Contact {
    // (Not found at samples that cannot be on the surface: the distance shrinks by no more
    // than the way along the curve, its chords' lengths doubled for the arcs. Those stand
    // in with the sign of the last found and less than its size by that way: farther than
    // the tolerances, with no root beside them nor a point touching the surface. The
    // neighbours of each sample found are found too, for the touching points sought there:
    // where the sample is nearer the surface than the way to them by that margin, as by the
    // same bound a sample farther cannot have a root or a touching point beside it.)
    let points: Vec<Point> = ts.iter().map(|&t| curve.point(t)).collect();
    let mut values: Vec<f64> = Vec::with_capacity(ts.len());
    let mut found: Vec<bool> = Vec::with_capacity(ts.len());
    let mut i = 0;
    while i < ts.len() {
        let d = g(ts[i]);
        values.push(d);
        found.push(true);
        let mut way = 0.0;
        let mut j = i + 1;
        while j + 1 < ts.len() {
            way += 2.0 * points[j - 1].distance(points[j]);
            if way >= 0.5 * d.abs() || d.abs() - way <= 2.0 * TOL.max(tolerance) {
                break;
            }
            values.push(d.signum() * (d.abs() - way));
            found.push(false);
            j += 1;
        }
        i = j;
    }
    let first_found = found.clone();
    let clear: Vec<bool> = (0..ts.len())
        .map(|i| {
            let way = [i.wrapping_sub(1), i + 1].into_iter().filter(|&k| k < ts.len()).map(|k| 2.0 * points[i].distance(points[k])).fold(0.0, f64::max);
            first_found[i] && values[i].abs() - way > 2.0 * TOL.max(tolerance)
        })
        .collect();
    for i in 0..ts.len() {
        if first_found[i] && !clear[i] {
            for k in [i.wrapping_sub(1), i + 1] {
                if k < ts.len() && !found[k] {
                    values[k] = g(ts[k]);
                    found[k] = true;
                }
            }
        }
    }
    // Lying on the surface within the tolerance of meeting points (shapes made by earlier
    // operations put edges on surfaces only that closely).
    let within = |bound: f64| values.iter().all(|v| v.abs() <= bound) && ts.windows(2).all(|w| g(0.5 * (w[0] + w[1])).abs() <= bound);
    // (Or within its own tolerance all along, crossing the surface to and fro: an edge made
    // only that close to a surface it lies on, as a fillet's along the face it rolls on.
    // Not one merely near it, as an edge of a neighbouring face may be.)
    let weaving = values.windows(2).filter(|w| w[0] * w[1] < 0.0).count() >= 4;
    let on = within(on_tol()) || (tolerance > on_tol() && weaving && within(tolerance));
    if on {
        return Contact::On;
    }
    // The root between `lo` and `hi`, the distance (`glo` at `lo`) changing sign between them.
    let bisected = |lo: f64, hi: f64, glo: f64| {
        let (mut lo, mut hi, mut glo) = (lo, hi, glo);
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if mid == lo || mid == hi {
                break;
            }
            let gm = g(mid);
            if gm == 0.0 {
                return mid;
            }
            if (gm < 0.0) == (glo < 0.0) {
                lo = mid;
                glo = gm;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    // The rate the distance changes at along the curve.
    let slope = |t: f64| {
        let (p, dp) = curve.d1(t);
        // (On a free-form surface the gradient comes with the distance, from one foot: the
        // unit normal there, the way the distance grows.)
        if let (_, Some(n)) = geom::signed_distance_and_normal(surface, p) {
            return n.dot(dp);
        }
        let h = 1e-7 * (1.0 + (p - Point::ORIGIN).length());
        let n = geom::normal_at_point(surface, p);
        let n = if geom::signed_distance(surface, p + n * h) < geom::signed_distance(surface, p - n * h) { -n } else { n };
        n.dot(dp)
    };
    // Where the curve touches the surface between `lo` and `hi`: where the distance's
    // derivative along it vanishes, found precisely by bisection (minimizing |g| itself is
    // imprecise there, g being quadratic). `None` where the derivative keeps its sign.
    let touching = |mut lo: f64, mut hi: f64| {
        let (slo, shi) = (slope(lo), slope(hi));
        if !(slo * shi < 0.0) {
            return None;
        }
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if mid == lo || mid == hi {
                break;
            }
            if (slope(mid) < 0.0) == (slo < 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some(0.5 * (lo + hi))
    };
    let mut roots = Vec::new();
    for i in 0..=n {
        if values[i].abs() <= TOL {
            roots.push(ts[i]);
        }
        // (Where a sample is itself a root, the interval beside it may hold another: the
        // sign just inside from it tells, as a line through a cylinder whose one crossing
        // falls on a sample.)
        let bracket = if i == n {
            None
        } else if values[i].abs() > TOL && values[i + 1].abs() > TOL {
            (values[i] * values[i + 1] < 0.0).then_some((ts[i], ts[i + 1], values[i]))
        } else if (values[i].abs() > TOL) != (values[i + 1].abs() > TOL) {
            let nudge = 1e-3 * (ts[i + 1] - ts[i]);
            let (outer, root) = if values[i].abs() > TOL { (i, i + 1) } else { (i + 1, i) };
            let inside = ts[root] + if root > outer { -nudge } else { nudge };
            let g_inside = g(inside);
            (g_inside.abs() > TOL && g_inside * values[outer] < 0.0).then(|| if outer < root { (ts[outer], inside, values[outer]) } else { (inside, ts[outer], g_inside) })
        } else {
            None
        };
        if let Some((lo, hi, glo)) = bracket {
            let t = bisected(lo, hi, glo);
            // A jump of the signed distance (on surfaces without a closed form) is no root.
            if g(t).abs() <= on_tol() {
                roots.push(t);
            }
        }
        // A touching point: |g| has a small local minimum without a sign change, where g's
        // derivative along the curve vanishes (see `touching`).
        // (Not beside a sample clear of the surface by more than the way to its neighbours:
        // the distance there stays above the tolerance, of one sign.)
        if i > 0 && i < n && found[i] && !clear[i] {
            let (a, b, c) = (values[i - 1], values[i], values[i + 1]);
            // (A strict extremum: where g is flat, as along a circle about a cylinder's axis,
            // there is none to find.)
            let flat = 1e-12 * (1.0 + a.abs().max(c.abs()));
            if b.abs() > TOL && b.abs() <= a.abs() && b.abs() <= c.abs() && (a.abs() - b.abs() > flat || c.abs() - b.abs() > flat) && a * b > 0.0 && b * c > 0.0 {
                let t = touching(ts[i - 1], ts[i + 1]).unwrap_or(ts[i]);
                let gt = g(t);
                if gt.abs() <= TOL {
                    roots.push(t);
                } else if gt * b < 0.0 {
                    // The curve dips through the surface between samples (a short stretch
                    // across a cylinder's edge): a root on either side of the extremum.
                    for (lo, hi) in [(ts[i - 1], t), (t, ts[i + 1])] {
                        let (mut lo, mut hi, glo) = (lo, hi, g(lo));
                        for _ in 0..100 {
                            let mid = 0.5 * (lo + hi);
                            if mid == lo || mid == hi {
                                break;
                            }
                            if (g(mid) < 0.0) == (glo < 0.0) {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        roots.push(0.5 * (lo + hi));
                    }
                }
            }
        }
    }
    roots.sort_by(f64::total_cmp);
    let resolution = 1e-9 * (last - first).abs().max(1e-12);
    roots.dedup_by(|b, a| (*b - *a).abs() <= resolution);
    // (Where the curve lies along the surface for a while, within the classifying distance
    // at three samples running or more, weaving across it at that scale (as a plate's corner
    // edge along the wall of its mirror image, from the vertex they share): it lies on it
    // there. It crosses the surface over that stretch only if on either side of it, met
    // once, where it leaves the surface; from an end of the curve, or back on the side it
    // came from, it lies along the surface and turns away, not met within the stretch.)
    let mut along = false;
    let mut i = 0;
    while i <= n {
        if !(found[i] && values[i].abs() <= on_tol()) {
            i += 1;
            continue;
        }
        let start = i;
        while i <= n && found[i] && values[i].abs() <= on_tol() {
            i += 1;
        }
        if i - start < 3 {
            continue;
        }
        // (Lying on the surface itself over the stretch, as far as where it runs off the
        // surface's edge (a circle across a thread's crest, a strip of a cylinder): the
        // samples beside it have their feet on the surface's bounds. Not where it turns
        // away from the surface within them.)
        let (u0, u1, v0, v1) = crate::geometry::ParametricSurface::bounds(surface);
        let on_bound = |k: usize| {
            let foot = geom::foot_on(surface, points[k]);
            let (du, dv) = (1e-9 * (u1 - u0).abs().max(1.0), 1e-9 * (v1 - v0).abs().max(1.0));
            (foot.u - u0).abs() <= du || (foot.u - u1).abs() <= du || (foot.v - v0).abs() <= dv || (foot.v - v1).abs() <= dv
        };
        let beside: Vec<usize> = [start.checked_sub(1), (i <= n).then_some(i)].into_iter().flatten().collect();
        if geom::freeform(surface) && !beside.is_empty() && beside.iter().all(|&k| on_bound(k)) {
            along = true;
        }
        let (lo, hi) = (ts[start], ts[i - 1]);
        let before = (start > 0).then(|| values[start - 1]).filter(|v| v.abs() > on_tol());
        let after = (i <= n).then(|| values[i]).filter(|v| v.abs() > on_tol());
        let crossing = matches!((before, after), (Some(b), Some(a)) if a * b < 0.0);
        let at_ends = |t: f64| (t - first).abs() <= resolution || (t - last).abs() <= resolution;
        let inside: Vec<usize> = (0..roots.len()).filter(|&k| roots[k] >= lo - resolution && roots[k] <= hi + resolution && !at_ends(roots[k])).collect();
        let keep = if crossing { inside.last().copied() } else { None };
        let mut k = 0;
        roots.retain(|_| {
            let kept = !inside.contains(&k) || Some(k) == keep;
            k += 1;
            kept
        });
    }
    // (A root taken at a sample is only within the tolerance of the surface: where the curve
    // meets the surface at a shallow angle, as far along it from where it crosses as the
    // tolerance over the angle's sine, which may be more than the classifying distance, and
    // a section of the surface with one of the curve's own faces, through the crossing,
    // then misses the vertex put at the sample. So where the curve crosses the surface about
    // such a sample, the samples before and after it clear of the surface on opposite sides,
    // the root is the crossing itself: the one next to the sample, towards the sample across
    // the surface from it. The distance may change sign more than once between the two, the
    // curve lying along the surface there as nearly as the surface was made (the arc a
    // fillet ends on along the next one's patches, which pass through it where they join):
    // so the nearest point on the other side is sought in steps from the sample, doubling
    // from where the distance would vanish if it changed evenly up to the other sample, and
    // the root found between that and the step before as between any two samples. The
    // sample stands where that is no nearer the surface, the signed distance jumping there.
    // Where the curve only touches the surface about the sample, the samples before and
    // after it clear of it on one side, it lies within the tolerance of the surface for as
    // far along as the square root of the tolerance times the surface's radius of curvature
    // across, both ways from where it touches (a line along a cylinder's top, a box's edge
    // where a fillet's cylinder meets its face): the sample anywhere in that stretch, and
    // the root is the touching point itself, as between samples, where that is no farther
    // from the surface than the sample (not where the distance has a cusp, as along a line
    // through a horn torus's apex, the touching point found there off it).)
    for root in roots.iter_mut() {
        let Some(i) = (1..n).find(|&i| ts[i] == *root) else { continue };
        let (before, at, after) = (values[i - 1], values[i], values[i + 1]);
        if at.abs() <= TOL && before.abs() > TOL && after.abs() > TOL && before * after > 0.0 {
            if let Some(t) = touching(ts[i - 1], ts[i + 1]).filter(|&t| g(t).abs() <= at.abs()) {
                *root = t;
            }
            continue;
        }
        if at == 0.0 || at.abs() > TOL || before.abs() <= TOL || after.abs() <= TOL || before * after > 0.0 {
            continue;
        }
        let (across, beyond) = if before * at < 0.0 { (ts[i - 1], before) } else { (ts[i + 1], after) };
        let mut step = (across - ts[i]) * (at / (at - beyond));
        let (mut near, mut g_near, mut far) = (ts[i], at, across);
        while step != 0.0 && step.abs() < (across - ts[i]).abs() {
            let t = ts[i] + step;
            let gt = g(t);
            if (gt < 0.0) != (at < 0.0) {
                far = t;
                break;
            }
            (near, g_near) = (t, gt);
            step *= 2.0;
        }
        let t = bisected(near, far, g_near);
        if g(t).abs() <= at.abs() {
            *root = t;
        }
    }
    roots.sort_by(f64::total_cmp);
    roots.dedup_by(|b, a| (*b - *a).abs() <= resolution);
    if along { Contact::Along(roots) } else { Contact::At(roots) }
}

/// [`surface_contact`] for a circle about a cylinder's or cone's axis (or a sphere's
/// centre): at a constant distance from it, on it or nowhere.
fn coaxial_contact(curve: &Curve, first: f64, last: f64, surface: &Surface) -> Option<Contact> {
    let Curve::Circle(circle) = curve else { return None };
    let f = circle.frame();
    let normal = Vector::from(f.x()).cross(Vector::from(f.y()));
    let around = |origin: Point, axis: Vector| {
        let d = circle.center() - origin;
        normal.cross(axis).length() <= 1e-12 && (d - axis * d.dot(axis)).length() <= 1e-12 * (1.0 + d.length())
    };
    let coaxial = match surface {
        Surface::Cylinder(c) => around(c.frame().origin(), Vector::from(c.frame().z())),
        Surface::Cone(c) => around(c.frame().origin(), Vector::from(c.frame().z())),
        Surface::Sphere(s) => circle.center().distance(s.frame().origin()) <= 1e-12 * (1.0 + s.radius()) || {
            let d = circle.center() - s.frame().origin();
            normal.cross(d).length() <= 1e-12 * (1.0 + d.length())
        },
        _ => false,
    };
    if !coaxial {
        return None;
    }
    let g = geom::signed_distance(surface, curve.point(first));
    Some(if g.abs() <= on_tol() && geom::signed_distance(surface, curve.point(0.5 * (first + last))).abs() <= on_tol() { Contact::On } else { Contact::At(Vec::new()) })
}

/// [`surface_contact`] in closed form for a helix of a screw (a curve kept with the screw, its
/// samples all on one helix: as far from the axis, at one phase, see [`screw_sections`]) against a strip
/// of the same screw, or a cylinder about its axis: made of such helices, the surface holds
/// the curve's or keeps clear of it. Clear where the curve's helix is none of the surface's
/// (no point of the strip's segment, or of the cylinder, on it); on it where it is one and
/// the curve runs within the strip's turns. `None` otherwise, or where that is unsure.
fn helix_contact(curve: &Curve, first: f64, last: f64, surface: &Surface) -> Option<Contact> {
    use crate::geometry::ParametricSurface;
    let Curve::BSpline(b) = curve else { return None };
    let helix = b.helix()?;
    let (axis, k, strip) = match surface {
        Surface::Cylinder(c) => (crate::math::Axis::new(c.frame().origin(), c.frame().z()), None, None),
        other => {
            let strip = screw_strip_of(other)?;
            (strip.axis, Some(strip.rise_per_radian()), Some(strip))
        }
    };
    let reach = b.poles().iter().map(|p| (*p - Point::ORIGIN).length()).fold(0.0, f64::max);
    if !helix.same_screw(axis, k.unwrap_or(helix.rise_per_radian), reach) {
        return None;
    }
    let (o, z) = (axis.origin, Vector::from(axis.direction));
    let perp = |v: Vector| v - z * v.dot(z);
    const N: usize = 16;
    let points: Vec<Point> = (0..=N).map(|i| curve.point(first + (last - first) * i as f64 / N as f64)).collect();
    let radii: Vec<f64> = points.iter().map(|&p| perp(p - o).length()).collect();
    let r = radii[0];
    let scale = 1.0 + r + (points[0] - Point::ORIGIN).length();
    let tight = 1e-9 * scale;
    if radii.iter().any(|&x| (x - r).abs() > tight) || !(r > 1e3 * tight) {
        return None;
    }
    let near = on_tol();
    match (k, strip) {
        // (About a cylinder's axis: any curve as far from it all along, a helix or not.)
        (None, _) => {
            let Surface::Cylinder(c) = surface else { return None };
            let gap = (r - c.radius()).abs();
            if gap <= near {
                Some(Contact::On)
            } else if gap > 2.0 * near {
                Some(Contact::At(Vec::new()))
            } else {
                None
            }
        }
        (Some(k), Some(strip)) => {
            if !(k.is_finite() && k != 0.0) {
                return None;
            }
            // One phase all along (the angle about the axis less the turn the height rises):
            // a helix of the screw.
            let e1 = Vector::from(Direction::from_vector(perp(if z.x.abs() < 0.9 { Vector::new(1.0, 0.0, 0.0) } else { Vector::new(0.0, 1.0, 0.0) })));
            let e2 = z.cross(e1);
            let phase = |p: Point| {
                let q = p - o;
                q.dot(e2).atan2(q.dot(e1)) - q.dot(z) / k
            };
            let wrap = |x: f64| x - TAU * (x / TAU).round();
            let phi = phase(points[0]);
            if points.iter().any(|&p| wrap(phase(p) - phi).abs() * r > tight) {
                return None;
            }
            // The strip's segment's points as far from the axis (two at most), and how far
            // round their helices lie from the curve's.
            let (u0, u1, v0, v1) = surface.bounds();
            let (sa, sb) = ((u0 - strip.u0) / (strip.u1 - strip.u0), (u1 - strip.u0) / (strip.u1 - strip.u0));
            let (sa, sb) = (sa.min(sb), sa.max(sb));
            let d = strip.end - strip.start;
            let (p0, q) = (perp(strip.start - o), perp(d));
            let (qq, pq, pp) = (q.dot(q), p0.dot(q), p0.dot(p0));
            if !(qq > 0.0) {
                return None;
            }
            let disc = pq * pq - qq * (pp - r * r);
            let mut on = None;
            if disc >= 0.0 {
                for t in [(-pq - disc.sqrt()) / qq, (-pq + disc.sqrt()) / qq] {
                    if t < sa - 1e-9 || t > sb + 1e-9 {
                        continue;
                    }
                    let x = strip.start + d * t;
                    let gap = wrap(phase(x) - phi).abs() * r;
                    if gap <= near {
                        on = Some(x);
                    } else if gap <= 2.0 * near {
                        return None;
                    }
                }
            }
            // (Near an end of the segment, unsure.)
            if disc.abs() <= 1e-12 * pq * pq {
                return None;
            }
            let Some(x) = on else { return Some(Contact::At(Vec::new())) };
            // The curve's turns from x along their helix, within the strip's.
            let turn_of = |p: Point| (p - x).dot(z) / k;
            let (c0, c1) = (turn_of(points[0]), turn_of(points[N]));
            let (t0, t1) = (strip.turn * (v0 - strip.v0), strip.turn * (v1 - strip.v0));
            let sign = Vector::from(strip.axis.direction).dot(z).signum();
            let (t0, t1) = (sign * t0, sign * t1);
            let margin = near / r;
            (c0.min(c1) >= t0.min(t1) - margin && c0.max(c1) <= t0.max(t1) + margin).then_some(Contact::On)
        }
        _ => None,
    }
}

/// [`surface_contact`] in closed form against a surface of extrusion, for a line along its
/// direction (as far from it all along: on it or clear of it) and for the surface's basis
/// curve moved along the direction (on it); and for a B-spline curve lying across the
/// direction (in a plane square to it, as the outline of a prism along it), by its heights
/// over the surface as where the extrusion of that curve meets it (see
/// [`extrusions_along`]): the same crossings, found the same way, where the curve and the
/// basis cross at a shallow angle, within the tolerance of each other for a stretch.
fn extrusion_contact(curve: &Curve, first: f64, last: f64, surface: &Surface) -> Option<Contact> {
    let Surface::Extrusion(e) = surface else { return None };
    let d = Vector::from(e.direction());
    match curve {
        Curve::Line(line) if Vector::from(line.direction).cross(d).length() <= 1e-12 => {
            Some(if geom::signed_distance(surface, curve.point(first)).abs() <= on_tol() { Contact::On } else { Contact::At(Vec::new()) })
        }
        Curve::BSpline(_) if same_shadow(curve, e.basis(), d) => Some(Contact::On),
        Curve::BSpline(b) if across(b, d) => match heights_along(curve, first, last, surface) {
            Heights::On => Some(Contact::On),
            Heights::Roots(roots) => Some(Contact::At(roots)),
            Heights::Unsure => None,
        },
        _ => None,
    }
}

/// Whether a B-spline curve lies in a plane square to `d` (a unit vector): its poles all as
/// far along it, to rounding.
fn across(b: &crate::geometry::curve::BSplineCurve, d: Vector) -> bool {
    let poles = b.poles();
    let heights = poles.iter().map(|p| (*p - Point::ORIGIN).dot(d));
    let (lo, hi) = heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| (lo.min(h), hi.max(h)));
    let size = poles.iter().map(|p| (*p - Point::ORIGIN).length()).fold(1.0, f64::max);
    hi - lo <= 1e-12 * size
}

/// [`surface_contact`] in closed form for a line against a cylinder or a sphere, where the
/// sampling would find the same: the distance from the axis (centre) along the line is the
/// root of a quadratic, `ρ(t)² = α (t - t*)² + ρ*²`, so the signed distance `ρ - r` is convex
/// along it, least at `t*`. The line crosses the surface where `ρ = r` and touches it at `t*`
/// where `ρ*` is within [`TOL`] of `r`. `None` (the sampling decides) where a sample of the
/// line's would itself lie within that of the surface near a root, where the line touches or
/// dips through it in the first or last stretch between samples, where it would lie along it
/// for a stretch of samples, or where it is about as far inside it as the classifying
/// distance.
fn line_quadric_contact(curve: &Curve, first: f64, last: f64, surface: &Surface) -> Option<Contact> {
    let Curve::Line(line) = curve else { return None };
    let d = Vector::from(line.direction);
    let (centre, axis, r) = match surface {
        Surface::Cylinder(c) => (c.frame().origin(), Some(Vector::from(c.frame().z())), c.radius()),
        Surface::Sphere(s) => (s.frame().origin(), None, s.radius()),
        _ => return None,
    };
    let across = |v: Vector| axis.map_or(v, |z| v - z * v.dot(z));
    let (w, dp) = (across(line.origin - centre), across(d));
    let alpha = dp.dot(dp);
    let g = |t: f64| geom::signed_distance(surface, curve.point(t));
    let (lo, hi) = (first.min(last), first.max(last));
    if !(alpha > 1e-20) {
        // Along a cylinder's axis: as far from it all along.
        return Some(if g(first).abs() <= on_tol() { Contact::On } else { Contact::At(Vec::new()) });
    }
    // The samples the sampling would take.
    let n = 32usize.max(geom::winding_samples(surface));
    let sample = |i: usize| first + (last - first) * i as f64 / n as f64;
    let spacing = (last - first).abs() / n as f64;
    let star = -w.dot(dp) / alpha;
    let rho_star = (w.dot(w) - w.dot(dp) * w.dot(dp) / alpha).max(0.0).sqrt();
    let least = g(star.clamp(lo, hi));
    let (g_lo, g_hi) = (g(lo), g(hi));
    // (Within the classifying distance all along: on it. About as far inside as that
    // distance: left to the sampling, which may step over the dip.)
    let on = g_lo.abs() <= on_tol() && g_hi.abs() <= on_tol();
    if on && least >= -on_tol() {
        return Some(Contact::On);
    }
    if on && least >= -2.0 * on_tol() {
        return None;
    }
    // (Lying within the classifying distance over two samples' spacing: the sampling may
    // find it along the surface.)
    // (Where `ρ` is within it of `r`: `|t - t*|` between these, one stretch about `t*` or one
    // about each crossing.)
    let away = |rho: f64| ((rho * rho - rho_star * rho_star).max(0.0) / alpha).sqrt();
    let (inner_reach, outer_reach) = (if rho_star < r - on_tol() { away(r - on_tol()) } else { 0.0 }, away(r + on_tol()));
    let width = if inner_reach > 0.0 { outer_reach - inner_reach } else { 2.0 * outer_reach };
    if rho_star <= r + on_tol() && width >= 1.9 * spacing {
        return None;
    }
    let within = |t: f64| t >= lo - 1e-12 * (1.0 + t.abs()) && t <= hi + 1e-12 * (1.0 + t.abs());
    let inner = |t: f64| {
        let (a, b) = (sample(1).min(sample(n - 1)), sample(1).max(sample(n - 1)));
        t > a && t < b
    };
    // (A sample within the tolerance of the surface beside a root: the sampling takes it.)
    let sample_on = |t: f64| {
        let k = ((t - first) / (last - first) * n as f64).floor() as i64;
        (k - 1..=k + 2).filter(|&i| i > 0 && i < n as i64).any(|i| g(sample(i as usize)).abs() <= TOL)
    };
    let mut roots: Vec<f64> = [first, last].into_iter().filter(|&t| g(t).abs() <= TOL).collect();
    if (rho_star - r).abs() <= TOL {
        // Touching (or dipping through within the tolerance) at the nearest point.
        if within(star) {
            if !inner(star) || sample_on(star) {
                return None;
            }
            roots.push(star.clamp(lo, hi));
        }
    } else if rho_star < r {
        let half = ((r * r - rho_star * rho_star) / alpha).sqrt();
        let (t0, t1) = (star - half, star + half);
        // (Both in one stretch between samples at either end: the sampling misses the dip.)
        let k = |t: f64| ((t - first) / (last - first) * n as f64).floor() as i64;
        let (k0, k1) = (k(t0), k(t1));
        if k0 == k1 && (k0 <= 0 || k0 >= n as i64 - 1) && (within(t0) || within(t1)) {
            return None;
        }
        for t in [t0, t1] {
            if within(t) {
                if sample_on(t) {
                    return None;
                }
                roots.push(t.clamp(lo, hi));
            }
        }
    }
    roots.sort_by(f64::total_cmp);
    let resolution = 1e-9 * (last - first).abs().max(1e-12);
    roots.dedup_by(|b, a| (*b - *a).abs() <= resolution);
    Some(Contact::At(roots))
}

/// [`surface_contact`] in closed form for a line, a circle or an ellipse against a plane.
fn plane_contact(curve: &Curve, first: f64, last: f64, surface: &Surface) -> Option<Contact> {
    let Surface::Plane(plane) = surface else { return None };
    let g = |t: f64| geom::signed_distance(surface, curve.point(t));
    let normal = geom::plane_normal(plane);
    let (lo, hi) = (first.min(last), first.max(last));
    let mut roots: Vec<f64> = [first, last].into_iter().filter(|&t| g(t).abs() <= TOL).collect();
    let within = |t: f64| t >= lo - 1e-12 * (1.0 + t.abs()) && t <= hi + 1e-12 * (1.0 + t.abs());
    match curve {
        Curve::Line(line) => {
            // Within the tolerance at both ends: all along.
            if g(lo).abs() <= on_tol() && g(hi).abs() <= on_tol() {
                return Some(Contact::On);
            }
            let slope = normal.dot(Vector::from(line.direction));
            if slope.abs() <= 1e-12 {
                return Some(Contact::At(roots));
            }
            let t = first - g(first) / slope;
            if within(t) {
                roots.push(t.clamp(lo, hi));
            }
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            // (A circle's radius both ways; an ellipse's radii along its axes.)
            let (f, rx, ry) = match curve {
                Curve::Circle(c) => (*c.frame(), c.radius(), c.radius()),
                Curve::Ellipse(e) => (*e.frame(), e.major_radius(), e.minor_radius()),
                _ => unreachable!(),
            };
            let (a, b) = (normal.dot(Vector::from(f.x())) * rx, normal.dot(Vector::from(f.y())) * ry);
            let c = (f.origin() - plane.origin()).dot(normal);
            let amplitude = a.hypot(b);
            if amplitude <= 1e-12 * rx.max(1.0) {
                // In a plane parallel to the surface.
                return Some(if c.abs() <= on_tol() { Contact::On } else { Contact::At(roots) });
            }
            // g(t) = c + amplitude cos(t - phase).
            let phase = b.atan2(a);
            // Within the tolerance at its ends and extremes in the range: all along.
            let extremes = [phase, phase + std::f64::consts::PI].map(|t| lo + (t - lo).rem_euclid(std::f64::consts::TAU));
            if [lo, hi].into_iter().chain(extremes.into_iter().filter(|&t| t <= hi)).all(|t| g(t).abs() <= on_tol()) {
                return Some(Contact::On);
            }
            let candidates: Vec<f64> = if c.abs() >= amplitude - TOL {
                // Touching (or missing) at the nearest point.
                let t = if c > 0.0 { phase + std::f64::consts::PI } else { phase };
                if (c.abs() - amplitude).abs() <= TOL { vec![t] } else { Vec::new() }
            } else {
                let spread = (-c / amplitude).clamp(-1.0, 1.0).acos();
                vec![phase + spread, phase - spread]
            };
            let period = std::f64::consts::TAU;
            for t in candidates {
                // Into the edge's range.
                let t = lo + (t - lo).rem_euclid(period);
                if within(t) {
                    roots.push(t.clamp(lo, hi));
                } else if within(t - period) {
                    roots.push((t - period).clamp(lo, hi));
                }
            }
        }
        _ => return None,
    }
    roots.sort_by(f64::total_cmp);
    let resolution = 1e-9 * (last - first).abs().max(1e-12);
    roots.dedup_by(|b, a| (*b - *a).abs() <= resolution);
    Some(Contact::At(roots))
}

/// Of the parameters where a curve meets a surface, those not inside a stretch lying on it:
/// a stretch's ends, found precisely.
fn stretch_ends(curve: &Curve, first: f64, last: f64, surface: &Surface, ts: Vec<f64>) -> Vec<f64> {
    let on = |t: f64| geom::signed_distance(surface, curve.point(t)).abs() <= TOL;
    let lying = |a: f64, b: f64| on(0.5 * (a + b)) && on(a + 0.25 * (b - a)) && on(a + 0.75 * (b - a));
    // The point between `inside` (on the surface) and `outside` where the curve leaves it.
    let leave = |mut inside: f64, mut outside: f64| {
        for _ in 0..60 {
            let mid = 0.5 * (inside + outside);
            if on(mid) {
                inside = mid;
            } else {
                outside = mid;
            }
        }
        inside
    };
    let step = (last - first) / 128.0;
    // A stretch where the curve only grazes the surface within the tolerance (touching it,
    // nearly tangent) is the touching point: on a stretch it lies on, the curve stays far
    // closer than the tolerance.
    let grazes = |a: f64, b: f64| {
        [0.25, 0.75].iter().any(|&s| geom::signed_distance(surface, curve.point(a + s * (b - a))).abs() > 0.01 * TOL)
    };
    let mut out = Vec::new();
    let mut run_start: Option<f64> = None;
    for i in 0..ts.len() {
        let before = i > 0 && lying(ts[i - 1], ts[i]);
        let after = i + 1 < ts.len() && lying(ts[i], ts[i + 1]);
        match (before, after) {
            (true, true) => {}
            (false, true) => run_start = Some(if ts[i] > first { leave(ts[i], (ts[i] - step).max(first)) } else { ts[i] }),
            (true, false) => {
                let end = if ts[i] < last { leave(ts[i], (ts[i] + step).min(last)) } else { ts[i] };
                let start = run_start.take().unwrap_or(end);
                if grazes(start, end) {
                    // The point of the stretch closest to the surface.
                    let closest = (0..=32)
                        .map(|k| start + (end - start) * k as f64 / 32.0)
                        .min_by(|&x, &y| {
                            let d = |t: f64| geom::signed_distance(surface, curve.point(t)).abs();
                            d(x).total_cmp(&d(y))
                        })
                        .unwrap_or(start);
                    out.push(closest);
                } else {
                    out.push(start);
                    out.push(end);
                }
            }
            _ => out.push(ts[i]),
        }
    }
    out
}

/// Where a plane across the direction of a surface of extrusion meets it: the extruded
/// curve projected along the direction onto the plane (exactly, for curves defined by poles
/// or, for a plane square to the direction, planar across it). A plane tilted from square to
/// the direction takes the projection along it, oblique to the plane (not one nearly along
/// the direction, which stretches the curve without bound).
fn plane_across_extrusion(plane: &Surface, extruded: &Face) -> Option<Section> {
    use crate::math::{AffineTransform, AffineTransformable, Matrix3, Transformable};
    let (Surface::Plane(plane), Surface::Extrusion(extrusion)) = (plane, &extruded.surface) else { return None };
    let (n, d) = (Vector::from(plane.normal()), Vector::from(extrusion.direction()));
    let square = n.cross(d).length() <= crate::tolerance::ANGULAR.sqrt();
    let slant = n.dot(d);
    if !square && slant.abs() < 0.05 {
        return None;
    }
    let basis = extrusion.basis();
    let (first, last) = (basis.first_parameter(), basis.last_parameter());
    // (Of the face's own curve, over the range of the one computed with where that is cut
    // down near the face (the same parameters): the section edges are made of it.)
    let basis = match &extruded.output {
        Surface::Extrusion(own) if own.direction() == extrusion.direction() => own.basis(),
        _ => basis,
    };
    let projection = if square {
        AffineTransform::plane_affinity(plane.origin(), plane.normal(), 0.0)
    } else {
        // p -> p - d (n·(p - o)) / (n·d).
        let (dv, nv) = ([d.x, d.y, d.z], [n.x, n.y, n.z]);
        let row = |i: usize| [0, 1, 2].map(|j| if i == j { 1.0 } else { 0.0 } - dv[i] * nv[j] / slant);
        AffineTransform::new(Matrix3::from_rows([row(0), row(1), row(2)]), d * (n.dot(plane.origin() - Point::ORIGIN) / slant))
    };
    let curve = match basis {
        Curve::BSpline(c) => Curve::BSpline(c.affine_transformed(&projection)),
        Curve::Bezier(c) => Curve::Bezier(c.affine_transformed(&projection)),
        _ if !square => return None,
        c => {
            // Planar across the direction: moved onto the plane.
            let height = |t: f64| n.dot(c.point(t) - plane.origin());
            let h = height(first);
            if (0..=16).any(|i| (height(first + (last - first) * i as f64 / 16.0) - h).abs() > TOL) {
                return None;
            }
            c.transformed(&crate::math::Transform::translation(-(n * h)))
        }
    };
    // (A whole circle or ellipse as the closed section it is, which runs on round its seam:
    // as an open one, from its parameter's start to its end, an arc across the seam (a board
    // across an elliptic wall where the ellipse's parameter starts) was found only in part.)
    if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) && (last - first - TAU).abs() <= 1e-12 {
        return Some(Section::Closed(curve, Default::default()));
    }
    // (So a periodic B-spline, the closed profile of a prism: a stretch of it inside both
    // faces across its seam was otherwise cut at the seam and lost. Its knots moved to start
    // at 0, as closed sections run from 0 to their period.)
    if let Curve::BSpline(c) = &curve {
        if c.is_periodic() {
            let mut c = c.clone();
            let k0 = c.knots()[0];
            for i in 0..c.knots().len() {
                let k = c.knots()[i];
                c.set_knot(i, k - k0);
            }
            return Some(Section::Closed(Curve::BSpline(c), Default::default()));
        }
    }
    Some(Section::Open(curve, first, last))
}

/// Where a plane along the direction of a surface of extrusion meets it: lines along the
/// direction through the points of the extruded curve on the plane, the roots of its
/// height above the plane, found between samples and either side of the turns of the
/// height (two roots close together, the curve dipping just through the plane, or one
/// where it touches the plane). `None` unless the plane is along the direction.
fn plane_along_extrusion(fa: &Face, fb: &Face) -> Option<Vec<Section>> {
    let (plane, extrusion, extruded) = match (&fa.surface, &fb.surface) {
        (Surface::Plane(p), Surface::Extrusion(e)) => (p, e, fb),
        (Surface::Extrusion(e), Surface::Plane(p)) => (p, e, fa),
        _ => return None,
    };
    let (n, d) = (Vector::from(plane.normal()), Vector::from(extrusion.direction()));
    if n.dot(d).abs() > crate::tolerance::ANGULAR {
        return None;
    }
    let curve = extrusion.basis();
    let (t0, t1) = swept_range(curve, extruded.u_range);
    if !(t1 > t0) {
        return Some(Vec::new());
    }
    let origin = plane.origin();
    let height = |t: f64| n.dot(curve.point(t) - origin);
    let slope = |t: f64| n.dot(curve.d1(t).1);
    const N: usize = 512;
    let ts: Vec<f64> = (0..=N).map(|i| t0 + (t1 - t0) * i as f64 / N as f64).collect();
    let hs: Vec<f64> = ts.iter().map(|&t| height(t)).collect();
    let ds: Vec<f64> = ts.iter().map(|&t| slope(t)).collect();
    // (The extruded curve in the plane: the surfaces are one there, met along no line.)
    if hs.iter().all(|h| h.abs() <= TOL) {
        return Some(Vec::new());
    }
    let boxes = [&fa.bbox, &fb.bbox];
    Some(height_roots(&height, &slope, &ts, &hs, &ds).into_iter().map(|t| line_across(curve.point(t) - n * height(t), extrusion.direction(), boxes)).collect())
}

/// The range of an extrusion's curve swept over a face's `u` range: a little beyond it, within
/// the curve's own range, unless the curve is periodic (a circle), whose face may lie
/// across its start (a half-circle from −π/2 to π/2): then the face's range as it is, at
/// most a period.
fn swept_range(curve: &Curve, (u0, u1): (f64, f64)) -> (f64, f64) {
    let span = u1 - u0;
    match curve.period() {
        Some(period) if 1.1 * span >= period => (u0, u0 + period),
        Some(_) => (u0 - 0.05 * span, u1 + 0.05 * span),
        None => ((u0 - 0.05 * span).max(curve.first_parameter()), (u1 + 0.05 * span).min(curve.last_parameter())),
    }
}

/// The roots of `height` over the samples `ts` (with its values `hs` and slopes `ds`
/// there): found between samples and either side of the turns of the height (two roots
/// close together, the curve dipping just through the surface, or one where it touches).
fn height_roots(height: &dyn Fn(f64) -> f64, slope: &dyn Fn(f64) -> f64, ts: &[f64], hs: &[f64], ds: &[f64]) -> Vec<f64> {
    let n = ts.len() - 1;
    let span = ts[n] - ts[0];
    let root = |f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64| {
        let flo = f(lo);
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if (f(mid) < 0.0) == (flo < 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo <= 1e-15 * span {
                break;
            }
        }
        0.5 * (lo + hi)
    };
    let mut roots = Vec::new();
    for i in 0..n {
        let (a, b) = (ts[i], ts[i + 1]);
        if hs[i] == 0.0 {
            roots.push(a);
            continue;
        }
        if hs[i] * hs[i + 1] < 0.0 {
            roots.push(root(height, a, b));
        } else if ds[i] * ds[i + 1] < 0.0 && hs[i + 1] != 0.0 {
            // A turn of the height: through the surface and back, or touching it.
            let turn = root(slope, a, b);
            let h = height(turn);
            if h * hs[i] < 0.0 {
                roots.push(root(height, a, turn));
                roots.push(root(height, turn, b));
            } else if h.abs() <= TOL {
                roots.push(turn);
            }
        }
    }
    if hs[n] == 0.0 {
        roots.push(ts[n]);
    }
    roots
}

/// The line through `p` along `d`, over the range of it that the boxes both cover.
fn line_across(p: Point, d: Direction, boxes: [&(Point, Point); 2]) -> Section {
    let line = Line::new(p, d);
    let dv = Vector::from(d);
    let along = |bx: &(Point, Point)| {
        let (lo, hi) = *bx;
        let ts = (0..8).map(|i| {
            let corner = Point::new(if i & 1 == 0 { lo.x } else { hi.x }, if i & 2 == 0 { lo.y } else { hi.y }, if i & 4 == 0 { lo.z } else { hi.z });
            (corner - line.origin).dot(dv)
        });
        ts.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| (a.min(t), b.max(t)))
    };
    let ((lo_a, hi_a), (lo_b, hi_b)) = (along(boxes[0]), along(boxes[1]));
    Section::Open(Curve::Line(line), lo_a.max(lo_b) - 1.0, hi_a.min(hi_b) + 1.0)
}

/// Where a surface of extrusion meets another along the same direction (a surface of
/// extrusion or a cylinder): lines along the direction through the points of the extruded
/// curve on the other surface, the roots of its distance from it. `None` where the
/// surfaces are not along one direction, or run together along a stretch of the curve
/// (left to the general tracing).
fn extrusions_along(fa: &Face, fb: &Face) -> Option<Vec<Section>> {
    let (extrusion, extruded, other) = match (&fa.surface, &fb.surface) {
        (Surface::Extrusion(e), o @ (Surface::Extrusion(_) | Surface::Cylinder(_))) => (e, fa, o),
        (o @ Surface::Cylinder(_), Surface::Extrusion(e)) => (e, fb, o),
        _ => return strips_along(fa, fb),
    };
    along_extrusion(extrusion, extruded.u_range, other, [&fa.bbox, &fb.bbox])
}

/// A B-spline strip straight one way, along one vector everywhere (degree 1 and one span
/// along v, its two rows of poles that vector apart, alike weighted, as a slide sweeps a
/// curve): the extrusion of its first row along the vector, its u the strip's. `None` for
/// other surfaces (and periodic strips).
fn strip_extrusion(surface: &Surface) -> Option<crate::geometry::surface::ExtrusionSurface> {
    use crate::geometry::ParametricSurface;
    let Surface::BSpline(b) = surface else { return None };
    if b.v_degree() != 1 || b.v_knots().len() != 2 || b.v_pole_count() != 2 || b.is_u_periodic() {
        return None;
    }
    let poles = b.poles();
    let by = poles.first()?[1] - poles[0][0];
    let size = poles.iter().flatten().map(|p| (*p - Point::ORIGIN).length()).fold(by.length(), f64::max);
    if !(by.length() > 1e-9 * size) || poles.iter().any(|row| (row[1] - row[0] - by).length() > 1e-12 * size) {
        return None;
    }
    if b.weights().is_some_and(|w| w.iter().any(|row| row[0] != row[1])) {
        return None;
    }
    let row: Vec<Point> = poles.iter().map(|row| row[0]).collect();
    let mut basis = crate::geometry::curve::BSplineCurve::try_new(row, b.u_knots().to_vec(), b.u_multiplicities().to_vec(), b.u_degree()).ok()?;
    if let Some(w) = b.weights() {
        basis = basis.with_weights(w.iter().map(|row| row[0]).collect());
    }
    Some(crate::geometry::surface::ExtrusionSurface::new(Curve::BSpline(basis), Direction::from_vector(by)))
}

/// [`extrusions_along`] for B-spline strips straight along one direction (see
/// [`strip_extrusion`]), against each other or an extrusion or cylinder along it: the lines
/// where their curves cross seen along it, as their extrusions meet.
fn strips_along(fa: &Face, fb: &Face) -> Option<Vec<Section>> {
    if !matches!(fa.surface, Surface::BSpline(_)) && !matches!(fb.surface, Surface::BSpline(_)) {
        return None;
    }
    let view = |s: &Surface| match s {
        Surface::Extrusion(_) | Surface::Cylinder(_) => Some(s.clone()),
        _ => strip_extrusion(s).map(Surface::Extrusion),
    };
    let (a, b) = (view(&fa.surface)?, view(&fb.surface)?);
    let (extrusion, extruded, other) = match (&a, &b) {
        (Surface::Extrusion(e), o @ (Surface::Extrusion(_) | Surface::Cylinder(_))) => (e, fa, o),
        (o @ Surface::Cylinder(_), Surface::Extrusion(e)) => (e, fb, o),
        _ => return None,
    };
    along_extrusion(extrusion, extruded.u_range, other, [&fa.bbox, &fb.bbox])
}

/// [`extrusions_along`] for `extrusion` over `u_range` against `other` along its direction,
/// the faces' boxes `boxes`.
fn along_extrusion(extrusion: &crate::geometry::surface::ExtrusionSurface, u_range: (f64, f64), other: &Surface, boxes: [&(Point, Point); 2]) -> Option<Vec<Section>> {
    let d = Vector::from(extrusion.direction());
    let other_direction = match other {
        Surface::Extrusion(e) => Vector::from(e.direction()),
        Surface::Cylinder(c) => Vector::from(c.frame().z()),
        _ => return None,
    };
    if d.cross(other_direction).length() > crate::tolerance::ANGULAR {
        return None;
    }
    if let Surface::Extrusion(o) = other {
        if same_shadow(extrusion.basis(), o.basis(), d) {
            return Some(Vec::new());
        }
    }
    let curve = extrusion.basis();
    let (t0, t1) = swept_range(curve, u_range);
    if !(t1 > t0) {
        return Some(Vec::new());
    }
    let roots = match heights_along(curve, t0, t1, other) {
        Heights::On => return Some(Vec::new()),
        Heights::Unsure => return None,
        Heights::Roots(roots) => roots,
    };
    let on_other = |p: Point| {
        let uv = geom::uv_of(other, p);
        geom::surface_point(other, uv).distance(p) <= 10.0 * TOL
    };
    Some(roots.into_iter().map(|t| curve.point(t)).filter(|&p| on_other(p)).map(|p| line_across(p, extrusion.direction(), boxes)).collect())
}

/// Where a curve crosses a surface along whose direction it does not run (the basis of an
/// extrusion, or a curve across the direction both run along), from its heights over it.
enum Heights {
    /// Within the tolerance of it all along (or crossing it back and forth, within twice the
    /// classifying distance of it all along).
    On,
    /// Running along it within the tolerance over a stretch, or touching it there: left to
    /// the general search.
    Unsure,
    /// Crossing or touching it at these parameters.
    Roots(Vec<f64>),
}

/// [`Heights`] of `curve` over `[t0, t1]` against `other`, from its signed distances at even
/// steps: the roots between samples and either side of the turns of the height (see
/// [`height_roots`]), where every stretch within the tolerance is a crossing at a shallow
/// angle (see [`shallow_crossings_only`]): found exactly however shallow (bisected on the
/// distance's sign), where the stretch within the tolerance about the crossing, as long as
/// the tolerance over the angle, may be much longer than the samples' spacing.
fn heights_along(curve: &Curve, t0: f64, t1: f64, other: &Surface) -> Heights {
    // (The distance from the other surface, along its normal at the foot point; where the
    // foot is held at the end of the other's extruded curve, not the distance to it.)
    let height = |t: f64| geom::signed_distance(other, curve.point(t));
    let slope = |t: f64| {
        let (p, tangent) = curve.d1(t);
        geom::signed_distance_with_gradient(other, p).map_or(0.0, |(_, g)| g.dot(tangent))
    };
    const N: usize = 256;
    let ts: Vec<f64> = (0..=N).map(|i| t0 + (t1 - t0) * i as f64 / N as f64).collect();
    let hs: Vec<f64> = ts.iter().map(|&t| height(t)).collect();
    // (The same surface over the whole face, as a copy of it: met along no line, as
    // coincident quadrics; met over a stretch only, left to the tracing.)
    if hs.iter().all(|h| h.abs() <= TOL) {
        return Heights::On;
    }
    if !shallow_crossings_only(&hs, curve.period().is_some_and(|period| t1 - t0 >= period)) {
        return Heights::Unsure;
    }
    let ds: Vec<f64> = ts.iter().map(|&t| slope(t)).collect();
    let mut roots = height_roots(&height, &slope, &ts, &hs, &ds);
    // The crossings a hair apart, the curve no farther from the surface between them than
    // points are taken to be on it (the classifying distance), as where a closed curve and
    // the same turned by a millionth cross at angles of that order.
    // (Crossing back and forth all along within twice that distance, the curve and the
    // surface's are one as far as the operations can tell: the faces on either lie within
    // that distance of a surface between them, everywhere. They are taken to lie on one
    // another, as copies do, the slivers between them lost: the operations would take most of
    // each for lying on the other, the pieces cut between the crossings left unmatched.)
    // (Only some stretches so: there the curve lies on the surface, crossing it and back; the
    // two crossings about such a stretch are none, the narrowest first, until none is left.
    // Its points then lie within that distance of the surface wherever they are across it
    // from the rest of the stretch they are now part of, taken as lying on it, not across.)
    let cyclic = curve.period().is_some_and(|period| t1 - t0 >= period);
    let narrow = on_tol();
    let farthest = |roots: &[f64], k: usize| {
        let m = roots.len();
        let (a, b) = (roots[k], if k + 1 < m { roots[k + 1] } else { roots[0] + (t1 - t0) });
        (1..16).map(|i| height(a + (b - a) * i as f64 / 16.0).abs()).fold(0.0, f64::max)
    };
    let stretches = |m: usize| if cyclic && m >= 2 { m } else { m.saturating_sub(1) };
    if roots.len() >= 2 && hs.iter().all(|h| h.abs() <= 2.0 * narrow) && (0..stretches(roots.len())).all(|k| farthest(&roots, k) <= 2.0 * narrow) {
        return Heights::On;
    }
    loop {
        let m = roots.len();
        let Some((k, gap)) = (0..stretches(m)).map(|k| (k, farthest(&roots, k))).min_by(|x, y| x.1.total_cmp(&y.1)) else { break };
        if gap > narrow {
            break;
        }
        if k + 1 < m {
            roots.drain(k..=k + 1);
        } else {
            roots.pop();
            roots.remove(0);
        }
    }
    Heights::Roots(roots)
}

/// Whether each stretch of the heights `hs` (at even steps along a curve) lying within the
/// tolerance of the other surface, over two samples or more, is the curve crossing it at a
/// shallow angle: the heights just before and after the stretch clear of the tolerance on
/// either side, changing sign once within it. (Not a stretch along which the surfaces run
/// together, nor where the curve touches the surface and turns back.) `cyclic` where the
/// samples go once round a closed curve, the last the first again: a stretch may run across
/// its start; else one at an end of the samples is not taken for a crossing.
fn shallow_crossings_only(hs: &[f64], cyclic: bool) -> bool {
    let m = if cyclic { hs.len() - 1 } else { hs.len() };
    let at = |i: usize| hs[i % m];
    let within = |i: usize| at(i).abs() <= TOL;
    // (Round a closed curve, from a sample clear of the tolerance; all within it is no
    // crossing.)
    let begin = if cyclic {
        match (0..m).find(|&i| !within(i)) {
            Some(i) => i,
            None => return false,
        }
    } else {
        0
    };
    let end = begin + m;
    let mut i = begin;
    while i < end {
        if !within(i) {
            i += 1;
            continue;
        }
        let mut j = i;
        while j + 1 < end && within(j + 1) {
            j += 1;
        }
        if j > i {
            if (!cyclic && (i == 0 || j + 1 >= m)) || at(i - 1) * at(j + 1) >= 0.0 {
                return false;
            }
            let changes = (i - 1..=j).filter(|&k| (at(k) < 0.0) != (at(k + 1) < 0.0)).count();
            if changes != 1 {
                return false;
            }
        }
        i = j + 1;
    }
    true
}

/// Whether two B-spline curves are the same seen along `d` (as the bases of one surface of
/// extrusion, a copy of the other's): equal degrees, knots and weights, and poles apart
/// along `d` only (a unit vector, or zero for the same curve), within the meeting tolerance.
fn same_shadow(a: &Curve, b: &Curve, d: Vector) -> bool {
    let (Curve::BSpline(a), Curve::BSpline(b)) = (a, b) else { return false };
    let near = |x: &[f64], y: &[f64]| x.len() == y.len() && x.iter().zip(y).all(|(p, q)| (p - q).abs() <= 1e-12 * (1.0 + p.abs()));
    a.degree() == b.degree()
        && a.multiplicities() == b.multiplicities()
        && near(a.knots(), b.knots())
        && match (a.weights(), b.weights()) {
            (None, None) => true,
            (Some(x), Some(y)) => near(x, y),
            _ => false,
        }
        && a.poles().len() == b.poles().len()
        && a.poles().iter().zip(b.poles()).all(|(&p, &q)| {
            let w = q - p;
            (w - d * w.dot(d)).length() <= on_tol()
        })
}

/// Whether two B-spline curves are one curve run in opposite directions: equal degrees,
/// the knots' spans, multiplicities, weights and poles of one those of the other in reverse
/// (poles within the meeting tolerance).
fn same_reversed(a: &Curve, b: &Curve) -> bool {
    let (Curve::BSpline(a), Curve::BSpline(b)) = (a, b) else { return false };
    let near = |p: f64, q: f64| (p - q).abs() <= 1e-12 * (1.0 + p.abs().max(q.abs()));
    let (ka, kb) = (a.knots(), b.knots());
    let (wa, wb) = (a.weights(), b.weights());
    a.degree() == b.degree()
        && a.multiplicities().iter().eq(b.multiplicities().iter().rev())
        && ka.len() == kb.len()
        && ka.windows(2).zip(kb.windows(2).rev()).all(|(x, y)| near(x[1] - x[0], y[1] - y[0]))
        && match (wa, wb) {
            (None, None) => true,
            (Some(x), Some(y)) => x.len() == y.len() && x.iter().zip(y.iter().rev()).all(|(&p, &q)| near(p, q)),
            _ => false,
        }
        && a.poles().len() == b.poles().len()
        && a.poles().iter().zip(b.poles().iter().rev()).all(|(&p, &q)| p.distance(q) <= on_tol())
}

/// The period of a closed section's curve, which starts at 0: 2π for a circle or ellipse,
/// its knots' span for a periodic B-spline.
fn closed_period(c: &Curve) -> f64 {
    match c {
        Curve::BSpline(b) => b.last_parameter() - b.first_parameter(),
        _ => TAU,
    }
}

/// A curve where two faces' surfaces meet.
enum Section {
    /// A line, restricted to a range covering both faces.
    Open(Curve, f64, f64),
    /// A circle or ellipse (period 2π), or a periodic B-spline (from 0 to its period), with
    /// its samples for projections onto it (found once).
    Closed(Curve, std::sync::OnceLock<Vec<Point>>),
    /// A chain of branches of a cylinder's or cone's intersection with another quadric,
    /// each run forwards or backwards; closed, or open where it leaves the faces' range.
    Chain(Vec<(QuadricCurve, bool)>, bool, ChainSamples),
    /// A curve traced on a parametrized surface (`(u, v)` samples) where another,
    /// elementary surface meets it, closed or not; points in between are interpolated in
    /// `(u, v)` and pulled onto the other surface.
    Sampled(Vec<Point>, bool, Box<Traced>),
}

/// A chain's points at even steps of its parameter, 256 a branch, found once (slow to find)
/// for [`Section::project`].
type ChainSamples = std::sync::OnceLock<Vec<Point>>;

/// A traced curve: its samples in the base surface's parameters, and the two surfaces.
struct Traced {
    uv: Vec<(f64, f64)>,
    /// The periods of the base's `u` and `v`, if the curve may cross their seams.
    u_period: Option<f64>,
    v_period: Option<f64>,
    /// The other surface's parameters at the samples, where known (marched along both).
    st: Option<Vec<(f64, f64)>>,
    base: Surface,
    other: Surface,
    /// The point last found by [`Section::point`] and its parameter's bits (asked for again
    /// as often as not: the point a projection onto the curve ends at).
    last: std::sync::Mutex<Option<(u64, Point)>>,
}

impl Traced {
    /// The point of the curve near `(u, v)` on the base surface.
    fn point(&self, uv: (f64, f64)) -> Point {
        use crate::geometry::ParametricSurface;
        let (u, v) = self.uv_at(uv);
        self.base.point(u, v)
    }

    /// The base's parameters of the curve near `(u, v)`: Newton steps in `(u, v)` on the
    /// other surface's signed distance, along its gradient.
    fn uv_at(&self, (mut u, mut v): (f64, f64)) -> (f64, f64) {
        use crate::geometry::ParametricSurface;
        if geom::freeform(&self.other) {
            if let Some(found) = self.on_both((u, v)) {
                return found;
            }
            // The gradient in closed form: the other surface's normal at the foot point
            // along the base's derivatives (one inversion per step).
            let mut last = None;
            for _ in 0..12 {
                let (p, du, dv) = self.base.d1(u, v);
                let (value, foot) = geom::signed_distance_from(&self.other, p, last);
                last = foot;
                if value.abs() <= 1e-12 {
                    break;
                }
                // (The normal at the foot just found: the gradient of that distance.)
                let n = match &last {
                    Some(foot) => foot.normal(),
                    None => geom::normal_at_point(&self.other, p),
                };
                let (fu, fv) = (n.dot(du), n.dot(dv));
                let norm = fu * fu + fv * fv;
                if norm <= 1e-300 {
                    break;
                }
                u -= value * fu / norm;
                v -= value * fv / norm;
            }
            return (u, v);
        }
        if geom::closed_form_gradient(&self.other) {
            // Analytic: the gradient in closed form too.
            for _ in 0..12 {
                let (p, du, dv) = self.base.d1(u, v);
                let Some((value, gradient)) = geom::signed_distance_with_gradient(&self.other, p) else { break };
                if value.abs() <= 1e-12 {
                    break;
                }
                let (fu, fv) = (gradient.dot(du), gradient.dot(dv));
                let norm = fu * fu + fv * fv;
                if norm <= 1e-300 {
                    break;
                }
                u -= value * fu / norm;
                v -= value * fv / norm;
            }
            return (u, v);
        }
        let last_foot = std::cell::Cell::new(None);
        let f = |u: f64, v: f64| {
            let (d, foot) = geom::signed_distance_from(&self.other, self.base.point(u, v), last_foot.get());
            last_foot.set(foot);
            d
        };
        for _ in 0..12 {
            let value = f(u, v);
            if value.abs() <= 1e-12 {
                break;
            }
            let h = 1e-7;
            let (fu, fv) = ((f(u + h, v) - f(u - h, v)) / (2.0 * h), (f(u, v + h) - f(u, v - h)) / (2.0 * h));
            let norm = fu * fu + fv * fv;
            if norm <= 1e-300 {
                break;
            }
            u -= value * fu / norm;
            v -= value * fv / norm;
        }
        (u, v)
    }

    /// [`Self::uv_at`] on a free-form other surface by Newton steps on the point both
    /// surfaces share, `base(u, v) = other(s, t)` (each step moving `(u, v)` the least,
    /// `(s, t)` taking up the rest), from the other's foot of the start; `None` where they
    /// do not converge.
    fn on_both(&self, (u, v): (f64, f64)) -> Option<(f64, f64)> {
        use crate::geometry::ParametricSurface;
        let foot = geom::foot_on(&self.other, self.base.point(u, v));
        self.on_both_from((u, v), (foot.u, foot.v))
    }

    /// Whether the surfaces are within the tolerance of each other all along the straight way
    /// from `a` to `b`, found at four points of it.
    fn along_both(&self, a: Point, b: Point) -> bool {
        (1..=4).all(|k| {
            let q = a + (b - a) * (k as f64 / 4.0);
            let foot = geom::surface_point(&self.base, geom::uv_of(&self.base, q));
            geom::signed_distance(&self.other, foot).abs() <= on_tol()
        })
    }

    /// How far `p`, the curve's point at parameter `t`, is off either surface: from its
    /// parameters there, where it was marched (sought afresh, the foot may be found on
    /// another winding of a coil).
    fn off_at(&self, t: f64, p: Point) -> f64 {
        let n = self.uv.len();
        let (i, f) = ((t.floor() as usize) % n, t - t.floor());
        let off = |surface: &Surface, values: Option<&[(f64, f64)]>| {
            let afresh = geom::signed_distance(surface, p).abs();
            match values {
                Some(values) if afresh > on_tol() => {
                    let from = values[if f < 0.5 { i } else { (i + 1) % n }];
                    afresh.min(crate::geometry::extrema::newton_foot_to_the_last(p, surface, from).point.distance(p))
                }
                _ => afresh,
            }
        };
        off(&self.base, Some(&self.uv)).max(off(&self.other, self.st.as_deref()))
    }

    /// Whether the curve at parameter `t` (by its samples, as [`Section::point`]) was
    /// followed past either surface's bounds (where it was marched).
    fn beyond_bounds(&self, t: f64) -> bool {
        use crate::geometry::ParametricSurface;
        let Some(st) = &self.st else { return false };
        let n = st.len();
        let (i, f) = ((t.floor() as usize) % n, t - t.floor());
        let at = |values: &[(f64, f64)]| {
            let (c, d) = (values[i], values[(i + 1) % n]);
            (c.0 + (d.0 - c.0) * f, c.1 + (d.1 - c.1) * f)
        };
        let past = |x: f64, lo: f64, hi: f64, periodic: bool| {
            let hair = 1e-7 * (hi - lo).abs().min(1e100).max(1.0);
            !periodic && (x < lo - hair || x > hi + hair)
        };
        let off = |surface: &Surface, (x, y): (f64, f64)| {
            let (x0, x1, y0, y1) = surface.bounds();
            past(x, x0, x1, surface.is_u_periodic()) || past(y, y0, y1, surface.is_v_periodic())
        };
        let (uv, st) = (at(&self.uv), at(st));
        if !(off(&self.base, uv) || off(&self.other, st)) {
            return false;
        }
        // (Between samples past the same bound, the curve may come back inside: a section
        // leaving a face's edge and meeting it again, its samples, only at its ends, each a
        // hair past it. Where the point found on both surfaces from there is not.)
        match self.on_both_with(uv, st) {
            Some((uv, st)) => off(&self.base, uv) || off(&self.other, st),
            None => true,
        }
    }

    /// The other surface's point and derivatives at `(s, t)`; beyond its bounds carried on
    /// across its edge in its tangent plane (square to the edge): where its distance, from
    /// the nearest point of the edge along the normal there, is 0.
    fn other_extended(&self, s: f64, t: f64) -> (Point, Vector, Vector) {
        use crate::geometry::ParametricSurface;
        let (s0, s1, t0, t1) = self.other.bounds();
        let (sc, tc) = (if self.other.is_u_periodic() { s } else { s.clamp(s0, s1) }, if self.other.is_v_periodic() { t } else { t.clamp(t0, t1) });
        let (q, qs, qt) = self.other.d1(sc, tc);
        let (ds, dt) = (s - sc, t - tc);
        if ds == 0.0 && dt == 0.0 {
            return (q, qs, qt);
        }
        let across = |a: Vector, b: Vector| {
            let bb = b.dot(b);
            if bb > 0.0 { a - b * (a.dot(b) / bb) } else { a }
        };
        let (es, et) = (if ds != 0.0 { across(qs, qt) } else { qs }, if dt != 0.0 { across(qt, qs) } else { qt });
        (q + es * ds + et * dt, es, et)
    }

    /// The base's parameters of the curve's point in the plane through `origin` square to
    /// `dir`, by Newton steps on both surfaces from `(u, v)` and `(s, t)` (as the curve was
    /// marched); `None` where they do not converge.
    fn across_chord(&self, (u, v): (f64, f64), (s, t): (f64, f64), origin: Point, dir: Vector) -> Option<(f64, f64)> {
        use crate::geometry::ParametricSurface;
        let residual = |x: [f64; 4]| {
            let (p, pu, pv) = self.base.d1(x[0], x[1]);
            let (q, qs, qt) = self.other_extended(x[2], x[3]);
            (p - q, (p - origin).dot(dir), p, [pu, pv, qs, qt])
        };
        let mut x = [u, v, s, t];
        let (mut f, mut g, mut p, mut d) = residual(x);
        for _ in 0..30 {
            let scale = 1e-12 * (1.0 + (p - Point::ORIGIN).length());
            if f.length() <= scale && g.abs() <= scale {
                return Some((x[0], x[1]));
            }
            let [pu, pv, qs, qt] = d;
            let m = [
                [pu.x, pv.x, -qs.x, -qt.x],
                [pu.y, pv.y, -qs.y, -qt.y],
                [pu.z, pv.z, -qs.z, -qt.z],
                [pu.dot(dir), pv.dot(dir), 0.0, 0.0],
            ];
            let step = super::march::solve4(m, [-f.x, -f.y, -f.z, -g])?;
            // (The step shortened until it comes nearer: from a guess off the curve, where the
            // surfaces' parameters bend, a whole step may lead far away.)
            let size = (f.length_squared() + g * g).sqrt();
            let mut k = 1.0;
            loop {
                let y = [x[0] + k * step[0], x[1] + k * step[1], x[2] + k * step[2], x[3] + k * step[3]];
                if !y.iter().all(|v| v.is_finite()) {
                    return None;
                }
                let (f2, g2, p2, d2) = residual(y);
                if (f2.length_squared() + g2 * g2).sqrt() < size || k < 1e-3 {
                    (x, f, g, p, d) = (y, f2, g2, p2, d2);
                    break;
                }
                k *= 0.5;
            }
        }
        None
    }

    /// [`Self::on_both`] from `(s, t)` on the other surface.
    fn on_both_from(&self, uv: (f64, f64), st: (f64, f64)) -> Option<(f64, f64)> {
        self.on_both_with(uv, st).map(|(uv, _)| uv)
    }

    /// [`Self::on_both_from`], with the other surface's parameters there too.
    fn on_both_with(&self, (mut u, mut v): (f64, f64), (mut s, mut t): (f64, f64)) -> Option<((f64, f64), (f64, f64))> {
        use crate::geometry::ParametricSurface;
        let (bu0, bu1, bv0, bv1) = self.base.bounds();
        // (u, v) weighed against (s, t): steps of the other's parameters a million times
        // cheaper.
        const FREE: f64 = 1e6;
        for _ in 0..20 {
            let (p, pu, pv) = self.base.d1(u, v);
            let (q, qs, qt) = self.other_extended(s, t);
            let f = p - q;
            if f.length() <= 1e-12 * (1.0 + (p - Point::ORIGIN).length()) {
                return Some(((u, v), (s, t)));
            }
            // J = [pu pv -qs -qt], the step -W J^T (J W J^T)^-1 f with W = diag(1, 1, FREE, FREE).
            let m = |a: Vector, b: Vector| a.x * b.x + a.y * b.y + a.z * b.z;
            let col = [pu, pv, qs * -1.0, qt * -1.0];
            let w = [1.0, 1.0, FREE, FREE];
            let mut mm = [[0.0; 3]; 3];
            for k in 0..4 {
                let c = [col[k].x, col[k].y, col[k].z];
                for r in 0..3 {
                    for cc in 0..3 {
                        mm[r][cc] += w[k] * c[r] * c[cc];
                    }
                }
            }
            let det = mm[0][0] * (mm[1][1] * mm[2][2] - mm[1][2] * mm[2][1]) - mm[0][1] * (mm[1][0] * mm[2][2] - mm[1][2] * mm[2][0]) + mm[0][2] * (mm[1][0] * mm[2][1] - mm[1][1] * mm[2][0]);
            let scale = mm[0][0].abs().max(mm[1][1].abs()).max(mm[2][2].abs());
            if !(det.abs() > 1e-24 * scale * scale * scale) {
                return None;
            }
            // y = M^-1 f by Cramer's rule.
            let fv = [f.x, f.y, f.z];
            let solve = |k: usize| {
                let mut a = mm;
                for r in 0..3 {
                    a[r][k] = fv[r];
                }
                (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])) / det
            };
            let y = Vector::new(solve(0), solve(1), solve(2));
            let step: Vec<f64> = (0..4).map(|k| -w[k] * m(col[k], y)).collect();
            (u, v, s, t) = (u + step[0], v + step[1], s + step[2], t + step[3]);
            if !(u.is_finite() && v.is_finite() && s.is_finite() && t.is_finite()) {
                return None;
            }
            // (Not off the base, where it is extrapolated; but a little, where the section was
            // marched, which follows them a little past its bounds.)
            let past = if self.st.is_some() { 0.05 } else { 0.0 };
            let off = |x: f64, lo: f64, hi: f64, periodic: bool| !periodic && (x < lo - past * (hi - lo) || x > hi + past * (hi - lo));
            if off(u, bu0, bu1, self.base.is_u_periodic()) || off(v, bv0, bv1, self.base.is_v_periodic()) {
                return None;
            }
        }
        None
    }

    /// The parameters a fraction `s` of the way from `a` to `b` (the short way round a
    /// periodic base's seam).
    fn between(&self, a: (f64, f64), b: (f64, f64), s: f64) -> (f64, f64) {
        let across = |d: f64, period: Option<f64>| match period {
            Some(period) => (d + 0.5 * period).rem_euclid(period) - 0.5 * period,
            None => d,
        };
        (a.0 + across(b.0 - a.0, self.u_period) * s, a.1 + across(b.1 - a.1, self.v_period) * s)
    }

    /// The samples in `uv` with more between them where the curve strays from the chords
    /// between them by more than a hundredth of their length and than `floor` (the
    /// tracing's grid may be coarse for the curve).
    fn densified(&self, closed: bool, floor: f64) -> Vec<(f64, f64)> {
        self.densified_to(closed, floor, 1e-2, 6)
    }

    /// [`Self::densified`], where the curve strays by more than `fraction` of the chords,
    /// halving them at most `depth_limit` times.
    fn densified_to(&self, closed: bool, floor: f64, fraction: f64, depth_limit: usize) -> Vec<(f64, f64)> {
        use crate::geometry::ParametricSurface;
        let at = |(u, v): (f64, f64)| self.base.point(u, v);
        fn split(traced: &Traced, at: &dyn Fn((f64, f64)) -> Point, a: (f64, f64), b: (f64, f64), depth: usize, floor: f64, fraction: f64, depth_limit: usize, out: &mut Vec<(f64, f64)>) {
            let (pa, pb) = (at(a), at(b));
            let m = traced.uv_at(traced.between(a, b, 0.5));
            let pm = at(m);
            let chord = pa.distance(pb);
            if depth < depth_limit && pm.distance(pa + (pb - pa) * 0.5) > (fraction * chord).max(floor) + on_tol() && pm.distance(pa) < chord && pm.distance(pb) < chord {
                split(traced, at, a, m, depth + 1, floor, fraction, depth_limit, out);
                out.push(m);
                split(traced, at, m, b, depth + 1, floor, fraction, depth_limit, out);
            }
        }
        let n = self.uv.len();
        let segments = if closed { n } else { n - 1 };
        let mut out = Vec::with_capacity(n);
        for k in 0..segments {
            out.push(self.uv[k]);
            split(self, &at, self.uv[k], self.uv[(k + 1) % n], 0, floor, fraction, depth_limit, &mut out);
        }
        if !closed {
            out.push(self.uv[n - 1]);
        }
        out
    }
}


impl Section {
    fn range(&self) -> (f64, f64) {
        match self {
            Section::Open(_, a, b) => (*a, *b),
            Section::Closed(c, _) => (0.0, closed_period(c)),
            Section::Chain(branches, ..) => (0.0, branches.len() as f64),
            Section::Sampled(points, closed, _) => (0.0, if *closed { points.len() } else { points.len() - 1 } as f64),
        }
    }

    fn closed(&self) -> bool {
        match self {
            Section::Open(..) => false,
            Section::Closed(..) => true,
            Section::Chain(_, closed, _) => *closed,
            Section::Sampled(_, closed, _) => *closed,
        }
    }

    fn point(&self, t: f64) -> Point {
        match self {
            Section::Open(c, ..) | Section::Closed(c, _) => c.point(t),
            Section::Chain(branches, closed, _) => {
                let n = branches.len();
                let t = if *closed { t.rem_euclid(n as f64) } else { t.clamp(0.0, n as f64) };
                let k = (t.floor() as usize).min(n - 1);
                let (branch, reversed) = &branches[k];
                let s = t - k as f64;
                let s = if *reversed { 1.0 - s } else { s };
                let (a, b) = branch.domain();
                let full = b - a >= TAU - 1e-12;
                // Away from full circles the branch ends are square-root singular: spacing
                // the angle like a cosine keeps points evenly spread along the curve.
                let angle = if full { a + s * (b - a) } else { a + (b - a) * 0.5 * (1.0 - (PI * s).cos()) };
                branch.point_clamped(angle)
            }
            Section::Sampled(points, closed, traced) => {
                let last = || traced.last.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
                if let Some((bits, p)) = *last() {
                    if bits == t.to_bits() {
                        return p;
                    }
                }
                let n = points.len();
                let (_, len) = self.range();
                let t = if *closed { t.rem_euclid(len) } else { t.clamp(0.0, len) };
                let i = (t.floor() as usize).min(if *closed { n - 1 } else { n - 2 });
                let s = t - i as f64;
                let (a, b) = (traced.uv[i], traced.uv[(i + 1) % n]);
                // Across the seam of a periodic base, interpolate the short way round.
                let across = |d: f64, period: Option<f64>| match period {
                    Some(period) => (d + 0.5 * period).rem_euclid(period) - 0.5 * period,
                    None => d,
                };
                let (du, dv) = (across(b.0 - a.0, traced.u_period), across(b.1 - a.1, traced.v_period));
                let uv = (a.0 + du * s, a.1 + dv * s);
                // (Where the curve was marched along both surfaces, as it was marched: on both,
                // in the plane square to the chord between the samples through the point
                // interpolated, from the parameters on both interpolated likewise. Elsewhere,
                // or where that does not converge, from the other's foot point.)
                let across_chord = || {
                    use crate::geometry::ParametricSurface;
                    let st = traced.st.as_ref()?;
                    let (c, d) = (st[i], st[(i + 1) % n]);
                    let (ds, dt) = (across(d.0 - c.0, traced.other.u_period()), across(d.1 - c.1, traced.other.v_period()));
                    let (pa, pb) = (points[i], points[(i + 1) % n]);
                    let chord = pb - pa;
                    if !(chord.length() > 0.0) {
                        return None;
                    }
                    let dir = chord * (1.0 / chord.length());
                    // (Not on another branch crossing the plane.)
                    let (u, v) = traced.across_chord(uv, (c.0 + ds * s, c.1 + dt * s), pa + chord * s, dir)?;
                    // (The curve strays from its chords by far less: the samples are spaced
                    // for that.)
                    (traced.base.point(u, v).distance(pa + chord * s) <= 0.25 * chord.length()).then_some((u, v))
                };
                let found = if traced.st.is_some() { across_chord().or_else(|| traced.on_both(uv)) } else { None };
                let p = match found {
                    Some((u, v)) => {
                        use crate::geometry::ParametricSurface;
                        traced.base.point(u, v)
                    }
                    None => traced.point(uv),
                };
                *last() = Some((t.to_bits(), p));
                p
            }
        }
    }

    /// A chain's samples ([`ChainSamples`]), found now (where it is cheaper: on a thread of
    /// their own, the same points as found when first needed).
    fn sample_chain(&self) {
        self.chain_projection_samples();
    }

    /// A chain's samples ([`ChainSamples`]), found when first needed; `None` for other sections.
    fn chain_projection_samples(&self) -> Option<&[Point]> {
        let Section::Chain(branches, _, samples) = self else { return None };
        let n = branches.len() * 256;
        let step = self.range().1 / n as f64;
        Some(samples.get_or_init(|| (0..n).map(|i| self.point(step * i as f64)).collect()))
    }

    /// The stretches of an open traced section within `radius` of the corner `p` (see
    /// [`Graph::crossings_at_shared_edges`]), by their parameters, and the
    /// steps of its tracing passing the corner by (cutting it, from the one arm to the other).
    fn stretches_at_corner(&self, p: Point, radius: f64) -> Vec<(f64, f64)> {
        let Section::Sampled(points, false, traced) = self else { return Vec::new() };
        let distance = |t: f64| self.point(t).distance(p);
        // (Samples, and more between those a stretch between which may pass within it.)
        const PARTS: usize = 16;
        let mut samples: Vec<(f64, bool)> = Vec::new();
        for (i, w) in points.windows(2).enumerate() {
            let near = segment_gap(w[0], w[1], p).0 <= 2.0 * radius;
            for k in 0..if near { PARTS } else { 1 } {
                let t = i as f64 + k as f64 / PARTS as f64;
                samples.push((t, near && distance(t) <= radius));
            }
        }
        let end = (points.len() - 1) as f64;
        samples.push((end, distance(end) <= radius));
        let edge = |mut inside: f64, mut outside: f64| {
            for _ in 0..50 {
                let m = 0.5 * (inside + outside);
                if distance(m) <= radius { inside = m } else { outside = m }
            }
            inside
        };
        let mut out = Vec::new();
        let mut from: Option<f64> = None;
        for (i, &(t, within)) in samples.iter().enumerate() {
            if within && from.is_none() {
                from = Some(if i == 0 { t } else { edge(t, samples[i - 1].0) });
            }
            if let (false, Some(start)) = (within, from) {
                out.push((start, edge(samples[i - 1].0, t)));
                from = None;
            }
        }
        if let Some(start) = from {
            out.push((start, end));
        }
        // (A step passing it by: from one sample to the corner, and on from there to the next,
        // the surfaces are within the tolerance of each other all the way, each way shorter
        // than the step.)
        let on_both = |a: Point, b: Point| traced.along_both(a, b);
        for (i, w) in points.windows(2).enumerate() {
            let step = w[0].distance(w[1]);
            let (t0, t1) = (i as f64, i as f64 + 1.0);
            if w[0].distance(p) < step && w[1].distance(p) < step && !out.iter().any(|s| s.0 <= t1 && t0 <= s.1) && on_both(w[0], p) && on_both(w[1], p) {
                out.push((t0, t1));
            }
        }
        out
    }

    /// The end of an open traced section given up short of the corner `p` it runs to (see
    /// [`Self::stretches_at_corner`]), the surfaces all but tangent there: nearer to it than
    /// half its length, and straight on from it to the corner the surfaces within the tolerance
    /// of each other.
    fn end_short_of(&self, p: Point) -> Option<f64> {
        let Section::Sampled(points, false, traced) = self else { return None };
        let length: f64 = points.windows(2).map(|w| w[0].distance(w[1])).sum();
        let (first, last) = (points[0], points[points.len() - 1]);
        let (t, end) = if first.distance(p) < last.distance(p) { (0.0, first) } else { ((points.len() - 1) as f64, last) };
        (end.distance(p) <= 0.5 * length && traced.along_both(end, p)).then_some(t)
    }

    /// The parameter of the point closest to `p`, and the distance.
    fn project(&self, p: Point) -> (f64, f64) {
        match self {
            Section::Open(c, a, b) => geom::project(c, *a, *b, p),
            // (A circle's and an ellipse's projections are in closed form.)
            Section::Closed(c @ (Curve::Circle(_) | Curve::Ellipse(_)), _) => geom::project(c, 0.0, TAU, p),
            Section::Closed(c, samples) => {
                let period = closed_period(c);
                geom::project_among(c, 0.0, period, Some(samples.get_or_init(|| geom::projection_samples(c, 0.0, period))), p)
            }
            Section::Sampled(points, closed, _) => {
                // The nearest stretch of the polyline, then the curve near it.
                let n = points.len();
                let segments = if *closed { n } else { n - 1 };
                let mut best = (0.0, f64::INFINITY);
                for i in 0..segments {
                    let (d, s) = segment_gap(points[i], points[(i + 1) % n], p);
                    if d < best.1 {
                        best = (i as f64 + s, d);
                    }
                }
                self.project_near(p, best.0)
            }
            Section::Chain(..) => {
                let len = self.range().1;
                let n = (len as usize) * 256;
                let points = self.chain_projection_samples().expect("a chain");
                let mut best = (0.0, f64::INFINITY);
                for (i, q) in points.iter().enumerate() {
                    let t = len * i as f64 / n as f64;
                    let d = q.distance(p);
                    if d < best.1 {
                        best = (t, d);
                    }
                }
                let step = len / n as f64;
                let t = golden_minimum(&|t| self.point(t).distance(p), best.0 - step, best.0 + step, 80);
                let t = if self.closed() { t.rem_euclid(len) } else { t.clamp(0.0, len) };
                let d = self.point(t).distance(p);
                if d < best.1 { (t, d) } else { best }
            }
        }
    }

    /// Where the surfaces of a traced section touch at `p` and cross there: how far off `p` the
    /// section may be, only roughly known there; `None` elsewhere, and where it passes farther off.
    fn rough_at(&self, p: Point) -> Option<f64> {
        let Section::Sampled(points, closed, traced) = self else { return None };
        if [&traced.base, &traced.other].iter().any(|s| geom::signed_distance(s, p).abs() > on_tol()) {
            return None;
        }
        let n = points.len();
        let segments = if *closed { n } else { n - 1 };
        let gaps: Vec<(f64, f64)> = (0..segments).map(|i| segment_gap(points[i], points[(i + 1) % n], p)).collect();
        let i = (0..segments).min_by(|&i, &j| gaps[i].0.total_cmp(&gaps[j].0))?;
        let ((d, s), length) = (gaps[i], points[i].distance(points[(i + 1) % n]));
        // (As far as the curve may bend away from its samples there, [`bend_room`]: running
        // straight on past the point, it passes beside it. Past an open section's end the
        // tracing may have stopped short of it.)
        let past_end = !*closed && ((i == 0 && s <= 0.0) || (i + 1 == segments && s >= 1.0));
        let room = if past_end { f64::INFINITY } else { bend_room(points, i, *closed) };
        let rough = (2.0 * length).min(room) + on_tol();
        // (Found on both surfaces the curve may be farther off than its samples' line.)
        (d <= rough && touching_across(&traced.base, &traced.other, p)).then(|| rough.max(self.project(p).1 + on_tol()))
    }

    /// The parameter of the point of a line or circle section closest to `p` by Newton steps
    /// from `seed` (others: the closest overall), and the distance.
    fn project_seeded(&self, p: Point, seed: f64) -> (f64, f64) {
        let (curve, lo, hi, periodic) = match self {
            Section::Open(c, a, b) => (c, a.min(*b), a.max(*b), false),
            Section::Closed(c, _) => (c, 0.0, closed_period(c), true),
            _ => return self.project(p),
        };
        // (A whole circle's distance has one minimum: found in closed form.)
        if periodic && matches!(curve, Curve::Circle(_)) {
            if let Some(found) = geom::conic_foot(curve, lo, hi, p) {
                return found;
            }
        }
        let mut t = seed;
        for _ in 0..12 {
            let (c, d1, d2) = curve.d2(t);
            let f = (c - p).dot(d1);
            let df = d1.dot(d1) + (c - p).dot(d2);
            if df.abs() <= 1e-300 {
                break;
            }
            let next = t - f / df;
            let next = if periodic { next } else { next.clamp(lo, hi) };
            let done = (next - t).abs() <= 1e-15 * (1.0 + t.abs());
            t = next;
            if done {
                break;
            }
        }
        if periodic {
            t = lo + (t - lo).rem_euclid(hi - lo);
        }
        (t, curve.point(t).distance(p))
    }

    /// The parameter of the point closest to `p` within one unit of `t`, and the distance.
    fn project_near(&self, p: Point, t: f64) -> (f64, f64) {
        let len = self.range().1;
        let (lo, hi) = if self.closed() { (t - 1.0, t + 1.0) } else { ((t - 1.0).max(0.0), (t + 1.0).min(len)) };
        // Newton along the curve: move by the gap's component along the tangent (no further
        // where the curve's points cannot be found).
        if t.is_nan() {
            return (lo, f64::INFINITY);
        }
        let mut t = t.clamp(lo, hi);
        let h = 1e-4;
        for _ in 0..12 {
            let q = self.point(t);
            let tangent = (self.point((t + h).min(hi)) - self.point((t - h).max(lo))) * (1.0 / (((t + h).min(hi) - (t - h).max(lo)).max(1e-300)));
            let step = (p - q).dot(tangent) / tangent.length_squared().max(1e-300);
            if !step.is_finite() {
                break;
            }
            let next = (t + step).clamp(lo, hi);
            if (next - t).abs() <= 1e-12 {
                t = next;
                break;
            }
            t = next;
        }
        let t = if self.closed() { t.rem_euclid(len) } else { t };
        (t, self.point(t).distance(p))
    }

    /// The edge geometry from `t0` to `t1` (wrapped past `t0` for closed curves), between
    /// the given end points.
    /// For a marched section, the parameter a fraction of the way along it from `t0` to
    /// `t1` (by the lengths between its samples).
    fn even_parameters(&self, t0: f64, t1: f64) -> Option<impl Fn(f64) -> f64> {
        let Section::Sampled(points, _, traced) = self else { return None };
        traced.st.as_ref()?;
        let n = points.len();
        let at = |t: f64| self.point(t);
        // The breaks: the ends and the samples between them, with the lengths to each.
        let mut ts = vec![t0];
        let mut k = t0.floor() + 1.0;
        while k < t1 {
            ts.push(k);
            k += 1.0;
        }
        ts.push(t1);
        let ps: Vec<Point> = ts.iter().map(|&t| if t.fract() == 0.0 { points[(t as usize) % n] } else { at(t) }).collect();
        let mut lengths = vec![0.0];
        for w in ps.windows(2) {
            lengths.push(lengths.last().expect("a length") + w[0].distance(w[1]));
        }
        let total = *lengths.last().expect("a length");
        if !(total > 0.0) {
            return None;
        }
        Some(move |f: f64| {
            let target = f * total;
            let i = lengths.partition_point(|&l| l < target).clamp(1, lengths.len() - 1);
            let (l0, l1) = (lengths[i - 1], lengths[i]);
            let w = if l1 > l0 { (target - l0) / (l1 - l0) } else { 0.0 };
            ts[i - 1] + (ts[i] - ts[i - 1]) * w
        })
    }

    /// `points` (a traced section's samples, at `params`) with more of the section's points
    /// between them about the samples at `turns`, where they turn sharply: 32 to each
    /// interval next to such a turn, 8 to the next on either side and 2 to the one after
    /// (other than the first and the last).
    /// Where two surfaces touch, their section can turn there within a sample (from one of
    /// the branches crossing there to the other, or back at the tip of a hairpin): fitted
    /// smoothly through the samples it overshoots the turn or cuts it short, and where it
    /// ran along a face's edge (two faces a hundred-millionth apart, all but coinciding)
    /// leaves the face, its pcurve crossing the face's boundary.
    fn densified_at_turns(&self, points: &[Point], params: &[f64], turns: &[usize], spacing: f64) -> (Vec<Point>, Vec<f64>) {
        let last = points.len() - 1;
        // Each interval's share: the most any turn near it asks for.
        let mut shares = vec![1usize; last];
        for &i in turns {
            for (reach, share) in [(1usize, 32usize), (2, 8), (3, 2)] {
                for interval in [i.checked_sub(reach), (i + reach - 1 < last).then_some(i + reach - 1)].into_iter().flatten() {
                    shares[interval] = shares[interval].max(share);
                }
            }
        }
        let (mut out, mut out_params) = (vec![points[0]], vec![params[0]]);
        for (k, &share) in shares.iter().enumerate() {
            // (Nor about the end vertices, see `sharp_turns`.)
            let share = if k == 0 || k + 1 == last { 1 } else { share };
            for j in 1..share {
                let t = params[k] + (params[k + 1] - params[k]) * j as f64 / share as f64;
                let p = self.point(t);
                // (Only points advancing along the interval, apart from those before.)
                let way = points[k + 1] - points[k];
                if (p - *out.last().expect("a point")).dot(way) > 0.0 && out.last().expect("a point").distance(p) > spacing && p.distance(points[k + 1]) > spacing {
                    out.push(p);
                    out_params.push(t);
                }
            }
            out.push(points[k + 1]);
            out_params.push(params[k + 1]);
        }
        (out, out_params)
    }

    fn edge_curve(&self, t0: f64, t1: f64, a: Point, b: Point) -> (Curve, f64, f64) {
        match self {
            Section::Open(c, ..) | Section::Closed(c, _) => (c.clone(), t0, t1),
            Section::Chain(..) | Section::Sampled(..) => {
                // Interpolated at the section's own parameters, the samples doubled until the
                // curve follows the section between them (to 1e-9 of its size).
                let size = 1.0 + a.distance(b) + a.distance(self.point(0.5 * (t0 + t1)));
                let mut n = 48;
                // (A marched section's samples are spaced as its steps were, unevenly: its
                // points taken evenly along it instead, by the lengths between the samples.)
                let along = self.even_parameters(t0, t1);
                // (A traced section's best fit so far and its error, kept while refining it.)
                let mut first_fit: Option<(crate::geometry::curve::BSplineCurve, f64)> = None;
                // (A free-form section's first fit, where it would have stood before.)
                let mut stood: Option<crate::geometry::curve::BSplineCurve> = None;
                // (A traced section's refinement where only a few of its stretches stray: the
                // last fit's error and the best fit so far.)
                let mut graded: Option<(crate::geometry::curve::BSplineCurve, f64)> = None;
                let mut graded_last: Option<(f64, usize)> = None;
                // (A section of exact points refined where its fit strays: the parameters of
                // the next fit, its points as before and the middles of the stretches between
                // them where the fit strayed too far, so that a section bending sharply
                // somewhere (equal cylinders on square axes just missing each other, their
                // section's branches all but meeting) is not sampled as densely everywhere.)
                let mut refined: Option<Vec<f64>> = None;
                let mut spent = 0;
                let curve = loop {
                    let mut params: Vec<f64> = match refined.take() {
                        Some(params) => params,
                        None => (0..=n).map(|i| along.as_ref().map_or(t0 + (t1 - t0) * i as f64 / n as f64, |f| f(i as f64 / n as f64))).collect(),
                    };
                    let count = params.len() - 1;
                    spent += count + 1;
                    let mut points: Vec<Point> = params.iter().map(|&t| self.point(t)).collect();
                    points[0] = a;
                    points[count] = b;
                    // Points that coincide (a stretch where the samples bunch up, or a sample
                    // next to the end vertex it was merged into) are one.
                    let spacing = on_tol().max(1e-9 * (1.0 + a.distance(b)));
                    let mut kept: Vec<Point> = Vec::with_capacity(points.len());
                    let mut kept_params: Vec<f64> = Vec::with_capacity(points.len());
                    for (p, t) in points.into_iter().zip(params.drain(..)) {
                        if kept.last().is_none_or(|q: &Point| q.distance(p) > spacing) {
                            kept.push(p);
                            kept_params.push(t);
                        }
                    }
                    if kept.last().is_some_and(|q| q.distance(b) > spacing) {
                        kept.push(b);
                        kept_params.push(t1);
                    } else if let Some(last) = kept.last_mut() {
                        *last = b;
                        *kept_params.last_mut().expect("a point") = t1;
                    }
                    // Each point advancing along the section's way there (from the points
                    // some way before it to some way after it), else dropped: where the
                    // surfaces nearly touch, points pulled onto the section may slide along
                    // it, back over its stretch before.
                    if matches!(self, Section::Sampled(..)) && kept.len() > 2 {
                        let last = kept.len() - 1;
                        let (mut points, mut ts) = (vec![kept[0]], vec![kept_params[0]]);
                        for i in 1..=last {
                            let way = kept[(i + 4).min(last)] - kept[i.saturating_sub(4)];
                            if i == last || (kept[i] - *points.last().expect("a point")).dot(way) > 0.0 {
                                points.push(kept[i]);
                                ts.push(kept_params[i]);
                            }
                        }
                        (kept, kept_params) = (points, ts);
                    }
                    // (A traced section's samples turning sharply: more of its points taken
                    // about each such turn, see `densified_at_turns`.)
                    if let (Section::Sampled(..), Some(turns)) = (self, sharp_turns(&kept)) {
                        (kept, kept_params) = self.densified_at_turns(&kept, &kept_params, &turns, spacing);
                    }
                    // (Straight from end to end where nothing else can be: a section all but a
                    // point, its ends maybe one.)
                    let straight = || crate::geometry::curve::BSplineCurve::new(vec![a, b], vec![0.0, 1.0], vec![2, 2], 1);
                    if kept.len() < 2 {
                        break fit::interpolate(&[a, b], false, 0.0).unwrap_or_else(|_| straight());
                    }
                    // Interpolated by chord length (a chain's own parameter slows to a stop at
                    // the ends of its branches); its accuracy measured from the section's points
                    // between the samples.
                    // (Where chord lengths do not increase, points all but coinciding: by the
                    // section's own parameter, else straight.)
                    let curve = match fit::interpolate(&kept, false, 0.0).or_else(|_| fit::interpolate_with_parameters(&kept, &kept_params)) {
                        Ok(curve) => curve,
                        Err(_) => break fit::interpolate(&[a, b], false, 0.0).unwrap_or_else(|_| straight()),
                    };
                    // (A traced section's points between its samples are found on both
                    // surfaces, but only so far as they converge where the surfaces nearly
                    // touch: its first fit stands where it strays from them by no more than half
                    // the classifying distance, else it is refined as far as the tolerance, the
                    // samples doubled to a few hundred while that converges. On two surfaces
                    // given exactly (no free-form patches), whose points converge, refined until
                    // it strays by no more than half the classifying distance. Within it, because
                    // what is later made where the same surfaces meet is to lie within that
                    // distance of the edge: another operand made there has its own copy of the
                    // section, the two to lie within it of each other where they coincide (a
                    // cylinder and a torus touching in a compressor's housing, each operand cut
                    // by the other's surfaces; within a ten-thousandth, they passed each other
                    // back and forth, crossing at points found along both, and the faces
                    // between were slivers); and a section a later operation finds across one of
                    // the two faces is to pass the vertices it puts on the edge (a nut's thread
                    // flanks met by its bore through 48 samples, a turn of the helix straying
                    // from the bore by 4.6e-5 between them: a countersink's cone, meeting the
                    // bore in a circle, missed the vertices on the helices and took nothing).)
                    let traced = matches!(self, Section::Sampled(..));
                    let as_curve = Curve::BSpline(curve.clone());
                    let (c0, c1) = (curve.first_parameter(), curve.last_parameter());
                    let samples = geom::projection_samples(&as_curve, c0, c1);
                    // (A traced section's error: how far the curve strays from both surfaces
                    // between its samples. Its points between them, found only as far as they
                    // converge, are no measure.)
                    // (Each stretch's error, for the exact points' refinement.)
                    let mut strays: Vec<f64> = Vec::new();
                    // (A point seeming off either surface by more than a tenth of the
                    // classifying distance measured again by the general search, kept
                    // if less: the foot sought from a grid over the surface may miss,
                    // where the distance runs along a narrow valley the steps cannot
                    // follow. A swept circle's half met near the start of the sweep,
                    // its directions across and along it all but parallel where the
                    // circle runs along the motion: a point lying on it seemed 0.12 off,
                    // and fits as close as 5.6e-7 and 8e-10 did not seem to converge.)
                    // (The section's error, the largest of these, settled lazily: the points
                    // taken from the largest reading down, each measured again, until the
                    // largest measured again is within a tenth of the next reading.)
                    let measured = |surface: &Surface, p: Point| {
                        let d = geom::signed_distance(surface, p).abs();
                        if d > 0.1 * on_tol() && geom::freeform(surface) { d.min(crate::geometry::extrema::nearest_on_surface(p, surface, None).2) } else { d }
                    };
                    let error = match self {
                        Section::Sampled(_, _, t) => {
                            let m = kept.len().max(2) * 2;
                            let mut readings: Vec<(f64, Point)> = (0..m)
                                .map(|i| {
                                    let p = curve.point(c0 + (c1 - c0) * (i as f64 + 0.5) / m as f64);
                                    (geom::signed_distance(&t.base, p).abs().max(geom::signed_distance(&t.other, p).abs()), p)
                                })
                                .collect();
                            readings.sort_by(|a, b| b.0.total_cmp(&a.0));
                            let mut settled: f64 = 0.0;
                            for &(reading, p) in &readings {
                                if settled >= 0.9 * reading {
                                    break;
                                }
                                settled = settled.max(measured(&t.base, p).max(measured(&t.other, p)));
                            }
                            settled
                        }
                        _ => {
                            strays = kept_params.windows(2).map(|w| geom::project_among(&as_curve, c0, c1, Some(&samples), self.point(0.5 * (w[0] + w[1]))).1).collect();
                            strays.iter().copied().fold(0.0, f64::max)
                        }
                    };
                    let exact = matches!(self, Section::Sampled(_, _, t) if !geom::freeform(&t.base) && !geom::freeform(&t.other));
                    let close_enough = if exact { error <= 0.5 * on_tol() } else { (n == 48 && error <= 0.5 * on_tol()) || error <= 0.1 * on_tol() };
                    if error <= 1e-9 * size || count >= 3072 || (traced && close_enough) {
                        break curve;
                    }
                    // (A traced section of which only a few stretches stray, as at a turn too
                    // tight for its samples (where a swept circle's rim meets a plane square to
                    // the motion at its start, the section turns round within 6e-5 at its end,
                    // the samples 0.04 apart; doubling them all, its error fell only by a
                    // square root): those stretches halved, while the error falls by at least a
                    // tenth each time, to a budget as doubling's. Where that stops, the best
                    // fit of these stands. Not a free-form section's first fit within a
                    // ten-thousandth, which stands or is refined as below.)
                    let standing = !exact && n == 48 && graded_last.is_none() && error <= 1e-4;
                    if traced && kept.len() > 2 && !standing {
                        let goal = if exact { 0.5 * on_tol() } else { 0.1 * on_tol() };
                        let mut chords = vec![0.0];
                        for w in kept.windows(2) {
                            chords.push(chords.last().expect("a chord") + w[0].distance(w[1]));
                        }
                        let total = *chords.last().expect("a chord");
                        let (p0, p1) = (kept_params[0], *kept_params.last().expect("a parameter"));
                        let at: Vec<f64> = if ((c1 - c0) - total).abs() <= 1e-9 * total.max(1.0) {
                            chords.iter().map(|c| c0 + c).collect()
                        } else {
                            kept_params.iter().map(|&t| c0 + (c1 - c0) * (t - p0) / (p1 - p0)).collect()
                        };
                        let Section::Sampled(_, _, surfaces) = self else { unreachable!("a traced section") };
                        let stray: Vec<f64> = at.windows(2).map(|w| {
                            let p = curve.point(0.5 * (w[0] + w[1]));
                            measured(&surfaces.base, p).max(measured(&surfaces.other, p))
                        }).collect();
                        let straying = stray.iter().filter(|&&e| e > goal).count();
                        let best = match graded.take() {
                            Some((best, best_error)) if best_error <= error => (best, best_error),
                            _ => (curve.clone(), error),
                        };
                        // (Two rounds in a row no better than the best by a tenth: stopped.
                        // One alone may not be, the first halving falling at the turn's
                        // stretch while its neighbours start to ring.)
                        let misses = match graded_last {
                            Some((last_best, misses)) if error > 0.9 * last_best => misses + 1,
                            _ => 0,
                        };
                        let progress = misses < 2;
                        if straying > 0 && 4 * straying <= stray.len() && progress && spent + kept.len() + straying <= 2 * 3072 {
                            let mut next = Vec::with_capacity(kept.len() + straying);
                            for (w, &e) in kept_params.windows(2).zip(&stray) {
                                next.push(w[0]);
                                if e > goal {
                                    next.push(0.5 * (w[0] + w[1]));
                                }
                            }
                            next.push(p1);
                            graded_last = Some((best.1, misses));
                            graded = Some((best.0, best.1));
                            refined = Some(next);
                            continue;
                        }
                        if graded_last.is_some() {
                            break best.0;
                        }
                    }
                    if !traced && strays.len() + 1 == kept_params.len() {
                        let mut next = Vec::with_capacity(2 * kept_params.len());
                        for (w, &e) in kept_params.windows(2).zip(&strays) {
                            next.push(w[0]);
                            if e > 1e-9 * size {
                                next.push(0.5 * (w[0] + w[1]));
                            }
                        }
                        next.push(t1);
                        // (No more than doubling would give, and more than this fit's points,
                        // else the points merged as coinciding stay as few and the refinement
                        // makes no way: the next fit uniform. All the fits' samples together
                        // no more than doubling up to its cap would take.)
                        if next.len() > count + 1 && next.len() <= 2 * count + 1 && spent + next.len() <= 2 * 3072 {
                            refined = Some(next);
                            continue;
                        }
                    }
                    // (Refined only while that converges, the error at least halving with each
                    // doubling, to a few hundred samples: else the best fit stands, the
                    // section's points between its samples not consistent enough. A free-form
                    // section's first fit within a ten-thousandth, which stood before it had
                    // to be within half the classifying distance, is refined only while the
                    // error falls by at least half what a cubic through points of one smooth
                    // curve has it fall by, as the fourth power of their spacing: 16 a doubling
                    // (a nut's thread flanks met by its bore: 4.5e-5, 2.9e-6, 1.8e-7). Falling
                    // by less (2.5, then 4.4: a loft's face leaving a plane along one of its
                    // edges, the section starting along that edge), the points do not lie on
                    // one such curve that closely, and the refined fit wandered across the
                    // edge: the first fit stands.)
                    if traced {
                        match first_fit.take() {
                            None => {
                                if !exact && n == 48 && error <= 1e-4 {
                                    stood = Some(curve.clone());
                                }
                                first_fit = Some((curve, error));
                            }
                            Some((best, best_error)) => {
                                let converging = error <= if stood.is_some() { best_error / 8.0 } else { 0.5 * best_error };
                                let best = if error < best_error { (curve, error) } else { (best, best_error) };
                                if !converging {
                                    break stood.take().unwrap_or(best.0);
                                }
                                if n >= 768 {
                                    break best.0;
                                }
                                first_fit = Some(best);
                            }
                        }
                    }
                    n *= 2;
                };
                let (first, last) = (curve.first_parameter(), curve.last_parameter());
                (Curve::BSpline(curve), first, last)
            }
        }
    }
}

/// The samples among `points` where they turn sharply, by more than 20 degrees from one to
/// the next and more than three times as much as the less turning of the samples either side
/// of them, if any, apart from the first two and the last two.
/// (A kink stands out from its neighbours: a section crossing from one branch to another, or
/// back at a hairpin's tip. Inside a run of samples each turning as sharply, as samples
/// doubling back and forth one after another, none does: the run's ends are taken, and the
/// points taken about them reach some way into it.)
fn sharp_turns(points: &[Point]) -> Option<Vec<usize>> {
    let angle = |i: usize| {
        let (before, after) = (points[i] - points[i - 1], points[i + 1] - points[i]);
        let lengths = before.length() * after.length();
        if lengths > 0.0 { (before.dot(after) / lengths).clamp(-1.0, 1.0).acos() } else { 0.0 }
    };
    // (Not next to the ends: the end points are the vertices the section was merged into,
    // which may lie off it, its last stretch then turning to meet them.)
    let turns: Vec<usize> = (2..points.len().saturating_sub(2))
        .filter(|&i| {
            let a = angle(i);
            a > 20f64.to_radians() && a > 3.0 * angle(i - 1).min(angle(i + 1))
        })
        .collect();
    (!turns.is_empty()).then_some(turns)
}

/// The curves where two faces' surfaces meet; lines are restricted to the faces' boxes,
/// branches on a cylinder or cone to near the face's range of `v`.
/// The size of a face: its box's diagonal.
fn size(face: &Face) -> f64 {
    face.bbox.0.distance(face.bbox.1)
}

fn sections(fa: &Face, fb: &Face, crossings: &super::march::Seeded) -> Vec<Section> {
    let (a, b) = (&fa.surface, &fb.surface);
    if let Some(sections) = screw_sections(fa, fb).or_else(|| screw_sections(fb, fa)) {
        return sections;
    }
    let boxes = [&fa.bbox, &fb.bbox];
    if let Some(section) = plane_across_extrusion(a, fb).or_else(|| plane_across_extrusion(b, fa)) {
        return vec![section];
    }
    if let Some(sections) = plane_along_extrusion(fa, fb) {
        return sections;
    }
    if let Some(sections) = extrusions_along(fa, fb) {
        return sections;
    }
    if let Some(sections) = meridians(fa, b).or_else(|| meridians(fb, a)) {
        return sections;
    }
    match (a, b) {
        (Surface::Revolution(r), _) if coaxial(r, b) => return parallels(fa, fb),
        (_, Surface::Revolution(r)) if coaxial(r, a) => return parallels(fb, fa),
        // (A free-form face smaller than the swept one it meets: the free-form one traced,
        // against the swept one's distance, a projection onto a curve rather than onto a
        // patch. The smaller face, for the grid it is traced on to be fine enough.)
        (Surface::Revolution(_) | Surface::Extrusion(_), s) if geom::freeform(s) && size(fb) < size(fa) => return sliced(fb, fa, crossings),
        (s, Surface::Revolution(_) | Surface::Extrusion(_)) if geom::freeform(s) && size(fa) < size(fb) => return sliced(fa, fb, crossings),
        (Surface::Revolution(_) | Surface::Extrusion(_), _) => return sliced(fa, fb, crossings),
        (_, Surface::Revolution(_) | Surface::Extrusion(_)) => return sliced(fb, fa, crossings),
        // The same free-form surface twice (pieces of one loft made twice) meets itself
        // everywhere: no section curves, like coincident quadrics.
        (s, t) if geom::freeform(s) && geom::freeform(t) && same_freeform(s, t) => return Vec::new(),
        // A free-form surface is traced in its parameters against the other's signed
        // distance (the cheaper one when both are free-form).
        (s, _) if geom::freeform(s) => return sliced(fa, fb, crossings),
        (_, s) if geom::freeform(s) => return sliced(fb, fa, crossings),
        _ => {}
    }
    // The stretch of a line within both faces' boxes (where the section can be).
    let line_range = |line: &Line| {
        let along = |bx: &(Point, Point)| {
            let (lo, hi) = *bx;
            let ts: Vec<f64> = (0..8)
                .map(|i| {
                    let corner = Point::new(
                        if i & 1 == 0 { lo.x } else { hi.x },
                        if i & 2 == 0 { lo.y } else { hi.y },
                        if i & 4 == 0 { lo.z } else { hi.z },
                    );
                    (corner - line.origin).dot(Vector::from(line.direction))
                })
                .collect();
            (ts.iter().copied().fold(f64::INFINITY, f64::min), ts.iter().copied().fold(f64::NEG_INFINITY, f64::max))
        };
        let ((lo_a, hi_a), (lo_b, hi_b)) = (along(boxes[0]), along(boxes[1]));
        (lo_a.max(lo_b) - 1.0, hi_a.min(hi_b) + 1.0)
    };
    // Where surfaces are nearly but not exactly parallel to a line (a plane tilted within
    // the angular tolerance from a cylinder's axis), the intersection is a long, nearly
    // straight curve: the line through two of its points, found near the faces, follows it
    // closely there.
    let through_curve = |l: Line| {
        let (lo, hi) = line_range(&l);
        // Newton steps on both surfaces' signed distances, along their normals.
        let on_both = |mut p: Point| {
            for _ in 0..20 {
                let (da, db) = (geom::signed_distance(a, p), geom::signed_distance(b, p));
                let (na, nb) = (geom::normal_at_point(a, p), geom::normal_at_point(b, p));
                let (sa, sb) = (
                    if geom::signed_distance(a, p + na * 1e-6) > da { 1.0 } else { -1.0 },
                    if geom::signed_distance(b, p + nb * 1e-6) > db { 1.0 } else { -1.0 },
                );
                let (na, nb) = (na * sa, nb * sb);
                let (m11, m12, m22) = (na.dot(na), na.dot(nb), nb.dot(nb));
                let det = m11 * m22 - m12 * m12;
                if det.abs() <= 1e-18 {
                    break;
                }
                let (alpha, beta) = ((-da * m22 + db * m12) / det, (-db * m11 + da * m12) / det);
                p = p + na * alpha + nb * beta;
                if da.abs().max(db.abs()) <= 1e-15 {
                    break;
                }
            }
            p
        };
        // Lines of a plane and a cylinder only (others, through a cone's apex or of planes,
        // are exact), when they stray.
        if !matches!((a, b), (Surface::Plane(_), Surface::Cylinder(_)) | (Surface::Cylinder(_), Surface::Plane(_))) {
            return l;
        }
        let off = |p: Point| geom::signed_distance(a, p).abs().max(geom::signed_distance(b, p).abs());
        if off(l.point(lo)).max(off(l.point(hi))) <= 0.1 * on_tol() {
            return l;
        }
        let (p, q) = (on_both(l.point(lo)), on_both(l.point(hi)));
        match crate::math::Direction::try_from_vector(q - p) {
            Some(d) if Vector::from(d).dot(Vector::from(l.direction)) > 0.0 => Line::new(p, d),
            _ => l,
        }
    };
    // Parallel planes within the meeting tolerance are one plane (shapes made earlier put
    // faces that should meet only that close).
    if let (Surface::Plane(p), Surface::Plane(q)) = (a, b) {
        let (np, nq) = (geom::plane_normal(p), geom::plane_normal(q));
        if np.cross(nq).length() <= 1e-12 && (q.origin() - p.origin()).dot(np).abs() <= on_tol() {
            return Vec::new();
        }
    }
    // (A cone's conics other than circles are traced as before, by angle about its axis.)
    let found = match intersect::quadrics(a, b, TOL) {
        QuadricIntersection::Ellipses(_) | QuadricIntersection::Parabolas(_) | QuadricIntersection::Hyperbolas(_) if matches!(a, Surface::Cone(_)) || matches!(b, Surface::Cone(_)) => QuadricIntersection::NotAnalytic,
        found => found,
    };
    match found {
        QuadricIntersection::Lines(lines) => lines
            .into_iter()
            .map(|l| {
                let l = through_curve(l);
                let (lo, hi) = line_range(&l);
                Section::Open(Curve::Line(l), lo, hi)
            })
            .collect(),
        QuadricIntersection::Circles(cs) | QuadricIntersection::CirclesAndPoints(cs, _) => cs.into_iter().map(|c| Section::Closed(Curve::Circle(c), Default::default())).collect(),
        QuadricIntersection::Ellipses(es) => es.into_iter().map(|e| Section::Closed(Curve::Ellipse(e), Default::default())).collect(),
        QuadricIntersection::NotAnalytic => {
            // Parametrize on a cylinder, else a cone, by angle around its axis.
            let rank = |f: &Face| match f.surface {
                Surface::Cylinder(_) => 0,
                Surface::Cone(_) => 1,
                _ => 2,
            };
            let (base, other) = if rank(fa) <= rank(fb) { (fa, fb) } else { (fb, fa) };
            let (lo, hi) = base.v_range;
            let margin = 0.5 * (hi - lo) + 1.0;
            let Some(curves) = intersect::ruled_quadric(&base.surface, &other.surface, TOL, Some((lo - margin, hi + margin))) else {
                todo!("intersecting these surfaces")
            };
            chains(&curves)
        }
        QuadricIntersection::Empty | QuadricIntersection::Same | QuadricIntersection::Points(_) => Vec::new(),
        other => todo!("section curves {other:?}"),
    }
}

/// True if `other` is a surface of revolution about the same axis as `r` (a plane square to
/// it counts as one).
fn coaxial(r: &RevolutionSurface, other: &Surface) -> bool {
    let axis = r.axis();
    let parallel = |d: Direction| Vector::from(d).cross(Vector::from(axis.direction)).length() <= 1e-9;
    let on_axis = |p: Point| {
        let d = p - axis.origin;
        (d - Vector::from(axis.direction) * d.dot(Vector::from(axis.direction))).length() <= on_tol()
    };
    match other {
        Surface::Plane(p) => parallel(p.normal()),
        Surface::Cylinder(c) => parallel(c.frame().z()) && on_axis(c.frame().origin()),
        Surface::Cone(c) => parallel(c.frame().z()) && on_axis(c.frame().origin()),
        Surface::Sphere(s) => on_axis(s.frame().origin()),
        Surface::Revolution(o) => parallel(o.axis().direction) && on_axis(o.axis().origin),
        _ => false,
    }
}

/// Where a surface of revolution whose meridian lies in a plane through its axis (as a
/// torus's) meets a plane through that axis: its meridian turned into the plane, on either
/// side of the axis. `None` for other pairs. (A meridian running on without end, as a line,
/// is taken over a margin about the face's range along it.)
fn meridians(face: &Face, plane: &Surface) -> Option<Vec<Section>> {
    use crate::math::{Axis, Transform, Transformable};
    let (Surface::Revolution(r), Surface::Plane(plane)) = (&face.surface, plane) else { return None };
    let axis = r.axis();
    let z = Vector::from(axis.direction);
    let n = Vector::from(plane.normal());
    if n.dot(z).abs() > 1e-9 || n.dot(axis.origin - plane.origin()).abs() > on_tol() {
        return None;
    }
    let basis = r.basis();
    let (mut first, mut last) = (basis.first_parameter(), basis.last_parameter());
    let unbounded = first <= -crate::tolerance::INFINITE || last >= crate::tolerance::INFINITE;
    if unbounded && face.v_period.is_none() {
        let margin = 0.1 * (face.v_range.1 - face.v_range.0);
        first = first.max(face.v_range.0 - margin);
        last = last.min(face.v_range.1 + margin);
    }
    if !(first.is_finite() && last.is_finite() && first < last) || first <= -crate::tolerance::INFINITE || last >= crate::tolerance::INFINITE {
        return None;
    }
    // The meridian's side of the axis: all its points off the axis there.
    let radial = |p: Point| {
        let d = p - axis.origin;
        d - z * d.dot(z)
    };
    let samples: Vec<Vector> = (0..=32).map(|i| radial(basis.point(first + (last - first) * i as f64 / 32.0))).collect();
    let side = samples.iter().copied().max_by(|a, b| a.length().total_cmp(&b.length()))?;
    if !(side.length() > on_tol()) {
        return None;
    }
    let side = side.normalized();
    if samples.iter().any(|v| v.cross(side).length() > on_tol() || v.dot(side) < -on_tol()) {
        return None;
    }
    let across = n.cross(z).normalized();
    let closed = matches!(basis, Curve::Circle(_) | Curve::Ellipse(_)) && last - first >= TAU - 1e-12;
    Some(
        [across, -across]
            .iter()
            .map(|&to| {
                let angle = z.dot(side.cross(to)).atan2(side.dot(to));
                let curve = basis.transformed(&Transform::rotation(Axis::new(axis.origin, axis.direction), angle));
                if closed { Section::Closed(curve, Default::default()) } else { Section::Open(curve, first, last) }
            })
            .collect(),
    )
}

/// The circles where a surface of revolution (`base`) meets a coaxial surface: the
/// parallels through the points where its meridian crosses or touches the other surface.
fn parallels(base: &Face, other: &Face) -> Vec<Section> {
    use crate::geometry::ParametricSurface;
    let Surface::Revolution(r) = &base.surface else { unreachable!() };
    let (s, q) = (&base.surface, &other.surface);
    let (_, _, bv0, bv1) = s.bounds();
    let (v0, v1) = match base.v_period {
        Some(period) => (base.v_range.0, base.v_range.0 + period),
        None => {
            let m = 0.1 * (base.v_range.1 - base.v_range.0);
            let (lo, hi) = (base.v_range.0 - m, base.v_range.1 + m);
            if base.v_period.is_some() { (lo, hi) } else { (lo.max(bv0), hi.min(bv1)) }
        }
    };
    let u = 0.5 * (base.u_range.0 + base.u_range.1);
    // (The meridian at u: its points as the surface gives them, the turn found once.)
    let turn = crate::math::Transform::rotation(r.axis(), u);
    let at = |v: f64| {
        use crate::math::Transformable;
        r.basis().point(v).transformed(&turn)
    };
    let f = |v: f64| geom::signed_distance(q, at(v));
    let n = 2000;
    let step = (v1 - v0) / n as f64;
    let values: Vec<f64> = (0..=n).map(|i| f(v0 + step * i as f64)).collect();
    // The same surface (coaxial surfaces of revolution meeting along a stretch of meridian
    // coincide): no section curves, like coincident quadrics.
    if values.iter().filter(|d| d.abs() <= on_tol()).count() > n / 2 {
        return Vec::new();
    }
    // Bisection on [a, b] for a function changing sign there.
    let bisect = |g: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64| {
        let ga = g(a) >= 0.0;
        for _ in 0..80 {
            let m = 0.5 * (a + b);
            if (g(m) >= 0.0) == ga {
                a = m;
            } else {
                b = m;
            }
        }
        0.5 * (a + b)
    };
    let mut roots: Vec<f64> = Vec::new();
    for i in 0..n {
        let (a, b) = (values[i], values[i + 1]);
        let (va, vb) = (v0 + step * i as f64, v0 + step * (i + 1) as f64);
        if a == 0.0 {
            roots.push(va);
        } else if (a > 0.0) != (b > 0.0) && b != 0.0 {
            roots.push(bisect(&f, va, vb));
        }
    }
    // Touching: |f| has a local minimum near zero without a sign change; it is a root of
    // the derivative.
    let h = 1e-7 * (v1 - v0);
    let df = |v: f64| (f(v + h) - f(v - h)) / (2.0 * h);
    // (Where |f| is a distance changing no faster than the point moves, and the meridian's
    // points move no faster than `speed` along it, |f| between the neighbouring samples is
    // at least the middle one's less that speed over their span: a minimum farther than that
    // from the surface cannot come within the tolerance, and is passed over unrefined.)
    let speed = meridian_speed(r.basis()).zip(geom::distance_slack(q));
    for i in 1..n {
        let (a, b, c) = (values[i - 1].abs(), values[i].abs(), values[i + 1].abs());
        if b > a || b > c || (values[i - 1] > 0.0) != (values[i + 1] > 0.0) {
            continue;
        }
        let (va, vc) = (v0 + step * (i - 1) as f64, v0 + step * (i + 1) as f64);
        if let Some((speed, slack)) = speed {
            let reach = speed * (vc - va);
            if b - reach - slack - 1e-9 * (1.0 + b + reach) > on_tol() {
                continue;
            }
        }
        let v = if (df(va) > 0.0) != (df(vc) > 0.0) { bisect(&df, va, vc) } else { v0 + step * i as f64 };
        if f(v).abs() <= on_tol() {
            roots.push(v);
        }
    }
    roots.sort_by(f64::total_cmp);
    roots.dedup_by(|x, y| (*x - *y).abs() <= 2.0 * step);
    let axis = r.axis();
    let z = Vector::from(axis.direction);
    roots
        .into_iter()
        .filter_map(|v| {
            let p = s.point(u, v);
            let center = axis.origin + z * (p - axis.origin).dot(z);
            let radial = p - center;
            (radial.length() > on_tol()).then(|| {
                Section::Closed(Curve::Circle(Circle::new(Frame::new(center, axis.direction, Direction::from_vector(radial)), radial.length())), Default::default())
            })
        })
        .collect()
}

/// The strip a B-spline surface is kept with, where it is one a segment sweeps along a screw.
fn screw_strip_of(surface: &Surface) -> Option<&crate::geometry::screw_strip::ScrewStrip> {
    match surface {
        Surface::BSpline(b) => b.screw_strip(),
        _ => None,
    }
}

/// The sections where a strip a segment sweeps along a screw (`fa`'s surface, see
/// [`crate::geometry::screw_strip`]) meets another such strip of the same screw, or a
/// cylinder about the screw's axis. Both are made of the screw's helices (each point's path
/// as the screw turns it), so they meet along whole helices: those through the points where
/// the first strip's segment meets the other's helices (on the cylinder, where it is the
/// cylinder's radius from the axis; on a strip, where its distance from the axis is the other
/// segment's at some point, and the two points' helices are one, the turn between them what
/// their heights' difference rises), each over the turns both surfaces span there. Found
/// along the segment, where the turn between the helices changes sign (bisected); `None`
/// (for the general search) for other surfaces, and where the surfaces may meet otherwise:
/// along a stretch of a helix family (one surface lying on the other) or touching (the turn
/// between the helices coming near nought without changing sign).
fn screw_sections(fa: &Face, fb: &Face) -> Option<Vec<Section>> {
    use crate::geometry::ParametricSurface;
    let strip = screw_strip_of(&fa.surface)?;
    let axis = strip.axis;
    let (o, z) = (axis.origin, Vector::from(axis.direction));
    let k = strip.rise_per_radian();
    if !(k.is_finite() && k != 0.0) {
        return None;
    }
    let scale = 1.0 + (strip.start - o).length() + (strip.end - o).length();
    let on_axis_line = |p: Point, d: Vector| {
        let r = p - o;
        d.cross(z).length() <= 1e-12 && (r - z * r.dot(z)).length() <= 1e-9 * scale
    };
    let perp = |v: Vector| v - z * v.dot(z);
    // The strip's own range: the segment's stretch and the turns, as the surface's bounds.
    let range = |s: &crate::geometry::screw_strip::ScrewStrip, surface: &Surface| {
        let (u0, u1, v0, v1) = surface.bounds();
        let (a, b) = ((u0 - s.u0) / (s.u1 - s.u0), (u1 - s.u0) / (s.u1 - s.u0));
        let (ta, tb) = (s.turn * (v0 - s.v0), s.turn * (v1 - s.v0));
        ((a.min(b), a.max(b)), (ta.min(tb), ta.max(tb)))
    };
    let ((sa0, sa1), turns_a) = range(strip, &fa.surface);
    let da = strip.end - strip.start;
    let at_a = |s: f64| strip.start + da * s;
    // The phase of a point: its angle about the axis less the turn its height rises, mod 2π
    // (one for all points of a helix), in a frame square to the axis.
    let e1 = Vector::from(crate::math::Direction::from_vector(perp(if z.x.abs() < 0.9 { Vector::new(1.0, 0.0, 0.0) } else { Vector::new(0.0, 1.0, 0.0) })));
    let e2 = z.cross(e1);
    let phase = |p: Point| {
        let r = p - o;
        r.dot(e2).atan2(r.dot(e1)) - r.dot(z) / k
    };
    let wrap = |x: f64| x - TAU * (x / TAU).round();
    // A helix through `p` (on `fa`'s strip), over the turns (relative to p, about the axis's
    // direction) both surfaces span.
    let helix = |p: Point, (lo, hi): (f64, f64)| -> Option<Section> {
        if !(hi - lo > 1e-9) {
            return None;
        }
        let from = {
            use crate::math::Transformable;
            p.transformed(&(crate::math::Transform::translation(z * (k * lo)) * crate::math::Transform::rotation(axis, lo)))
        };
        let curve = crate::sweep::helix_arc(axis, k, from, hi - lo).ok()?;
        Some(Section::Open(Curve::BSpline(curve), 0.0, 1.0))
    };
    let samples = 256;
    let step = (sa1 - sa0) / samples as f64;
    let bisect = |g: &dyn Fn(f64) -> Option<f64>, mut lo: f64, mut hi: f64| -> Option<f64> {
        let mut glo = g(lo)?;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let gm = g(mid)?;
            if (gm >= 0.0) == (glo >= 0.0) {
                (lo, glo) = (mid, gm);
            } else {
                hi = mid;
            }
        }
        Some(0.5 * (lo + hi))
    };
    // The roots of g along the segment (sampled, bisected where it changes sign), `None` where
    // it comes near nought without changing sign; `Err` with a point where it stays there.
    let roots = |g: &dyn Fn(f64) -> Option<f64>, near: f64| -> Option<std::result::Result<Vec<f64>, f64>> {
        let values: Vec<Option<f64>> = (0..=samples).map(|i| g(sa0 + step * i as f64)).collect();
        let mut found = Vec::new();
        let mut small = 0;
        for i in 0..=samples {
            let Some(x) = values[i] else { continue };
            if x.abs() <= near {
                small += 1;
                if small > 2 {
                    return Some(Err(sa0 + step * i as f64));
                }
            } else {
                small = 0;
            }
            if i == samples {
                break;
            }
            let Some(y) = values[i + 1] else { continue };
            let (a, b) = (sa0 + step * i as f64, sa0 + step * (i + 1) as f64);
            // (Not across a jump of the wrapped turn between helices: a change of sign far from 0.)
            if (x >= 0.0) != (y >= 0.0) && x.abs() < 1.0 && y.abs() < 1.0 {
                found.push(bisect(g, a, b)?);
            } else if i > 0 {
                if let Some(w) = values[i - 1] {
                    // A local least |g| near nought without a change of sign: touching.
                    if x.abs() < w.abs() && x.abs() < y.abs() && (w >= 0.0) == (y >= 0.0) && x.abs() <= 1e3 * near {
                        return None;
                    }
                }
            }
        }
        Some(Ok(found))
    };
    let tol = 1e-9;
    match &fb.surface {
        Surface::Cylinder(c) => {
            let f = c.frame();
            if !on_axis_line(f.origin(), Vector::from(f.z())) {
                return None;
            }
            let radius = c.radius();
            let g = |s: f64| Some(perp(at_a(s) - o).length() - radius);
            let mut sections = Vec::new();
            // (Along the cylinder for a stretch: the segment lies on it, square to its helices.)
            for s in roots(&g, tol * scale)?.ok()? {
                sections.extend(helix(at_a(s), turns_a));
            }
            Some(sections)
        }
        other => {
            let strip_b = screw_strip_of(other)?;
            let zb = Vector::from(strip_b.axis.direction);
            if !on_axis_line(strip_b.axis.origin, zb) || (strip_b.rise_per_radian() - k).abs() > 1e-12 * k.abs() {
                return None;
            }
            // (About z: a strip turning about -z turns the other way about z.)
            let sigma = zb.dot(z).signum();
            let ((sb0, sb1), (tb0, tb1)) = range(strip_b, other);
            let turns_b = if sigma > 0.0 { (tb0, tb1) } else { (-tb1, -tb0) };
            let db = strip_b.end - strip_b.start;
            let (pb, qb) = (perp(strip_b.start - o), perp(db));
            let (qa2, pq, pp) = (qb.dot(qb), pb.dot(qb), pb.dot(pb));
            if !(qa2 > 1e-24 * scale * scale) {
                return None;
            }
            let margin = 1e-9;
            // The other segment's point as far from the axis as `fa`'s at s, on either branch.
            let other_at = |s: f64, branch: f64| -> Option<f64> {
                let r2 = perp(at_a(s) - o).dot(perp(at_a(s) - o));
                let disc = pq * pq - qa2 * (pp - r2);
                if disc < 0.0 {
                    return None;
                }
                let t = (-pq + branch * disc.sqrt()) / qa2;
                (t >= sb0 - margin && t <= sb1 + margin).then_some(t)
            };
            let mut sections = Vec::new();
            for branch in [-1.0, 1.0] {
                let g = |s: f64| -> Option<f64> {
                    let t = other_at(s, branch)?;
                    Some(wrap(phase(at_a(s)) - phase(strip_b.start + db * t)))
                };
                // The turn from `fa`'s point at s to the other's on its helix (the rise between
                // them), and the turns both strips span there, relative to the first.
                let common = |s: f64, t: f64| {
                    let (pa, pbt) = (at_a(s), strip_b.start + db * t);
                    let psi = (pbt - pa).dot(z) / k;
                    (pa, (turns_a.0.max(psi + turns_b.0), turns_a.1.min(psi + turns_b.1)))
                };
                match roots(&g, tol)? {
                    Ok(found) => {
                        for s in found {
                            let Some(t) = other_at(s, branch) else { continue };
                            let (pa, turns) = common(s, t);
                            sections.extend(helix(pa, turns));
                        }
                    }
                    // (One helicoid along a stretch: no section where the strips' turns only
                    // meet end to end (one stage's after the stage before), else left to the
                    // general search, as coincident surfaces are.)
                    Err(s) => {
                        let t = other_at(s, branch)?;
                        let (_, (lo, hi)) = common(s, t);
                        if hi - lo > 1e-9 {
                            return None;
                        }
                    }
                }
            }
            Some(sections)
        }
    }
}

/// A bound on how fast a meridian (the basis of a surface of revolution) moves along its
/// parameter, everywhere: a circle's radius, an ellipse's major radius, a line's unit
/// speed; `None` for other curves.
fn meridian_speed(basis: &Curve) -> Option<f64> {
    match basis {
        Curve::Line(_) => Some(1.0),
        Curve::Circle(c) => Some(c.radius()),
        Curve::Ellipse(e) => Some(e.major_radius()),
        _ => None,
    }
}

/// Whether `a`'s surface lies on `b`'s over `a`'s range (the same surface, or one made from
/// it): a grid of its points all on `b`'s surface, to far within the tolerance (not merely
/// near it, as planes a hair apart).
fn coincide(a: &Face, b: &Face) -> bool {
    use crate::geometry::ParametricSurface;
    if a.operand == b.operand {
        return false;
    }
    (0..=4).all(|i| {
        (0..=4).all(|j| {
            let u = a.u_range.0 + (a.u_range.1 - a.u_range.0) * (0.1 + 0.2 * i as f64);
            let v = a.v_range.0 + (a.v_range.1 - a.v_range.0) * (0.1 + 0.2 * j as f64);
            geom::signed_distance(&b.surface, a.surface.point(u, v)).abs() <= 1e-3 * on_tol()
        })
    })
}

/// How far the curve over `[first, last]` strays from `surface` (sampled).
fn farthest(curve: &Curve, first: f64, last: f64, surface: &Surface) -> f64 {
    (0..=32).map(|i| geom::signed_distance(surface, curve.point(first + (last - first) * i as f64 / 32.0)).abs()).fold(0.0, f64::max)
}

/// The curves where a face's surface without a closed-form intersection (`base`, swept by
/// its parameters) meets an elementary one: the zero contour of the other surface's signed
/// distance over a grid in the base's `(u, v)` (marching squares, wrapping round in a
/// periodic `u`), with crossing points found exactly on the grid lines.
/// True if two free-form surfaces are the same: equal degrees, knots and weights, poles
/// within the meeting tolerance.
fn same_freeform(a: &Surface, b: &Surface) -> bool {
    let close = |p: &[Vec<Point>], q: &[Vec<Point>]| {
        p.len() == q.len() && p.iter().zip(q).all(|(r, s)| r.len() == s.len() && r.iter().zip(s).all(|(x, y)| x.distance(*y) <= on_tol()))
    };
    let near = |x: &[f64], y: &[f64]| x.len() == y.len() && x.iter().zip(y).all(|(a, b)| (a - b).abs() <= 1e-12 * (1.0 + a.abs()));
    match (a, b) {
        (Surface::BSpline(p), Surface::BSpline(q)) => {
            let (pu, pv, qu, qv) = (p.u_knot_vector(), p.v_knot_vector(), q.u_knot_vector(), q.v_knot_vector());
            pu.degree == qu.degree
                && pv.degree == qv.degree
                && pu.multiplicities == qu.multiplicities
                && pv.multiplicities == qv.multiplicities
                && near(&pu.knots, &qu.knots)
                && near(&pv.knots, &qv.knots)
                && close(p.poles(), q.poles())
                && match (p.weights(), q.weights()) {
                    (None, None) => true,
                    (Some(x), Some(y)) => x.len() == y.len() && x.iter().zip(y).all(|(r, s)| near(r, s)),
                    _ => false,
                }
        }
        (Surface::Bezier(p), Surface::Bezier(q)) => {
            close(p.poles(), q.poles())
                && match (p.weights(), q.weights()) {
                    (None, None) => true,
                    (Some(x), Some(y)) => x.len() == y.len() && x.iter().zip(y).all(|(r, s)| near(r, s)),
                    _ => false,
                }
        }
        _ => false,
    }
}

/// True if a free-form surface surely misses a plane: its poles (whose hull holds it) all
/// lie on one side, beyond the tolerance.
fn misses(s: &Surface, q: &Surface) -> bool {
    let Surface::Plane(_) = q else { return false };
    let poles: Vec<Point> = match s {
        Surface::BSpline(b) => b.poles().iter().flatten().copied().collect(),
        Surface::Bezier(b) => b.poles().iter().flatten().copied().collect(),
        _ => return false,
    };
    let d: Vec<f64> = poles.iter().map(|&p| geom::signed_distance(q, p)).collect();
    d.iter().all(|&x| x > TOL) || d.iter().all(|&x| x < -TOL)
}

/// Grid cells across `u` and `v` for tracing sections on a surface: fine for surfaces of
/// revolution and extrusion (whose sections may wind), by knot spans and degrees for
/// B-spline and Bezier patches.
fn grid_size(s: &Surface) -> (usize, usize) {
    let by = |spans: usize, degree: usize| (4 * spans * degree.max(1)).clamp(16, 240);
    match s {
        Surface::BSpline(b) => (by(b.u_knots().len() - 1, b.u_degree()), by(b.v_knots().len() - 1, b.v_degree())),
        Surface::Bezier(b) => (by(1, b.u_degree()), by(1, b.v_degree())),
        _ => (720, 120),
    }
}

fn sliced(base: &Face, other: &Face, crossings: &super::march::Seeded) -> Vec<Section> {
    use crate::geometry::ParametricSurface;
    let (s, q) = (&base.surface, &other.surface);
    if misses(s, q) {
        return Vec::new();
    }
    let (bu0, bu1, bv0, bv1) = s.bounds();
    let (nu, nv) = grid_size(s);
    // The grid is offset by an irrational fraction of a step, so that a section along an
    // iso-line of the base (a meridian of a torus cut by a plane through its axis) does
    // not run along a grid line.
    let shift = 0.381_966_011_250_105;
    let mut periodic = base.u_period.is_some() && base.u_range.1 - base.u_range.0 >= TAU - 1e-9;
    let (u0, u1) = if periodic {
        let u0 = base.u_range.0 + shift * TAU / nu as f64;
        (u0, u0 + TAU)
    } else {
        // Within the surface's bounds, unless u is periodic (the face's range may lie
        // across them).
        let span = base.u_range.1 - base.u_range.0;
        let (lo, hi) = (base.u_range.0 - 0.05 * span - shift * 1.1 * span / nu as f64, base.u_range.1 + 0.05 * span);
        if base.u_period.is_some() { (lo, hi) } else { (lo.max(bu0), hi.min(bu1)) }
    };
    let mut v_periodic = base.v_period.filter(|&period| base.v_range.1 - base.v_range.0 >= period - 1e-9);
    let (v0, v1) = match v_periodic {
        Some(period) => {
            let v0 = base.v_range.0 + shift * period / nv as f64;
            (v0, v0 + period)
        }
        None => {
            let span = base.v_range.1 - base.v_range.0;
            let (lo, hi) = (base.v_range.0 - 0.1 * span - shift * 1.2 * span / nv as f64, base.v_range.1 + 0.1 * span);
            if base.v_period.is_some() { (lo, hi) } else { (lo.max(bv0), hi.min(bv1)) }
        }
    };
    // Where the base is much larger than the other face, only the part of it near the
    // other's box (found from samples, widened by their spacing) is traced: the grid is
    // fine enough there for sections small on the base.
    let (u0, u1, v0, v1) = {
        const N: usize = 64;
        let (lo, hi) = other.extent;
        let size = lo.distance(hi);
        // (The same for every other face: kept with the base. Evaluated row by row along u,
        // as the B-spline batches them, the same points.)
        let (samples, spacing) = base.samples.get_or_init(|| {
            let us: Vec<f64> = (0..=N).map(|i| u0 + (u1 - u0) * i as f64 / N as f64).collect();
            let vs: Vec<f64> = (0..=N).map(|j| v0 + (v1 - v0) * j as f64 / N as f64).collect();
            let rows = s.points_on_grid(&us, &vs);
            let samples: Vec<Vec<Point>> = (0..=N).map(|i| (0..=N).map(|j| rows[j][i]).collect()).collect();
            let spacing = (0..N).flat_map(|i| (0..N).map(move |j| (i, j))).map(|(i, j)| samples[i][j].distance(samples[i + 1][j]).max(samples[i][j].distance(samples[i][j + 1]))).fold(0.0, f64::max);
            (samples, spacing)
        });
        let spacing = *spacing;
        let margin = spacing + 0.05 * size;
        let near = |p: Point| p.x >= lo.x - margin && p.x <= hi.x + margin && p.y >= lo.y - margin && p.y <= hi.y + margin && p.z >= lo.z - margin && p.z <= hi.z + margin;
        let (mut imin, mut imax, mut jmin, mut jmax) = (usize::MAX, 0, usize::MAX, 0);
        let (mut by_u, mut by_v) = ([false; N], [false; N]);
        for i in 0..=N {
            for j in 0..=N {
                if near(samples[i][j]) {
                    (imin, imax, jmin, jmax) = (imin.min(i), imax.max(i), jmin.min(j), jmax.max(j));
                    (by_u[i % N], by_v[j % N]) = (true, true);
                }
            }
        }
        // (Round a closed direction, the samples near the other face within an arc of under
        // half of it, as on a torus far larger than the face: that arc, from the sample after
        // the widest gap between them on round to the one before it, a step wider each way.
        // `None` where they run round more of it.)
        let arc = |near: &[bool; N]| -> Option<(f64, f64)> {
            let (mut gap, mut after) = (0, 0);
            for start in (0..N).filter(|&k| near[k]) {
                let run = (1..=N).take_while(|&d| !near[(start + d) % N]).count();
                if run > gap {
                    (gap, after) = (run, start + run + 1);
                }
            }
            (gap > N / 2).then(|| ((after % N) as f64 - 1.0, (after % N + N - gap) as f64))
        };
        if imin == usize::MAX {
            (u0, u1, v0, v1)
        } else {
            let at = |a: f64, b: f64, k: f64| a + (b - a) * k / N as f64;
            let (iu, ju) = if periodic {
                match arc(&by_u) {
                    Some(window) => {
                        periodic = false;
                        window
                    }
                    None => (0.0, N as f64),
                }
            } else {
                (imin.saturating_sub(1) as f64, (imax + 1).min(N) as f64)
            };
            let (iv, jv) = if v_periodic.is_some() {
                match arc(&by_v) {
                    Some(window) => {
                        v_periodic = None;
                        window
                    }
                    None => (0.0, N as f64),
                }
            } else {
                (jmin.saturating_sub(1) as f64, (jmax + 1).min(N) as f64)
            };
            (at(u0, u1, iu), at(u0, u1, ju), at(v0, v1, iv), at(v0, v1, jv))
        }
    };
    // (On a base straight along v, a surface of extrusion or a cylinder, v at a point is its
    // distance along the direction from the base's curve or origin: only the heights the
    // other face's box spans across that direction can be near it, exactly, however large
    // the box is the other ways (a thin cylinder crossing a long extrusion, the sampled
    // window above as wide as the box is long).)
    let unclipped_v = (v0, v1);
    let (v0, v1) = {
        let along = match s {
            Surface::Extrusion(e) if v_periodic.is_none() => {
                let b = crate::geometry::bounds::curve(e.basis(), 0.0);
                Some((Vector::from(e.direction()), (b.min, b.max)))
            }
            Surface::Cylinder(c) if v_periodic.is_none() => Some((Vector::from(c.frame().z()), (c.frame().origin(), c.frame().origin()))),
            _ => None,
        };
        let finite = |p: Point| p.x.is_finite() && p.y.is_finite() && p.z.is_finite();
        match along {
            // (Not against an unbounded face: its box is too.)
            Some(_) if !(finite(other.extent.0) && finite(other.extent.1)) => (v0, v1),
            Some((d, (cmin, cmax))) => {
                let span = |lo: Point, hi: Point| {
                    let ts = (0..8).map(|i| {
                        let corner = Point::new(if i & 1 == 0 { lo.x } else { hi.x }, if i & 2 == 0 { lo.y } else { hi.y }, if i & 4 == 0 { lo.z } else { hi.z });
                        (corner - Point::ORIGIN).dot(d)
                    });
                    ts.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| (a.min(t), b.max(t)))
                };
                // (The other face's surface over its ranges, bounded tightly: its boxes are
                // widened by its grid's spacing, as wide as it is long.)
                let tight = crate::geometry::bounds::surface_within(q, other.u_range.0, other.u_range.1, other.v_range.0, other.v_range.1, 0.0);
                let (olo, ohi) = if finite(tight.min) && finite(tight.max) { span(tight.min, tight.max) } else { (f64::NEG_INFINITY, f64::INFINITY) };
                let (clo, chi) = span(cmin, cmax);
                let (lo, hi) = (olo - chi, ohi - clo);
                // (Widened a little, as the window above: sections are traced a way past.)
                let margin = 0.1 * (hi - lo) + 1e3 * on_tol();
                let (lo, hi) = (lo - margin, hi + margin);
                if !(lo.is_finite() && hi.is_finite() && lo < hi) {
                    (v0, v1)
                } else if hi <= v0 || lo >= v1 {
                    return Vec::new();
                } else {
                    (v0.max(lo), v1.min(hi))
                }
            }
            None => (v0, v1),
        }
    };
    // Traced by marching along the curves, where that is done: seeds sought on the grid's
    // lattice, steps no longer than its cells.
    let marched = || {
        let mut spacing = base.samples.get().map_or(0.0, |s| s.1);
        // (Over the heights clipped to above, the spacing of samples there: those over the
        // whole face, as far apart as it is long, would make the steps as long.)
        if (v0, v1) != unclipped_v {
            const N: usize = 16;
            let at = |i: usize, j: usize| s.point(u0 + (u1 - u0) * i as f64 / N as f64, v0 + (v1 - v0) * j as f64 / N as f64);
            spacing = (0..N).flat_map(|i| (0..N).map(move |j| (i, j))).map(|(i, j)| at(i, j).distance(at(i + 1, j)).max(at(i, j).distance(at(i, j + 1)))).fold(0.0, f64::max) * N as f64 / 64.0;
        }
        let range = super::march::Range { u: (u0, u1), v: (v0, v1), u_period: if periodic { base.u_period } else { None }, v_period: v_periodic, u_wrap: base.u_period, v_wrap: base.v_period };
        // (On a surface of extrusion, as many columns along its curve as make the lattice's
        // cells no longer that way than four times across, but as many as a B-spline curve's
        // spans would have: a short curve swept far, as a letter's outline cast onto a face,
        // has few. The steps as on the whole lattice.)
        let columns = match s {
            Surface::Extrusion(e) => {
                let samples: Vec<Point> = (0..=32).map(|k| e.basis().point(u0 + (u1 - u0) * k as f64 / 32.0)).collect();
                let along = samples.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>();
                let across = (v1 - v0).abs();
                let spans = match e.basis() {
                    Curve::BSpline(b) => (4 * (b.knots().len().max(2) - 1) * b.degree().max(1)).clamp(16, 240),
                    _ => 16,
                };
                if across > 0.0 { ((4.0 * nv as f64 * along / across).ceil() as usize).max(spans).min(nu) } else { nu }
            }
            _ => nu,
        };
        super::march::trace(s, q, range, (columns, nv), spacing * 64.0 / nu.max(nv) as f64, crossings, 10.0 * (base.drift.max(other.drift) + on_tol()), (other.u_range, other.v_range))
    };
    // (Where either surface is free-form, or a surface of extrusion: on its grid of signed
    // distances, as fine as a quadric's, sections are slow to find.)
    let extrusion = |x: &Surface| matches!(x, Surface::Extrusion(_));
    if geom::freeform(s) || geom::freeform(q) || extrusion(s) || extrusion(q) {
        if let Some(chains) = marched() {
            let mut out = Vec::new();
            for super::march::Chain { uv, st, closed } in chains {
                let traced = Traced { uv, u_period: base.u_period, v_period: v_periodic, st: Some(st), base: s.clone(), other: q.clone(), last: Default::default() };
                let points: Vec<Point> = traced.uv.iter().map(|&(u, v)| s.point(u, v)).collect();
                out.push(Section::Sampled(points, closed, Box::new(traced)));
            }
            return out;
        }
    }
    // (On a torus (a surface of revolution of a circle) met by a plane, a cylinder or a cone,
    // as many nodes as make the cells a two-hundredth of the smaller face across, if fewer:
    // the sections there are smooth, and a far finer grid, as the whole surface's is on a
    // small face, takes long to search.)
    let (nu, nv) = match (s, q) {
        (Surface::Revolution(r), Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)) if matches!(r.basis(), Curve::Circle(_)) => {
            let size = base.extent.0.distance(base.extent.1).min(other.extent.0.distance(other.extent.1));
            let cell = size / 200.0;
            let length = |at: &dyn Fn(f64) -> Point| (0..16).map(|k| at(k as f64 / 16.0).distance(at((k + 1) as f64 / 16.0))).sum::<f64>();
            let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
            let along_u = length(&|x| s.point(u0 + (u1 - u0) * x, vm));
            let along_v = length(&|x| s.point(um, v0 + (v1 - v0) * x));
            let count = |l: f64, n: usize| if cell > 0.0 { ((l / cell).ceil() as usize).clamp(16, n) } else { n };
            (count(along_u, nu), count(along_v, nv))
        }
        _ => (nu, nv),
    };
    let coarse = (nu, nv) != grid_size(s);
    // Along the grid, each foot point on a free-form other surface starts the next search.
    let last_foot = std::cell::Cell::new(None);
    let f = |u: f64, v: f64| {
        let (d, foot) = geom::signed_distance_from(q, s.point(u, v), last_foot.get());
        last_foot.set(foot);
        d
    };
    let columns = if periodic { nu } else { nu + 1 };
    let rows = if v_periodic.is_some() { nv } else { nv + 1 };
    let u_at = |i: usize| u0 + (u1 - u0) * i as f64 / nu as f64;
    let v_at = |j: usize| v0 + (v1 - v0) * j as f64 / nv as f64;
    // The grid's points evaluated row by row along u, then the distances in the order the
    // foot points chain.
    let us: Vec<f64> = (0..columns).map(u_at).collect();
    let grid = s.points_on_grid(&us, &(0..rows).map(v_at).collect::<Vec<f64>>());
    // (And kept column by column, as the distances are found: node (i, j) at i·rows + j.)
    let nodes: Vec<Point> = (0..columns).flat_map(|i| grid.iter().map(move |row| row[i])).collect();
    let node = |i: usize, j: usize| nodes[i * rows + j];
    // (Only the signs matter, and a distance moves by no more than the point does: a point
    // farther from the other surface than from a neighbour has the neighbour's sign, a
    // distance at least as far as it less the gap kept for it. Not on a free-form other,
    // whose feet chain.)
    let lipschitz = !geom::freeform(q);
    let margin = 1e3 * on_tol();
    // (Blocks of nodes all far from the other surface, by the distance at the block's middle
    // less how far its points (and their neighbours beyond) reach from it, and farther than
    // the block across: one sign, none of its nodes next to a node of the other.)
    const BLOCK: usize = 8;
    let filled: Vec<Vec<Option<f64>>> = if lipschitz && columns >= 2 * BLOCK && rows >= 2 * BLOCK {
        let mut filled = vec![vec![None; rows]; columns];
        for bi in (0..columns).step_by(BLOCK) {
            for bj in (0..rows).step_by(BLOCK) {
                let (ie, je) = ((bi + BLOCK).min(columns), (bj + BLOCK).min(rows));
                let mut b = crate::math::BoundingBox::EMPTY;
                for i in bi.saturating_sub(1)..(ie + 1).min(columns) {
                    for j in bj.saturating_sub(1)..(je + 1).min(rows) {
                        b.add_point(node(i, j));
                    }
                }
                let c = node((bi + ie) / 2, (bj + je) / 2);
                let (d, _) = geom::signed_distance_from(q, c, None);
                let corner = |k: usize| Point::new(if k & 1 == 0 { b.min.x } else { b.max.x }, if k & 2 == 0 { b.min.y } else { b.max.y }, if k & 4 == 0 { b.min.z } else { b.max.z });
                let reach = d.abs() - (0..8).map(|k| c.distance(corner(k))).fold(0.0, f64::max);
                if reach > margin + (b.max - b.min).length() {
                    for column in &mut filled[bi..ie] {
                        for value in &mut column[bj..je] {
                            *value = Some(reach.copysign(d));
                        }
                    }
                }
            }
        }
        filled
    } else {
        Vec::new()
    };
    let mut values: Vec<Vec<f64>> = Vec::with_capacity(columns);
    for i in 0..columns {
        let mut column = Vec::with_capacity(rows);
        for j in 0..rows {
            if let Some(value) = filled.get(i).and_then(|c| c[j]) {
                column.push(value);
                continue;
            }
            let p = node(i, j);
            if lipschitz {
                let below = (j > 0).then(|| (column[j - 1], node(i, j - 1)));
                let left = (i > 0).then(|| (values[i - 1][j], node(i - 1, j)));
                let (reach, d) = [below, left].into_iter().flatten().map(|(d, q): (f64, Point)| (d.abs() - p.distance(q), d)).fold((0.0, 0.0), |a, b| if b.0 > a.0 { b } else { a });
                if reach > margin {
                    column.push(reach.copysign(d));
                    continue;
                }
            }
            let (d, foot) = geom::signed_distance_from(q, p, last_foot.get());
            last_foot.set(foot);
            column.push(d);
        }
        values.push(column);
    }
    // Whether the distance crosses zero between two neighbouring nodes: of different signs,
    // and near enough the other surface for that. (A distance moves by no more than the
    // point does, here along the base between them, at most a few times their chord: where
    // it is farther at both than that, the signs differ only as feet on the other's bounds
    // give them, the point not square to it there.)
    let near = 10.0 * (base.drift.max(other.drift) + on_tol());
    let crosses = |a: (usize, usize), b: (usize, usize)| {
        let (da, db) = (values[a.0 % columns][a.1 % rows], values[b.0 % columns][b.1 % rows]);
        (da >= 0.0) != (db >= 0.0) && da.abs() + db.abs() <= 2.0 * node(a.0 % columns, a.1 % rows).distance(node(b.0 % columns, b.1 % rows)) + near
    };
    // A root of g on [a, b] (g(a) and g(b) of different signs, zero counting as positive).
    // (Done once a and b are neighbouring numbers, where the steps would not move them,
    // unless the other surface is free-form: each of its distances starts the next.)
    let stateless = !geom::freeform(q);
    let bisect = |g: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64| {
        // (On an analytic other surface, whose distances are smooth: by a bracketed root
        // finder, which closes in on the root as bisection does but in far fewer steps;
        // down to neighbouring numbers, or a zero.)
        if stateless {
            let (ga, gb) = (g(a), g(b));
            if (ga >= 0.0) == (gb >= 0.0) {
                return 0.5 * (a + b);
            }
            return crate::pieces::set40::zero_between(&mut |x| g(x), a, ga, b, gb, 0.0);
        }
        let ga = g(a) >= 0.0;
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            if stateless && m == a {
                break;
            }
            if (g(m) >= 0.0) == ga {
                a = m;
            } else {
                if stateless && m == b {
                    break;
                }
                b = m;
            }
        }
        0.5 * (a + b)
    };
    // Crossing points, keyed by grid edge: (i, j, along u?).
    let mut crossing: HashMap<(usize, usize, bool), (f64, f64)> = HashMap::default();
    let mut point_on = |i: usize, j: usize, along_u: bool| -> (f64, f64) {
        let key = (i % columns, j % rows, along_u);
        *crossing.entry(key).or_insert_with(|| {
            if along_u {
                let v = v_at(j);
                let a = u_at(i);
                (bisect(&|u| f(u, v), a, a + (u1 - u0) / nu as f64), v)
            } else {
                let u = u_at(i);
                (u, bisect(&|v| f(u, v), v_at(j), v_at(j + 1)))
            }
        })
    };
    // Segments between crossing points, cell by cell.
    let cells_u = if periodic { nu } else { nu };
    let mut links: HashMap<(usize, usize, bool), Vec<(usize, usize, bool)>> = HashMap::default();
    let mut link = |a: (usize, usize, bool), b: (usize, usize, bool)| {
        let norm = |k: (usize, usize, bool)| (k.0 % columns, k.1 % rows, k.2);
        let (a, b) = (norm(a), norm(b));
        links.entry(a).or_default().push(b);
        links.entry(b).or_default().push(a);
    };
    for i in 0..cells_u {
        let (here, next) = (&values[i], &values[(i + 1) % columns]);
        for j in 0..nv {
            // (i and j within the nodes' columns and rows.)
            let s00 = here[j] >= 0.0;
            // (No edge crossed where the corners' signs are all the same.)
            let up = if j + 1 == rows { 0 } else { j + 1 };
            if (next[j] >= 0.0) == s00 && (here[up] >= 0.0) == s00 && (next[up] >= 0.0) == s00 {
                continue;
            }
            // Cell edges: bottom, right, top, left.
            let edges = [((i, j, true), crosses((i, j), (i + 1, j))), ((i + 1, j, false), crosses((i + 1, j), (i + 1, j + 1))), ((i, j + 1, true), crosses((i, j + 1), (i + 1, j + 1))), ((i, j, false), crosses((i, j), (i, j + 1)))];
            let crossed: Vec<(usize, usize, bool)> = edges.iter().filter(|e| e.1).map(|e| e.0).collect();
            match crossed.len() {
                2 => link(crossed[0], crossed[1]),
                4 => {
                    // A saddle: the centre's sign tells which corners connect.
                    let centre = f(0.5 * (u_at(i) + u_at(i + 1)), 0.5 * (v_at(j) + v_at(j + 1))) >= 0.0;
                    if centre == s00 {
                        link(crossed[0], crossed[1]);
                        link(crossed[2], crossed[3]);
                    } else {
                        link(crossed[0], crossed[3]);
                        link(crossed[1], crossed[2]);
                    }
                }
                _ => {}
            }
        }
    }
    // Walk the links into polylines, from free ends first, then loops.
    let mut keys: Vec<(usize, usize, bool)> = links.keys().copied().collect();
    keys.sort_unstable();
    let mut used: HashMap<(usize, usize, bool), bool> = HashMap::default();
    let mut out = Vec::new();
    let starts: Vec<(usize, usize, bool)> =
        keys.iter().copied().filter(|k| links[k].len() == 1).chain(keys.iter().copied()).collect();
    for start in starts {
        if used.get(&start).copied().unwrap_or(false) {
            continue;
        }
        let mut chain = vec![start];
        used.insert(start, true);
        let mut current = start;
        let closed = loop {
            let next = links[&current].iter().copied().find(|k| !used.get(k).copied().unwrap_or(false));
            match next {
                Some(k) => {
                    used.insert(k, true);
                    chain.push(k);
                    current = k;
                }
                None => break chain.len() > 2 && links[&current].contains(&start),
            }
        };
        let mut uv: Vec<(f64, f64)> = chain.iter().map(|&(i, j, along)| point_on(i, j, along)).collect();
        // Unwrap u (and a periodic v) along the curve.
        let u_period = base.u_period.unwrap_or(TAU);
        for k in 1..uv.len() {
            let du = uv[k].0 - uv[k - 1].0;
            uv[k].0 -= (du / u_period).round() * u_period * if periodic { 1.0 } else { 0.0 };
            if let Some(period) = v_periodic {
                let dv = uv[k].1 - uv[k - 1].1;
                uv[k].1 -= (dv / period).round() * period;
            }
        }
        if uv.len() >= 2 {
            let mut traced = Traced { uv, u_period: base.u_period, v_period: v_periodic, st: None, base: s.clone(), other: q.clone(), last: Default::default() };
            // (Where it strays from the samples' chords by more than a few ten-thousandths of
            // the other face. The factor is tuned on the tests: finer, a section running along
            // an edge two faces share moves across it, where telling which face it lies in
            // is ill-conditioned.)
            // (On a free-form base, whose grid follows its poles and may be coarse.)
            if geom::freeform(s) {
                traced.uv = traced.densified(closed, 3e-4 * other.extent.0.distance(other.extent.1));
            } else if coarse {
                // (On a torus's grid made coarser: where it strays by more than three
                // thousandths of the chords, with no floor. A hundredth, as above, left a beer mat
                // holder's sections a few ten-thousandths short, its fillets 2% too big; a
                // thousandth, a fillet elsewhere unsound.)
                traced.uv = traced.densified_to(closed, 0.0, 3e-3, 6);
            }
            let points: Vec<Point> = traced.uv.iter().map(|&(u, v)| s.point(u, v)).collect();
            out.push(Section::Sampled(points, closed, Box::new(traced)));
        }
    }
    out
}

/// Whether surfaces `a` and `b` touch at `p` (on both, their normals parallel) crossing each
/// other there: the difference of their curvatures is indefinite, so that their section is
/// two branches crossing in `p` (not a curve along which they touch, as a fillet and its
/// face, nor `p` alone).
/// The closest points of two curves from `(u, s)`, by Gauss-Newton on both parameters
/// within their ranges: where they cross, their crossing (quadratically, at any angle); kept
/// only where it brings them nearer.
pub(super) fn closest_points(a: &Curve, (a0, a1): (f64, f64), b: &Curve, (b0, b1): (f64, f64), (mut u, mut s): (f64, f64)) -> (f64, f64) {
    let clamp = |x: f64, lo: f64, hi: f64| x.clamp(lo.min(hi), lo.max(hi));
    let mut gap = a.point(u).distance(b.point(s));
    for _ in 0..30 {
        let ((x, ta), (y, tb)) = (a.d1(u), b.d1(s));
        let r = x - y;
        let (p, q, w) = (ta.dot(ta), ta.dot(tb), tb.dot(tb));
        let det = p * w - q * q;
        if !(det.abs() > 1e-300) {
            break;
        }
        // (r + ta du - tb ds) square to both tangents.
        let (f, g) = (-r.dot(ta), r.dot(tb));
        let (du, ds) = ((f * w + q * g) / det, (q * f + p * g) / det);
        let (nu, ns) = (clamp(u + du, a0, a1), clamp(s + ds, b0, b1));
        let next = a.point(nu).distance(b.point(ns));
        if !(next < gap) {
            break;
        }
        (u, s, gap) = (nu, ns, next);
        if gap <= 1e-15 {
            break;
        }
    }
    (u, s)
}

/// The normal curvature of surface `s` at its point of parameters `[u, v]` along the tangent
/// direction `w`, as seen along `n` (positive where the surface turns towards `n`); `None`
/// where its parametrization is singular there.
fn normal_curvature(s: &Surface, [u, v]: geom::Uv, n: Vector, w: Vector) -> Option<f64> {
    use crate::geometry::ParametricSurface;
    let d = s.d2(u, v);
    let (e, f, g) = (d.du.dot(d.du), d.du.dot(d.dv), d.dv.dot(d.dv));
    let det = e * g - f * f;
    if !(det.abs() > 1e-300) {
        return None;
    }
    // w = α du + β dv (w is tangent).
    let (wu, wv) = (w.dot(d.du), w.dot(d.dv));
    let (alpha, beta) = ((g * wu - f * wv) / det, (e * wv - f * wu) / det);
    let second = (d.duu * (alpha * alpha) + d.duv * (2.0 * alpha * beta) + d.dvv * (beta * beta)).dot(n);
    let first = (d.du * alpha + d.dv * beta).length_squared();
    (first > 1e-300).then(|| second / first)
}

fn touching_across(a: &Surface, b: &Surface, p: Point) -> bool {
    // (Each surface's parameters of the point found once, for its normal and curvatures.)
    let (uv_a, n) = geom::uv_and_normal_at_point(a, p);
    let (uv_b, nb) = geom::uv_and_normal_at_point(b, p);
    if n.cross(nb).length() > 1e-3 {
        return false;
    }
    let e1 = {
        let x = if n.x.abs() < 0.9 { Vector::new(1.0, 0.0, 0.0) } else { Vector::new(0.0, 1.0, 0.0) };
        let x = x - n * x.dot(n);
        x * (1.0 / x.length())
    };
    let e2 = n.cross(e1);
    let diff = |w: Vector| -> Option<f64> { Some(normal_curvature(a, uv_a, n, w)? - normal_curvature(b, uv_b, n, w)?) };
    let (Some(h11), Some(h22), Some(hd)) = (diff(e1), diff(e2), diff((e1 + e2) * std::f64::consts::FRAC_1_SQRT_2)) else {
        return false;
    };
    // κ(d) for d = (e1 + e2)/√2 is (h11 + 2 h12 + h22) / 2.
    let h12 = hd - 0.5 * (h11 + h22);
    let size = h11 * h11 + h22 * h22 + 2.0 * h12 * h12;
    // (Not the same surface twice, where the difference is rounding.)
    size.sqrt() > 1e-9 && h11 * h22 - h12 * h12 < -1e-3 * size
}

/// Where `f` is least between `lo` and `hi` (about one minimum there), by `steps` golden
/// sections: each narrows the bracket to 0.618 of itself, keeping one of its two points
/// inside the bracket and the value there, so that it takes one new value of `f`. The
/// bracket's middle.
fn golden_minimum(f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64, steps: usize) -> f64 {
    let ratio = 0.618_033_988_749_895;
    let (mut x1, mut x2) = (hi - ratio * (hi - lo), lo + ratio * (hi - lo));
    let (mut f1, mut f2) = (f(x1), f(x2));
    for step in 0..steps {
        let lower = f1 < f2;
        if lower {
            (hi, x2, f2) = (x2, x1, f1);
            x1 = hi - ratio * (hi - lo);
        } else {
            (lo, x1, f1) = (x1, x2, f2);
            x2 = lo + ratio * (hi - lo);
        }
        if step + 1 < steps {
            if lower {
                f1 = f(x1);
            } else {
                f2 = f(x2);
            }
        }
    }
    0.5 * (lo + hi)
}

/// How far a sampled curve may stray from its stretch between samples `i` and `i + 1` of
/// `points`, by how its neighbouring stretches turn from it. The curve leaves each sample
/// along a direction turned from the stretch by no more than the stretch beyond turns from it
/// (each stretch runs in the curve's mean direction over it), and, turning one way between
/// two samples, keeps within the triangle on the stretch that those directions make: its apex,
/// at angles `α` and `β` at the ends of a stretch of length `L`, lies `L / (cot α + cot β)`
/// from it, no more than `L / 2 · tan` of the larger. That holds where the curve runs
/// smoothly and where branches meet in a corner between the samples alike (the corner the
/// apex). Unbounded where a stretch beyond is missing (the end of an open curve) or turns by
/// a right angle or more.
fn bend_room(points: &[Point], i: usize, closed: bool) -> f64 {
    let n = points.len();
    let (a, b) = (points[i], points[(i + 1) % n]);
    let before = if i > 0 { Some(points[i - 1]) } else if closed { Some(points[n - 1]) } else { None };
    let after = if i + 2 < n { Some(points[i + 2]) } else if closed { Some(points[(i + 2) % n]) } else { None };
    let (Some(before), Some(after)) = (before, after) else { return f64::INFINITY };
    let chord = b - a;
    let length = chord.length();
    let cosine = |u: Vector, v: Vector| u.dot(v) / (u.length() * v.length());
    let turned = [cosine(a - before, chord), cosine(after - b, chord)];
    // (A stretch beyond of no length, or turned square or back, gives no direction to bound
    // the curve by.)
    if turned.iter().any(|c| !(*c > 0.0)) {
        return f64::INFINITY;
    }
    let tangent = turned.iter().map(|&c| (1.0 - c * c).max(0.0).sqrt() / c).fold(0.0, f64::max);
    0.5 * length * tangent
}

/// The distance from `p` to the segment `ab`, and the parameter of the closest point.
pub(super) fn segment_gap(a: Point, b: Point, p: Point) -> (f64, f64) {
    let ab = b - a;
    let s = ((p - a).dot(ab) / ab.length_squared().max(1e-300)).clamp(0.0, 1.0);
    ((a + ab * s).distance(p), s)
}

/// Branches joined end to end into chains: open ones from a free end, then closed loops.
fn chains(curves: &intersect::QuadricCurves) -> Vec<Section> {
    let n = curves.curves.len();
    let mut used = vec![false; n];
    let mut out = Vec::new();
    // Walk from branch `start`, entered at its `start_end` (0 = start, 1 = end).
    let walk = |start: usize, from_end: usize, used: &mut Vec<bool>| {
        let mut chain = Vec::new();
        let (mut current, mut entered) = (start, from_end);
        loop {
            used[current] = true;
            chain.push((curves.curves[current].clone(), entered == 1));
            let exit = 1 - entered;
            match curves.joins[current][exit] {
                Some(next) if !used[next] => {
                    // Joined branches meet at the same angle: entered at the matching end.
                    let at = |i: usize, e: usize| if e == 0 { curves.curves[i].domain().0 } else { curves.curves[i].domain().1 };
                    let angle = at(current, exit);
                    let near = |x: f64| ((x - angle).rem_euclid(TAU)).min((angle - x).rem_euclid(TAU));
                    entered = if near(at(next, 0)) <= near(at(next, 1)) { 0 } else { 1 };
                    current = next;
                }
                Some(next) => return (chain, next == start),
                None => return (chain, false),
            }
        }
    };
    for i in 0..n {
        if used[i] {
            continue;
        }
        let free = curves.joins[i].iter().position(|j| j.is_none());
        let full = {
            let (a, b) = curves.curves[i].domain();
            b - a >= TAU - 1e-9
        };
        if full {
            used[i] = true;
            out.push(Section::Chain(vec![(curves.curves[i].clone(), false)], true, ChainSamples::default()));
            continue;
        }
        if let Some(e) = free {
            let (chain, closed) = walk(i, e, &mut used);
            out.push(Section::Chain(chain, closed, ChainSamples::default()));
        }
    }
    for i in 0..n {
        if !used[i] {
            let (chain, closed) = walk(i, 0, &mut used);
            out.push(Section::Chain(chain, closed, ChainSamples::default()));
        }
    }
    out
}

impl Graph {
    /// Splits edges where they meet faces of the other operand, recording the meeting
    /// points on those faces, and the edges lying on their surfaces.
    pub fn intersect_edges_with_faces(&mut self) {
        /// Where an edge meets a face of the other operand.
        enum Meeting {
            /// A degenerate edge's vertex lies on the face.
            Vertex(usize),
            /// The edge lies on the face's surface.
            On,
            /// The edge crosses the face at these parameters and points (and, where it meets
            /// the face at its boundary, within the tolerances of a boundary edge, that edge
            /// and its parameter: both split at one vertex).
            At(Vec<(f64, Point, Option<(usize, f64)>)>),
        }
        // Each edge's meetings, found for all edges at once (locating points reads the
        // operands' own edges and vertices, which this does not change); then recorded in
        // order.
        let edges: Vec<usize> = (0..self.edges.len()).filter(|&ei| self.edges[ei].operand.is_some()).collect();
        // Each edge's own faces (of its operand).
        let mut own_faces: Vec<Vec<usize>> = vec![Vec::new(); self.edges.len()];
        for (fi, face) in self.faces.iter().enumerate() {
            for u in &face.boundary {
                if !own_faces[u.edge].contains(&fi) {
                    own_faces[u.edge].push(fi);
                }
            }
        }
        let found = crate::parallel::map(&edges, |&ei| {
            let edge = &self.edges[ei];
            let operand = edge.operand.expect("an operand's edge");
            let mut meetings = Vec::new();
            for fi in self.index().faces_overlapping_others(operand, &edge.bbox) {
                let face = &self.faces[fi];
                let Some(curve) = &edge.curve else {
                    let p = self.vertices.points[edge.start];
                    if geom::signed_distance(&face.surface, p).abs() <= on_tol() && face.locate(p, &self.edges, &self.vertices) != Location::Outside {
                        meetings.push((fi, Meeting::Vertex(edge.start)));
                    }
                    continue;
                };
                // (Clear of a free-form face's grid of boxes: no contact, without the search.)
                if geom::freeform(&face.surface) && clear_of_face(face, curve, edge.first, edge.last, edge.tolerance) {
                    continue;
                }
                // (An edge lying along a free-form face over a stretch, not all along it (as a
                // circle across a thread's crest, that strip of a cylinder): on it there, as
                // far as it is split where it crosses the face's boundary; and met where it
                // crosses the surface elsewhere.)
                let contact = match surface_contact(curve, edge.first, edge.last, &face.surface, edge.tolerance) {
                    Contact::Along(ts) => {
                        if geom::freeform(&face.surface) {
                            meetings.push((fi, Meeting::On));
                        }
                        Contact::At(ts)
                    }
                    contact => contact,
                };
                match contact {
                    Contact::Along(_) => unreachable!("taken as met above"),
                    Contact::On => meetings.push((fi, Meeting::On)),
                    // (An edge of a face on the very surface of this one lies on it as far as
                    // it strays from its own face's: a fitted section bounding a face cut to
                    // a surface strays from it between its fit points by more than its
                    // tolerance says.)
                    // (Only where the edge's middle, one of the points `farthest` takes, is that
                    // close to the face: a quick test, most edges near a face being clear of it.)
                    Contact::At(_)
                        if geom::signed_distance(&face.surface, curve.point(0.5 * (edge.first + edge.last))).abs() <= 1e3 * on_tol() + on_tol()
                            && own_faces[ei].iter().any(|&own| {
                            let own = &self.faces[own];
                            let strays = farthest(curve, edge.first, edge.last, &own.surface);
                            strays <= 1e3 * on_tol() && coincide(own, face) && farthest(curve, edge.first, edge.last, &face.surface) <= strays + on_tol()
                        }) =>
                    {
                        meetings.push((fi, Meeting::On))
                    }
                    Contact::At(ts) => {
                        let ts = if edge.free { stretch_ends(curve, edge.first, edge.last, &face.surface, ts) } else { ts };
                        // (An edge may meet a face just past its boundary, by as far as the
                        // face's edges stray from it: tolerant edges read from a file.)
                        let at = ts
                            .into_iter()
                            .map(|t| (t, curve.point(t)))
                            .filter_map(|(t, p)| {
                                let location = face.locate(p, &self.edges, &self.vertices);
                                // (Inside, but met at a shallow angle (the edge lying nearly
                                // along the surface, as where a face tangent to the edge's own
                                // meets it), so found only roughly along the edge: where a
                                // boundary edge passes within the tolerances that near, the
                                // edge meets the face there, on its boundary (one vertex with
                                // its meeting the face across that edge).)
                                if location == Location::Inside {
                                    // (Or within a free-form face's own tolerance of its
                                    // boundary, crossing a boundary edge there: one vertex for
                                    // both, as on the boundary below. As where mirrored plates'
                                    // offset edges cross in the plane between them, each
                                    // meeting the other's wall only a little apart.)
                                    if geom::freeform(&face.surface) && face.drift > on_tol() && face.near_boundary(p, face.drift, &self.edges, &self.vertices) {
                                        if let Some(crossing @ (_, _, Some(_))) = self.meeting_at_boundary(curve, edge.first, edge.last, t, face, face.drift.min(1e3 * on_tol())) {
                                            return Some(crossing);
                                        }
                                    }
                                    let snapped = self.meeting_at_boundary(curve, edge.first, edge.last, t, face, 0.0).filter(|m| m.2.is_none() && m.1.distance(p) <= 1e3 * on_tol());
                                    return Some(snapped.unwrap_or((t, p, None)));
                                }
                                // (On its boundary, or near it: a boundary edge passing within
                                // the tolerances is met there too; on a free-form face at any
                                // angle, within the face's own tolerance where that is wider
                                // (at most a thousand times the classifying distance), as
                                // where the rims of two filled faces' walls cross.)
                                if location == Location::Boundary || (face.drift > on_tol() && face.near_boundary(p, face.drift, &self.edges, &self.vertices)) {
                                    let within = if geom::freeform(&face.surface) && face.drift > on_tol() { face.drift.min(1e3 * on_tol()) } else { 0.0 };
                                    return match self.meeting_at_boundary(curve, edge.first, edge.last, t, face, within) {
                                        Some(crossing @ (_, _, Some(_))) => Some(crossing),
                                        _ => Some((t, p, None)),
                                    };
                                }
                                self.meeting_at_boundary(curve, edge.first, edge.last, t, face, 0.0)
                            })
                            .collect();
                        meetings.push((fi, Meeting::At(at)));
                    }
                }
            }
            meetings
        });
        for (&ei, meetings) in edges.iter().zip(found) {
            for (fi, meeting) in meetings {
                match meeting {
                    Meeting::Vertex(v) => self.faces[fi].vertices_on.push(v),
                    Meeting::On => self.faces[fi].on_edges.push(ei),
                    Meeting::At(at) => {
                        for (t, p, crossing) in at {
                            match crossing {
                                Some((other, s)) => {
                                    // (As far off the surfaces as the edges are apart there.)
                                    let gap = self.edges[other].point(s, &self.vertices).distance(p);
                                    let within = 2.0 * gap + on_tol();
                                    // (The vertex either edge has there already, from the
                                    // other's meeting this one's face: one for both.)
                                    let known = [ei, other].iter().flat_map(|&e| self.edges[e].splits.iter().map(|&(_, v)| v)).find(|&v| self.vertices.points[v].distance(p) <= within);
                                    let v = match known {
                                        Some(v) => {
                                            let q = self.vertices.points[v];
                                            let (a, b) = (&self.edges[ei], &self.edges[other]);
                                            let (t, s) = (geom::project(a.curve.as_ref().unwrap(), a.first, a.last, q).0, geom::project(b.curve.as_ref().unwrap(), b.first, b.last, q).0);
                                            self.add_split(ei, t, v);
                                            self.add_split(other, s, v);
                                            v
                                        }
                                        None => self.add_crossing(ei, t, other, s),
                                    };
                                    self.faces[fi].vertices_on.push(v);
                                    let allowance = self.loose_vertices.entry(v).or_insert(0.0);
                                    *allowance = allowance.max(within);
                                }
                                None => {
                                    // (Within as far as either strays of an end of the edge or
                                    // a corner of the face, up to twice the classifying
                                    // distance (a vertex only just off the face it was cut
                                    // to): that vertex is where it meets the face, not a
                                    // second one beside it.)
                                    let reach = self.faces[fi].drift.max(self.edges[ei].tolerance).min(2.0 * on_tol());
                                    let corners = self.faces[fi].boundary.iter().flat_map(|u| [self.edges[u.edge].start, self.edges[u.edge].end]);
                                    let end = [self.edges[ei].start, self.edges[ei].end].into_iter().chain(corners).map(|v| (v, self.vertices.points[v].distance(p))).filter(|&(_, d)| d > on_tol() && d <= reach).min_by(|a, b| a.1.total_cmp(&b.1));
                                    let v = match end {
                                        Some((v, _)) => v,
                                        None => self.vertices.add(p),
                                    };
                                    self.add_split(ei, t, v);
                                    self.faces[fi].vertices_on.push(v);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// Splits two edges where they cross (at `t` on `e1`, `s` on `e2`). Where they cross at
    /// a small angle the point is found only roughly along them (by the tolerance over the
    /// angle's sine): an end vertex of either within that is where they meet.
    fn add_crossing(&mut self, e1: usize, t: f64, e2: usize, s: f64) -> usize {
        let p = self.edges[e1].point(t, &self.vertices);
        let (Some(c1), Some(c2)) = (self.edges[e1].curve.clone(), self.edges[e2].curve.clone()) else {
            let v = self.vertices.add(p);
            self.add_split(e1, t, v);
            self.add_split(e2, s, v);
            return v;
        };
        let (d1, d2) = (c1.d1(t).1, c2.d1(s).1);
        let sine = d1.cross(d2).length() / (d1.length() * d2.length()).max(1e-300);
        let reach = (on_tol() / sine.max(1e-12)).min(1e2 * on_tol());
        let ends = [self.edges[e1].start, self.edges[e1].end, self.edges[e2].start, self.edges[e2].end];
        // (Or farther, where they touch there: curves tangent where they meet (as where a
        // surface tangent to another meets a third) run within the tolerance of each other
        // for a while, the point found anywhere along that. An end within a little of the
        // edges' lengths, with both curves through it and within the tolerance of each other
        // all the way to it, is where they meet.)
        let (a, b) = (&self.edges[e1], &self.edges[e2]);
        let short = a.bbox.0.distance(a.bbox.1).min(b.bbox.0.distance(b.bbox.1));
        let touching = |q: Point| {
            let (tq, dq) = geom::project(&c1, a.first, a.last, q);
            dq <= 2.0 * on_tol()
                && geom::project(&c2, b.first, b.last, q).1 <= 2.0 * on_tol()
                && (1..8).all(|k| geom::project(&c2, b.first, b.last, c1.point(t + (tq - t) * k as f64 / 8.0)).1 <= 2.0 * on_tol())
        };
        let snapped = ends
            .into_iter()
            .map(|v| (v, self.vertices.points[v].distance(p)))
            .filter(|&(v, d)| d <= reach || (d <= (1e-3 * short).min(1e4 * on_tol()) && touching(self.vertices.points[v])))
            .min_by(|a, b| a.1.total_cmp(&b.1));
        match snapped {
            Some((v, _)) => {
                let q = self.vertices.points[v];
                let (t, s) = {
                    let (a, b) = (&self.edges[e1], &self.edges[e2]);
                    (geom::project(&c1, a.first, a.last, q).0, geom::project(&c2, b.first, b.last, q).0)
                };
                self.add_split(e1, t, v);
                self.add_split(e2, s, v);
                v
            }
            None => {
                let v = self.vertices.add(p);
                self.add_split(e1, t, v);
                self.add_split(e2, s, v);
                v
            }
        }
    }

    /// Records a split point on an edge (ignoring its own end vertices: an edge does not
    /// pass through them again).
    /// Vertex `v`, put on edge `ei` by a section ending on it, put on the edges of the other
    /// operand lying along `ei` (on the same line or circle) through it too: where the two
    /// operands' faces meet along one edge each has (two blocks side by side, their faces
    /// touching there), a section met only one of them, and the other, left whole, did not
    /// match its pieces. (Not on an edge a section ended on near there itself: each has its
    /// own vertex there, and both on each would leave a sliver between them.)
    fn split_coincident(&mut self, ei: usize, v: usize) {
        let (Some(curve), operand) = (self.edges[ei].curve.clone(), self.edges[ei].operand) else { return };
        let p = self.vertices.points[v];
        for j in 0..self.edges.len() {
            let e = &self.edges[j];
            if j == ei || e.operand.is_none() || e.operand == operand || v == e.start || v == e.end {
                continue;
            }
            let Some(c) = &e.curve else { continue };
            // (Or one ellipse, as where a revolved cap is set on a lofted blade's end: there the
            // edges still cross where their stretches in common end, found as for any curves.)
            if !(same_carrier(&curve, c) || same_ellipse(&curve, c)) {
                continue;
            }
            let (s, d) = geom::project(c, e.first, e.last, p);
            let inside = s > e.first.min(e.last) + 1e-9 && s < e.first.max(e.last) - 1e-9;
            let reach = 1e-3 * c.point(e.first).distance(c.point(e.last));
            if d <= on_tol() && inside && !e.splits.iter().any(|&(_, w)| self.vertices.points[w].distance(p) <= reach) {
                self.add_split(j, s, v);
            }
        }
    }

    /// Drops the split points of coincident edges found nowhere else: a vertex no edge ends
    /// at, splitting only edges on one ellipse (the two operands' edges along it, as a cap
    /// revolved onto a lofted blade's elliptic end: met all along where they are searched for
    /// crossings, each point found splitting both). The edges are left whole there, a few
    /// pieces each where they end, not hundreds.
    pub fn drop_spurious_splits(&mut self) {
        let mut ending: crate::hashing::FastSet<usize> = Default::default();
        for e in &self.edges {
            ending.insert(e.start);
            ending.insert(e.end);
        }
        let mut split_at: HashMap<usize, Vec<usize>> = HashMap::default();
        for (ei, e) in self.edges.iter().enumerate() {
            for &(_, v) in &e.splits {
                split_at.entry(v).or_default().push(ei);
            }
        }
        let mut drop: crate::hashing::FastSet<usize> = Default::default();
        for (v, edges) in &split_at {
            if ending.contains(v) || edges.len() < 2 {
                continue;
            }
            let curves: Option<Vec<&Curve>> = edges.iter().map(|&e| self.edges[e].curve.as_ref()).collect();
            let Some(curves) = curves else { continue };
            let first = &self.edges[edges[0]];
            if curves.iter().all(|c| same_ellipse(curves[0], c)) || edges.iter().all(|&e| on_one_circle(first, &self.edges[e])) {
                drop.insert(*v);
            }
        }
        if drop.is_empty() {
            return;
        }
        for e in &mut self.edges {
            e.splits.retain(|&(_, v)| !drop.contains(&v));
        }
    }

    pub fn add_split(&mut self, ei: usize, t: f64, v: usize) {
        let e = &mut self.edges[ei];
        if v == e.start || v == e.end {
            return;
        }
        if !e.splits.iter().any(|&(_, w)| w == v) {
            e.splits.push((t, v));
        }
    }

    /// Splits edges of the two operands where they cross, when one of them is not on a face
    /// (crossings of edges on faces are found from the faces).
    pub fn intersect_free_edges(&mut self) {
        let mut crossings: Vec<(usize, usize, f64, f64)> = Vec::new();
        for (i, j) in self.index().edge_pairs() {
            let (a, b) = (&self.edges[i], &self.edges[j]);
            {
                if !(a.free || b.free) {
                    continue;
                }
                // Within the edges' default tolerances: curves passing closer than on_tol but
                // further than that only come near.
                for (t, s) in edge_crossings(a, b, 2.0 * TOL) {
                    crossings.push((i, j, t, s));
                }
            }
        }
        for (e1, e2, t, s) in crossings {
            self.add_crossing(e1, t, e2, s);
        }
    }

    /// Where an edge meeting a face's surface at a shallow angle (lying nearly along it)
    /// meets the face itself, found just outside the face: the meeting point is found only
    /// within the tolerance over the sine of that angle along the surface, so where the face's
    /// boundary is that near, the edge meets it there: at the edge's point nearest the
    /// boundary edge, where the two pass within the tolerance (as where two faces lying
    /// nearly on one another have their edges cross), the boundary edge given to be split
    /// there too. So too at any angle where the boundary edge passes `within` (the face's
    /// own tolerance, met on or near its boundary): the edges cross there, one vertex
    /// splitting both. `None` otherwise.
    fn meeting_at_boundary(&self, curve: &Curve, first: f64, last: f64, t: f64, face: &Face, within: f64) -> Option<(f64, Point, Option<(usize, f64)>)> {
        let p = curve.point(t);
        let tangent = curve.d1(t).1;
        let n = face.outward_normal(p);
        let (a, b) = (tangent.length(), n.length());
        if !(a > 0.0 && b > 0.0) {
            return None;
        }
        let sine = (tangent.dot(n) / (a * b)).abs();
        let tangent = sine < TANGENT_SINE;
        if !tangent && within <= 0.0 {
            return None;
        }
        let reach = if tangent { on_tol() / sine.max(1e-6) } else { 0.0 }.max(within);
        // The nearest boundary edge of the face, and the closest points of the two curves
        // (alternate projections from `p`).
        let nearest = face
            .boundary
            .iter()
            .filter(|b| b.bounds)
            .filter_map(|b| {
                let e = &self.edges[b.edge];
                let c = e.curve.as_ref()?;
                let (s, d) = geom::project(c, e.first, e.last, p);
                Some((d, b.edge, s))
            })
            .min_by(|x, y| x.0.total_cmp(&y.0))?;
        if nearest.0 > reach {
            return None;
        }
        let other = &self.edges[nearest.1];
        let other_curve = other.curve.as_ref()?;
        let (mut s, mut u) = (nearest.2, t);
        for _ in 0..16 {
            let before = (u, s);
            u = geom::project(curve, first, last, other_curve.point(s)).0;
            s = geom::project(other_curve, other.first, other.last, curve.point(u)).0;
            // (A round leaving both as they were: so would the next.)
            if (u, s) == before {
                break;
            }
        }
        // (Then, on a free-form face whose edges stray from it by more than the classifying
        // distance, where they run at a slight angle, Gauss-Newton on both at once: alternate
        // projections close in on a crossing by only the square of the cosine of the curves'
        // angle each round, hardly at all at a slight one (mirrored plates' offset edges in
        // the plane between them, at 0.03), stopping well short of it.)
        let (da, db) = (curve.d1(u).1, other_curve.d1(s).1);
        if geom::freeform(&face.surface) && face.drift > on_tol() && da.cross(db).length() < 0.1 * da.length() * db.length() {
            (u, s) = closest_points(curve, (first, last), other_curve, (other.first, other.last), (u, s));
        }
        let (x, y) = (curve.point(u), other_curve.point(s));
        let gap = x.distance(y);
        // (Within the boundary edge's tolerance, or the tolerance over the sine of the angle
        // the edge meets the face's surface at (as the rims of two faces lying nearly on one
        // another, passing a hair apart where they would cross): one vertex splits both. At
        // most a thousandth, and only on a free-form face (an edge lying along an exact one
        // is found on it as such).)
        // (Within the boundary edge's own tolerance, or where the edge comes nearest it at an
        // end of it (passing a corner of the face, not crossing an edge): the edge's point
        // only.)
        let at_end = [other.start, other.end].iter().any(|&v| self.vertices.points[v].distance(y) <= gap.max(on_tol()));
        if gap <= on_tol().max(other.tolerance) {
            return Some((u, x, None));
        }
        if at_end {
            return None;
        }
        let loose = if tangent && geom::freeform(&face.surface) { (on_tol() / sine.max(1e-6)).min(1e-3) } else { 0.0 };
        // (The face's own tolerance only up to a thousandth of the shorter edge: a short
        // edge passing a little off the boundary edge, as the walls' corner edges of two
        // mirrored plates meeting at a cell's corner, crosses the face there, not the
        // boundary edge; split at that point, it would be cut off its own curve.)
        let short = curve.point(first).distance(curve.point(last)).min(other_curve.point(other.first).distance(other_curve.point(other.last)));
        let within = within.min(1e-3 * short);
        (gap <= loose.max(other.tolerance).max(within)).then_some((u, x, Some((nearest.1, s))))
    }

    /// Edges lying on a face of the other operand cross its boundary edges: splits both
    /// there.
    pub fn intersect_edges_on_faces(&mut self) {
        // The pairs of edges whose boxes meet, in order; their crossings found on the pool.
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        for face in &self.faces {
            // (With many edges both ways, the boundary's edges in a tree over their boxes;
            // those met taken in the boundary's order all the same.)
            let tree = (face.on_edges.len() * face.boundary.len() > 1024)
                .then(|| crate::math::Bvh::new(&face.boundary.iter().map(|b| super::graph::to_box(&self.edges[b.edge].bbox)).collect::<Vec<_>>()));
            let mut near: Vec<usize> = Vec::new();
            for &ei in &face.on_edges {
                near.clear();
                match &tree {
                    Some(tree) => {
                        near.extend(tree.overlapping(&super::graph::to_box(&self.edges[ei].bbox)));
                        near.sort_unstable();
                    }
                    None => near.extend(0..face.boundary.len()),
                }
                for &k in &near {
                    let b = &face.boundary[k];
                    let (e1, e2) = (&self.edges[ei], &self.edges[b.edge]);
                    if !geom::boxes_overlap(&e1.bbox, &e2.bbox) {
                        continue;
                    }
                    pairs.push((ei, b.edge));
                }
            }
        }
        let edges = &self.edges;
        let found = crate::parallel::map(&pairs, |&(e1, e2)| edge_crossings(&edges[e1], &edges[e2], on_tol()));
        for (&(e1, e2), crossings) in pairs.iter().zip(found) {
            for (t, s) in crossings {
                self.add_crossing(e1, t, e2, s);
            }
        }
    }

    /// Every vertex lying on an edge (away from its ends) splits it, so that both
    /// operands agree on their meeting points.
    pub fn share_vertices(&mut self) {
        // The vertices as points in a tree, to find those in each edge's box.
        let points: Vec<crate::math::BoundingBox> = self.vertices.points.iter().map(|&p| crate::math::BoundingBox::new(p, p)).collect();
        let tree = crate::math::Bvh::new(&points);
        for ei in 0..self.edges.len() {
            let e = &self.edges[ei];
            let Some(curve) = &e.curve else { continue };
            let mut found = Vec::new();
            let mut near = tree.overlapping(&super::graph::to_box(&e.bbox));
            near.sort_unstable();
            for v in near {
                let p = self.vertices.points[v];
                if v == e.start || v == e.end {
                    continue;
                }
                let (t, d) = geom::project(curve, e.first, e.last, p);
                if d <= on_tol() {
                    found.push((t, v));
                }
            }
            for (t, v) in found {
                self.add_split(ei, t, v);
            }
        }
    }

    /// Section edges on a face, where it meets faces of two other operands, cross where all
    /// three meet: splits them there (with more than two operands; with two, such points
    /// lie on an operand's edge, found from it).
    pub fn intersect_sections(&mut self) {
        let mut owners: Vec<Vec<usize>> = vec![Vec::new(); self.edges.len()];
        for (fi, face) in self.faces.iter().enumerate() {
            for &e in &face.sections {
                owners[e].push(fi);
            }
        }
        let partner = |e: usize, fi: usize| owners[e].iter().copied().find(|&g| g != fi);
        let mut crossings: Vec<(usize, usize, f64, f64)> = Vec::new();
        for (fi, face) in self.faces.iter().enumerate() {
            for (a, &e1) in face.sections.iter().enumerate() {
                for &e2 in &face.sections[a + 1..] {
                    let (Some(g1), Some(g2)) = (partner(e1, fi), partner(e2, fi)) else { continue };
                    if self.faces[g1].operand == self.faces[g2].operand {
                        continue;
                    }
                    let (x, y) = (&self.edges[e1], &self.edges[e2]);
                    if !geom::boxes_overlap(&x.bbox, &y.bbox) {
                        continue;
                    }
                    for (t, u) in edge_crossings(x, y, on_tol()) {
                        crossings.push((e1, e2, t, u));
                    }
                }
            }
        }
        for (e1, e2, t, u) in crossings {
            self.add_crossing(e1, t, e2, u);
        }
    }

    /// Section edges: where faces of the two operands meet, inside both.
    pub fn intersect_faces(&mut self) {
        let pairs = self.index().face_pairs();
        // Each pair's section curves, and where they cross each other (two ellipses of equal
        // cylinders), found for all pairs at once; then added in order.
        let found = crate::parallel::map(&pairs, |&(fa, fb)| {
            // (Where edges of either meet the other, in both boxes: points the sections pass.)
            let (x, y) = (&self.faces[fa], &self.faces[fb]);
            let crossings: Vec<Point> = x.vertices_on.iter().chain(&y.vertices_on).map(|&v| self.vertices.points[v]).filter(|&p| geom::box_contains(&x.bbox, p) && geom::box_contains(&y.bbox, p)).collect();
            // (Free-form faces near each other by their boxes, clear of each other by their
            // grids': no section, without the search.)
            if (geom::freeform(&x.surface) || geom::freeform(&y.surface)) && faces_clear(x, y) {
                return (Vec::new(), Vec::new());
            }
            // (And beside the corners where they cross at an edge they share, a branch running
            // from each across them: past where they are within the tolerance of each other.)
            let corners = if crossings.is_empty() { Vec::new() } else { self.crossings_at_shared_edges(fa, fb, &self.edges_on_other(fa, fb)) };
            let beside_corners = corners.iter().flat_map(|&(p, radius, across)| [2.0, -2.0].map(|k| (p + across * (k * radius), 2.0 * radius))).collect();
            let mut curves = sections(x, y, &super::march::Seeded { crossings, beside_corners });
            for &(p, radius, _) in &corners {
                drop_traced_twice(&mut curves, p, radius);
            }
            // (Chains' samples, needed for each below: found here, for all pairs at once.)
            for c in &curves {
                c.sample_chain();
            }
            // Each curve's box (from samples, grown by their spacing): curves whose boxes are
            // apart do not cross (nearly tangent surfaces can give many short curves). (Only
            // where there are two curves at least to cross.)
            let boxes: Vec<crate::math::BoundingBox> = curves
                .iter()
                .take(if curves.len() < 2 { 0 } else { curves.len() })
                .map(|c| {
                    let (lo, hi) = c.range();
                    let points: Vec<Point> = (0..=64).map(|i| c.point(lo + (hi - lo) * i as f64 / 64.0)).collect();
                    let spacing = points.windows(2).map(|w| w[0].distance(w[1])).fold(0.0, f64::max);
                    let mut b = crate::math::BoundingBox::EMPTY;
                    for p in points {
                        b.add_point(p);
                    }
                    b.enlarged(spacing + on_tol())
                })
                .collect();
            // (A plane meets a cone clear of its apex in one conic, whose pieces and branches
            // do not cross: through it, in lines crossing there, which are found below.)
            let one_conic = |p: &Surface, c: &Surface| match (p, c) {
                (Surface::Plane(p), Surface::Cone(c)) => {
                    let n = Vector::from(geom::plane_normal(p));
                    let apex = c.apex();
                    n.dot(apex - p.origin()).abs() > 1e3 * on_tol() * (1.0 + (apex - Point::ORIGIN).length())
                }
                _ => false,
            };
            let conic = one_conic(&x.surface, &y.surface) || one_conic(&y.surface, &x.surface);
            let mut crossings = Vec::new();
            for i in 0..curves.len() {
                for j in i + 1..curves.len() {
                    if boxes[i].distance_to_box(&boxes[j]) > 0.0 {
                        continue;
                    }
                    if conic && matches!((&curves[i], &curves[j]), (Section::Chain(..), Section::Chain(..))) {
                        continue;
                    }
                    crossings.extend(section_crossings(&curves[i], &curves[j]));
                }
            }
            (curves, crossings)
        });
        // (The edges sections ended on, with the vertices put there.)
        let mut ended: Vec<(usize, usize)> = Vec::new();
        for (&(fa, fb), (curves, crossings)) in pairs.iter().zip(found) {
            // The crossings are vertices of both sections.
            for p in crossings {
                let v = self.vertices.add(p);
                self.faces[fa].vertices_on.push(v);
                self.faces[fb].vertices_on.push(v);
            }
            // (Where the surfaces touch tangent along an edge lying on both, the points of it
            // other branches of the section cross it at: vertices on the edge, and on the
            // sections passing them, as nearly as their samples allow. Only near traced
            // sections: those found in closed form pass such points exactly, and where
            // quadrics touch along a curve, their curvatures across it keep their order.)
            let mut contacts: Vec<Vec<(f64, usize)>> = vec![Vec::new(); curves.len()];
            let traced: Vec<(Point, Point)> = curves
                .iter()
                .filter_map(|c| match c {
                    Section::Sampled(points, ..) => {
                        let mut b = crate::math::BoundingBox::EMPTY;
                        for &p in points {
                            b.add_point(p);
                        }
                        let spacing = points.windows(2).map(|w| w[0].distance(w[1])).fold(0.0, f64::max);
                        let b = b.enlarged(spacing + on_tol());
                        Some((b.min, b.max))
                    }
                    _ => None,
                })
                .collect();
            // (Where free-form faces a hair apart cross at an edge they share: the points of it
            // they cross at, each with how far round it they are within the tolerance of each
            // other, and the edges split there.)
            let mut corners: Vec<stretches::Corner> = Vec::new();
            let mut shared: Vec<usize> = Vec::new();
            if !traced.is_empty() {
                let mut lying = self.edges_on_other(fa, fb);
                lying.retain(|&e| traced.iter().any(|b| geom::boxes_overlap(b, &self.edges[e].bbox)));
                lying.sort_unstable();
                lying.dedup();
                for (p, radius, _) in self.crossings_at_shared_edges(fa, fb, &lying) {
                    if !curves.iter().any(|c| !c.stretches_at_corner(p, radius).is_empty() || c.end_short_of(p).is_some()) {
                        continue;
                    }
                    let split: Vec<(usize, f64)> = lying
                        .iter()
                        .filter_map(|&e| {
                            let edge = &self.edges[e];
                            let (s, d) = geom::project(edge.curve.as_ref()?, edge.first, edge.last, p);
                            (d <= on_tol()).then_some((e, s))
                        })
                        .collect();
                    let v = self.vertices.add(p);
                    self.faces[fa].vertices_on.push(v);
                    self.faces[fb].vertices_on.push(v);
                    for &(e, s) in &split {
                        self.add_split(e, s, v);
                    }
                    corners.push(stretches::Corner { vertex: v, place: p, radius, edges: split.into_iter().map(|x| x.0).collect() });
                }
                if geom::freeform(&self.faces[fa].surface) && geom::freeform(&self.faces[fb].surface) {
                    shared.clone_from(&lying);
                }
                for p in self.tangent_contact_crossings(fa, fb, &lying) {
                    // (On both faces: an edge may lie on the other face's surface past it.)
                    if [fa, fb].iter().any(|&f| self.faces[f].locate(p, &self.edges, &self.vertices) == Location::Outside) {
                        continue;
                    }
                    let passing: Vec<(usize, f64)> = curves
                        .iter()
                        .enumerate()
                        .filter_map(|(k, section)| {
                            let (t, d) = section.project(p);
                            let reach = match section {
                                Section::Sampled(points, ..) => {
                                    let n = points.len();
                                    let i = (t.floor().max(0.0) as usize).min(n.saturating_sub(2));
                                    2.0 * points[i].distance(points[(i + 1) % n]) + on_tol()
                                }
                                _ => on_tol(),
                            };
                            (d <= reach).then_some((k, t))
                        })
                        .collect();
                    if passing.is_empty() {
                        continue;
                    }
                    let v = self.vertices.add(p);
                    self.faces[fa].vertices_on.push(v);
                    self.faces[fb].vertices_on.push(v);
                    for &e in &lying {
                        let edge = &self.edges[e];
                        let Some(c) = &edge.curve else { continue };
                        let (s, d) = geom::project(c, edge.first, edge.last, p);
                        if d <= on_tol() {
                            self.add_split(e, s, v);
                            ended.push((e, v));
                        }
                    }
                    for (k, t) in passing {
                        contacts[k].push((t, v));
                    }
                }
            }
            // (A traced section ending on an edge of either face that lies on the other face
            // too, as the edge two faces lying nearly on one another share, meets that edge
            // where the edge passes it: no edge crosses the other face there to tell.)
            let mut ends: Vec<Vec<(f64, usize)>> = Vec::with_capacity(curves.len());
            for (section, contacts) in curves.iter().zip(contacts) {
                let mut met: Vec<(f64, usize)> = contacts;
                let (mut meetings, mut at_vertices) = self.section_end_meetings(fa, fb, section);
                // (Not on an edge it meets at such a corner: past it, it runs along that edge.)
                for stretches::Corner { place: p, radius, edges, .. } in &corners {
                    if !section.stretches_at_corner(*p, *radius).is_empty() {
                        meetings.retain(|m| !edges.contains(&m.0));
                        at_vertices.retain(|&(_, v)| self.vertices.points[v].distance(*p) > *radius);
                    }
                }
                // (Nor on an edge lying on both faces where it runs along it, a hair off,
                // crossing it at a grazing angle by the noise of either: rounding such a
                // corner, or with none, where it stays on those edges to either side.)
                let stays = |t: f64| {
                    let (lo, hi) = section.range();
                    [t - 1.0, t + 1.0].iter().filter(|&&x| x >= lo && x <= hi).all(|&x| {
                        let p = section.point(x);
                        shared.iter().any(|&e| self.edges[e].curve.as_ref().is_some_and(|c| geom::project(c, self.edges[e].first, self.edges[e].last, p).1 <= on_tol()))
                    })
                };
                meetings.retain(|&(e, s, t, _)| !(shared.contains(&e) && self.runs_along(section, t, e, s) && (!corners.is_empty() || stays(t))));
                for (t, v) in at_vertices {
                    met.push((t, v));
                }
                for (edge, s, t, q) in meetings {
                    // (One vertex where it meets coincident edges, or meets an edge where it
                    // has one already, or the sections cross: a vertex there lying on the
                    // edge. Found along the edge only roughly, where the surfaces touch.)
                    let e = &self.edges[edge];
                    // (Or, the section's end met already on an edge this one coincides with,
                    // as the two operands' edges along a mirror do, there as roughly: one
                    // vertex on both, within a thousandth of the edge.)
                    let rough = e.curve.as_ref().map_or(0.0, |c| 1e-3 * c.point(e.first).distance(c.point(e.last)));
                    let on_edge = |v: usize| {
                        let x = self.vertices.points[v];
                        let near = x.distance(q) <= 100.0 * on_tol() || (met.iter().any(|m| m.1 == v) && x.distance(q) <= rough);
                        near && e.curve.as_ref().is_some_and(|c| geom::project(c, e.first, e.last, x).1 <= 10.0 * on_tol())
                    };
                    let known = met.iter().map(|m| m.1).chain(e.splits.iter().map(|p| p.1)).chain(self.faces[fa].vertices_on.iter().chain(&self.faces[fb].vertices_on).copied());
                    if let Some(v) = known.filter(|&v| on_edge(v)).min_by(|&v, &w| self.vertices.points[v].distance(q).total_cmp(&self.vertices.points[w].distance(q))) {
                        let s = geom::project(e.curve.as_ref().unwrap(), e.first, e.last, self.vertices.points[v]).0;
                        self.add_split(edge, s, v);
                        ended.push((edge, v));
                        if !met.iter().any(|m| m.1 == v) {
                            met.push((t, v));
                        }
                        continue;
                    }
                    let v = self.vertices.add(q);
                    self.add_split(edge, s, v);
                    ended.push((edge, v));
                    self.faces[fa].vertices_on.push(v);
                    self.faces[fb].vertices_on.push(v);
                    met.push((t, v));
                }
                ends.push(met);
            }
            self.add_section_edges(fa, fb, &curves, ends, &corners);
        }
        for (edge, v) in ended {
            self.split_coincident(edge, v);
        }
    }

    /// Whether `section` runs along edge `e` where it meets it (at its `t`, the edge's `s`): the
    /// two within two hundredths of a radian of one direction.
    fn runs_along(&self, section: &Section, t: f64, e: usize, s: f64) -> bool {
        let Some(curve) = &self.edges[e].curve else { return false };
        let (lo, hi) = section.range();
        let (t0, t1) = ((t - 0.5).max(lo), (t + 0.5).min(hi));
        let (chord, tangent) = (section.point(t1) - section.point(t0), curve.d1(s).1);
        chord.cross(tangent).length() <= 0.02 * chord.length() * tangent.length()
    }

    /// Where two free-form faces meeting along an edge of either (within the tolerance: `lying`)
    /// cross each other there: the points of the edge where the angle between them, turning
    /// about it, changes sign; each with how far round it the faces are within the tolerance of
    /// each other, and the direction across the edge in them. From such a point their section
    /// runs across the faces, and along the edge.
    /// The faces a hair apart, though (two plates' walls along the plane between them, a
    /// hundred-millionth from each other), the section only comes near it, rounding the corner:
    /// the gap between them about the point is `turning * x * h`, `x` along the edge and `h`
    /// away from it, and the section where that is the hair. Within `sqrt(2 tolerance /
    /// turning)` of the point it is less than the tolerance.
    fn crossings_at_shared_edges(&self, fa: usize, fb: usize, lying: &[usize]) -> Vec<(Point, f64, Vector)> {
        let (a, b) = (&self.faces[fa].surface, &self.faces[fb].surface);
        let mut out: Vec<(Point, f64, Vector)> = Vec::new();
        if !(geom::freeform(a) && geom::freeform(b)) {
            return out;
        }
        for &e in lying {
            let edge = &self.edges[e];
            let Some(c) = &edge.curve else { continue };
            let last: [std::cell::Cell<Option<geom::Foot>>; 2] = Default::default();
            // The sine of the angle from one to the other about the edge.
            let angle = |t: f64| {
                let (p, tangent) = c.d1(t);
                let (_, na) = geom::uv_and_normal_near(a, p, &last[0]);
                let (_, nb) = geom::uv_and_normal_near(b, p, &last[1]);
                na.cross(nb).dot(tangent) / tangent.length().max(1e-300)
            };
            const N: usize = 64;
            let ts: Vec<f64> = (0..=N).map(|i| edge.first + (edge.last - edge.first) * i as f64 / N as f64).collect();
            let points: Vec<Point> = ts.iter().map(|&t| c.point(t)).collect();
            let length: f64 = points.windows(2).map(|w| w[0].distance(w[1])).sum();
            let angles: Vec<f64> = ts.iter().map(|&t| angle(t)).collect();
            for i in 0..N {
                let (x0, x1) = (angles[i], angles[i + 1]);
                if !((x0 < 0.0 && x1 >= 0.0) || (x0 > 0.0 && x1 <= 0.0)) {
                    continue;
                }
                let turning = (x1 - x0).abs() / points[i].distance(points[i + 1]).max(1e-300);
                let radius = (2.0 * on_tol() / turning).sqrt();
                // (Nearly tangent along a good part of the edge, they do not cross at a point
                // of it.)
                if !(radius <= 0.05 * length) {
                    continue;
                }
                let (mut lo, mut hi) = (ts[i], ts[i + 1]);
                for _ in 0..60 {
                    let m = 0.5 * (lo + hi);
                    if (angle(m) > 0.0) == (x0 > 0.0) { lo = m } else { hi = m }
                }
                let (p, tangent) = c.d1(0.5 * (lo + hi));
                let across = geom::normal_at_point(a, p).cross(tangent);
                let across = across * (1.0 / across.length().max(1e-300));
                if [a, b].iter().any(|s| geom::signed_distance(s, p).abs() > on_tol()) {
                    continue;
                }
                // (At a vertex the edges have that near, there: the faces are as near each other.)
                let p = lying
                    .iter()
                    .flat_map(|&e| [self.edges[e].start, self.edges[e].end].into_iter().chain(self.edges[e].splits.iter().map(|x| x.1)))
                    .map(|v| self.vertices.points[v])
                    .filter(|q| q.distance(p) <= radius)
                    .min_by(|q, r| q.distance(p).total_cmp(&r.distance(p)))
                    .unwrap_or(p);
                // (Once, where edges of both run along there.)
                if !out.iter().any(|(q, ..)| q.distance(p) <= radius) {
                    out.push((p, radius, across));
                }
            }
        }
        out
    }

    /// Where the faces' surfaces touch tangent along an edge of either lying on the other
    /// (a cylinder against a torus along a meridian circle of its radius), the points of that
    /// edge where they cross from one side of each other to the other: where the difference
    /// of their normal curvatures square to the edge changes sign. Other branches of their
    /// section pass through those points, which a traced branch finds only roughly there
    /// (the surfaces part from each other there to fourth order, not second).
    fn tangent_contact_crossings(&self, fa: usize, fb: usize, lying: &[usize]) -> Vec<Point> {
        let (a, b) = (&self.faces[fa].surface, &self.faces[fb].surface);
        let mut out: Vec<Point> = Vec::new();
        for &e in lying {
            let edge = &self.edges[e];
            let Some(c) = &edge.curve else { continue };
            // The difference at `t`, with the larger of the two curvatures' sizes; `None` where
            // the surfaces are not tangent (or a curvature is not found). (Nearly tangent as
            // [`touching_across`] takes it: an edge lying on both within the tolerance a hair
            // off the line along which they touch, as a cylinder's end a little short of the
            // torus's meridian plane, is crossed by the other branches about where that line
            // is, nearer than the hair.)
            // (Each surface's parameters of the point found once, for its normal and
            // curvature; on a free-form surface from the foot of the point before, along the
            // edge.)
            let last: [std::cell::Cell<Option<geom::Foot>>; 2] = Default::default();
            let difference = |t: f64| -> Option<(f64, f64)> {
                let (p, tangent) = c.d1(t);
                let (uv_a, n) = geom::uv_and_normal_near(a, p, &last[0]);
                let (uv_b, nb) = geom::uv_and_normal_near(b, p, &last[1]);
                if n.cross(nb).length() > 1e-3 {
                    return None;
                }
                let w = n.cross(tangent);
                let length = w.length();
                if !(length > 1e-300) {
                    return None;
                }
                let w = w * (1.0 / length);
                let (ka, kb) = (normal_curvature(a, uv_a, n, w)?, normal_curvature(b, uv_b, n, w)?);
                Some((ka - kb, ka.abs().max(kb.abs())))
            };
            const N: usize = 64;
            let ts: Vec<f64> = (0..=N).map(|i| edge.first + (edge.last - edge.first) * i as f64 / N as f64).collect();
            // (Tangent all along the edge, or not a contact along it.)
            let Some(values) = ts.iter().map(|&t| difference(t)).collect::<Option<Vec<(f64, f64)>>>() else { continue };
            let size = values.iter().map(|v| v.1).fold(0.0, f64::max);
            // (Differences as small as rounding are none: the same surface twice.)
            let tiny = 1e-9 * size;
            if values.iter().all(|v| v.0.abs() <= tiny) {
                continue;
            }
            let sign = |x: f64| if x > tiny { 1 } else if x < -tiny { -1 } else { 0 };
            let mut found: Vec<f64> = Vec::new();
            // (An end where they are level, as a closed edge's vertex there.)
            for (k, t) in [(0, edge.first), (N, edge.last)] {
                if sign(values[k].0) == 0 {
                    found.push(t);
                }
            }
            // Bisection between samples of either sign; round the end of a closed edge too.
            let span = edge.last - edge.first;
            let wrapped = |t: f64| if t > edge.last { t - span } else { t };
            let bisect = |t0: f64, s0: i32, t1: f64| {
                let (mut lo, mut hi) = (t0, t1);
                for _ in 0..80 {
                    let m = 0.5 * (lo + hi);
                    if m == lo || m == hi {
                        break;
                    }
                    match difference(wrapped(m)) {
                        Some((x, _)) if (x > 0.0) == (s0 > 0) => lo = m,
                        Some(_) => hi = m,
                        None => break,
                    }
                }
                wrapped(0.5 * (lo + hi))
            };
            let signed: Vec<(f64, i32)> = ts.iter().zip(&values).map(|(&t, v)| (t, sign(v.0))).filter(|v| v.1 != 0).collect();
            for w in signed.windows(2) {
                if w[0].1 != w[1].1 {
                    found.push(bisect(w[0].0, w[0].1, w[1].0));
                }
            }
            if let (true, Some(&(t_first, s_first)), Some(&(t_last, s_last))) = (edge.start == edge.end, signed.first(), signed.last()) {
                if s_first != s_last {
                    found.push(bisect(t_last, s_last, t_first + span));
                }
            }
            for t in found {
                let p = c.point(t);
                if !out.iter().any(|q| q.distance(p) <= on_tol()) {
                    out.push(p);
                }
            }
        }
        out
    }

    /// Where an open traced section, near either end, passes a boundary edge of either face
    /// lying on the other face's surface too, where the surfaces touch nearly tangent
    /// (within ten times the classifying distance): the edge, its parameter there, the
    /// section's, and the point on the edge.
    fn section_end_meetings(&self, fa: usize, fb: usize, section: &Section) -> (Vec<(usize, f64, f64, Point)>, Vec<(f64, usize)>) {
        let Section::Sampled(points, false, traced) = section else { return Default::default() };
        // (Where either face is free-form: two lying nearly on one another as offsets and
        // ruled walls of a filling can, or a lofted face whose edge lies on a cylinder the
        // loft crosses, touching it where the section from across the face meets that edge.)
        if traced.st.is_none() || points.len() < 2 || !(geom::freeform(&self.faces[fa].surface) || geom::freeform(&self.faces[fb].surface)) {
            return Default::default();
        }
        // (And the edges' own vertices it ends on, with its parameter there.)
        let mut ends: Vec<(f64, usize)> = Vec::new();
        let both_freeform = geom::freeform(&self.faces[fa].surface) && geom::freeform(&self.faces[fb].surface);
        let (lo, hi) = section.range();
        let span = hi - lo;
        let reach = 10.0 * on_tol();
        // (Where they touch tangent, a trace may stop anywhere in the band in which the
        // surfaces are within the tolerances of each other (as wide as the root of the
        // tolerance times their radius): some way short of the edge, met all the same.)
        let tangent_reach = 1e3 * on_tol();
        let mut out: Vec<(usize, f64, f64, Point)> = Vec::new();
        // (The stretch at each end a tenth of the section long, in space: its points may bunch
        // where it ends, the surfaces turning tangent there, as where two branches of the
        // section cross, a tenth of the parameters then reaching hardly any way.)
        let length: f64 = points.windows(2).map(|w| w[0].distance(w[1])).sum();
        let stretch = |end: f64, toward: f64| {
            let p = section.point(end);
            let mut k = 0.1;
            while k < 0.5 && section.point(end + (toward - end) * k).distance(p) < 0.1 * length {
                k += 0.05;
            }
            end + (toward - end) * k
        };
        let (at_lo, at_hi) = (stretch(lo, hi), stretch(hi, lo));
        for (end, a, b) in [(lo, lo, at_lo), (hi, at_hi, hi)] {
            let at_end = section.point(end);
            let far = section.point(if end == lo { b } else { a }).distance(at_end);
            for (f, g) in [(fa, fb), (fb, fa)] {
                for bound in self.faces[f].boundary.iter().filter(|b| b.bounds) {
                    let e = &self.edges[bound.edge];
                    let Some(c) = &e.curve else { continue };
                    if geom::project(c, e.first, e.last, at_end).1 > far + tangent_reach {
                        continue;
                    }
                    // (Only an edge lying on the other face's surface too.)
                    let lying = (0..=4).all(|k| {
                        let x = c.point(e.first + (e.last - e.first) * k as f64 / 4.0);
                        geom::signed_distance(&self.faces[g].surface, x).abs() <= reach.max(self.faces[g].drift)
                    });
                    if !lying {
                        continue;
                    }
                    let gap = |t: f64| geom::project(c, e.first, e.last, section.point(t)).1;
                    // (Against a surface not free-form, not a section running along the
                    // edge, the edge itself where it lies on that surface: it meets the edge
                    // all over the stretch, as nearly as a section traced where the surfaces
                    // touch follows it. Between free-form faces lying nearly on one another,
                    // such a section is the edge they share, met all the same.)
                    if !both_freeform && gap(a) <= tangent_reach && gap(0.5 * (a + b)) <= tangent_reach && gap(b) <= tangent_reach {
                        continue;
                    }
                    // (Its nearest approach over the stretch: sampled, then narrowed by golden
                    // sections. Fifty of them narrow the bracket, two samples wide, to some
                    // 1e-10 of itself: the section's parameter to far below its points'
                    // accuracy.)
                    let n = 32;
                    let samples: Vec<(f64, f64)> = (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).map(|t| (t, gap(t))).collect();
                    let best = samples.iter().min_by(|x, y| x.1.total_cmp(&y.1)).map_or(end, |x| x.0);
                    let step = (b - a) / n as f64;
                    let t = golden_minimum(&gap, (best - step).max(a), (best + step).min(b), 50);
                    if gap(t) > tangent_reach {
                        continue;
                    }
                    let (s, _) = geom::project(c, e.first, e.last, section.point(t));
                    // (Not at the edge's own ends: those are vertices already.)
                    let q = c.point(s);
                    // (Only where the surfaces touch there, nearly tangent: elsewhere a section
                    // crossing the edge is found where the edge crosses the face. Where a
                    // surface's normal there is not found, at a corner where its parameters
                    // fold (where a swept sheet's fold meets the sheet's end, its two directions
                    // parallel there), as the normals there turning away from the surface's own
                    // a thousandth of the edge to either side tell: from those points, the
                    // surfaces' touching along the edge seen just beside it; only at the edge's
                    // own vertex.)
                    let at_vertex = [e.start, e.end].into_iter().any(|v| q.distance(self.vertices.points[v]) <= reach);
                    let normals = |x: Point| {
                        let (n1, n2) = (geom::normal_at_point(&traced.base, x), geom::normal_at_point(&traced.other, x));
                        let unit = |n: Vector| n * (1.0 / n.length().max(1e-300));
                        (unit(n1), unit(n2))
                    };
                    let sine_of = |(n1, n2): (Vector, Vector)| n1.cross(n2).length();
                    let apart = |sine: f64| sine >= TANGENT_SINE || (gap(t) > reach && sine > 1e-3);
                    let at_q = normals(q);
                    if apart(sine_of(at_q)) {
                        if !at_vertex {
                            continue;
                        }
                        let beside = 1e-3 * (e.last - e.first);
                        let around: Vec<(Vector, Vector)> = [s - beside, s + beside].into_iter().filter(|&x| x > e.first && x < e.last).map(|x| normals(c.point(x))).collect();
                        let unfound = !around.is_empty() && around.iter().all(|n| n.0.cross(at_q.0).length() > TANGENT_SINE || n.1.cross(at_q.1).length() > TANGENT_SINE);
                        if !unfound || apart(around.iter().map(|&n| sine_of(n)).fold(0.0, f64::max)) {
                            continue;
                        }
                    }
                    // (There the section ends on that vertex: met exactly, as where two faces
                    // lying nearly on one another meet at a corner they share and part from it.)
                    if let Some(v) = [e.start, e.end].into_iter().find(|&v| q.distance(self.vertices.points[v]) <= reach) {
                        if !ends.iter().any(|&(_, w)| w == v) {
                            ends.push((t, v));
                        }
                        continue;
                    }
                    // (Once on each edge: on edges of both faces where they coincide, as the
                    // edge two faces lying nearly on one another each have.)
                    if !out.iter().any(|&(other, _, _, p)| other == bound.edge && p.distance(q) <= reach) {
                        out.push((bound.edge, s, t, q));
                    }
                }
            }
        }
        (out, ends)
    }

}

/// Those of the open sections `curves` running all along a longer one within `radius`, that one
/// traced from about the corner `p` (an end within half its length of it, the tracing given up
/// as the surfaces come to be tangent there), dropped: one branch traced twice, from either end
/// or on from where it was left.
fn drop_traced_twice(curves: &mut Vec<Section>, p: Point, radius: f64) {
    let length = |c: &Section| match c {
        Section::Sampled(points, ..) => points.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>(),
        _ => 0.0,
    };
    let from_corner = |c: &Section| {
        let (lo, hi) = c.range();
        matches!(c, Section::Sampled(_, false, _)) && [lo, hi].iter().any(|&t| c.point(t).distance(p) <= 0.5 * length(c))
    };
    let along = |c: &Section, other: &Section| {
        let (lo, hi) = c.range();
        (0..=8).all(|i| other.project(c.point(lo + (hi - lo) * i as f64 / 8.0)).1 <= radius)
    };
    let mut i = 0;
    while i < curves.len() {
        let twice = matches!(curves[i], Section::Sampled(_, false, _))
            && (0..curves.len()).any(|j| {
                let (x, y) = (length(&curves[i]), length(&curves[j]));
                i != j && from_corner(&curves[j]) && (x < y || x == y && i > j) && along(&curves[i], &curves[j])
            });
        if twice {
            curves.remove(i);
        } else {
            i += 1;
        }
    }
}

/// The point on both surfaces nearest `p` (Newton steps along their normals).
fn onto_both(a: &Surface, b: &Surface, mut p: Point) -> Point {
    for _ in 0..20 {
        // (On a free-form surface the distance and its normal from one foot: that normal is
        // the distance's gradient, the way it grows.)
        let ((da, foot_na), (db, foot_nb)) = (geom::signed_distance_and_normal(a, p), geom::signed_distance_and_normal(b, p));
        if da.abs().max(db.abs()) <= 1e-12 {
            break;
        }
        // (The normals as the distances grow along them.)
        let toward = |s: &Surface, d: f64| {
            let n = geom::normal_at_point(s, p);
            if geom::signed_distance(s, p + n * 1e-6) > d { n } else { -n }
        };
        let na = foot_na.unwrap_or_else(|| toward(a, da));
        let nb = foot_nb.unwrap_or_else(|| toward(b, db));
        let (m11, m12, m22) = (na.dot(na), na.dot(nb), nb.dot(nb));
        let det = m11 * m22 - m12 * m12;
        if det.abs() <= 1e-18 {
            break;
        }
        let (alpha, beta) = ((-da * m22 + db * m12) / det, (-db * m11 + da * m12) / det);
        p = p + na * alpha + nb * beta;
    }
    p
}

/// True if two curves are one ellipse: the same centre, radii and plane, the major axes
/// along one line.
fn same_ellipse(a: &Curve, b: &Curve) -> bool {
    let (Curve::Ellipse(x), Curve::Ellipse(y)) = (a, b) else { return false };
    let tol = on_tol();
    let axis = |f: &crate::math::Frame| Vector::from(f.x()).cross(Vector::from(f.y()));
    x.center().distance(y.center()) <= tol
        && (x.major_radius() - y.major_radius()).abs() <= tol
        && (x.minor_radius() - y.minor_radius()).abs() <= tol
        && axis(x.frame()).cross(axis(y.frame())).length() <= 1e-9
        && Vector::from(x.frame().x()).cross(Vector::from(y.frame().x())).length() * x.major_radius() <= tol
}

/// True if edges `a` and `b` lie on one circle: as circles, or one of them a B-spline
/// (a rational one, the circle exactly) on the other's circle.
fn on_one_circle(a: &Edge, b: &Edge) -> bool {
    let (Some(x), Some(y)) = (&a.curve, &b.curve) else { return false };
    let on = |c: &Circle, e: &Edge, curve: &Curve| {
        let tol = on_tol();
        let n = Vector::from(c.frame().x()).cross(Vector::from(c.frame().y()));
        (0..=8).all(|k| {
            let p = curve.point(e.first + (e.last - e.first) * k as f64 / 8.0);
            let d = p - c.center();
            let h = d.dot(n);
            h.abs() <= tol && ((d - n * h).length() - c.radius()).abs() <= tol
        })
    };
    match (x, y) {
        (Curve::Circle(_), Curve::Circle(_)) => same_carrier(x, y),
        (Curve::Circle(c), Curve::BSpline(_)) => on(c, b, y),
        (Curve::BSpline(_), Curve::Circle(c)) => on(c, a, x),
        _ => false,
    }
}

/// True if two curves are the same circle or B-spline, or lie on the same line.
fn same_carrier(a: &Curve, b: &Curve) -> bool {
    let tol = on_tol();
    match (a, b) {
        (Curve::Line(x), Curve::Line(y)) => {
            let dx = Vector::from(x.direction);
            let d = y.origin - x.origin;
            dx.cross(Vector::from(y.direction)).length() <= 1e-9 && (d - dx * d.dot(dx)).length() <= tol
        }
        (Curve::Circle(x), Curve::Circle(y)) => {
            let axis = |c: &Circle| Vector::from(c.frame().x()).cross(Vector::from(c.frame().y()));
            x.center().distance(y.center()) <= tol && (x.radius() - y.radius()).abs() <= tol && axis(x).cross(axis(y)).length() <= 1e-9
        }
        // (One B-spline twice, as a copy of a shape fused with it: the same knots, weights
        // and poles; or run the other way, as a mirrored copy's edge along the mirror.)
        (Curve::BSpline(_), Curve::BSpline(_)) => same_shadow(a, b, Vector::new(0.0, 0.0, 0.0)) || same_reversed(a, b),
        _ => false,
    }
}

/// The smallest distance between segments `x0 x1` and `y0 y1`.
fn segments_gap(x0: Point, x1: Point, y0: Point, y1: Point) -> f64 {
    let (s, t) = crate::pieces::set14::closest_on_segments([x0.x, x0.y, x0.z], [x1.x, x1.y, x1.z], [y0.x, y0.y, y0.z], [y1.x, y1.y, y1.z]);
    (x0 + (x1 - x0) * s).distance(y0 + (y1 - y0) * t)
}

/// Whether two sections on circles (whole or arcs) cannot meet within the tolerance: a
/// point on one within it of the other lies (nearly) on both circles' spheres and planes, so
/// the spheres meet and each circle reaches the other's plane.
fn circles_apart(a: &Section, b: &Section) -> bool {
    let circle = |s: &Section| match s {
        Section::Open(Curve::Circle(c), ..) | Section::Closed(Curve::Circle(c), _) => Some(c.clone()),
        _ => None,
    };
    let (Some(p), Some(q)) = (circle(a), circle(b)) else { return false };
    let normal = |c: &Circle| {
        let f = c.frame();
        Vector::from(f.x()).cross(Vector::from(f.y()))
    };
    let (np, nq) = (normal(&p), normal(&q));
    let between = q.center() - p.center();
    let d = between.length();
    let (rp, rq) = (p.radius(), q.radius());
    // (Twice the tolerance, and a little for rounding.)
    let slack = 2.0 * on_tol() + 1e-9 * (1.0 + d + rp + rq);
    if d > rp + rq + slack || d < (rp - rq).abs() - slack {
        return true;
    }
    // How far a circle reaches from its centre along the other's normal.
    let reach = |r: f64, n: Vector, other: Vector| r * (1.0 - n.dot(other).powi(2)).max(0.0).sqrt();
    between.dot(nq).abs() > reach(rp, np, nq) + slack || between.dot(np).abs() > reach(rq, nq, np) + slack
}

/// [`section_crossings`] of a section against a line or a conic, by the distances from
/// samples of `a` to `b`, refined at their least.
fn scanned_crossings(a: &Section, b: &Section) -> Vec<Point> {
    let (lo, hi) = a.range();
    let n = 720;
    let step = (hi - lo) / n as f64;
    // (An open section on a curve other than a line or a circle is projected onto by its
    // samples: found once for all the points projected onto it here.)
    let open_samples = match b {
        Section::Open(c, first, last) if !matches!(c, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)) => Some(geom::projection_samples(c, *first, *last)),
        _ => None,
    };
    let project_b = |q: Point| match (b, &open_samples) {
        (Section::Open(c, first, last), Some(samples)) => geom::project_among(c, *first, *last, Some(samples), q),
        _ => b.project(q),
    };
    // Distances from samples of `a`, with the feet on `b`.
    let samples: Vec<(f64, f64, f64)> = (0..=n + 1)
        .map(|i| {
            let t = lo + (hi - lo) * i as f64 / n as f64;
            let (s, d) = project_b(a.point(t));
            (t, s, d)
        })
        .collect();
    // Local minima of the distance; where the curves (nearly) coincide there are many,
    // and the deepest are enough.
    let mut minima: Vec<usize> = (1..samples.len() - 1)
        .filter(|&i| samples[i].2 < samples[i - 1].2 && samples[i].2 <= samples[i + 1].2)
        .collect();
    minima.sort_by(|&x, &y| samples[x].2.total_cmp(&samples[y].2));
    minima.truncate(64);
    let mut out: Vec<Point> = Vec::new();
    for i in minima {
        let (t, seed, _) = samples[i];
        // The distance to `b` near the sample's foot (Newton from it).
        let gap = |x: f64| b.project_seeded(a.point(x), seed).1;
        let p = a.point(golden_minimum(&gap, t - step, t + step, 80));
        if b.project(p).1 <= on_tol() && !out.iter().any(|q| q.distance(p) <= on_tol()) {
            out.push(p);
        }
    }
    out
}

/// [`section_crossings`] of two lines or conics (circles, ellipses) in closed form: the points
/// of `a` where it comes within the tolerance of `b`, at the least gaps between them; `None`
/// where that is not clear (planes nearly parallel, a curve nearly in the other's plane, a
/// crossing at a range's end), to be found by sampling.
///
/// A point of `a` within the tolerance of a planar `b` is as near `b`'s plane: about where
/// `a` crosses that plane (its height above it, a sinusoid along a conic or linear along a
/// line, vanishes), or where its height is least without vanishing. A conic within the
/// tolerance of a line is so about where the line crosses the conic's plane; two lines about
/// their nearest points. From each of these, the nearest points of the two curves by Newton
/// steps on the squared gap.
fn conic_crossings(a: &Section, b: &Section) -> Option<Vec<Point>> {
    // The curve, its range, and whether that is its whole period.
    fn conic(s: &Section) -> Option<(&Curve, f64, f64, bool)> {
        match s {
            Section::Open(c @ (Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)), first, last) => Some((c, first.min(*last), first.max(*last), false)),
            Section::Closed(c @ (Curve::Circle(_) | Curve::Ellipse(_)), _) => Some((c, 0.0, TAU, true)),
            _ => None,
        }
    }
    let (ca, alo, ahi, aclosed) = conic(a)?;
    let (cb, blo, bhi, bclosed) = conic(b)?;
    // A conic's frame and radii along its X and Y axes.
    let frame = |c: &Curve| match c {
        Curve::Circle(c) => Some((*c.frame(), c.radius(), c.radius())),
        Curve::Ellipse(e) => Some((*e.frame(), e.major_radius(), e.minor_radius())),
        _ => None,
    };
    let unit = |v: Vector| v * (1.0 / v.length());
    let normal = |f: &Frame| unit(Vector::from(f.x()).cross(Vector::from(f.y())));
    // (Heights or gaps as small as this, against a tolerance a thousand times smaller, leave
    // the nearest points to be found by sampling.)
    let shallow = 1e3 * on_tol();
    let mut seeds: Vec<f64> = Vec::new();
    match (ca, frame(ca), cb, frame(cb)) {
        (_, Some((fa, ra, sa)), _, Some((fb, _, _))) => {
            // A conic against a conic's plane: h(t) = h0 + h1 cos t + h2 sin t.
            let n = normal(&fb);
            let h0 = (fa.origin() - fb.origin()).dot(n);
            let (h1, h2) = (ra * Vector::from(fa.x()).dot(n), sa * Vector::from(fa.y()).dot(n));
            let amplitude = h1.hypot(h2);
            if !(amplitude > shallow) {
                return None;
            }
            let phase = h2.atan2(h1);
            if h0.abs() <= amplitude {
                let half = (-h0 / amplitude).clamp(-1.0, 1.0).acos();
                seeds.extend([phase + half, phase - half]);
            }
            // (The height's extremes, where they come near the plane.)
            if (h0 + amplitude).abs() <= 2.0 * on_tol() {
                seeds.push(phase);
            }
            if (h0 - amplitude).abs() <= 2.0 * on_tol() {
                seeds.push(phase + PI);
            }
        }
        (Curve::Line(l), None, _, Some((fb, _, _))) => {
            let n = normal(&fb);
            let slope = Vector::from(l.direction).dot(n);
            if !(slope.abs() > 1e-3) {
                return None;
            }
            seeds.push(-(l.origin - fb.origin()).dot(n) / slope);
        }
        (_, Some((fa, _, _)), Curve::Line(l), None) => {
            // Where the line crosses the conic's plane, and the conic's point nearest there.
            let n = normal(&fa);
            let slope = Vector::from(l.direction).dot(n);
            if !(slope.abs() > 1e-3) {
                return None;
            }
            let x = l.origin + Vector::from(l.direction) * (-(l.origin - fa.origin()).dot(n) / slope);
            seeds.push(geom::conic_foot(ca, 0.0, TAU, x)?.0);
        }
        (Curve::Line(la), None, Curve::Line(lb), None) => {
            // The nearest points of the two lines.
            let (u, v) = (Vector::from(la.direction), Vector::from(lb.direction));
            let w = la.origin - lb.origin;
            let (uv, uw, vw) = (u.dot(v), u.dot(w), v.dot(w));
            let den = 1.0 - uv * uv;
            if !(den > 1e-6) {
                return None;
            }
            seeds.push((uv * vw - uw) / den);
        }
        _ => return None,
    }
    let step = (ahi - alo) / 720.0;
    let mut out: Vec<Point> = Vec::new();
    for seed in seeds {
        let mut s = if aclosed { seed.rem_euclid(TAU) } else { seed };
        if !aclosed && (s < alo - step || s > ahi + step) {
            continue;
        }
        // Alternate projections onto either curve (within their ranges) towards their nearest
        // points about the seed; clear of each other there, they do not cross about it.
        let mut t = b.project(ca.point(s)).0;
        for _ in 0..4 {
            s = a.project(cb.point(t)).0;
            t = b.project(ca.point(s)).0;
        }
        if ca.point(s).distance(cb.point(t)) > shallow {
            continue;
        }
        // Newton steps on the gradient of |A(s) - B(t)|² / 2.
        let mut done = false;
        for _ in 0..30 {
            let (pa, da, dda) = ca.d2(s);
            let (pb, db, ddb) = cb.d2(t);
            let gap = pa - pb;
            let (g1, g2) = (gap.dot(da), -gap.dot(db));
            let (h11, h12, h22) = (da.dot(da) + gap.dot(dda), -da.dot(db), db.dot(db) - gap.dot(ddb));
            let det = h11 * h22 - h12 * h12;
            if !(det > 0.0 && h11 > 0.0) {
                break;
            }
            let (ds, dt) = ((h22 * g1 - h12 * g2) / det, (h11 * g2 - h12 * g1) / det);
            if !(ds.is_finite() && dt.is_finite()) || ds.abs() > 0.5 || dt.abs() > 0.5 {
                break;
            }
            s -= ds;
            t -= dt;
            // (Converged to rounding; or, where the steps stall at rounding's level, close.)
            let size = (ds.abs() / (1.0 + s.abs())).max(dt.abs() / (1.0 + t.abs()));
            done = size <= 1e-12;
            if size <= 1e-15 {
                break;
            }
        }
        if !done {
            return None;
        }
        if aclosed {
            s = s.rem_euclid(TAU);
        }
        if bclosed {
            t = t.rem_euclid(TAU);
        }
        let p = ca.point(s);
        if cb.point(t).distance(p) > on_tol() {
            continue;
        }
        // (At or past either range's end: the sampling decides.)
        if (!aclosed && !(s > alo && s < ahi)) || (!bclosed && !(t > blo && t < bhi)) {
            return None;
        }
        if b.project(p).1 <= on_tol() && !out.iter().any(|q| q.distance(p) <= on_tol()) {
            out.push(p);
        }
    }
    Some(out)
}

/// Points where two section curves meet.
fn section_crossings(a: &Section, b: &Section) -> Vec<Point> {
    if circles_apart(a, b) {
        return Vec::new();
    }
    if let (Section::Sampled(pa, ca, _), Section::Sampled(pb, cb, _)) = (a, b) {
        // Two traced curves: where their polylines come close, refined near there.
        let segments = |p: &Vec<Point>, closed: bool| if closed { p.len() } else { p.len() - 1 };
        let (na, nb) = (segments(pa, *ca), segments(pb, *cb));
        let length = |p: &Vec<Point>, i: usize| p[i].distance(p[(i + 1) % p.len()]);
        let mut out: Vec<Point> = Vec::new();
        // Refined from `(ta, tb)` (stretches `i` of `a` and `j` of `b`) by alternate projections.
        let refine = |i: usize, j: usize, ta: f64, tb: f64, out: &mut Vec<Point>| {
            let (mut q, mut sa, mut sb) = (a.point(ta), ta, tb);
            // (Done where a round leaves everything as it was: so would the next.)
            let state = |q: Point, sa: f64, sb: f64| [q.x, q.y, q.z, sa, sb].map(f64::to_bits);
            // (Also done where the gap between the curves, shrinking as it does, would not
            // come within the tolerance in the rounds left: curves running side by side
            // without crossing.)
            const ROUNDS: usize = 8;
            let mut gap = f64::INFINITY;
            for round in 0..ROUNDS {
                let before = state(q, sa, sb);
                (sb, _) = b.project_near(q, sb);
                let qb = b.point(sb);
                (sa, _) = a.project_near(qb, sa);
                q = a.point(sa);
                if state(q, sa, sb) == before {
                    break;
                }
                let now = q.distance(qb);
                let ratio = now / gap;
                let left = (ROUNDS - 1 - round) as i32;
                if now > on_tol() && (ratio >= 1.0 || now * ratio.powi(left) > on_tol()) {
                    break;
                }
                gap = now;
            }
            // Only crossings within this pair of stretches.
            let within = |s: f64, k: usize| s >= k as f64 - 1e-9 && s <= k as f64 + 1.0 + 1e-9;
            if within(sa, i) && within(sb, j) && b.point(sb).distance(q) <= on_tol() && !out.iter().any(|x| x.distance(q) <= on_tol()) {
                out.push(q);
            }
        };
        if let (Section::Sampled(_, _, ta), Section::Sampled(_, _, tb)) = (a, b) {
            if ta.base == tb.base && ta.uv.len() == pa.len() && tb.uv.len() == pb.len() {
                // Traced on one surface: where their polylines cross in its parameters
                // (curves running side by side there do not cross).
                let period = |x: Option<f64>| x.filter(|p| *p > 0.0);
                let (pu, pv) = (period(ta.u_period.or(tb.u_period)), period(ta.v_period.or(tb.v_period)));
                // `b`'s point moved by whole periods to be nearest `near`.
                let shifted = |p: (f64, f64), near: (f64, f64)| {
                    let by = |x: f64, to: f64, period: Option<f64>| period.map_or(x, |p| x + ((to - x) / p).round() * p);
                    (by(p.0, near.0, pu), by(p.1, near.1, pv))
                };
                for i in 0..na {
                    let (a0, a1) = (ta.uv[i], ta.uv[(i + 1) % ta.uv.len()]);
                    let a1 = shifted(a1, a0);
                    for j in 0..nb {
                        let b0 = shifted(tb.uv[j], a0);
                        let b1 = shifted(tb.uv[(j + 1) % tb.uv.len()], b0);
                        // Where a0 + s (a1 - a0) = b0 + r (b1 - b0), both within [0, 1].
                        let (dx, dy, ex, ey) = (a1.0 - a0.0, a1.1 - a0.1, b1.0 - b0.0, b1.1 - b0.1);
                        let den = dx * ey - dy * ex;
                        if den == 0.0 {
                            continue;
                        }
                        let (fx, fy) = (b0.0 - a0.0, b0.1 - a0.1);
                        let (s, r) = ((fx * ey - fy * ex) / den, (fx * dy - fy * dx) / den);
                        let slack = 1e-9;
                        if s < -slack || s > 1.0 + slack || r < -slack || r > 1.0 + slack {
                            continue;
                        }
                        refine(i, j, i as f64 + s.clamp(0.0, 1.0), j as f64 + r.clamp(0.0, 1.0), &mut out);
                    }
                }
                return out;
            }
        }
        for i in 0..na {
            for j in 0..nb {
                let (x0, x1, y0, y1) = (pa[i], pa[(i + 1) % pa.len()], pb[j], pb[(j + 1) % pb.len()]);
                let reach = length(pa, i).max(length(pb, j));
                // Quick rejection by the segments' middles, then by how close they come (the
                // polylines of crossing curves cross within their sag).
                if (x0 + (x1 - x0) * 0.5).distance(y0 + (y1 - y0) * 0.5) > 2.0 * reach + on_tol() {
                    continue;
                }
                if segments_gap(x0, x1, y0, y1) > 0.05 * reach + on_tol() {
                    continue;
                }
                refine(i, j, i as f64 + 0.5, j as f64 + 0.5, &mut out);
            }
        }
        return out;
    }
    if let Section::Sampled(points, closed, _) = b {
        // Against a traced curve: compare with its polyline first.
        let n = points.len();
        let segments = if *closed { n } else { n - 1 };
        let near_b = |q: Point| (0..segments).map(|i| segment_gap(points[i], points[(i + 1) % n], q).0).fold(f64::INFINITY, f64::min);
        let (lo, hi) = a.range();
        let m = 720;
        let step = (hi - lo) / m as f64;
        let d: Vec<f64> = (0..=m).map(|i| near_b(a.point(lo + step * i as f64))).collect();
        let reach = (0..segments).map(|i| points[i].distance(points[(i + 1) % n])).fold(0.0, f64::max);
        let mut out: Vec<Point> = Vec::new();
        for i in 1..m {
            if d[i] > d[i - 1] || d[i] > d[i + 1] || d[i] > reach {
                continue;
            }
            // Alternate projections between the curves.
            let mut q = a.point(lo + step * i as f64);
            for _ in 0..30 {
                let before = q;
                q = b.point(b.project(q).0);
                q = a.point(a.project(q).0);
                // (A round leaving the point as it was: so would the next.)
                if q == before {
                    break;
                }
            }
            if b.project(q).1 <= on_tol() && !out.iter().any(|x| x.distance(q) <= on_tol()) {
                out.push(q);
            }
        }
        return out;
    }
    if let Section::Sampled(..) = a {
        return section_crossings(b, a);
    }
    // A line or circle projects onto in closed form: the distances from samples of the
    // other to it, refined at their minima.
    let exact = |s: &Section| matches!(s, Section::Open(..) | Section::Closed(..));
    if exact(a) && !exact(b) {
        return section_crossings(b, a);
    }
    if exact(b) {
        return conic_crossings(a, b).unwrap_or_else(|| scanned_crossings(a, b));
    }
    // Two chains (slow to project onto): distances from samples of `a` to a polyline of
    // `b`, then, where they are least, the nearest points of the curves from there (see
    // `crossing_near`).
    let (blo, bhi) = b.range();
    let m = 1024;
    let bt: Vec<f64> = (0..=m).map(|j| blo + (bhi - blo) * j as f64 / m as f64).collect();
    let bp: Vec<Point> = bt.iter().map(|&t| b.point(t)).collect();
    let reach_b = bp.windows(2).map(|w| w[0].distance(w[1])).fold(0.0, f64::max);
    let (lo, hi) = a.range();
    let n = 720;
    let ta: Vec<f64> = (0..=n).map(|i| lo + (hi - lo) * i as f64 / n as f64).collect();
    let pa: Vec<Point> = ta.iter().map(|&t| a.point(t)).collect();
    let reach = reach_b + pa.windows(2).map(|w| w[0].distance(w[1])).fold(0.0, f64::max);
    // Polylines whose boxes (grown by the spacing of their points) are apart do not meet.
    let bbox = |ps: &[Point]| {
        let mut b = crate::math::BoundingBox::EMPTY;
        for &p in ps {
            b.add_point(p);
        }
        b
    };
    if bbox(&pa).enlarged(reach + on_tol()).distance_to_box(&bbox(&bp)) > 0.0 {
        return Vec::new();
    }
    // The nearest point of `b`'s polyline: blocks of segments with their boxes, skipped when
    // farther than the best so far.
    const BLOCK: usize = 32;
    let blocks: Vec<(usize, crate::math::BoundingBox)> = (0..m).step_by(BLOCK).map(|j| (j, bbox(&bp[j..(j + BLOCK + 1).min(m + 1)]))).collect();
    // (From the segment nearest the sample before, whose foot is near: a small best so far
    // skips most blocks.)
    let hint = std::cell::Cell::new(0usize);
    let near_b = |q: Point| {
        let mut best = (f64::INFINITY, blo);
        let mut at = hint.get();
        for j in hint.get().saturating_sub(2)..(hint.get() + 3).min(m) {
            let (d, s) = segment_gap(bp[j], bp[j + 1], q);
            if d < best.0 {
                (best, at) = ((d, bt[j] + s * (bt[j + 1] - bt[j])), j);
            }
        }
        for &(start, ref bx) in &blocks {
            if bx.distance_to_point(q) >= best.0 {
                continue;
            }
            for j in start..(start + BLOCK).min(m) {
                let (d, s) = segment_gap(bp[j], bp[j + 1], q);
                if d < best.0 {
                    (best, at) = ((d, bt[j] + s * (bt[j + 1] - bt[j])), j);
                }
            }
        }
        hint.set(at);
        best
    };
    let gaps: Vec<(f64, f64)> = pa.iter().map(|&q| near_b(q)).collect();
    // Local minima of the gap (where the curves nearly coincide there are many: the deepest
    // are enough).
    let mut minima: Vec<usize> = (0..=n)
        .filter(|&i| {
            let d = gaps[i].0;
            let (before, after) = (if i > 0 { gaps[i - 1].0 } else { f64::INFINITY }, if i < n { gaps[i + 1].0 } else { f64::INFINITY });
            d <= before && d <= after && d <= reach
        })
        .collect();
    minima.sort_by(|&x, &y| gaps[x].0.total_cmp(&gaps[y].0));
    minima.truncate(64);
    minima.sort_unstable();
    let mut out: Vec<Point> = Vec::new();
    for i in minima {
        let (sa, sb) = crossing_near(a, b, ta[i], gaps[i].1, 2.0 * (hi - lo).abs() / n as f64, 2.0 * (bhi - blo).abs() / m as f64);
        let q = a.point(sa);
        // (A point found already first: the projection onto all of `b` costs most.)
        if b.point(sb).distance(q) <= on_tol() && !out.iter().any(|x| x.distance(q) <= on_tol()) && b.project(q).1 <= on_tol() {
            out.push(q);
        }
    }
    out
}

/// Where curves `a` and `b` come nearest from `(sa, sb)` on them: Gauss–Newton on both
/// parameters at once (damped where a step would not bring them nearer), which converges
/// fast where they cross at however small an angle; alternate projections between them,
/// converging slowly there, where it stalls short or strays farther than `within_a` and
/// `within_b` (in their parameters) from where it started, nearer another crossing.
fn crossing_near(a: &Section, b: &Section, start_a: f64, start_b: f64, within_a: f64, within_b: f64) -> (f64, f64) {
    let (mut sa, mut sb) = (start_a, start_b);
    let ((alo, ahi), (blo, bhi)) = (a.range(), b.range());
    let clamp = |s: f64, lo: f64, hi: f64| s.clamp(lo.min(hi), lo.max(hi));
    let tangent = |c: &Section, s: f64, lo: f64, hi: f64| {
        let h = 1e-7 * (hi - lo).abs().max(1e-12);
        let (x, y) = (clamp(s - h, lo, hi), clamp(s + h, lo, hi));
        (c.point(y) - c.point(x)) * (1.0 / (y - x).max(1e-300))
    };
    let mut gap = a.point(sa).distance(b.point(sb));
    let mut damping = 0.0;
    for _ in 0..40 {
        if gap <= 1e-3 * on_tol() {
            break;
        }
        let (da, db) = (tangent(a, sa, alo, ahi), tangent(b, sb, blo, bhi));
        let r = a.point(sa) - b.point(sb);
        // (J = [da, -db]: Jᵀ J + λ diag, Jᵀ r.)
        let (m11, m12, m22) = (da.dot(da), -da.dot(db), db.dot(db));
        let (g1, g2) = (da.dot(r), -db.dot(r));
        let mut stepped = false;
        for _ in 0..8 {
            let (k11, k22) = (m11 * (1.0 + damping), m22 * (1.0 + damping));
            let det = k11 * k22 - m12 * m12;
            if !(det.abs() > 1e-300) {
                damping = damping.max(1e-6) * 10.0;
                continue;
            }
            let (x1, x2) = ((k22 * g1 - m12 * g2) / det, (k11 * g2 - m12 * g1) / det);
            let (na, nb) = (clamp(sa - x1, alo, ahi), clamp(sb - x2, blo, bhi));
            let now = a.point(na).distance(b.point(nb));
            if now < gap {
                (sa, sb, gap) = (na, nb, now);
                damping *= 0.1;
                stepped = true;
                break;
            }
            damping = damping.max(1e-6) * 10.0;
        }
        if !stepped {
            break;
        }
    }
    // (Where it stalls short of meeting, or strays, alternate projections from the start.)
    if gap > on_tol() || (sa - start_a).abs() > within_a || (sb - start_b).abs() > within_b {
        (sa, sb) = (start_a, start_b);
        let mut q = a.point(sa);
        for _ in 0..60 {
            let previous = q;
            (sb, _) = b.project_near(q, sb);
            (sa, _) = a.project_near(b.point(sb), sa);
            q = a.point(sa);
            if q.distance(previous) <= 1e-12 {
                break;
            }
        }
    }
    (sa, sb)
}

/// Whether two curves are helices of one screw (see [`crate::geometry::screw_strip::Helix`]):
/// two paths along it are one, or apart all along (a screw carries points at one distance
/// from each other), so they cross nowhere.
fn same_screw_helices(c1: &Curve, c2: &Curve) -> bool {
    let (Curve::BSpline(a), Curve::BSpline(b)) = (c1, c2) else { return false };
    let (Some(h1), Some(h2)) = (a.helix(), b.helix()) else { return false };
    let scale = a.poles().iter().chain(b.poles()).map(|p| (*p - Point::ORIGIN).length()).fold(0.0, f64::max);
    h1.same_screw(h2.axis, h2.rise_per_radian, scale)
}

/// Points where two edges cross (pass within `tolerance`) away from their ends: `(t on e1,
/// s on e2)`.
fn edge_crossings(e1: &Edge, e2: &Edge, tolerance: f64) -> Vec<(f64, f64)> {
    let (Some(c1), Some(c2)) = (&e1.curve, &e2.curve) else { return Vec::new() };
    // On one circle or line (pieces of coincident edges of the two operands) the edges
    // cross nowhere: their ends split each other as vertices lying on them.
    if same_carrier(c1, c2) || same_screw_helices(c1, c2) {
        return Vec::new();
    }
    // The edges' samples (kept with them: an edge meets many others).
    let (k1, k2) = (e1.chords.get_or_init(|| Chords::of(c1, e1.first, e1.last)), e2.chords.get_or_init(|| Chords::of(c2, e2.first, e2.last)));
    let (t1, p1, t2, p2) = (&k1.params, &k1.points, &k2.params, &k2.points);
    let mut out: Vec<(f64, f64)> = Vec::new();
    // Chords' boxes widened by half their length (the reach below): pairs whose boxes miss
    // each other are passed over, a run of the second edge's at once where its box misses.
    let misses = |(lo1, hi1): &([f64; 3], [f64; 3]), (lo2, hi2): &([f64; 3], [f64; 3])| (0..3).any(|k| lo1[k] > hi2[k] || lo2[k] > hi1[k]);
    for i in 0..p1.len() - 1 {
        let box1 = k1.boxes[i];
        for (run, run_box) in k2.runs.iter().enumerate() {
            if misses(&box1, run_box) {
                continue;
            }
            for j in run * Chords::RUN..((run + 1) * Chords::RUN).min(p2.len() - 1) {
                if misses(&box1, &k2.boxes[j]) {
                    continue;
                }
                // Closest points of the two chords.
                let (a, b, c, d) = (p1[i], p1[i + 1], p2[j], p2[j + 1]);
                let (u, v, s, r): (Vector, Vector, f64, f64) = crate::pieces::closest_on_segments(a, b, c, d);
                let gap = (a + u * s).distance(c + v * r);
                // (Curves stray from their chords by less than half a chord; a line's chord is
                // the line.)
                let straight = |c: &Curve| matches!(c, Curve::Line(_));
                let half = |c: &Curve, chord: Vector| if straight(c) { 0.0 } else { 0.5 * chord.length() };
                let reach = if straight(c1) || straight(c2) { half(c1, u) + half(c2, v) + tolerance } else { 0.5 * (u.length() + v.length()) };
                if gap > reach {
                    continue;
                }
                // Newton on |c1(t) - c2(s)|².
                let (mut t, mut q) = (t1[i] + (t1[i + 1] - t1[i]) * s, t2[j] + (t2[j + 1] - t2[j]) * r);
                for _ in 0..40 {
                    let (x, dx) = c1.d1(t);
                    let (y, dy) = c2.d1(q);
                    let f = x - y;
                    // Gauss-Newton: [dx -dy] [δt δq]ᵀ = -f.
                    let (m11, m12, m22) = (dx.dot(dx), -dx.dot(dy), dy.dot(dy));
                    let (r1, r2) = (-f.dot(dx), f.dot(dy));
                    let det = m11 * m22 - m12 * m12;
                    if det.abs() <= 1e-300 {
                        break;
                    }
                    let (dt, dq) = ((r1 * m22 - m12 * r2) / det, (m11 * r2 - m12 * r1) / det);
                    t += dt;
                    q += dq;
                    // Converged: the steps are down to rounding.
                    if dt.abs() <= 1e-15 * (1.0 + t.abs()) && dq.abs() <= 1e-15 * (1.0 + q.abs()) {
                        break;
                    }
                }
                let inside = |x: f64, a: f64, b: f64| x > a.min(b) + 1e-9 && x < a.max(b) - 1e-9;
                if !inside(t, e1.first, e1.last) || !inside(q, e2.first, e2.last) {
                    continue;
                }
                // Where a free edge, or a free-form one (a traced section's curve, shared by faces
                // of both operands), coincides with the other (a common stretch), they do not
                // cross: the stretch's ends split the edges as vertices lying on them.
                let step = 1e-3 * (e1.last - e1.first).abs();
                let along = [t - step, t + step].into_iter().filter(|&x| inside(x, e1.first, e1.last));
                let free_form = |c: &Curve| matches!(c, Curve::BSpline(_) | Curve::Bezier(_));
                if (e1.free || e2.free || (free_form(c1) && free_form(c2)))
                    && along.clone().count() > 0
                    && along.into_iter().all(|x| geom::project(c2, e2.first, e2.last, c1.point(x)).1 <= on_tol())
                {
                    continue;
                }
                if c1.point(t).distance(c2.point(q)) <= tolerance && !out.iter().any(|&(x, _)| (x - t).abs() <= 1e-9) {
                    out.push((t, q));
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Lines against cylinders and spheres, and ellipses against planes, in closed form find
    /// what the sampling finds: crossing, touching (tangent, and dipping through within the
    /// tolerance), missing, lying on and along the axis; where left to it, the sampling.
    #[test]
    fn closed_form_contacts_match_the_sampled_ones() {
        use crate::geometry::curve::Ellipse;
        use crate::geometry::surface::{Cylinder, Plane, Sphere};
        let cylinder = Surface::Cylinder(Cylinder::new(Frame::new(Point::new(0.5, -0.2, 1.0), Direction::new(0.1, 0.2, 1.0), Direction::new(1.0, 0.0, 0.0)), 2.0));
        let sphere = Surface::Sphere(Sphere::new(Frame::new(Point::new(-1.0, 0.3, 0.2), Direction::new(0.0, 0.0, 1.0), Direction::new(1.0, 0.0, 0.0)), 1.5));
        let mut seed = 4242u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let same = |a: &Contact, b: &Contact| match (a, b) {
            (Contact::On, Contact::On) => true,
            (Contact::At(x), Contact::At(y)) | (Contact::Along(x), Contact::Along(y)) => x.len() == y.len() && x.iter().zip(y).all(|(p, q)| (p - q).abs() <= 1e-9 * (1.0 + p.abs())),
            _ => false,
        };
        let (mut closed, mut total) = (0, 0);
        for surface in [&cylinder, &sphere] {
            let (centre, axis, r) = match surface {
                Surface::Cylinder(c) => (c.frame().origin(), Vector::from(c.frame().z()), c.radius()),
                Surface::Sphere(s) => (s.frame().origin(), Vector::new(0.0, 0.0, 1.0), s.radius()),
                _ => unreachable!(),
            };
            let side = Vector::from(Direction::from_vector(axis.cross(Vector::new(1.0, 0.0, 0.0))));
            let across = axis.cross(side);
            let mut lines: Vec<(Line, f64, f64)> = Vec::new();
            for _ in 0..400 {
                let o = centre + Vector::new(next() - 0.5, next() - 0.5, next() - 0.5) * (4.0 * r);
                let d = Direction::new(next() - 0.5, next() - 0.5, next() - 0.5);
                lines.push((Line::new(o, d), -6.0 * next(), 6.0 * next()));
            }
            // Tangent, dipping within the tolerance, missing by it; along the axis on the
            // surface and off it; short ones lying on it.
            for (gap, along) in [(0.0, 0.0), (-0.5 * TOL, 0.0), (0.5 * TOL, 0.3), (3.0 * TOL, 0.0), (-3.0 * TOL, 0.1), (0.5, 0.0), (-1e-3, 0.0)] {
                lines.push((Line::new(centre + side * (r + gap), Direction::from_vector(across + axis * along)), -3.3, 4.1));
            }
            lines.push((Line::new(centre + side * r, Direction::from_vector(axis)), -1.0, 2.0));
            lines.push((Line::new(centre + side * (r + 0.1), Direction::from_vector(axis)), -1.0, 2.0));
            lines.push((Line::new(centre + side * r, Direction::from_vector(across)), -1e-4, 1e-4));
            for (line, first, last) in lines {
                let curve = Curve::Line(line);
                total += 1;
                if let Some(found) = line_quadric_contact(&curve, first, last, surface) {
                    closed += 1;
                    let sampled = sampled_contact(&curve, first, last, surface, TOL);
                    assert!(same(&found, &sampled), "{line:?} {first}..{last} on {surface:?}: {found:?}, sampled {sampled:?}");
                }
            }
        }
        // (Most in closed form.)
        assert!(closed * 10 >= total * 9, "{closed} of {total} in closed form");
        // Ellipses against planes.
        let ellipse = Curve::Ellipse(Ellipse::new(Frame::new(Point::new(0.2, 0.1, 0.0), Direction::new(0.3, -0.2, 1.0), Direction::new(1.0, 0.0, 0.0)), 3.0, 1.2));
        for _ in 0..300 {
            let plane = Surface::Plane(Plane::new(Point::ORIGIN + Vector::new(next() - 0.5, next() - 0.5, next() - 0.5) * 6.0, Direction::new(next() - 0.5, next() - 0.5, next() - 0.5)));
            let (first, last) = if next() < 0.5 { (0.0, TAU) } else { (-3.0 * next(), 3.0 * next()) };
            let found = plane_contact(&ellipse, first, last, &plane).unwrap();
            let sampled = sampled_contact(&ellipse, first, last, &plane, TOL);
            assert!(same(&found, &sampled), "{plane:?} {first}..{last}: {found:?}, sampled {sampled:?}");
        }
    }

    /// Crossings of lines and conics found in closed form are those the sampling finds:
    /// the ellipses two equal cylinders meet in, circles and an arc across each other's
    /// planes, lines through an ellipse and a circle, lines crossing and passing within the
    /// tolerance; coplanar conics are left to the sampling.
    #[test]
    fn conic_crossings_match_the_sampled_ones() {
        use crate::geometry::curve::Ellipse;
        let dir = |x: f64, y: f64, z: f64| Direction::new(x, y, z);
        let s2 = std::f64::consts::SQRT_2;
        let closed = |c: Curve| Section::Closed(c, Default::default());
        let ellipse = |o: Point, z: Direction, x: Direction, a: f64, b: f64| Curve::Ellipse(Ellipse::new(Frame::new(o, z, x), a, b));
        let circle = |o: Point, z: Direction, x: Direction, r: f64| Curve::Circle(Circle::new(Frame::new(o, z, x), r));
        let line = |o: Point, d: Direction| Curve::Line(Line::new(o, d));
        let o = Point::ORIGIN;
        let cases: Vec<(Section, Section, usize)> = vec![
            // Equal cylinders along X and Y: ellipses in the planes x = y and x = -y.
            (closed(ellipse(o, dir(1.0, -1.0, 0.0), dir(1.0, 1.0, 0.0), 2.0 * s2, 2.0)), closed(ellipse(o, dir(1.0, 1.0, 0.0), dir(1.0, -1.0, 0.0), 2.0 * s2, 2.0)), 2),
            // Tilted and moved.
            (
                closed(ellipse(Point::new(0.3, 0.1, -0.2), dir(1.0, -1.0, 0.2), dir(1.0, 1.0, 0.0), 2.5, 1.5)),
                closed(circle(Point::new(0.3, 0.1, -0.2), dir(0.2, 1.0, 1.0), dir(1.0, 0.0, 0.0), 1.9)),
                0,
            ),
            (closed(circle(o, dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0), 1.0)), closed(circle(o, dir(0.0, 1.0, 0.0), dir(1.0, 0.0, 0.0), 1.0)), 2),
            (closed(circle(o, dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0), 1.0)), Section::Open(circle(o, dir(0.0, 1.0, 0.0), dir(1.0, 0.0, 0.0), 1.0), -0.5, 0.5), 1),
            (closed(circle(o, dir(0.0, 0.0, 1.0), dir(0.0, 1.0, 0.0), 1.0)), closed(circle(Point::new(0.0, 0.0, 0.0), dir(0.0, 1.0, 0.0), dir(1.0, 0.0, 0.0), 1.0)), 2),
            (Section::Open(line(Point::new(1.8, 0.0, 0.0), dir(0.0, 0.6, 0.8)), -5.0, 5.0), closed(ellipse(o, dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0), 2.0, 1.0)), 0),
            (Section::Open(line(Point::new(2.0, 0.0, -1.0), dir(0.0, 0.0, 1.0)), -5.0, 5.0), closed(ellipse(o, dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0), 2.0, 1.0)), 1),
            (closed(ellipse(o, dir(0.0, 0.3, 1.0), dir(1.0, 0.0, 0.0), 2.0, 1.0)), Section::Open(line(Point::new(-2.0, 0.0, -1.0), dir(0.0, 0.0, 1.0)), -5.0, 5.0), 1),
            (Section::Open(line(Point::new(-1.0, 0.0, 0.0), dir(1.0, 0.0, 0.0)), -5.0, 5.0), Section::Open(line(Point::new(0.0, -1.0, 0.0), dir(0.2, 1.0, 0.0)), -5.0, 5.0), 1),
            (Section::Open(line(Point::new(-1.0, 0.0, 0.0), dir(1.0, 0.0, 0.0)), -5.0, 5.0), Section::Open(line(Point::new(0.0, -1.0, 3e-7), dir(0.0, 1.0, 0.0)), -5.0, 5.0), 1),
            (Section::Open(line(Point::new(-1.0, 0.0, 0.0), dir(1.0, 0.0, 0.0)), -5.0, 5.0), Section::Open(line(Point::new(0.0, -1.0, 1e-4), dir(0.0, 1.0, 0.0)), -5.0, 5.0), 0),
        ];
        for (k, (a, b, count)) in cases.iter().enumerate() {
            let found = conic_crossings(a, b).unwrap_or_else(|| panic!("case {k}: left to sampling"));
            let sampled = scanned_crossings(a, b);
            assert_eq!(found.len(), *count, "case {k}: {found:?}");
            assert_eq!(sampled.len(), *count, "case {k}: sampled {sampled:?}");
            for p in &found {
                assert!(sampled.iter().any(|q| q.distance(*p) <= 1e-9), "case {k}: {p:?} not among {sampled:?}");
            }
        }
        // Coplanar: left to the sampling.
        let a = closed(circle(o, dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0), 1.0));
        let b = closed(ellipse(Point::new(0.5, 0.0, 0.0), dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0), 1.0, 0.5));
        assert!(conic_crossings(&a, &b).is_none());
    }

    /// Samples running along a line and turning up from it: the turn found (and none among a
    /// circle's samples, 48 of them).
    #[test]
    fn samples_turning_sharply() {
        let mut points: Vec<Point> = (0..=40).map(|i| Point::new(0.0125 * i as f64, 0.0, 2e-6)).collect();
        points.extend((1..=8).map(|k| Point::new(0.5 + 0.001 * k as f64, 0.0, 2e-6 + 0.0125 * k as f64)));
        assert_eq!(sharp_turns(&points), Some(vec![40]));
        let circle: Vec<Point> = (0..48).map(|i| Point::new((i as f64 * TAU / 48.0).cos(), (i as f64 * TAU / 48.0).sin(), 0.0)).collect();
        assert_eq!(sharp_turns(&circle), None);
        // (Nor a coarsely sampled one, turning 30 degrees at each sample.)
        let coarse: Vec<Point> = (0..12).map(|i| Point::new((i as f64 * TAU / 12.0).cos(), (i as f64 * TAU / 12.0).sin(), 0.0)).collect();
        assert_eq!(sharp_turns(&coarse), None);
    }

    /// A line through a cylinder of radius 3 at a shallow angle (a sine of 0.02 where it
    /// leaves it), its middle, one of its samples, 5 × 10⁻⁸ inside the cylinder: within the
    /// tolerance of it, and 2.5 × 10⁻⁶ along the line short of where it leaves. It meets the
    /// cylinder there, at the crossing as where it enters between two samples, not at the
    /// sample: a vertex put at the sample would lie off the section of the cylinder with a
    /// face through the line as nearly tangent to it by more than the classifying distance.
    #[test]
    fn a_sample_beside_a_shallow_crossing_is_not_the_crossing() {
        let cylinder = Surface::Cylinder(crate::geometry::surface::Cylinder::new(Frame::new(Point::ORIGIN, Direction::Z, Direction::X), 3.0));
        let direction = Direction::new(0.02, 0.9998, 0.0);
        let middle = Point::new(3.0 - 5e-8, 0.0, 0.0);
        let line = Curve::Line(Line::new(middle - Vector::from(direction), direction));
        assert!(geom::signed_distance(&cylinder, line.point(1.0)).abs() > 4e-8);
        let Contact::At(roots) = surface_contact(&line, 0.0, 2.0, &cylinder, 0.0) else { panic!("crossing it") };
        assert_eq!(roots.len(), 2, "{roots:?}");
        for t in roots {
            let off = geom::signed_distance(&cylinder, line.point(t));
            assert!(off.abs() <= 1e-12, "at {t}: {off:e} off the cylinder");
        }
    }

    /// A curve lying along a surface between two of its samples as nearly as the surface was
    /// made, their distance changing sign three times there (0.6, 0.35 and 0.02 of the
    /// samples' spacing before the second sample, which is 8 × 10⁻⁸ past the last): it meets
    /// the surface at the crossing next to that sample, not at another of them.
    #[test]
    fn a_sample_beside_the_last_of_three_crossings_is_met_at_that_one() {
        let plane = Surface::Plane(crate::geometry::surface::Plane::XY);
        let line = Curve::Line(Line::new(Point::ORIGIN, Direction::X));
        let n = 32;
        let ts: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
        let g = |t: f64| {
            let x = (t - 0.5) * n as f64;
            -1.9e-5 * (x + 0.6) * (x + 0.35) * (x + 0.02)
        };
        assert!(g(0.5) < 0.0 && g(0.5) > -TOL);
        let Contact::At(roots) = contact_from(&line, 0.0, 1.0, &plane, 0.0, n, &ts, &g) else { panic!("crossing it") };
        assert_eq!(roots.len(), 1, "{roots:?}");
        assert!((roots[0] - (0.5 - 0.02 / n as f64)).abs() <= 1e-12, "{roots:?}");
    }

    /// The plane z = 0 and the surface z = x y (y − 0.4) meet in the lines x = 0, y = 0 and
    /// y = 0.4, and touch at the origin, crossing there (where the first two cross). A section
    /// traced along y = 0.4, its samples 0.5 apart and in line, passes 0.4 beside the origin
    /// (within two samples' spacing): it runs straight on past it, not through it, and does not
    /// pass it. (A funnel's rib, filleted, against the funnel's wall it lies along: such a section
    /// was split at a point 0.41 beside it, its piece from there leaving the surfaces, no pcurve
    /// found for it.) A section traced along y = 0 and turning, across the origin, onto x = 0,
    /// its samples a quarter from it on either side, cuts the corner there by 0.18: it may bend
    /// out as far as the stretches either side of the corner turn, and passes it.
    #[test]
    fn a_section_running_straight_past_a_point_where_the_surfaces_touch_does_not_pass_it() {
        use crate::geometry::surface::{BezierSurface, Plane};
        let (size, a) = (3.0, 0.4);
        // (Bernstein poles, over u and v from 0 to 1 for x and y from −size to size: linear
        // in x, quadratic in y.)
        let poles = [-size, size]
            .iter()
            .map(|&x| {
                let z = |y: f64| x * y * (y - a);
                let (z0, z1, zm) = (z(-size), z(size), z(0.0));
                vec![Point::new(x, -size, z0), Point::new(x, 0.0, 2.0 * zm - 0.5 * (z0 + z1)), Point::new(x, size, z1)]
            })
            .collect();
        let other = Surface::Bezier(BezierSurface::new(poles));
        let base = Surface::Plane(Plane::XY);
        let section = |points: Vec<Point>| {
            let uv = points.iter().map(|&p| { let uv = geom::uv_of(&base, p); (uv[0], uv[1]) }).collect();
            let traced = Traced { uv, u_period: None, v_period: None, st: None, base: base.clone(), other: other.clone(), last: Default::default() };
            Section::Sampled(points, false, Box::new(traced))
        };
        for p in [Point::new(0.0, a, 0.0), Point::new(1.3, 0.0, 0.0)] {
            assert!(geom::signed_distance(&other, p).abs() <= 1e-12, "{p:?} off the surface");
        }
        assert!(touching_across(&base, &other, Point::ORIGIN));
        let straight = section((0..=10).map(|i| Point::new(-2.5 + 0.5 * i as f64, a, 0.0)).collect());
        assert_eq!(straight.rough_at(Point::ORIGIN), None);
        let mut corner: Vec<Point> = (0..=9).map(|i| Point::new(-2.5 + 0.25 * i as f64, 0.0, 0.0)).collect();
        corner.extend((1..=9).map(|i| Point::new(0.0, 0.25 * i as f64, 0.0)));
        let corner = section(corner);
        assert!(corner.rough_at(Point::ORIGIN).is_some_and(|rough| rough >= corner.project(Point::ORIGIN).1));
    }
}
