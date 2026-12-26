//! In each section square to the edge the ball's centre lies at its radius from both sides
//! of the edge, each side a face at the edge with its neighbours across edges away from
//! the edge's ends. Distances are to the faces as bounded (to a face's edges where its
//! surface's nearest point lies off it), so a ball touching a face beyond, or rolling over
//! the edge between two, comes out of the same equations.
//!
//! The solid is then rebuilt without tangent meetings for a boolean to find:
//!
//! 1. A wedge is cut away: in each section, from one contact out and round beyond the edge
//!    to the other, closed by the chord between the contacts. Its faces cross the solid's
//!    faces, along the contact curves and away from them.
//! 2. The lens between that chord and the ball's arc is lofted the same way and kept
//!    within the solid (trimmed by the faces at the edge's ends, and where the ball hangs
//!    over a hole, by the faces there).
//! 3. The chord faces of both are dropped, and the rest sewn along the contact curves and
//!    the chords' traces on the end faces. Faces split along the way are merged again.
//!
//! At a concave edge the fillet adds what lies between the faces and the ball. The wedge
//! there runs from within the ball out through each contact, along a line crossing the face
//! (so that cutting it away splits the faces exactly along the contacts); the solid's faces
//! it leaves and the ball's arcs between the contacts are sewn. Around a closed edge the
//! sections make rings, with no ends.

use crate::error::{Error, Result};
use crate::geometry::curve::{Circle, Curve};
use crate::geometry::extrema::{nearest_on_curve, nearest_on_surface};
use crate::geometry::surface::Surface;
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Direction, Frame, Point, Point2, Vector};
use crate::topo::{Model, Kind, Ref, TypedId};
use crate::blend::topo_query as tq;
use crate::{boolean, loft, make, sew, unify};

mod apex;
mod faces;
mod trim;

pub(super) use faces::{fillet_faces, full_round};
pub(super) use apex::{roll_past, Apex};

/// A face measured from: its surface where it is, its boundary in its parameters (to tell
/// points on it) and its edges' curves.
struct Bounded {
    face: Ref,
    /// A box around it.
    bbox: crate::math::BoundingBox,
    surface: Surface,
    loops: Vec<Vec<Point2>>,
    /// The pcurves `loops` samples, each with its range.
    loop_curves: Vec<(crate::geometry::curve2::Curve2, f64, f64)>,
    edges: Vec<(Curve, f64, f64)>,
    /// The edges themselves.
    edge_shapes: Vec<Ref>,
    /// The faces across each of `edges`.
    beyond: Vec<Vec<Surface>>,
    u_period: Option<f64>,
    v_period: Option<f64>,
    uv_tolerance: f64,
    near: std::cell::Cell<Option<(f64, f64)>>,
}

impl Bounded {
    fn of(model: &Model, shape: Ref, face: Ref) -> Option<Bounded> {
        Self::of_with(model, face, Some(shape))
    }

    /// [`Bounded::of`], with the faces beyond its edges and its box (for measuring distances
    /// to it among others) found or not: only telling points on it from points off it, they
    /// are not needed, and finding them is the slow part. The faces beyond are looked for
    /// within `whole` (the shape `face` belongs to), when given.
    fn of_with(model: &Model, face: Ref, whole: Option<Ref>) -> Option<Bounded> {
        let surface = tq::placed_surface(model, &face).ok()?;
        let mut loops = Vec::new();
        let mut loop_curves = Vec::new();
        for side in tq::sides_of(model, &face).ok()? {
            let Some((pcurve, first, last)) = tq::curve2_of(model, side.use_id).ok()? else { continue };
            const N: usize = 128;
            loops.push((0..=N).map(|i| pcurve.point(first + (last - first) * i as f64 / N as f64)).collect::<Vec<Point2>>());
            loop_curves.push((pcurve, first, last));
        }
        let mut edges = Vec::new();
        let mut edge_shapes = Vec::new();
        for e in model.occurrences(&face, Kind::Edge).ok()? {
            let e = Ref { reversed: false, ..e };
            let Some(curve) = tq::curve_of(model, &e).ok()? else { continue };
            edges.push(curve);
            edge_shapes.push(e);
        }
        let ids: Vec<crate::topo::EdgeId> = edge_shapes.iter().filter_map(|e| crate::topo::EdgeId::from_any(e.id)).collect();
        let beyond: Vec<Vec<Surface>> = match whole {
            None => vec![Vec::new(); ids.len()],
            Some(shape) => {
                let around = crate::topo::AncestorIndex::build(model, shape.id, Kind::Edge, Kind::Face).ok()?;
                ids.iter()
                    .map(|&e| {
                        around
                            .parents_of(e)
                            .iter()
                            .filter(|&&f| f != face.id)
                            .filter_map(|&f| crate::topo::FaceId::from_any(f))
                            .filter_map(|f| model.face(f).ok().map(|f| f.surface().clone()))
                            .collect()
                    })
                    .collect()
            }
        };
        let (mut lo, mut hi) = (Point2::new(f64::INFINITY, f64::INFINITY), Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
        for q in loops.iter().flatten() {
            (lo.x, lo.y, hi.x, hi.y) = (lo.x.min(q.x), lo.y.min(q.y), hi.x.max(q.x), hi.y.max(q.y));
        }
        let uv_tolerance = 1e-7 * lo.distance(hi);
        let bbox = if whole.is_some() { crate::properties::bounding_box(model, face) } else { crate::math::BoundingBox::default() };
        Some(Bounded { face, bbox, edge_shapes, u_period: surface.u_period(), v_period: surface.v_period(), surface, loops, loop_curves, edges, beyond, uv_tolerance, near: std::cell::Cell::new(None) })
    }

    /// Whether `(u, v)` lies on the face (inside its loops, even-odd, or on them).
    fn contains(&self, uv: (f64, f64)) -> bool {
        self.locate(uv) != Some(false)
    }

    /// Where `(u, v)` lies: inside the face (`Some(true)`), on its loops (`None`) or outside
    /// (`Some(false)`).
    fn locate(&self, (u, v): (f64, f64)) -> Option<bool> {
        // How far `q` lies from the segment `a b`.
        let gap = |a: Point2, b: Point2, q: Point2| {
            let (ab, aq) = (b - a, q - a);
            let s = (aq.dot(ab) / ab.dot(ab).max(1e-300)).clamp(0.0, 1.0);
            (aq - ab * s).length()
        };
        let shifts = |period: Option<f64>| match period {
            Some(p) => vec![0.0, -p, p],
            None => vec![0.0],
        };
        for su in shifts(self.u_period) {
            for sv in shifts(self.v_period) {
                let q = Point2::new(u + su, v + sv);
                // (The ray a little off `q`, by less than the loops are told from: through a
                // point where a loop closes, its two ends a rounding error apart, as a circle's
                // start level with `q`, it would cross it once too few.)
                let y = q.y + 0.37 * self.uv_tolerance;
                let crosses = |a: Point2, b: Point2| -> bool { crate::pieces::crosses_level([a.x, a.y], [b.x, b.y], q.x, y) };
                let mut crossings = 0;
                for (l, (pcurve, first, last)) in self.loops.iter().zip(&self.loop_curves) {
                    let step = (last - first) / (l.len() - 1) as f64;
                    for (i, w) in l.windows(2).enumerate() {
                        // (Near a curve its samples stray from, its own points: within their
                        // sag a point is told from the loop by the loop itself. Not near where
                        // `q` lies outside the segment's box grown by more than that.)
                        let (dx, dy) = ((w[1].x - w[0].x).abs(), (w[1].y - w[0].y).abs());
                        let grown = 0.25 * (dx + dy) + self.uv_tolerance;
                        let boxed = q.x >= w[0].x.min(w[1].x) - grown && q.x <= w[0].x.max(w[1].x) + grown && q.y >= w[0].y.min(w[1].y) - grown && q.y <= w[0].y.max(w[1].y) + grown;
                        if boxed && gap(w[0], w[1], q) <= 0.25 * w[0].distance(w[1]) + self.uv_tolerance {
                            const FINE: usize = 128;
                            let at = |j: usize| if j == 0 { w[0] } else if j == FINE { w[1] } else { pcurve.point(first + step * (i as f64 + j as f64 / FINE as f64)) };
                            let mut a = w[0];
                            for j in 1..=FINE {
                                let b = at(j);
                                if gap(a, b, q) <= self.uv_tolerance {
                                    return None;
                                }
                                crossings += usize::from(crosses(a, b));
                                a = b;
                            }
                        } else {
                            crossings += usize::from(crosses(w[0], w[1]));
                        }
                    }
                }
                if crossings % 2 == 1 {
                    return Some(true);
                }
            }
        }
        Some(false)
    }

    /// The distance from `p` to the face, the nearest point of it, and where that lies: on
    /// the face (`None`) or on its edge of that index.
    fn nearest(&self, p: Point) -> (f64, Point, Option<usize>) {
        let (u, v, d) = nearest_on_surface(p, &self.surface, self.near.get());
        // (A foot on the surface's bounds and on the face's loops, the point lying beyond
        // them: the nearest point is on one of the face's edges, found there with which.)
        let on_bounds = {
            use crate::geometry::ParametricSurface;
            let (u0, u1, v0, v1) = self.surface.bounds();
            (self.u_period.is_none() && (u <= u0 || u >= u1)) || (self.v_period.is_none() && (v <= v0 || v >= v1))
        };
        if u.is_finite() && v.is_finite() && self.locate((u, v)).unwrap_or(!on_bounds) {
            self.near.set(Some((u, v)));
            return (d, self.surface.point(u, v), None);
        }
        self.edges
            .iter()
            .enumerate()
            .map(|(i, (c, a, b))| {
                let foot = nearest_on_curve(p, c, *a, *b);
                let q = c.point(foot.parameter);
                (q.distance(p), q, Some(i))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap_or((f64::INFINITY, p, None))
    }
}

/// One side of the edge: the faces to keep the ball's radius from; and along an open edge,
/// its ends' planes (a point and the way out past it), past which a face beyond the edge's
/// own is no matter.
struct Side(Vec<Bounded>, Vec<(Point, Vector)>);

/// What a contact lies on: a face of the side, and an edge of it or the face itself.
type Support = (usize, Option<usize>);

impl Side {
    /// The distance from `p` to the side, the nearest point and what that lies on: of the
    /// points nearest on its faces, those toward `at` (the ball's side facing the edge, the
    /// part of it the fillet is: a face its far side reaches is no matter).
    fn nearest(&self, p: Point, at: Point) -> (f64, Point, Support) {
        // (Nearest boxes first; a face whose box lies further than a point found is passed
        // over.)
        let mut order: Vec<(f64, usize)> = self.0.iter().enumerate().map(|(i, f)| (f.bbox.distance_to_point(p), i)).collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut best = (f64::INFINITY, p, (0, None));
        for (reach, i) in order {
            if reach > best.0 {
                break;
            }
            let (d, q, edge) = self.0[i].nearest(p);
            // (Of two as near, the first: an edge two faces share is as near on both.)
            let nearer = d < best.0 || (d == best.0 && i < best.2 .0);
            // (Not a face beyond the edge's own where it lies past an end, or in its plane as far as
            // the face tells points on its boundary and lying past it: the ball's end
            // section reaches over it, where a face round the end, as a slab's top round a
            // block standing on it, goes on; the face at the end cuts the fillet there.)
            let past = i > 0 && self.1.iter().any(|&(o, out)| {
                let band = 2.0 * self.0[i].uv_tolerance.max(1e-9 * (1.0 + (q - o).length()));
                let off = (q - o).dot(out);
                // (In the plane: past where the face lies on the far side of it, nothing of it
                // just short of the plane there.)
                off > band || (off > -band && {
                    let inner = q - out * (5.0 * band);
                    let (u, v, _) = nearest_on_surface(inner, &self.0[i].surface, None);
                    self.0[i].locate((u, v)) == Some(false)
                })
            });
            if nearer && !past && (q - p).dot(at - p) > 0.0 {
                best = (d, q, (i, edge));
            }
        }
        best
    }
}

/// The faces of each side of `edge` (between `faces`): each face and its neighbours across
/// edges meeting neither end of `edge` (the faces beyond it, not those at the edge's ends).
fn sides(model: &Model, shape: Ref, edge: Ref, faces: [Ref; 2]) -> Result<[Side; 2]> {
    let (a, b) = model.ends(&edge)?;
    let ends = [a, b];
    let all = model.occurrences(&shape, Kind::Face)?;
    let side = |face: Ref, other: Ref| -> Result<Side> {
        let mut members = vec![face];
        for e in model.occurrences(&face, Kind::Edge)? {
            if e.id == edge.id {
                continue;
            }
            let (p, q) = model.ends(&e)?;
            if ends.contains(&p) || ends.contains(&q) {
                continue;
            }
            let e_id = tq::id_of::<crate::topo::EdgeId>(&e)?;
            for &f in &all {
                let fresh = f.id != face.id && f.id != other.id && !members.iter().any(|m| m.id == f.id);
                if fresh && tq::uses_edge(model, &f, e_id)? {
                    members.push(f);
                }
            }
        }
        Ok(Side(members.into_iter().filter_map(|f| Bounded::of(model, shape, f)).collect(), Vec::new()))
    };
    Ok([side(faces[0], faces[1])?, side(faces[1], faces[0])?])
}

/// A section of the fillet: the point of the edge (or its continuation), the ball's centre
/// and where it touches the two sides.
#[derive(Clone, Copy)]
struct Section {
    /// The edge's parameter.
    t: f64,
    at: Point,
    center: Point,
    contacts: [Point; 2],
    /// The contacts' parameters on the faces they lie on (not on edges).
    uv: [Option<Point2>; 2],
    /// The ball's radius there.
    radius: f64,
}

/// Where [`roll`] puts a section at each switch of what the contacts lie on: nowhere, or
/// one found by bisection (where the contact first lies on what it switches to), or found
/// faster where the ball rolls from a face onto its edge or back.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Switches {
    Ignored,
    Bisected,
    Found,
}

/// The ball along an edge, section by section (see [`roll`]).
struct Rolled {
    sections: Vec<Section>,
    /// What the contacts of each section lie on.
    supports: Vec<[Support; 2]>,
    /// The sections where the contacts switch.
    breaks: Vec<usize>,
    side_set: [Side; 2],
    convex: bool,
    closed: bool,
    /// The edge's tangents at its start and end.
    tangents: [Vector; 2],
}

/// The curve a fillet runs along: one edge's, or a chain of edges going on into one another
/// smoothly. Piece `i` runs from `a` to `b` of its curve (the chain's way along it, which
/// may be against the curve's), at spine parameters `i` to `i + 1`.
struct Spine {
    pieces: Vec<(Curve, f64, f64)>,
    /// Each piece's length up to each of [`Spine::SAMPLES`] steps along it, from the
    /// spine's start.
    lengths: Vec<Vec<f64>>,
    closed: bool,
}

impl Spine {
    const SAMPLES: usize = 64;
    /// The fewest sections along one piece.
    const LEAST: usize = 4;

    fn new(pieces: Vec<(Curve, f64, f64)>, closed: bool) -> Spine {
        let mut total = 0.0;
        let lengths = pieces
            .iter()
            .map(|(c, a, b)| {
                let points: Vec<Point> = (0..=Self::SAMPLES).map(|i| c.point(a + (b - a) * i as f64 / Self::SAMPLES as f64)).collect();
                let start = total;
                let along: Vec<f64> = std::iter::once(start).chain(points.windows(2).scan(start, |l, w| { *l += w[0].distance(w[1]); Some(*l) })).collect();
                total = *along.last().expect("samples");
                along
            })
            .collect();
        Spine { pieces, lengths, closed }
    }

    /// The parameter range: 0 to the number of pieces.
    fn end(&self) -> f64 {
        self.pieces.len() as f64
    }

    /// The piece at spine parameter `s`, and the fraction along it.
    fn piece(&self, s: f64) -> (usize, f64) {
        let i = (s.floor().max(0.0) as usize).min(self.pieces.len() - 1);
        (i, (s - i as f64).clamp(0.0, 1.0))
    }

    /// The point at `s` and the unit direction along the spine there.
    fn d1(&self, s: f64) -> (Point, Vector) {
        let (i, f) = self.piece(s);
        let (c, a, b) = &self.pieces[i];
        let (p, d) = c.d1(a + (b - a) * f);
        (p, d.normalized() * (b - a).signum())
    }

    /// About `count` parameters along the spine, from its start to its end: each piece's
    /// share by its length, at least [`Spine::LEAST`] (evenly in its own parameter within
    /// it). Sections spaced so are about as far apart on long pieces as on short ones, and
    /// a short piece is not passed over.
    fn parameters(&self, count: usize) -> Vec<f64> {
        let total = *self.lengths.last().and_then(|l| l.last()).expect("samples");
        let mut ts = Vec::with_capacity(count + 1);
        for (i, along) in self.lengths.iter().enumerate() {
            let length = along.last().expect("samples") - along[0];
            let n = ((count as f64 * length / total.max(1e-300)).round() as usize).max(Self::LEAST);
            ts.extend((0..n).map(|k| i as f64 + k as f64 / n as f64));
        }
        ts.push(self.end());
        ts
    }

    /// The fraction of the spine's length up to `s`.
    fn fraction(&self, s: f64) -> f64 {
        let (i, f) = self.piece(s);
        let along = &self.lengths[i];
        let x = f * Self::SAMPLES as f64;
        let k = (x.floor() as usize).min(Self::SAMPLES - 1);
        let l = along[k] + (along[k + 1] - along[k]) * (x - k as f64);
        let total = *self.lengths.last().and_then(|l| l.last()).expect("samples");
        l / total.max(1e-300)
    }
}

/// The faces of `shape` bounded by `edge`, each with the direction of the edge in its
/// boundary (+1 along the edge's own).
fn faces_of(model: &Model, shape: Ref, edge: Ref) -> Result<Vec<(Ref, f64)>> {
    let mut faces: Vec<(Ref, f64)> = Vec::new();
    for face in model.occurrences(&shape, Kind::Face)? {
        for side in tq::sides_of(model, &face)? {
            if side.edge.id == edge.id {
                faces.push((face, if side.edge.reversed { -1.0 } else { 1.0 }));
            }
        }
    }
    Ok(faces)
}

/// The ball of radius `radius(s)` along `edge` of `shape` (`s` the fraction of the edge's
/// length from its start), in `count` sections and one more where the contacts change what
/// they lie on (the ball rolling onto another face, or over an edge; found by bisection,
/// where the fillet's faces end). Around a closed edge the last section is the first.
fn roll(model: &Model, shape: Ref, edge: Ref, radius: &dyn Fn(f64) -> f64, count: usize, switches: Switches) -> Result<Rolled> {
    let faces = faces_of(model, shape, edge)?;
    let [(f0, along0), (f1, along1)] = faces[..] else {
        return Err(Error::InvalidInput(format!("a fillet edge must bound two faces, it bounds {}", faces.len())));
    };
    let (curve, t0, t1) = tq::curve_of(model, &edge)?.ok_or_else(|| Error::InvalidInput("a degenerate edge has no fillet".into()))?;
    let (va, vb) = model.ends(&Ref { reversed: false, ..edge })?;
    let closed = va == vb;
    let mut side_set = sides(model, shape, edge, [f0, f1])?;
    if !closed {
        use crate::geometry::ParametricCurve;
        let (_, d0) = curve.d1(t0);
        let (_, d1) = curve.d1(t1);
        let ends = vec![(curve.point(t0), -d0.normalized()), (curve.point(t1), d1.normalized())];
        for side in &mut side_set {
            side.1 = ends.clone();
        }
    }
    let spine = Spine::new(vec![(curve.clone(), t0, t1)], closed);
    let rolled = roll_on(model, &spine, side_set, [(f0, along0), (f1, along1)], radius, count, switches);
    // (Around a closed edge on a periodic curve whose contacts switch just at its start, as
    // where the ball rides a rim the edge's start lies within: rolled from elsewhere round
    // it, the radius law turned with it.)
    match rolled {
        Err(Error::InvalidInput(ref why)) if closed && why.contains("switch at the closed edge's start") && curve.period().is_some_and(|p| ((t1 - t0) - p).abs() <= 1e-9 * p) => {
            for k in 1..8 {
                let shift = (t1 - t0) * k as f64 / 8.0;
                let turned = Spine::new(vec![(curve.clone(), t0 + shift, t1 + shift)], true);
                let law = |s: f64| radius((s + k as f64 / 8.0).fract());
                if let Ok(rolled) = roll_on(model, &turned, sides(model, shape, edge, [f0, f1])?, [(f0, along0), (f1, along1)], &law, count, switches) {
                    return Ok(rolled);
                }
            }
            rolled
        }
        other => other,
    }
}

/// [`roll`] along `spine`, between the sides `side_set`; `faces` the faces at the spine's
/// start, each with the spine's direction in its boundary (+1 along it); `count` sections
/// for each piece of the spine.
fn roll_on(model: &Model, spine: &Spine, side_set: [Side; 2], faces: [(Ref, f64); 2], radius: &dyn Fn(f64) -> f64, count: usize, switches: Switches) -> Result<Rolled> {
    let [(f0, along0), (f1, along1)] = faces;
    let (t0, t1) = (0.0, spine.end());
    let closed = spine.closed;
    let count = count * spine.pieces.len();
    // The radius at a parameter of the spine (by the fraction of its length up to there),
    // and the largest, for scales.
    let radius_at = |t: f64| radius(spine.fraction(t));
    let largest = largest(radius);
    if !(largest > 0.0) {
        return Err(Error::InvalidInput(format!("fillet radius must be positive, got {largest}")));
    }
    // The faces' outward normals at the start of the edge, for the ball's first place.
    let outward = |model: &Model, face: Ref, p: Point| -> Option<Vector> {
        let surface = tq::placed_surface(model, &face).ok()?;
        let (u, v, _) = nearest_on_surface(p, &surface, None);
        let (_, du, dv) = surface.d1(u, v);
        let n = du.cross(dv);
        // (None at a singular point, as a cone's apex.)
        if n.length() <= 1e-300 {
            return None;
        }
        let n = n.normalized();
        Some(if model.outward_against_normal(&face).ok()? { -n } else { n })
    };
    let path = spine;
    let spine = |t: f64| -> (Point, Vector) { path.d1(t) };
    // The first place: between the faces' tangent planes at the start of the edge (or just
    // along it, where a face's surface is singular there).
    let ((p0, d0), (n0, n1)) = [0.0, 1e-4, 1e-2]
        .iter()
        .find_map(|&f| {
            let (p, d) = spine(t0 + (t1 - t0) * f);
            Some(((p, d), (outward(model, f0, p)?, outward(model, f1, p)?)))
        })
        .ok_or_else(|| Error::InvalidInput("a fillet's faces have no normals at its edge".into()))?;
    // (Into each face, square to the edge.)
    let (w0, w1) = (n0.cross(d0 * along0).normalized(), n1.cross(d0 * along1).normalized());
    // (Convex where the faces' normals point apart from where the material lies between;
    // the ball lies between the faces either way, in the material or out of it.)
    let convex = n0.dot(w1) < 0.0;
    let half = 0.5 * w0.dot(w1).clamp(-1.0, 1.0).acos();
    let mut offset = (w0 + w1).normalized() * (radius_at(t0) / half.sin().max(1e-3));
    // In the section through a point of the edge, Newton steps from a nearby centre (as an
    // offset from the edge): the section, and what the contacts lie on.
    let solve = |t: f64, offset: Vector| -> Result<(Section, [Support; 2])> {
        let (at, tangent) = spine(t);
        let radius = radius_at(t);
        let ex = (offset - tangent * offset.dot(tangent)).normalized();
        let ey = tangent.cross(ex);
        // The distances to the sides less the radius, the nearest points and what they lie
        // on; the distances' gradients are the directions from those points.
        let f = |x: f64, y: f64| {
            let p = at + ex * x + ey * y;
            let (a, b) = (side_set[0].nearest(p, at), side_set[1].nearest(p, at));
            (p, [a.0 - radius, b.0 - radius], [a.1, b.1], [a.2, b.2])
        };
        let (mut x, mut y) = (offset.dot(ex), offset.dot(ey));
        for _ in 0..80 {
            let (p, v, feet, on) = f(x, y);
            if v[0].abs().max(v[1].abs()) <= 1e-10 * radius.max(1.0) {
                let uv = |k: usize, (face, rim): Support| if rim.is_none() { side_set[k].0[face].near.get().map(|(u, v)| Point2::new(u, v)) } else { None };
                return Ok((Section { t, at, center: p, contacts: feet, uv: [uv(0, on[0]), uv(1, on[1])], radius }, on));
            }
            // (Nothing on a side facing the edge, or the centre on it: no section here.)
            let (d0, d1) = (p - feet[0], p - feet[1]);
            if !(v[0].is_finite() && v[1].is_finite()) || d0.length() <= 1e-12 * radius || d1.length() <= 1e-12 * radius {
                break;
            }
            let n = [d0.normalized(), d1.normalized()];
            let j = [[n[0].dot(ex), n[0].dot(ey)], [n[1].dot(ex), n[1].dot(ey)]];
            let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
            if !(det.abs() > 1e-300) {
                break;
            }
            let (dx, dy) = ((v[0] * j[1][1] - v[1] * j[0][1]) / det, (v[1] * j[0][0] - v[0] * j[1][0]) / det);
            let scale = (dx.hypot(dy) / (0.25 * radius)).max(1.0);
            x -= dx / scale;
            y -= dy / scale;
        }
        Err(Error::InvalidInput("no fillet section here (the ball rolling over)".into()))
    };
    // Where one side switches between a face and an edge of it: from the edge to its
    // surface's point nearest the ball's centre (into the face before the switch, out of it
    // after), and whether the face is the first support.
    // (The side switching, the face and its edge, and whether the face is the first support.)
    let switching = |previous: [Support; 2], support: [Support; 2]| -> Option<(usize, usize, usize, bool)> {
        let changed: Vec<usize> = (0..2).filter(|&k| previous[k] != support[k]).collect();
        let [k] = changed[..] else { return None };
        match (previous[k], support[k]) {
            ((f, None), (g, Some(e))) if f == g => Some((k, f, e, true)),
            ((g, Some(e)), (f, None)) if f == g => Some((k, f, e, false)),
            _ => None,
        }
    };
    let onto_edge = |s: &Section, previous: [Support; 2], support: [Support; 2]| -> Option<(Vector, bool)> {
        let (k, face, rim, first) = switching(previous, support)?;
        let bounded = &side_set[k].0[face];
        let (u, v, _) = nearest_on_surface(s.center, &bounded.surface, bounded.near.get());
        let q = bounded.surface.point(u, v);
        let (curve, a, b) = &bounded.edges[rim];
        Some((q - nearest_on_curve(q, curve, *a, *b).point, first))
    };
    let mut sections: Vec<Section> = Vec::with_capacity(count + 1);
    let mut supports: Vec<[Support; 2]> = Vec::new();
    let mut breaks: Vec<usize> = Vec::new();
    let mut last_t = t0;
    let ts: Vec<f64> = if path.pieces.len() == 1 { (0..=count).map(|i| t0 + (t1 - t0) * i as f64 / count as f64).collect() } else { path.parameters(count) };
    for t in ts {
        let (section, support) = solve(t, offset)?;
        if let (Some(&previous), Some(&before)) = (supports.last(), sections.last()) {
            let (mut previous, mut before) = (previous, before);
            // (Each switch within the step in turn: the two sides may switch close together.)
            for _ in 0..4 {
                if previous == support || switches == Switches::Ignored {
                    break;
                }
                let (mut lo, mut hi, mut start) = (last_t, t, before.center - before.at);
                let (v_lo, v_hi) = (onto_edge(&before, previous, support), onto_edge(&section, previous, support));
                let (s, reached) = match (v_lo, v_hi) {
                    // (A section already at the switch, as a symmetrical solid's may be: no way
                    // into the face to measure along, and that section is the switch.)
                    (Some((v_lo, first)), Some((v_hi, _))) if switches == Switches::Found && (if first { v_lo } else { v_hi }).length() <= 1e-9 * (1.0 + largest) => {
                        (if first { before } else { section }, support)
                    }
                    // Where the ball rolls from a face onto its edge (or back): how far into the
                    // face the surface's point nearest the centre lies, through nothing at the
                    // switch (along the way into the face where it lies on it), by secants
                    // through points on the face, where it runs smoothly (past the edge it runs
                    // on otherwise).
                    (Some((v_lo, first)), Some((v_hi, _))) if switches == Switches::Found => {
                        let into = if first { v_lo } else { v_hi };
                        let into = if into.length() > 0.0 { into.normalized() } else { into };
                        let measure = |s: &Section| onto_edge(s, previous, support).map_or(0.0, |(v, _)| v.dot(into));
                        let (g_lo, g_hi) = (v_lo.dot(into), v_hi.dot(into));
                        let (mut inside, mut past) = if first { ((lo, g_lo), (hi, g_hi)) } else { ((hi, g_hi), (lo, g_lo)) };
                        let mut before_inside: Option<(f64, f64)> = None;
                        let mut found = None;
                        for _ in 0..60 {
                            let (a, ga) = inside;
                            let (b, gb) = past;
                            let secant = before_inside.filter(|&(_, gp)| gp != ga).map(|(p, gp)| a - ga * (a - p) / (ga - gp));
                            let falsi = a - ga * (b - a) / (gb - ga);
                            let between = |x: f64| (x - a) * (x - b) < 0.0;
                            let mid = secant.filter(|&x| between(x)).or(Some(falsi).filter(|&x| between(x))).unwrap_or(0.5 * (a + b));
                            let (s, _) = solve(mid, start)?;
                            let g = measure(&s);
                            if g.abs() <= 1e-9 * (1.0 + largest) || (b - a).abs() <= 1e-9 * (t1 - t0).abs() {
                                found = Some(s);
                                break;
                            }
                            if g > 0.0 {
                                before_inside = Some(inside);
                                inside = (mid, g);
                            } else {
                                past = (mid, g);
                            }
                            start = s.center - s.at;
                        }
                        match found {
                            Some(s) => (s, support),
                            None => (solve(past.0, start)?.0, support),
                        }
                    }
                    _ => {
                        // Otherwise (and for booleans, which want the switch where the
                        // contact first lies on the edge) by bisection.
                        while (hi - lo).abs() > 1e-12 * (t1 - t0).abs() {
                            let mid = 0.5 * (lo + hi);
                            let (s, k) = solve(mid, start)?;
                            if k == previous {
                                lo = mid;
                                start = s.center - s.at;
                            } else {
                                hi = mid;
                            }
                        }
                        solve(hi, start)?
                    }
                };
                // (A switch found a hair from the section before or this one (as where the
                // contacts switch just where two of a chain's edges meet): that section is the
                // break, not one beside it, which would make the faces slivers.)
                let near = 1e-6 * (t1 - t0).abs();
                if (s.t - last_t).abs() <= near {
                    let k = sections.len() - 1;
                    if breaks.last() != Some(&k) {
                        breaks.push(k);
                    }
                    supports[k] = reached;
                } else if (t - s.t).abs() <= near {
                    breaks.push(sections.len());
                    break;
                } else {
                    breaks.push(sections.len());
                    sections.push(s);
                    supports.push(reached);
                }
                (previous, before, last_t) = (reached, s, s.t);
            }
        }
        offset = section.center - section.at;
        sections.push(section);
        supports.push(support);
        last_t = t;
    }
    if closed {
        // (Exactly the first, for the loft to close on itself.)
        let n = sections.len();
        sections[n - 1] = Section { t: sections[n - 1].t, ..sections[0] };
        if supports[n - 1] != supports[0] {
            return Err(Error::InvalidInput("a run-over fillet whose contacts switch at the closed edge's start".into()));
        }
    }
    Ok(Rolled { sections, supports, breaks, side_set, convex, closed, tangents: [spine(t0).1, spine(t1).1] })
}

/// Whether the ball of `radius` along `edge` of `shape` touches anything but the edge's two
/// faces somewhere (where the fillet must roll on onto the faces beyond).
pub(super) fn needed(model: &Model, shape: Ref, edge: Ref, radius: f64) -> bool {
    needed_along(model, shape, edge, &|_| radius)
}

/// [`needed`] for the ball of radius `radius(s)` (`s` the fraction of the edge's length).
pub(super) fn needed_along(model: &Model, shape: Ref, edge: Ref, radius: &dyn Fn(f64) -> f64) -> bool {
    let Ok(rolled) = roll(model, shape, edge, radius, 16, Switches::Ignored) else { return false };
    // (Not at the ends of an open edge, where the contacts meet the faces there.)
    let n = rolled.supports.len();
    let inner = if rolled.closed { &rolled.supports[..] } else { &rolled.supports[1..n - 1] };
    inner.iter().any(|s| s.iter().any(|&support| support != (0, None)))
}

/// Whether `face` goes on past `p`, a point of its surface off it, along `direction`: whether
/// the line from `p` that way (in the face's parameters, as it starts) enters the face, its
/// boundary crossed somewhere past `p`. (A contact off its face over a groove or a hole has
/// the face again beyond it; one past the face's far side has nothing of it there.)
pub(super) fn face_beyond(model: &Model, face: Ref, p: Point, direction: Vector, known: &KnownFaces) -> bool {
    let Some(bounded) = known.get(model, face) else { return true };
    let (u0, v0, _) = nearest_on_surface(p, &bounded.surface, None);
    let (u1, v1, _) = nearest_on_surface(p + direction.normalized() * 1e-3, &bounded.surface, Some((u0, v0)));
    let (du, dv) = (u1 - u0, v1 - v0);
    if !(du.hypot(dv) > 0.0) {
        return true;
    }
    // (Each side of the loops crossed by the ray from (u0, v0) along (du, dv).)
    let cross = |ax: f64, ay: f64, bx: f64, by: f64| ax * by - ay * bx;
    bounded.loops.iter().any(|l| {
        l.windows(2).any(|w| {
            let (a, b) = (w[0], w[1]);
            let (ex, ey) = (b.x - a.x, b.y - a.y);
            let den = cross(du, dv, ex, ey);
            if den == 0.0 {
                return false;
            }
            let (qx, qy) = (a.x - u0, a.y - v0);
            let t = cross(qx, qy, ex, ey) / den;
            let s = cross(qx, qy, du, dv) / den;
            t > 0.0 && (0.0..=1.0).contains(&s)
        })
    })
}

/// The largest of `radius(s)` along an edge (`s` from 0 to 1), sampled.
fn largest(radius: &dyn Fn(f64) -> f64) -> f64 {
    (0..=32).map(|i| radius(i as f64 / 32.0)).fold(0.0, f64::max)
}

/// `shape` with `edge` rounded by a ball of `radius` rolling on the faces at the edge and on
/// beyond them (see the [module](self) documentation).
pub(super) fn fillet(model: &mut Model, shape: Ref, edge: Ref, radius: f64) -> Result<Ref> {
    fillet_along(model, shape, edge, &|_| radius)
}

/// [`fillet`] by a ball of radius `radius(s)` (`s` the fraction of the edge's length from
/// its start).
pub(super) fn fillet_along(model: &mut Model, shape: Ref, edge: Ref, law: &dyn Fn(f64) -> f64) -> Result<Ref> {
    // (Its largest radius, for scales.)
    let radius = largest(law);
    // Round a whole circle, the same all round: what it takes away or adds, turned whole
    // (exact, of the turned arc a torus).
    if let Some((Curve::Circle(circle), first, last)) = tq::curve_of(model, &edge)? {
        if (last - first - std::f64::consts::TAU).abs() <= 1e-9 && largest(law) - law(0.5) <= 1e-12 * radius.max(1.0) && law(0.0) == law(0.5) {
            if let Ok(result) = roll(model, shape, edge, law, 16, Switches::Ignored).and_then(|rolled| revolved_fill(model, shape, &rolled, &circle)) {
                return Ok(result);
            }
        }
    }
    // Built directly (on a copy, whose edges it splits), where it can be; otherwise by
    // boolean operations.
    if let Ok(result) = directly(model, shape, edge, law) {
        return Ok(result);
    }
    // (Finer along curved edges, where the faces through the sections are smooth.)
    let straight = matches!(tq::curve_of(model, &edge)?, Some((Curve::Line(_), _, _)));
    let rolled = roll(model, shape, edge, law, if straight { 48 } else { 192 }, Switches::Bisected)?;
    let built = by_booleans(model, shape, rolled, radius, &Drawing::default());
    match built {
        // (Along a straight edge whose section is to be the same all along, where the faces
        // split along the contacts do not close (as where the solid goes on past an end
        // beside what a concave fillet adds, or a convex one runs on past the face it rolled
        // onto): what it adds or takes away, put on or cut whole.)
        Err(e) if straight => {
            let rolled = roll(model, shape, edge, law, 32, Switches::Ignored)?;
            constant_fill(model, shape, &rolled).map_err(|_| e)
        }
        other => other,
    }
}

/// The section a fillet along a straight open edge keeps all along, as `rolled` found it
/// (in its own place): at a concave edge, the ball's section where it is the same everywhere
/// (the ball's centre and contacts as far from the edge and the same way). At a convex one,
/// the section where a contact lies on a face beyond the edge's own (an earlier round across
/// a smooth edge, curving toward the ball, which it rolled onto), the same wherever it does,
/// those places one run along the edge, and the face ending where the run does: past there
/// the ball would ride the face's sharp edge, which a ball within the solid cannot, and the
/// fillet runs on with the section it has, as if the face did.
fn constant_section(rolled: &Rolled) -> Option<Section> {
    let Rolled { sections, supports, side_set, convex, closed, .. } = rolled;
    let (first, last) = (sections.first()?, sections.last()?);
    if *closed || sections.len() < 2 {
        return None;
    }
    let run = last.at - first.at;
    let tolerance = 1e-9 * (first.radius.max(1.0) + run.length());
    let along = run.normalized();
    // (`s` the section `t` moved along the edge.)
    let same = |s: &Section, t: &Section| {
        let by = s.at - t.at;
        let moved = |p: Point, q: Point| (p - by).distance(q) <= tolerance;
        (by - along * by.dot(along)).length() <= tolerance && moved(s.center, t.center) && moved(s.contacts[0], t.contacts[0]) && moved(s.contacts[1], t.contacts[1]) && (s.radius - t.radius).abs() <= tolerance
    };
    let section = if !*convex {
        sections.iter().all(|s| same(s, first)).then_some(*first)?
    } else {
        // (The sections with a contact on a face beyond, on that face itself.)
        let beyond: Vec<usize> = (0..sections.len()).filter(|&i| supports[i].iter().any(|k| k.0 != 0 && k.1.is_none())).collect();
        let (&a, &b) = (beyond.first()?, beyond.last()?);
        if b - a + 1 != beyond.len() {
            return None;
        }
        let s = sections[a];
        let k = (0..2).find(|&k| supports[a][k].0 != 0)?;
        let face = supports[a][k].0;
        if !beyond.iter().all(|&i| supports[i][k] == (face, None) && same(&sections[i], &s)) {
            return None;
        }
        // (Elsewhere the face beyond has ended: the contact moved there lies off it.)
        let bounded = &side_set[k].0[face];
        for (i, t) in sections.iter().enumerate() {
            if beyond.contains(&i) {
                continue;
            }
            let p = s.contacts[k] + (t.at - s.at);
            let (u, v, d) = nearest_on_surface(p, &bounded.surface, None);
            if d > 1e-6 * (1.0 + s.radius) || bounded.contains((u, v)) {
                return None;
            }
        }
        s
    };
    (!narrows(&section) && (section.center - section.at).dot(along).abs() <= tolerance).then_some(section)
}

/// The fillet along a straight open edge with a section the same all along (see
/// [`constant_section`]): the region in the section between the ball's arc and the lines from
/// the contacts to the edge's point, run along the edge, and added to the solid at a concave
/// edge or cut from it at a convex one. What the fillet adds is that region less what of it
/// lies in the solid already, and what it takes away the region's part in the solid, so the
/// lines from the contacts to the edge must run through the solid at a concave edge and
/// outside it at a convex one (or along its faces): along a face's line, or across a face
/// beyond that bulges out of the solid (concave) or curves into it (convex). At a concave
/// edge the region ends flush with the edge's ends; at a convex one it runs on past them,
/// where nothing of the solid lies within it.
fn constant_fill(model: &mut Model, shape: Ref, rolled: &Rolled) -> Result<Ref> {
    let refuse = |why: &str| Err(Error::InvalidInput(format!("a fillet with one section all along {why}")));
    let Rolled { sections, supports, side_set, convex, tangents, .. } = rolled;
    let convex = *convex;
    let Some(section) = constant_section(rolled) else { return refuse("whose section changes along the edge") };
    if !convex {
        open_concave_ends(model, shape, sections, supports, side_set, *tangents)?;
    }
    let (first, last) = (sections[0], sections[sections.len() - 1]);
    let run = last.at - first.at;
    let along = run.normalized();
    let reach = section.radius;
    // (The section at a point of the edge, by how far along it.)
    let at = |t: f64| {
        let by = first.at + run * t - section.at;
        Section { at: section.at + by, center: section.center + by, contacts: [section.contacts[0] + by, section.contacts[1] + by], ..section }
    };
    // (The lines from the contacts to the edge through the solid at a concave edge, outside it
    // at a convex one: their points, a hair off them away from the region, not on the wrong
    // side, along the edge. And at a convex edge, nothing of the solid just past its ends
    // within the region.)
    let classifier = boolean::PointClassifier::new(model, shape)?;
    let wrong = if convex { boolean::PointLocation::Inside } else { boolean::PointLocation::Outside };
    for f in [0.02, 0.25, 0.5, 0.75, 0.98] {
        let s = at(f);
        let middle = s.contacts[0] + (s.contacts[1] - s.contacts[0]) * 0.5;
        for c in s.contacts {
            for i in 1..8 {
                let p = s.at + (c - s.at) * (i as f64 / 8.0);
                if classifier.locate(p - (middle - p) * 1e-6) == wrong {
                    return refuse("whose region's sides cross the solid");
                }
            }
        }
    }
    if convex {
        for (s, out) in [(at(0.0), -along), (at(1.0), along)] {
            let inside = s.at + ((s.contacts[0] - s.at) + (s.contacts[1] - s.at)) * 0.3;
            for d in [1e-3, 0.5, 1.0] {
                if classifier.locate(inside + out * (d * reach)) != boolean::PointLocation::Outside {
                    return refuse("where the solid goes on past its end");
                }
            }
        }
    }
    let start = if convex { at(0.0).at - along * reach } else { first.at };
    let s = Section { at: start, center: start + (section.center - section.at), contacts: [start + (section.contacts[0] - section.at), start + (section.contacts[1] - section.at)], ..section };
    let arc = arc_edge(model, &s)?;
    let (c0, c1) = model.ends(&arc)?;
    let (c0, c1) = (Ref::to(c0), Ref::to(c1));
    let corner = make::vertex(model, s.at);
    let back = make::edge(model, c1, corner)?;
    let out = make::edge(model, corner, c0)?;
    let wire = make::wire(model, &[arc, back, out])?;
    let face = make::planar_face(model, wire)?;
    let length = run.length() + if convex { 2.0 * reach } else { 0.0 };
    let region = crate::sweep::extrude(model, face, along * length)?.shape;
    let result = if convex { boolean::difference(model, shape, region)? } else { boolean::union(model, shape, region)? };
    let result = unify::unify_same_domain(model, result)?;
    // (Checked: valid, and what it adds or takes away no more than the region, nor less than
    // nothing.)
    let (before, after, most) = (super::volume_of(model, shape), super::volume_of(model, result), super::volume_of(model, region).abs());
    let slack = 1e-6 * before.abs().max(1.0);
    let change = if convex { before - after } else { after - before };
    if !crate::validity::check(model, result).is_valid() || change < -slack || change > most + slack {
        return Err(Error::Failed("a fillet with one section all along that does not come out right".into()));
    }
    Ok(result)
}

/// The fillet round the whole of a circle whose ball `rolled` found the same all round (each
/// section the first turned about the circle's axis): the region between the ball's arc and
/// the edge in one section, its sides from the edge to the contacts along the solid's faces,
/// turned about the axis and cut away (at a convex edge) or added (at a concave one). Refused
/// where the sections differ, or a side of the region leaves the solid's boundary (a face
/// curving in the section, which the side's chord does not follow).
fn revolved_fill(model: &mut Model, shape: Ref, rolled: &Rolled, circle: &Circle) -> Result<Ref> {
    let refuse = |why: &str| Err(Error::InvalidInput(format!("a fillet round a circle {why}")));
    let Rolled { sections, convex, closed, .. } = rolled;
    let convex = *convex;
    if !*closed || sections.len() < 3 {
        return refuse("not rolled all round");
    }
    let (o, z) = (circle.center(), Vector::from(circle.frame().z()));
    // A point in the section's own terms: along the axis, and out from it.
    let meridian = |p: Point| {
        let q = p - o;
        let h = q.dot(z);
        (h, (q - z * h).length())
    };
    let first = sections[0];
    let scale = first.radius.max(circle.radius()).max(1.0);
    let tolerance = 1e-9 * scale;
    let same = |p: Point, q: Point| {
        let ((a, b), (c, d)) = (meridian(p), meridian(q));
        (a - c).abs() <= tolerance && (b - d).abs() <= tolerance
    };
    for s in sections.iter() {
        if !(same(s.at, first.at) && same(s.center, first.center) && same(s.contacts[0], first.contacts[0]) && same(s.contacts[1], first.contacts[1]) && (s.radius - first.radius).abs() <= tolerance) {
            return refuse("whose sections differ round it");
        }
    }
    // (The section and the axis in one plane: the ball's centre in the edge point's half
    // plane through the axis.)
    let out = (first.at - o) - z * (first.at - o).dot(z);
    let normal = z.cross(out).normalized();
    if [first.center, first.contacts[0], first.contacts[1]].iter().any(|&p| (p - first.at).dot(normal).abs() > tolerance) {
        return refuse("whose section leaves its plane");
    }
    // The region's sides from the edge to the contacts on the solid's boundary, just off them
    // away from the region not on the wrong side.
    let classifier = boolean::PointClassifier::new(model, shape)?;
    let wrong = if convex { boolean::PointLocation::Inside } else { boolean::PointLocation::Outside };
    let middle = first.contacts[0] + (first.contacts[1] - first.contacts[0]) * 0.5;
    for c in first.contacts {
        for i in 1..8 {
            let p = first.at + (c - first.at) * (i as f64 / 8.0);
            if classifier.locate(p) != boolean::PointLocation::Boundary || classifier.locate(p - (middle - p) * 1e-6) == wrong {
                return refuse("whose region's sides leave the solid's faces");
            }
        }
    }
    let arc = arc_edge(model, &first)?;
    let (c0, c1) = model.ends(&arc)?;
    let (c0, c1) = (Ref::to(c0), Ref::to(c1));
    let corner = make::vertex(model, first.at);
    let back = make::edge(model, c1, corner)?;
    let away = make::edge(model, corner, c0)?;
    let wire = make::wire(model, &[arc, back, away])?;
    let face = make::planar_face(model, wire)?;
    let axis = crate::math::Axis::new(o, circle.frame().z());
    let region = crate::sweep::revolve(model, face, axis, std::f64::consts::TAU)?.shape;
    let result = if convex { boolean::difference(model, shape, region)? } else { boolean::union(model, shape, region)? };
    let result = unify::unify_same_domain(model, result)?;
    // (Checked: valid, and what it adds or takes away no more than the region, nor less than
    // nothing.)
    let (before, after, most) = (super::volume_of(model, shape), super::volume_of(model, result), super::volume_of(model, region).abs());
    let slack = 1e-6 * before.abs().max(1.0);
    let change = if convex { before - after } else { after - before };
    if !crate::validity::check(model, result).is_valid() || change < -slack || change > most + slack {
        return Err(Error::Failed("a fillet round a circle that does not come out right".into()));
    }
    Ok(result)
}

/// How [`by_booleans`] draws the wedge and the lens where not as for a fillet along an edge.
#[derive(Default, Clone, Copy)]
struct Drawing<'a> {
    /// The wedge's section through each section of the ball, a polygon from the first contact
    /// to the second; the lens's arc then runs from the first contact through the section's
    /// point `at` to the second (a full round's, tangent to the face it replaces there).
    wedge: Option<&'a dyn Fn(&Section) -> Vec<Point>>,
    /// Whether the sections are translates of one another along the spine, a line square to
    /// them: the wedge and the lens are then their end sections extruded (the lens's round an
    /// exact cylinder), not lofted.
    straight: bool,
}

/// The fillet of `shape` the ball `rolled` makes (its largest radius `radius`), built by
/// boolean operations: the wedge cut away, the lens within the solid kept, and the two
/// sewn (see the [module](self) documentation), drawn as `drawing` says.
fn by_booleans(model: &mut Model, shape: Ref, rolled: Rolled, radius: f64, drawing: &Drawing) -> Result<Ref> {
    let Drawing { wedge, straight } = *drawing;
    let Rolled { mut sections, supports, breaks, side_set, convex, closed, tangents } = rolled;
    // (Faces through the sections lie on what the ball touches where that is a plane or a
    // rim, ruled ones exactly. Along a curved face, smooth ones, on it within the
    // interpolation's error.)
    let curved = supports.iter().any(|s| (0..2).any(|k| s[k].1.is_none() && !matches!(side_set[k].0[s[k].0].surface, Surface::Plane(_))));
    // (And at an open concave edge, where the ball rides a rim: its contact runs along the
    // rim's curve, which faces ruled between the sections would cut across.)
    let curved = curved || (!convex && !closed && supports.iter().any(|s| s.iter().any(|k| k.1.is_some())));
    // (Not over a rim with more of the solid beyond, where the face there is not a quadric:
    // the faces through the sections would run along it too near to cut cheaply.)
    for (section, support) in sections.iter().zip(&supports) {
        for k in 0..2 {
            let (face, Some(rim)) = support[k] else { continue };
            let quadric = |s: &Surface| matches!(s, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_));
            if side_set[k].0[face].beyond[rim].iter().all(quadric) {
                continue;
            }
            let past = section.contacts[k] + (section.contacts[k] - section.center).normalized() * (1e-3 * section.radius);
            if !matches!(boolean::classify_point(model, shape, past), Ok(boolean::PointLocation::Outside)) {
                return Err(Error::InvalidInput("run-over fillets past bosses that are not quadrics are not supported yet".into()));
            }
        }
    }
    if !convex && !closed {
        open_concave_ends(model, shape, &sections, &supports, &side_set, tangents)?;
    }
    let (sections, breaks) = if closed {
        (sections, breaks)
    } else {
        // Past the ends, the end sections carried on along the edge's tangent there.
        let (first, last) = (sections[0], sections[sections.len() - 1]);
        // (Brought into the plane square to the edge there: a loft's end sections are planar.)
        let carry = |s: Section, by: Vector| {
            let t = by.normalized();
            let flat = |p: Point| p - t * (p - s.at).dot(t);
            Section { at: s.at + by, center: flat(s.center) + by, contacts: [flat(s.contacts[0]) + by, flat(s.contacts[1]) + by], ..s }
        };
        // (Where the fillet narrows to nothing toward an end, only its last section there:
        // the lens closes to its point once.)
        let mut breaks = breaks;
        while sections.len() > 2 && narrows(&sections[sections.len() - 1]) && narrows(&sections[sections.len() - 2]) {
            let gone = sections.len() - 2;
            sections.remove(gone);
            breaks.retain(|&b| b != gone);
            for b in breaks.iter_mut().filter(|b| **b > gone) {
                *b -= 1;
            }
        }
        while sections.len() > 2 && narrows(&sections[0]) && narrows(&sections[1]) {
            sections.remove(1);
            breaks.retain(|&b| b != 1);
            for b in breaks.iter_mut().filter(|b| **b > 1) {
                *b -= 1;
            }
        }
        let (first, last) = (sections[0], sections[sections.len() - 1]);
        // (Not where the fillet narrows to nothing at the end, its contacts meeting there (a
        // face narrowing to the edge's end): the lens ends at their point, and nothing lies
        // past it to cut.)
        // (Nor where the solid goes on past the end (the edge ending on a face across it, as
        // a pocket's rim at the pocket's inner corner): the wedge carried on would cut into it.
        // Told by the middle of the lens's chord a quarter of the radius on.)
        let goes_on = |model: &Model, s: &Section, by: Vector| {
            let p = s.contacts[0] + (s.contacts[1] - s.contacts[0]) * 0.5 + by.normalized() * (0.25 * s.radius);
            matches!(boolean::classify_point(model, shape, p), Ok(boolean::PointLocation::Inside))
        };
        // (Nor along a concave edge: its wedge holds the solid's corner at the edge, which
        // past an end may go on, as a ledge's top past the wall standing on it; the cove ends
        // in the planes of its end sections, capped there.)
        let (narrow_first, narrow_last) = (!convex || narrows(&first) || goes_on(model, &first, -tangents[0]), !convex || narrows(&last) || goes_on(model, &last, tangents[1]));
        if !narrow_first {
            sections.insert(0, carry(first, tangents[0] * -first.radius));
        }
        if !narrow_last {
            sections.push(carry(last, tangents[1] * last.radius));
        }
        let shift = usize::from(!narrow_first);
        (sections, breaks.into_iter().map(|b| b + shift).collect())
    };
    // Only the sections the faces need: where the fillet runs straight (the ball on planes),
    // its ends; and where the contacts switch.
    let (sections, breaks) = if curved { (sections, breaks) } else { thinned(&sections, &breaks, 1e-7 * radius.max(1.0), !closed) };

    // The wedge: from one contact out, round beyond the edge and in to the other, closed by
    // the chord between them; and the lens between that chord and the ball's arc. (Out
    // from the contacts the way from the ball's centre to the edge: across whatever faces
    // meet there, and smoothly along the edge, unlike the faces' normals where the ball
    // rolls over a rim.) Around a closed edge, a ring of them.
    let mut wedge_wires = Vec::new();
    let mut lens_wires = Vec::new();
    for s in &sections[..if closed { sections.len() - 1 } else { sections.len() }] {
        let toward = (s.at - s.center).normalized();
        // (Further out where a contact is the edge's point itself, as where the ball reaches
        // the end of a face narrowing to nothing: the point out from it is not this one.)
        let at_edge = s.contacts.iter().any(|c| c.distance(s.at) <= 1e-3 * s.radius);
        let beyond = s.at + toward * (if at_edge { 0.75 } else { 0.5 } * s.radius);
        if let Some(draw) = wedge {
            wedge_wires.push(polygon(model, &draw(s))?);
            lens_wires.push(lens_through(model, s)?);
        } else if convex {
            let out = |c: Point| c + toward * (0.5 * s.radius);
            wedge_wires.push(polygon(model, &[s.contacts[0], out(s.contacts[0]), beyond, out(s.contacts[1]), s.contacts[1]])?);
            lens_wires.push(if narrows(s) { make::vertex(model, s.contacts[1]) } else { lens(model, s)? });
        } else {
            // (At a concave edge, the wedge along a line from within the ball out through
            // each contact, crossing the face there: the solid is cut exactly along the
            // contacts. The line leans from the ball's radius toward the edge, into the
            // solid even where the ball stands over a rim. And the ball's arc alone.)
            let across = |c: Point| ((c - s.center).normalized() + toward).normalized() * s.radius;
            let (inner, deep) = (|c: Point| c - across(c) * 0.25, |c: Point| c + across(c) * 0.5);
            wedge_wires.push(polygon(model, &[inner(s.contacts[0]), deep(s.contacts[0]), beyond, deep(s.contacts[1]), inner(s.contacts[1])])?);
            lens_wires.push(arc(model, s)?);
        }
    }
    if closed {
        wedge_wires.push(wedge_wires[0]);
        lens_wires.push(lens_wires[0]);
    }
    // (Both the same way: then the chords are the same faces in both, and their edges along
    // the contacts lie on the faces there.)
    let options = loft::LoftOptions { solid: !closed, ruled: !curved, spacing: loft::Spacing::ByDistance, ..Default::default() };
    let run = sections[sections.len() - 1].at - sections[0].at;
    let solid = |model: &mut Model, wires: &[Ref], what: &str| -> Result<Ref> {
        if straight {
            let face = make::planar_face(model, wires[0]).map_err(|e| Error::Failed(format!("the {what}'s section: {e}")))?;
            return Ok(crate::sweep::extrude(model, face, run).map_err(|e| Error::Failed(format!("extruding the {what}: {e}")))?.shape);
        }
        let lofted = loft::loft_breaking(model, wires, &options, &breaks).map_err(|e| Error::Failed(format!("lofting the {what}: {e}")))?;
        if !closed {
            return Ok(lofted);
        }
        let shells = model.occurrences(&lofted, Kind::Shell)?;
        let [shell] = shells[..] else {
            return Err(Error::Failed(format!("a {what} ring of {} shells", shells.len())));
        };
        solid_of(model, shell)
    };
    let wedge = solid(model, &wedge_wires, "wedge")?;
    // (A face on one of `walls`: on that very surface (whose edges may stray from it by more
    // than the distance below, where they were traced along another face's boundary, as a
    // rim the wall crosses), or its corners and middle on it, the boolean operations
    // rebuilding flat ones as planes.)
    let on_wall = |model: &Model, f: Ref, walls: &[Surface]| -> Result<bool> {
        let surface = tq::placed_surface(model, &f)?;
        if walls.contains(&surface) {
            return Ok(true);
        }
        let (u0, u1, v0, v1) = tq::uv_bounds(model, tq::id_of(&f)?)?;
        let mut points: Vec<Point> = model.occurrences(&f, Kind::Vertex)?.iter().map(|v| tq::point_of(model, v)).collect::<Result<_>>()?;
        points.push(surface.point(0.5 * (u0 + u1), 0.5 * (v0 + v1)));
        // (And its edges' middles: the middle of a lens's end, its parameters' box's, may lie
        // on the chord, its arc's does not.)
        for e in model.occurrences(&f, Kind::Edge)? {
            if let Some((c, a, b)) = tq::curve_of(model, &e)? {
                points.push(c.point(0.5 * (a + b)));
            }
        }
        let tol = 1e-6 * (1.0 + radius);
        Ok(walls.iter().any(|w| points.iter().all(|&p| nearest_on_surface(p, w, None).2 <= tol)))
    };
    let keep = |model: &Model, s: Ref, walls: &[Surface]| -> Result<Vec<Ref>> {
        let mut kept = Vec::new();
        for f in model.occurrences(&s, Kind::Face)? {
            if !on_wall(model, f, walls)? {
                kept.push(f);
            }
        }
        Ok(kept)
    };
    // (The cut built once: only some of its faces are kept, and what is sewn from them is
    // checked below.)
    let cut = boolean::difference_once(model, shape, wedge).map_err(|e| Error::Failed(format!("cutting the wedge: {e}")))?;
    // (Its shells left open, as where the wedge's faces meet the solid's along curves
    // only nearly the same: with the looser tolerances too.)
    let cut = if closed_shells(model, cut) { cut } else { boolean::difference_after(model, shape, wedge, cut).map_err(|e| Error::Failed(format!("cutting the wedge: {e}")))? };
    // (Or nothing cut at all, the wedge's edges along the contacts not found to split the
    // faces they lie on (as where a contact ends on an edge between tangent faces): with the
    // looser tolerances.)
    let untouched = (super::volume_of(model, cut) - super::volume_of(model, shape)).abs() <= 1e-9 * super::volume_of(model, shape).abs().max(1.0);
    let cut = if untouched { crate::tolerance::with_loosened(true, || boolean::difference_once(model, shape, wedge)).map_err(|e| Error::Failed(format!("cutting the wedge: {e}")))? } else { cut };
    // (At a convex edge, its shells still open along a face kept, not only along the
    // wedge's chords that are left out: the lens, sewn on along the contacts, does not
    // close that, and the pieces sewn would not close (on the public CadQuery scripts, never
    // once), found only slowly.)
    if convex && !closed_shells(model, cut) {
        let kept = keep(model, cut, &chords(model, wedge, &sections)?)?;
        let mut uses: crate::hashing::FastMap<crate::topo::AnyId, usize> = Default::default();
        for f in model.occurrences(&cut, Kind::Face)? {
            for side in tq::sides_of(model, &f)? {
                *uses.entry(side.edge.id).or_default() += 1;
            }
        }
        let mut open = false;
        for f in &kept {
            open |= tq::sides_of(model, f)?.iter().any(|side| uses.get(&side.edge.id) == Some(&1));
        }
        if open {
            return Err(Error::Failed("a run-over fillet whose wedge's cut leaves the shell open".into()));
        }
    }
    let faces = if convex {
        let lens_solid = solid(model, &lens_wires, "lens")?;
        let (wedge_walls, lens_walls) = (chords(model, wedge, &sections)?, chords(model, lens_solid, &sections)?);
        // The lens within the solid (trimmed by the faces at the edge's ends, and where the
        // ball hangs over a hole or past a rim, by the faces there). Both less their chords,
        // sewn.
        let trimmed = boolean::intersection(model, lens_solid, shape).map_err(|e| Error::Failed(format!("trimming the lens: {e}")))?;
        let mut faces = keep(model, cut, &wedge_walls)?;
        faces.extend(keep(model, trimmed, &lens_walls)?);
        faces
    } else {
        // At a concave edge, what the wedge takes away is for the ball's arc to bound (the
        // wedge lies within the solid but for its part in the ball): the solid's faces as
        // the wedge trims them, and the arc, sewn.
        // (Along an open edge too, over all its sections: none is carried on past the ends
        // here, and the fillet's ends are capped in the end sections' planes. Ruled as the
        // wedge is, so that the two meet along the contacts.)
        let (arc_wires, arc_breaks, ruled) = (&lens_wires[..], breaks.clone(), !curved);
        let arcs = loft::loft_breaking(model, arc_wires, &loft::LoftOptions { solid: false, ruled, spacing: loft::Spacing::ByDistance, ..Default::default() }, &arc_breaks).map_err(|e| Error::Failed(format!("lofting the fillet: {e}")))?;
        let walls: Vec<Surface> = model.occurrences(&wedge, Kind::Face)?.iter().map(|f| tq::placed_surface(model, f)).collect::<Result<_>>()?;
        let mut faces = keep(model, cut, &walls)?;
        faces.extend(model.occurrences(&arcs, Kind::Face)?);
        faces
    };
    let sewn = sew::sew(model, &faces, &sew::SewOptions { tolerance: 1e-5 * radius.max(1.0), ..Default::default() })?;
    let shells = model.occurrences(&sewn, Kind::Shell)?;
    let [shell] = shells[..] else {
        return Err(Error::Failed(format!("a run-over fillet whose pieces do not close ({} shells)", shells.len())));
    };
    let shell = if closed { shell } else { capped(model, shell, 1e-5 * radius.max(1.0))? };
    // (Open, its pieces not meeting edge to edge, it cannot come out right: told before
    // the faces are merged and the result measured and checked.)
    if edge_runs(model, &shell)?.values().any(|&used| used != (1, 1)) {
        return Err(Error::Failed("a run-over fillet whose pieces leave the shell open".into()));
    }
    let solid = solid_of(model, shell)?;
    let result = unify::unify_same_domain(model, solid)?;
    // (Edges sewn from lofted pieces and the solid's faces stray from their faces' pcurves
    // by a little more than the classifying distance: made as tolerant as that, up to a
    // hundred thousandth of the radius.)
    tolerant_of_pcurves(model, result, 1e-5 * (1.0 + radius))?;
    // (Checked: valid, and what it takes away (at a concave edge, adds) no more than the
    // wedge, nor less than nothing.)
    let (before, after, wedge_volume) = (super::volume_of(model, shape), super::volume_of(model, result), super::volume_of(model, wedge));
    let slack = 1e-6 * before.abs().max(1.0);
    let change = if convex { before - after } else { after - before };
    if !crate::validity::check(model, result).is_valid() || change < -slack || change > wedge_volume + slack {
        return Err(Error::Failed("a run-over fillet that does not come out right".into()));
    }
    Ok(result)
}

/// Where a run-over fillet along an open concave edge can be closed at its ends: neither
/// narrowing to nothing there nor with the solid going on past them, so that the ends of
/// what it adds lie in the planes of its end sections, square to the edge. And where the
/// ball keeps to the edge's own faces, riding their rims, or rolls on across a smooth edge
/// onto a face beyond that curves away from it (an earlier convex round: the ball rolls
/// over onto it). Where it would reach past a face's sharp edge onto another face, or across
/// a smooth edge onto one curving toward it, the round runs on as if the face did, trimmed
/// where it meets what is there: not this way.
fn open_concave_ends(model: &Model, shape: Ref, sections: &[Section], supports: &[[Support; 2]], side_set: &[Side; 2], tangents: [Vector; 2]) -> Result<()> {
    let refuse = |why: &str| Err(Error::InvalidInput(format!("a run-over fillet along an open concave edge {why}")));
    for (s, support) in sections.iter().zip(supports) {
        for k in 0..2 {
            let (j, _) = support[k];
            if j == 0 {
                continue;
            }
            if !rolls_onto_convex(model, shape, &side_set[k], j, s.contacts[k]) {
                return refuse("rolling onto faces beyond its own");
            }
        }
    }
    // (A rim it rides sharp: across a smooth one the face runs on into the next.)
    let smooth_rim = supports.iter().any(|s| (0..2).any(|k| s[k].1.is_some_and(|rim| side_set[k].0[s[k].0].edge_shapes.get(rim).is_some_and(|&e| super::smooth(model, shape, e)))));
    if smooth_rim {
        return refuse("riding a smooth edge");
    }
    let (Some(&first), Some(&last)) = (sections.first(), sections.last()) else { return refuse("with no sections") };
    if narrows(&first) || narrows(&last) {
        return refuse("narrowing to nothing at an end");
    }
    let classifier = boolean::PointClassifier::new(model, shape)?;
    // (Just past each end, within what the fillet adds: nothing of the solid there.)
    for (s, out) in [(first, -tangents[0]), (last, tangents[1])] {
        let inside = s.at + ((s.contacts[0] - s.at) + (s.contacts[1] - s.at)) * 0.3;
        if !matches!(classifier.locate(inside + out.normalized() * (1e-3 * s.radius)), boolean::PointLocation::Outside) {
            return refuse("where the solid goes on past its end");
        }
    }
    Ok(())
}

/// Whether face `j` of `side` (not its first, the edge's own face) meets that face along a
/// smooth edge and bulges out of the solid at `contact`, a point of it: the contact lies
/// behind the plane tangent to both faces at the edge's point nearest it. (A ball outside the
/// solid touching it there rolls over onto it.)
fn rolls_onto_convex(model: &Model, shape: Ref, side: &Side, j: usize, contact: Point) -> bool {
    let (own, beyond) = (&side.0[0], &side.0[j]);
    let shared = own.edge_shapes.iter().zip(&own.edges).filter(|(e, _)| beyond.edge_shapes.iter().any(|f| f.id == e.id));
    let mut found = false;
    for (&e, (curve, a, b)) in shared {
        if !super::smooth(model, shape, e) {
            return false;
        }
        let q = nearest_on_curve(contact, curve, *a, *b).point;
        let (u, v, _) = nearest_on_surface(q, &own.surface, None);
        let (_, du, dv) = own.surface.d1(u, v);
        let n = du.cross(dv);
        if !(n.length() > 0.0) {
            return false;
        }
        let Ok(against) = model.outward_against_normal(&own.face) else { return false };
        let n = if against { -n.normalized() } else { n.normalized() };
        // (The contact on the edge itself, the faces meeting smoothly there: nothing to tell
        // by, nor anything to roll onto.)
        let size = 1e-9 * (1.0 + (q - Point::ORIGIN).length());
        if q.distance(contact) <= size {
            continue;
        }
        if (contact - q).dot(n) >= -size {
            return false;
        }
        found = true;
    }
    found
}

/// `shell` with its holes closed: each loop of its edges used by one face only, where it lies
/// in a plane, filled by a planar face (the ends of a fillet along an open concave edge, in
/// the planes of its end sections), all sewn again.
fn capped(model: &mut Model, shell: Ref, tolerance: f64) -> Result<Ref> {
    use crate::hashing::FastMap;
    let mut uses: FastMap<crate::topo::EdgeId, (usize, Ref)> = FastMap::default();
    for f in model.occurrences(&shell, Kind::Face)? {
        for side in tq::sides_of(model, &f)? {
            if !tq::is_degenerate(model, &side.edge)? {
                uses.entry(side.edge_id()).or_insert((0, side.edge)).0 += 1;
            }
        }
    }
    let mut free: Vec<Ref> = uses.values().filter(|(n, _)| *n == 1).map(|&(_, e)| Ref { reversed: false, ..e }).collect();
    if free.is_empty() {
        return Ok(shell);
    }
    let ends = |model: &Model, e: Ref| tq::end_points(model, &e);
    let mut faces: Vec<Ref> = model.occurrences(&shell, Kind::Face)?;
    while let Some(start) = free.pop() {
        // Chained end to end, by where they meet.
        let mut chain = vec![start];
        let (origin, mut at) = ends(model, start)?;
        while at.distance(origin) > tolerance {
            let mut found = None;
            for (k, &e) in free.iter().enumerate() {
                let (a, b) = ends(model, e)?;
                if a.distance(at) <= tolerance || b.distance(at) <= tolerance {
                    found = Some(k);
                    break;
                }
            }
            let Some(k) = found else {
                return Err(Error::Failed("a run-over fillet whose open end is no loop".into()));
            };
            let e = free.swap_remove(k);
            let (a, b) = ends(model, e)?;
            at = if a.distance(at) <= tolerance { b } else { a };
            chain.push(e);
        }
        let wire = make::wire_within(model, &chain, tolerance)?;
        faces.push(make::planar_face(model, wire).map_err(|e| Error::Failed(format!("a run-over fillet's open end: {e}")))?);
    }
    let sewn = sew::sew(model, &faces, &sew::SewOptions { tolerance, ..Default::default() })?;
    let shells = model.occurrences(&sewn, Kind::Shell)?;
    let [shell] = shells[..] else {
        return Err(Error::Failed(format!("a run-over fillet whose capped pieces make {} shells", shells.len())));
    };
    Ok(shell)
}

/// `shape` with the chain `edges` (going on into one another smoothly at shared vertices)
/// rounded by one ball of `radius` rolling along them all, on the faces at the edges and on
/// beyond them, built by boolean operations (see the [module](self) documentation).
pub(super) fn fillet_chain(model: &mut Model, shape: Ref, edges: &[Ref], radius: f64) -> Result<Ref> {
    let mut curved = false;
    for e in edges {
        curved |= !matches!(tq::curve_of(model, e)?, Some((Curve::Line(_), _, _)));
    }
    let (rolled, _) = roll_chain(model, shape, edges, &|_| radius, if curved { 96 } else { 48 }, Switches::Bisected)?;
    by_booleans(model, shape, rolled, radius, &Drawing::default())
}

/// Whether the ball of `radius` along the chain `edges` of `shape` touches anything but the
/// faces at the edges somewhere (away from an open chain's ends).
pub(super) fn chain_needed(model: &Model, shape: Ref, edges: &[Ref], radius: f64) -> bool {
    let rolled = roll_chain(model, shape, edges, &|_| radius, 8, Switches::Ignored);
    let Ok((rolled, own)) = rolled else { return false };
    // (Each section's contacts on the faces at the edge it lies along; at a vertex between
    // two, on either's.)
    let n = rolled.supports.len();
    let range = if rolled.closed { 0..n } else { 1..n - 1 };
    range.into_iter().any(|i| {
        let (s, t) = (rolled.supports[i], rolled.sections[i].t);
        let last = own.len() - 1;
        let pieces = [(t.floor().max(0.0) as usize).min(last), ((t.ceil().max(1.0) as usize) - 1).min(last)];
        (0..2).any(|k| s[k].1.is_some() || !pieces.iter().any(|&p| own[p][k] == s[k].0))
    })
}

/// Whether `edges` make one chain (see [`chain_order`]).
pub(super) fn is_chain(model: &Model, edges: &[Ref]) -> bool {
    chain_order(model, edges).is_some()
}

/// `edges` in order along the chain they make (each next one from the vertex the last ends
/// at), each with whether the chain runs against it; and whether the chain closes. `None`
/// where they are not one chain (three meeting at a vertex, or apart).
fn chain_order(model: &Model, edges: &[Ref]) -> Option<(Vec<(Ref, bool)>, bool)> {
    use crate::topo::AnyId;
    let ends: Vec<(AnyId, AnyId)> = edges
        .iter()
        .map(|&e| {
            let (a, b) = model.ends(&Ref { reversed: false, ..e }).ok()?;
            Some((a.into(), b.into()))
        })
        .collect::<Option<_>>()?;
    let n = edges.len();
    let mut uses: crate::hashing::FastMap<AnyId, usize> = Default::default();
    for &(a, b) in &ends {
        *uses.entry(a).or_default() += 1;
        *uses.entry(b).or_default() += 1;
    }
    if n == 0 || uses.values().any(|&u| u > 2) {
        return None;
    }
    let start = (0..n).find_map(|i| if uses[&ends[i].0] == 1 { Some((i, false)) } else if uses[&ends[i].1] == 1 { Some((i, true)) } else { None });
    let closed = start.is_none();
    let (mut i, mut against) = start.unwrap_or((0, false));
    let mut used = vec![false; n];
    let mut order = Vec::with_capacity(n);
    loop {
        used[i] = true;
        order.push((edges[i], against));
        let tip = if against { ends[i].0 } else { ends[i].1 };
        match (0..n).find(|&j| !used[j] && (ends[j].0 == tip || ends[j].1 == tip)) {
            Some(j) => {
                against = ends[j].0 != tip;
                i = j;
            }
            None => break,
        }
    }
    (order.len() == n).then_some((order, closed))
}

/// A face's outward normal at its surface's point nearest `p`.
fn outward_normal(model: &Model, face: Ref, p: Point) -> Option<Vector> {
    let surface = tq::placed_surface(model, &face).ok()?;
    let (u, v, _) = nearest_on_surface(p, &surface, None);
    let (_, du, dv) = surface.d1(u, v);
    let n = du.cross(dv);
    if n.length() <= 1e-300 {
        return None;
    }
    let n = n.normalized();
    Some(if model.outward_against_normal(&face).ok()? { -n } else { n })
}

/// [`roll`] along the chain `edges`: its sides each the faces at the edges on that side (one
/// edge's face going on into the next edge's on the same side, the same face or tangent to
/// it), with their neighbours. Also, for each edge, its faces' places among its sides'.
fn roll_chain(model: &Model, shape: Ref, edges: &[Ref], radius: &dyn Fn(f64) -> f64, count: usize, switches: Switches) -> Result<(Rolled, Vec<[usize; 2]>)> {
    let (order, closed) = chain_order(model, edges).ok_or_else(|| Error::InvalidInput("fillet edges that are not one chain".into()))?;
    let mut pieces = Vec::with_capacity(order.len());
    let mut sided: Vec<[(Ref, f64); 2]> = Vec::with_capacity(order.len());
    for &(edge, against) in &order {
        let faces = faces_of(model, shape, edge)?;
        let [(g0, a0), (g1, a1)] = faces[..] else {
            return Err(Error::InvalidInput(format!("a fillet edge must bound two faces, it bounds {}", faces.len())));
        };
        let (curve, t0, t1) = tq::curve_of(model, &edge)?.ok_or_else(|| Error::InvalidInput("a degenerate edge has no fillet".into()))?;
        let (a, b, sign) = if against { (t1, t0, -1.0) } else { (t0, t1, 1.0) };
        let mut pair = [(g0, a0 * sign), (g1, a1 * sign)];
        if let Some(previous) = sided.last() {
            let same = |x: Ref, y: Ref| x.id == y.id;
            let keep = if same(pair[0].0, previous[0].0) || same(pair[1].0, previous[1].0) {
                true
            } else if same(pair[0].0, previous[1].0) || same(pair[1].0, previous[0].0) {
                false
            } else {
                let p = curve.point(a);
                let normal = |f: Ref| outward_normal(model, f, p).unwrap_or(Vector::new(0.0, 0.0, 0.0));
                let n0 = normal(pair[0].0);
                n0.dot(normal(previous[0].0)) >= n0.dot(normal(previous[1].0))
            };
            if !keep {
                pair.swap(0, 1);
            }
        }
        pieces.push((curve, a, b));
        sided.push(pair);
    }
    let chain: Vec<crate::topo::AnyId> = order.iter().map(|(e, _)| e.id).collect();
    let ends: Vec<crate::topo::VertexId> = if closed {
        Vec::new()
    } else {
        let vertex = |(e, against): (Ref, bool), last: bool| -> Result<crate::topo::VertexId> {
            let (a, b) = model.ends(&Ref { reversed: false, ..e })?;
            Ok(if against == last { a } else { b })
        };
        vec![vertex(order[0], false)?, vertex(order[order.len() - 1], true)?]
    };
    let all = model.occurrences(&shape, Kind::Face)?;
    let primary = |k: usize| {
        let mut faces: Vec<Ref> = Vec::new();
        for pair in &sided {
            if !faces.iter().any(|f| f.id == pair[k].0.id) {
                faces.push(pair[k].0);
            }
        }
        faces
    };
    let side = |k: usize| -> Result<(Side, Vec<usize>)> {
        let (mine, other) = (primary(k), primary(1 - k));
        let mut members = mine.clone();
        for face in &mine {
            for e in model.occurrences(face, Kind::Edge)? {
                if chain.contains(&e.id) {
                    continue;
                }
                let (p, q) = model.ends(&e)?;
                if ends.contains(&p) || ends.contains(&q) {
                    continue;
                }
                let e_id = tq::id_of::<crate::topo::EdgeId>(&e)?;
                for &f in &all {
                    let fresh = !members.iter().any(|m| m.id == f.id) && !other.iter().any(|o| o.id == f.id);
                    if fresh && tq::uses_edge(model, &f, e_id)? {
                        members.push(f);
                    }
                }
            }
        }
        // (Each edge's face on this side, by its place among the side's faces measured.)
        let kept: Vec<Ref> = members.iter().copied().filter(|&f| Bounded::of(model, shape, f).is_some()).collect();
        let own: Vec<usize> = sided.iter().map(|pair| kept.iter().position(|f| f.id == pair[k].0.id).unwrap_or(usize::MAX)).collect();
        let bounded: Vec<Bounded> = kept.iter().filter_map(|&f| Bounded::of(model, shape, f)).collect();
        Ok((Side(bounded, Vec::new()), own))
    };
    let ((s0, own0), (s1, own1)) = (side(0)?, side(1)?);
    let own: Vec<[usize; 2]> = own0.into_iter().zip(own1).map(|(a, b)| [a, b]).collect();
    let spine = Spine::new(pieces.clone(), closed);
    let rolled = roll_on(model, &spine, [s0, s1], sided[0], radius, count, switches);
    match rolled {
        // (Around a closed chain whose contacts switch just at its start, as where the faces
        // beyond meet there: rolled from half way along its first edge instead, that edge's
        // two halves its first piece and its last, the radius law turned with it.)
        Err(Error::InvalidInput(ref why)) if closed && why.contains("switch at the closed edge's start") => {
            let (curve, a, b) = pieces[0].clone();
            let m = 0.5 * (a + b);
            let mut turned = vec![(curve.clone(), m, b)];
            turned.extend(pieces[1..].iter().cloned());
            turned.push((curve, a, m));
            let shift = spine.fraction(0.5);
            let law = |s: f64| radius((s + shift).fract());
            let (s0, s1) = (side(0)?.0, side(1)?.0);
            let rolled = roll_on(model, &Spine::new(turned, true), [s0, s1], sided[0], &law, count, switches)?;
            let mut own = own;
            own.push(own[0]);
            Ok((rolled, own))
        }
        rolled => Ok((rolled?, own)),
    }
}

/// The edges of `shape` made as tolerant as their faces' pcurves stray from them, where that
/// is more than their tolerance and no more than `limit`; the vertices then as tolerant as
/// their edges.
fn tolerant_of_pcurves(model: &mut Model, shape: Ref, limit: f64) -> Result<()> {
    let mut wider: Vec<(crate::topo::EdgeId, f64)> = Vec::new();
    for face in model.occurrences(&shape, Kind::Face)? {
        let surface = tq::surface_of(model, &face)?.clone();
        for side in tq::sides_of(model, &face)? {
            let (c, edge) = (side.use_id, side.edge_id());
            let Some((pcurve, p0, p1)) = tq::curve2_of(model, c)? else { continue };
            // (At the same parameters on both, as the edge's own curve has them; a degenerate
            // edge's point, its vertex.)
            let record = model.edge(edge)?;
            let curve = record.curve().cloned();
            let pole = model.point(record.start())?;
            let stray = (0..=16)
                .map(|k| {
                    let t = p0 + (p1 - p0) * k as f64 / 16.0;
                    let uv = pcurve.point(t);
                    surface.point(uv.x, uv.y).distance(curve.as_ref().map_or(pole, |c| c.point(t)))
                })
                .fold(0.0, f64::max);
            if stray > record.tolerance() && stray <= limit {
                wider.push((edge, 1.5 * stray));
            }
        }
    }
    for (edge, tolerance) in wider {
        if tolerance > model.edge(edge)?.tolerance() {
            model.set_edge_tolerance(edge, tolerance)?;
        }
    }
    crate::modify::update_tolerances(model, shape)
}

/// [`fillet_along`] built directly (see [`trim`]).
fn directly(model: &mut Model, shape: Ref, edge: Ref, law: &dyn Fn(f64) -> f64) -> Result<Ref> {
    let (copy, edge) = copied(model, shape, edge)?;
    let straight = matches!(tq::curve_of(model, &edge)?, Some((Curve::Line(_), _, _)));
    let Rolled { sections, supports, breaks, side_set, convex, closed, tangents } = roll(model, copy, edge, law, if straight { 32 } else { 64 }, Switches::Found)?;
    let result = trim::build(model, copy, edge, &sections, &supports, &breaks, &side_set, largest(law), convex, closed, tangents)?;
    // (Checked: what is kept or dropped amiss leaves the shell open. Built this way it is
    // turned out, its faces as they were and the fillet's facing out.)
    if !closed_shells(model, result) {
        return Err(Error::Failed("a run-over fillet that does not come out right".into()));
    }
    // (The contact curves' pcurves pass through their sections only, straying between by what
    // the fit leaves.)
    tolerant_of_pcurves(model, result, 1e-5 * (1.0 + largest(law)))?;
    Ok(result)
}

/// Whether every shell of `shape` is closed: each of its edges run along once each way.
fn closed_shells(model: &Model, shape: Ref) -> bool {
    let Ok(shells) = model.occurrences(&shape, Kind::Shell) else { return false };
    shells.into_iter().all(|shell| {
        let mut uses: crate::hashing::FastMap<crate::topo::EdgeId, (usize, usize)> = Default::default();
        let Ok(faces) = model.children(shell.id) else { return false };
        for face in faces {
            let face = Ref { reversed: face.reversed ^ shell.reversed, ..face };
            let Ok(sides) = tq::sides_of(model, &face) else { return false };
            for side in sides {
                let entry = uses.entry(side.edge_id()).or_default();
                if side.edge.reversed { entry.1 += 1 } else { entry.0 += 1 }
            }
        }
        !uses.is_empty() && uses.values().all(|&n| n == (1, 1))
    })
}

/// How often each edge of `shell` that is not degenerate is run along by its faces:
/// (along the edge's direction, against it).
fn edge_runs(model: &Model, shell: &Ref) -> Result<crate::hashing::FastMap<crate::topo::EdgeId, (usize, usize)>> {
    let mut uses: crate::hashing::FastMap<crate::topo::EdgeId, (usize, usize)> = Default::default();
    for f in model.occurrences(shell, Kind::Face)? {
        for side in tq::sides_of(model, &f)? {
            if !tq::is_degenerate(model, &side.edge)? {
                let used = uses.entry(side.edge_id()).or_default();
                if side.edge.reversed { used.1 += 1 } else { used.0 += 1 }
            }
        }
    }
    Ok(uses)
}

/// A copy of `shape`, and its edge where `edge` of `shape` is.
fn copied(model: &mut Model, shape: Ref, edge: Ref) -> Result<(Ref, Ref)> {
    let at = |model: &Model, e: Ref| -> Result<Option<[Point; 2]>> { Ok(tq::curve_of(model, &e)?.map(|(c, a, b)| [c.point(a), c.point(0.5 * (a + b))])) };
    let [start, middle] = at(model, edge)?.ok_or_else(|| Error::InvalidInput("a degenerate edge has no fillet".into()))?;
    let copy = crate::modify::copy(model, shape, false)?;
    let near = 1e-9 * (1.0 + start.distance(middle));
    let mut found = None;
    for e in model.occurrences(&copy, Kind::Edge)? {
        if at(model, e)?.is_some_and(|[s, m]| s.distance(start) <= near && m.distance(middle) <= near) {
            found = Some(e);
            break;
        }
    }
    let found = found.ok_or_else(|| Error::Failed("the edge not found in a copy of its shape".into()))?;
    Ok((copy, Ref { reversed: false, ..found }))
}

/// The solid bounded by the closed `shell` (its faces turned out).
pub(super) fn solid_of(model: &mut Model, shell: Ref) -> Result<Ref> {
    let id = tq::id_of::<crate::topo::ShellId>(&shell)?;
    let solid = Ref::to(model.add_solid(&[crate::topo::child(id, shell.reversed, shell.placement)])?);
    if super::volume_of(model, solid) >= 0.0 {
        return Ok(solid);
    }
    let turned = Ref::to(model.add_solid(&[crate::topo::child(id, !shell.reversed, shell.placement)])?);
    Ok(turned)
}

/// The surfaces of a loft's faces along the chords between the contacts: those all of
/// whose vertices are contacts of the sections, of two sections or more (not an end cap).
fn chords(model: &Model, solid: Ref, sections: &[Section]) -> Result<Vec<Surface>> {
    let size = sections[0].at.distance(sections[sections.len() - 1].at) + sections[0].at.distance(sections[0].center);
    let section_of = |p: Point| sections.iter().position(|s| s.contacts.iter().any(|&c| c.distance(p) <= 1e-7 * (1.0 + size)));
    let mut out = Vec::new();
    for f in model.occurrences(&solid, Kind::Face)? {
        let found: Vec<Option<usize>> = model.occurrences(&f, Kind::Vertex)?.iter().map(|v| Ok(section_of(tq::point_of(model, v)?))).collect::<Result<_>>()?;
        let mut at: Vec<usize> = found.iter().flatten().copied().collect();
        at.sort_unstable();
        at.dedup();
        if !(found.iter().all(Option::is_some) && at.len() >= 2) {
            continue;
        }
        // (Through the middle of a chord it spans, unlike the arc's faces.)
        let surface = tq::placed_surface(model, &f)?;
        let s = &sections[at[0]];
        let middle = s.contacts[0] + (s.contacts[1] - s.contacts[0]) * 0.5;
        if nearest_on_surface(middle, &surface, None).2 <= 1e-6 * (1.0 + size) {
            out.push(tq::surface_of(model, &f)?.clone());
        }
    }
    Ok(out)
}

/// Whether the fillet narrows to nothing at section `s`: its contacts (nearly) one point.
fn narrows(s: &Section) -> bool {
    s.contacts[0].distance(s.contacts[1]) <= 1e-3 * s.radius
}

/// A closed wire of straight edges through `points`.
/// The sections that stay (with the breaks among them renumbered): the ends and breaks,
/// and between them those off the straight line from one kept section to the next by more
/// than `tolerance`.
fn thinned(sections: &[Section], breaks: &[usize], tolerance: f64, ends: bool) -> (Vec<Section>, Vec<usize>) {
    let points = |s: &Section| [s.at, s.center, s.contacts[0], s.contacts[1]];
    // Whether those strictly between `k` and `j` lie on the lines from one to the other.
    let straight = |k: usize, j: usize| {
        let (a, b) = (points(&sections[k]), points(&sections[j]));
        let along = (sections[j].at - sections[k].at).length();
        (k + 1..j).all(|i| {
            let fraction = if along > 0.0 { (sections[i].at - sections[k].at).length() / along } else { 0.0 };
            points(&sections[i]).iter().zip(a.iter().zip(&b)).all(|(&p, (&from, &to))| (p - (from + (to - from) * fraction)).length() <= tolerance)
        })
    };
    // (The breaks, and the sections at the edge's ends (with `ends`, past which they are
    // carried), kept: the faces there are cut by the faces at the ends.)
    let ends = if ends { vec![1, sections.len().saturating_sub(2)] } else { Vec::new() };
    let mut stops: Vec<usize> = breaks.iter().copied().chain(ends).collect();
    stops.sort_unstable();
    let mut kept = vec![0];
    let mut kept_breaks = Vec::new();
    let mut k = 0;
    while k + 1 < sections.len() {
        // As far on as stays straight, but not past a break.
        let limit = stops.iter().copied().find(|&b| b > k).unwrap_or(sections.len() - 1).min(sections.len() - 1);
        let mut j = k + 1;
        while j < limit && straight(k, j + 1) {
            j += 1;
        }
        if breaks.contains(&j) {
            kept_breaks.push(kept.len());
        }
        kept.push(j);
        k = j;
    }
    (kept.iter().map(|&i| sections[i]).collect(), kept_breaks)
}

fn polygon(model: &mut Model, points: &[Point]) -> Result<Ref> {
    let vertices: Vec<Ref> = points.iter().map(|&p| make::vertex(model, p)).collect();
    let n = vertices.len();
    let edges: Vec<Ref> = (0..n).map(|i| make::edge(model, vertices[i], vertices[(i + 1) % n])).collect::<Result<_>>()?;
    make::wire(model, &edges)
}

/// The ball's arc in a section, from the first contact to the second on the edge's side.
fn arc(model: &mut Model, s: &Section) -> Result<Ref> {
    let edge = arc_edge(model, s)?;
    make::wire(model, &[edge])
}

/// [`arc`]'s edge.
fn arc_edge(model: &mut Model, s: &Section) -> Result<Ref> {
    let (a, b) = (s.contacts[0] - s.center, s.contacts[1] - s.center);
    let angle = a.cross(b).length().atan2(a.dot(b));
    let circle = Circle::new(Frame::new(s.center, Direction::from_vector(a.cross(b)), Direction::from_vector(a)), s.radius);
    make::edge_from_curve_range(model, Curve::Circle(circle), 0.0, angle)
}

/// The lens in a section between the ball's arc (from the first contact to the second,
/// on the edge's side) and the chord back.
fn lens(model: &mut Model, s: &Section) -> Result<Ref> {
    let (a, b) = (s.contacts[0] - s.center, s.contacts[1] - s.center);
    let angle = a.cross(b).length().atan2(a.dot(b));
    let normal = a.cross(b);
    // (A section whose contacts meet, the faces tangent there: no arc across.)
    let (Some(z), Some(x)) = (Direction::try_from_vector(normal), Direction::try_from_vector(a)) else {
        return Err(Error::InvalidInput("a fillet's section has no arc across (its faces are tangent there)".into()));
    };
    let circle = Circle::new(Frame::new(s.center, z, x), s.radius);
    let arc = make::edge_from_curve_range(model, Curve::Circle(circle), 0.0, angle)?;
    let (start, end) = model.ends(&arc)?;
    let chord = make::edge(model, Ref::to(end), Ref::to(start))?;
    make::wire(model, &[arc, chord])
}

/// The lens in a section between the ball's arc from the first contact through `at` to the
/// second, and the chord back.
fn lens_through(model: &mut Model, s: &Section) -> Result<Ref> {
    let (a, m, b) = (s.contacts[0] - s.center, s.at - s.center, s.contacts[1] - s.center);
    let angle = |p: Vector, q: Vector| p.cross(q).length().atan2(p.dot(q));
    let (Some(z), Some(x)) = (Direction::try_from_vector(a.cross(m)), Direction::try_from_vector(a)) else {
        return Err(Error::InvalidInput("a round's section has no arc across".into()));
    };
    let circle = Circle::new(Frame::new(s.center, z, x), s.radius);
    let arc = make::edge_from_curve_range(model, Curve::Circle(circle), 0.0, angle(a, m) + angle(m, b))?;
    let (start, end) = model.ends(&arc)?;
    let chord = make::edge(model, Ref::to(end), Ref::to(start))?;
    make::wire(model, &[arc, chord])
}

/// Faces as [`rolls_off`] measures them, each made once (for several edges of one face).
#[derive(Default)]
pub(super) struct KnownFaces(std::cell::RefCell<crate::hashing::FastMap<crate::topo::AnyId, Option<std::rc::Rc<Bounded>>>>);

impl KnownFaces {
    fn get(&self, model: &Model, face: Ref) -> Option<std::rc::Rc<Bounded>> {
        self.0.borrow_mut().entry(face.id).or_insert_with(|| Bounded::of_with(model, face, None).map(std::rc::Rc::new)).clone()
    }
}

/// Whether the ball of the fillet along a straight edge between `faces`, touching them at
/// `contacts` in the section at the edge's start (the edge running along `tangent` for
/// `length`, from `ends[0]` to `ends[1]`), touches them off their bounds somewhere along it:
/// where it must roll onto the faces beyond. (Not where a contact leaves its face across an
/// edge from one of the edge's ends, as a face narrowing to its end: the fillet's end meets
/// the faces there as at any end. Unless `narrowing`: for an edge of a chain, whose ends are
/// not the fillet's.) With `within`, the solid the faces bound and whether the edge is
/// convex, only where the ball would roll on across a smooth edge as the contract has it:
/// a convex fillet's contact leaving its face across a smooth edge onto a face bulging out of
/// the solid too, as an earlier convex round, does not (the fillet runs on there as if its
/// face did, trimmed against that face), and a concave fillet's does only onto such a face
/// (see [`bulges_past`]).
#[allow(clippy::too_many_arguments)]
pub(super) fn rolls_off(model: &Model, within: Option<(Ref, bool)>, faces: [Ref; 2], tangent: Vector, length: f64, contacts: [Point; 2], ends: [Point; 2], known: &KnownFaces, narrowing: bool) -> bool {
    const SAMPLES: usize = 32;
    faces.iter().zip(contacts).any(|(&face, contact)| {
        (0..=SAMPLES).any(|i| {
            // (Not at the very ends, where the contact meets the faces there.)
            let s = length * (0.02 + 0.96 * i as f64 / SAMPLES as f64);
            let p = contact + tangent.normalized() * s;
            off_face(model, face, p, length, ends, known, narrowing)
                && match within {
                    None => true,
                    Some((shape, true)) => bulges_past(model, shape, face, p, known) != Some(true),
                    Some((shape, false)) => bulges_past(model, shape, face, p, known) == Some(true),
                }
        })
    })
}

/// Where `p`, a point of `face`'s surface off the face, lies past a smooth edge of it (the
/// boundary edge nearest it): whether the face across bulges out of the solid there, its
/// surface lying behind the plane tangent to `face`'s surface at `p` (on the material's side),
/// as an earlier convex round's. A convex fillet's ball reaching past such an edge runs on as
/// if its face did and is trimmed against the face across, along a crease; one curving the
/// other way, toward the ball, it rolls onto. A concave fillet's ball, outside the solid,
/// rolls onto a face that bulges out and runs on past one that does not. `None` past a sharp
/// edge, or with no one face across.
pub(super) fn bulges_past(model: &Model, shape: Ref, face: Ref, p: Point, known: &KnownFaces) -> Option<bool> {
    let bounded = known.get(model, face)?;
    let Some((i, q)) = bounded
        .edges
        .iter()
        .enumerate()
        .map(|(i, (c, a, b))| (i, nearest_on_curve(p, c, *a, *b).point))
        .min_by(|x, y| x.1.distance(p).total_cmp(&y.1.distance(p)))
    else {
        return None;
    };
    let edge = bounded.edge_shapes[i];
    if !super::smooth(model, shape, edge) {
        return None;
    }
    // (The face across the edge.)
    let across: Vec<Ref> = tq::faces_using(model, &shape, tq::id_of(&edge).ok()?).ok()?.into_iter().filter(|f| f.id != face.id).collect();
    let [other] = across[..] else { return None };
    let surface = tq::placed_surface(model, &other).ok()?;
    // (`face`'s outward normal at `p`.)
    let (u, v, _) = nearest_on_surface(p, &bounded.surface, None);
    let (_, du, dv) = bounded.surface.d1(u, v);
    let n = du.cross(dv);
    if !(n.length() > 0.0) {
        return None;
    }
    let n = if model.outward_against_normal(&face).ok()? { -n.normalized() } else { n.normalized() };
    // (Off the face by no more than a rounding error: nothing to tell by.)
    let size = 1e-9 * (1.0 + (q - Point::ORIGIN).length());
    if p.distance(q) <= size {
        return None;
    }
    let (a, b, _) = nearest_on_surface(p, &surface, None);
    Some((surface.point(a, b) - p).dot(n) < -size)
}

/// Whether `p`, a point of `face`'s surface (within `1e-6·(1 + size)`), lies off the face as
/// bounded, for a fillet or chamfer along an edge from `ends[0]` to `ends[1]` (of length
/// about `size`). (Not where it leaves the face across an edge from one of the edge's ends,
/// as a face narrowing to its end, unless `narrowing`: see [`rolls_off`].)
pub(super) fn off_face(model: &Model, face: Ref, p: Point, size: f64, ends: [Point; 2], known: &KnownFaces, narrowing: bool) -> bool {
    let Some(bounded) = known.get(model, face) else { return false };
    // (Whether the face's boundary edge nearest `p` runs from one of the edge's ends.)
    let from_an_end = |p: Point| {
        let gap = |&(ref c, first, last): &(Curve, f64, f64)| (0..=64).map(|i| c.point(first + (last - first) * i as f64 / 64.0).distance(p)).fold(f64::INFINITY, f64::min);
        let Some(nearest) = (0..bounded.edges.len()).min_by(|&i, &j| gap(&bounded.edges[i]).total_cmp(&gap(&bounded.edges[j]))) else { return false };
        let (c, first, last) = &bounded.edges[nearest];
        [c.point(*first), c.point(*last)].iter().any(|q| ends.iter().any(|e| q.distance(*e) <= crate::tolerance::LINEAR))
    };
    let (u, v, d) = nearest_on_surface(p, &bounded.surface, None);
    d <= 1e-6 * (1.0 + size) && !bounded.contains((u, v)) && (narrowing || !from_an_end(p))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives::Cylinder;
    use std::f64::consts::{FRAC_PI_2, PI};

    /// A disc's middle level with where its circle starts and ends: on the face, though the
    /// circle's two ends lie a rounding error apart there and a ray from the point along
    /// that level passes between them.
    #[test]
    fn a_point_level_with_where_a_loop_closes_lies_within_it() {
        let mut model = Model::new();
        let solid = Cylinder::new(5.0, 12.0).build(&mut model).unwrap();
        let discs: Vec<Ref> = model.occurrences(&solid, Kind::Face).unwrap().into_iter().filter(|f| matches!(tq::surface_of(&model, f).unwrap(), Surface::Plane(_))).collect();
        assert_eq!(discs.len(), 2);
        for disc in discs {
            let bounded = Bounded::of_with(&model, disc, None).unwrap();
            for p in [Point::new(2.0, 0.0, 0.0), Point::new(-2.0, 0.0, 0.0), Point::new(0.0, 0.0, 0.0)] {
                let (u, v, _) = nearest_on_surface(p, &bounded.surface, None);
                assert_eq!(bounded.locate((u, v)), Some(true), "{p:?}");
            }
            let (u, v, _) = nearest_on_surface(Point::new(7.0, 0.0, 0.0), &bounded.surface, None);
            assert_eq!(bounded.locate((u, v)), Some(false));
        }
    }

    /// A plate with a wall standing on it, a hole bored through the wall along x whose
    /// bottom is 0.75 above the plate, and the concave edge where the wall meets the plate
    /// rounded 1.5: where the ball's contact on the wall would fall in the hole, it rides
    /// the hole's rim. The volume is the suite's closed form (`fillets/rides-a-hole-rim`).
    #[test]
    fn a_round_at_a_walls_foot_rides_the_rim_of_a_hole_through_the_wall() {
        use crate::math::Frame;
        use crate::primitives::Cuboid;
        let mut model = Model::new();
        let plate = Cuboid::from_corners(Point::new(0.0, 0.0, -4.0), Point::new(24.0, 12.0, 0.0)).build(&mut model).unwrap();
        let wall = Cuboid::from_corners(Point::new(12.0, 0.0, 0.0), Point::new(15.0, 12.0, 9.0)).build(&mut model).unwrap();
        let base = boolean::union(&mut model, plate, wall).unwrap();
        let hole = Cylinder::new(2.5, 8.0).with_frame(Frame::new(Point::new(9.0, 6.0, 3.25), Direction::X, Direction::Y)).build(&mut model).unwrap();
        let bored = boolean::difference(&mut model, base, hole).unwrap();
        let foot = model
            .occurrences(&bored, Kind::Edge)
            .unwrap()
            .into_iter()
            .find(|e| tq::curve_of(&model, e).unwrap().is_some_and(|(c, a, b)| c.point(0.5 * (a + b)).distance(Point::new(12.0, 6.0, 0.0)) < 1e-9))
            .unwrap();
        let rounded = crate::blend::fillet(&mut model, bored, &[foot], 1.5).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        let v = crate::properties::volume(&model, rounded).mass;
        assert!((v - 1422.480436365).abs() < 1e-7 * v, "{v}");
    }

    /// The same wall, its hole leaning 8° down towards the plate, its rim 0.75 above it at
    /// the lowest still: the ball rides the rim there too, an ellipse on the wall now, whose
    /// traced edge strays from the wall. The volume and area are the suite's closed form
    /// (`fillets/rides-a-leaning-hole-rim`).
    #[test]
    fn a_round_at_a_walls_foot_rides_the_rim_of_a_hole_leaning_through_the_wall() {
        use crate::math::Frame;
        use crate::primitives::Cuboid;
        let (sin, cos) = 8f64.to_radians().sin_cos();
        let axis = Direction::new(cos, 0.0, -sin);
        // Through (12, 6, 0.75 + 2.5 / cos 8°), from 3.5 before the wall to 3.5 past it.
        let entry = Point::new(8.5, 6.0, 0.75 + 2.5 / cos + 3.5 * sin / cos);
        let mut model = Model::new();
        let plate = Cuboid::from_corners(Point::new(0.0, 0.0, -4.0), Point::new(24.0, 12.0, 0.0)).build(&mut model).unwrap();
        let wall = Cuboid::from_corners(Point::new(12.0, 0.0, 0.0), Point::new(15.0, 12.0, 9.0)).build(&mut model).unwrap();
        let base = boolean::union(&mut model, plate, wall).unwrap();
        let hole = Cylinder::new(2.5, 7.0 / cos).with_frame(Frame::new(entry, axis, Direction::Y)).build(&mut model).unwrap();
        let bored = boolean::difference(&mut model, base, hole).unwrap();
        let foot = edge_through(&mut model, bored, Point::new(12.0, 6.0, 0.0));
        let rounded = crate::blend::fillet(&mut model, bored, &[foot], 1.5).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        let (v, a) = (crate::properties::volume(&model, rounded).mass, crate::properties::area(&model, rounded).mass);
        assert!((v - 1421.903479414).abs() < 1e-6 * v, "{v}");
        assert!((a - 1135.516960802).abs() < 1e-5 * a, "{a}");
    }

    /// The section a ball of radius `r` fills (or takes) at a wall's foot whose floor runs
    /// only `g < r` out before a rim, the ball riding the rim: the rectangle `g × h` less the
    /// disc's part in it, `h = √(r² − (r − g)²)`.
    fn ridden(r: f64, g: f64) -> f64 {
        let h = (r * r - (r - g) * (r - g)).sqrt();
        g * h - (std::f64::consts::PI * r * r / 4.0 - 0.5 * ((r - g) * h + r * r * ((r - g) / r).asin()))
    }

    /// The edge of `shape` through `p`.
    fn edge_through(model: &mut Model, shape: Ref, p: Point) -> Ref {
        let at = crate::make::vertex(model, p);
        model.occurrences(&shape, Kind::Edge).unwrap().into_iter().find(|&e| crate::distance::distance(model, at, e).unwrap().value < 1e-7).unwrap()
    }

    /// A ledge 10 × 30 × 4 with a wall 4 × 20 × 6 standing on it 1.36 back from its front
    /// edge, the wall's foot in front rounded 2.72: the ball, wider than the ledge before
    /// the wall, rides the ledge's front rim all along, and the round ends square at the
    /// wall's ends, where the ledge goes on (not cut into past them, nor hanging out over
    /// the front). `V = 1680 + 20·S`.
    #[test]
    fn a_walls_foot_round_rides_the_ledges_front_rim_and_ends_at_the_walls_ends() {
        use crate::primitives::Cuboid;
        let (g, r) = (1.36119141305909, 2.723359916660669);
        let mut model = Model::new();
        let ledge = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(10.0, 30.0, 4.0)).build(&mut model).unwrap();
        let wall = Cuboid::from_corners(Point::new(g, 5.0, 4.0), Point::new(g + 4.0, 25.0, 10.0)).build(&mut model).unwrap();
        let s = boolean::union(&mut model, ledge, wall).unwrap();
        let foot = edge_through(&mut model, s, Point::new(g, 17.7, 4.0));
        let rounded = crate::blend::fillet(&mut model, s, &[foot], r).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        let v = crate::properties::volume(&model, rounded).mass;
        let want = 1680.0 + 20.0 * ridden(r, g);
        assert!((v - want).abs() < 1e-7 * want, "{v} against {want}");
    }

    /// A block 8 × 20 × 1.72 on a slab 12 × 30 × 6, flush with its back, its top's front
    /// edge rounded 2.82: the ball, inside the solid, finds the front face shorter than its
    /// reach and rides the concave edge where it meets the slab; the slab's top running
    /// round the block's ends is no face the ball touches there. `V = 2160 + 160g − 20·S`.
    #[test]
    fn a_blocks_top_round_rides_its_foot_where_its_front_is_short() {
        use crate::primitives::Cuboid;
        let (g, r) = (1.7185241306933676, 2.82182720067547);
        let mut model = Model::new();
        let slab = Cuboid::from_corners(Point::new(0.0, 0.0, 0.0), Point::new(12.0, 30.0, 6.0)).build(&mut model).unwrap();
        let block = Cuboid::from_corners(Point::new(0.0, 5.0, 6.0), Point::new(8.0, 25.0, 6.0 + g)).build(&mut model).unwrap();
        let s = boolean::union(&mut model, slab, block).unwrap();
        let rim = edge_through(&mut model, s, Point::new(8.0, 15.47, 6.0 + g));
        let rounded = crate::blend::fillet(&mut model, s, &[rim], r).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        let v = crate::properties::volume(&model, rounded).mass;
        let want = 2160.0 + 160.0 * g - 20.0 * ridden(r, g);
        assert!((v - want).abs() < 1e-7 * want, "{v} against {want}");
    }

    /// A piece of a closed plane loop: a segment, or an arc about `center` of `radius` from
    /// angle `from` turning by `sweep` (counter-clockwise where positive).
    enum Piece {
        Line([f64; 2], [f64; 2]),
        Arc { center: [f64; 2], radius: f64, from: f64, sweep: f64 },
    }

    /// The area (by Green's theorem, ½∮ x dy − y dx; positive counter-clockwise) and length
    /// of a closed loop of pieces.
    fn measured(loop_: &[Piece]) -> (f64, f64) {
        let (mut area, mut length) = (0.0, 0.0);
        for piece in loop_ {
            match *piece {
                Piece::Line(a, b) => {
                    area += 0.5 * (a[0] * b[1] - b[0] * a[1]);
                    length += (b[0] - a[0]).hypot(b[1] - a[1]);
                }
                Piece::Arc { center: [cx, cy], radius: r, from, sweep } => {
                    let to = from + sweep;
                    area += 0.5 * (r * r * sweep + r * (cx * (to.sin() - from.sin()) - cy * (to.cos() - from.cos())));
                    length += r * sweep.abs();
                }
            }
        }
        (area, length)
    }

    /// Of a closed loop of pieces (counter-clockwise) in the plane of a section turned about
    /// the axis x = 0: its area's moment about the axis, ∫ x dA = ½∮ x² dy, and each piece's
    /// length and ∫ x dl (for Pappus's theorems: what the section sweeps turned).
    fn moments(loop_: &[Piece]) -> (f64, Vec<(f64, f64)>) {
        let mut moment = 0.0;
        let mut pieces = Vec::new();
        for piece in loop_ {
            match *piece {
                Piece::Line(a, b) => {
                    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
                    moment += 0.5 * dy * (a[0] * a[0] + a[0] * dx + dx * dx / 3.0);
                    pieces.push((dx.hypot(dy), dx.hypot(dy) * 0.5 * (a[0] + b[0])));
                }
                Piece::Arc { center: [cx, _], radius: r, from, sweep } => {
                    let to = from + sweep;
                    // ∫ (cx + r cos θ)² r cos θ dθ.
                    let f = |t: f64| r * (cx * cx * t.sin() + cx * r * (t + (2.0 * t).sin() / 2.0) + r * r * (t.sin() - t.sin().powi(3) / 3.0));
                    moment += 0.5 * (f(to) - f(from));
                    pieces.push((r * sweep.abs(), r * (cx * sweep.abs() + r * (to.sin() - from.sin()) * sweep.signum())));
                }
            }
        }
        (moment, pieces)
    }

    /// The prism `h` high on the outline `points` (counter-clockwise, in z = 0).
    fn prism(model: &mut Model, points: &[[f64; 2]], h: f64) -> Ref {
        let n = points.len();
        let edges: Vec<Ref> = (0..n)
            .map(|i| {
                let (p, q) = (points[i], points[(i + 1) % n]);
                make::edge_between(model, Point::new(p[0], p[1], 0.0), Point::new(q[0], q[1], 0.0)).unwrap()
            })
            .collect();
        let wire = make::wire(model, &edges).unwrap();
        let face = make::planar_face(model, wire).unwrap();
        crate::sweep::extrude(model, face, Vector::new(0.0, 0.0, h)).unwrap().shape
    }

    /// The edge of `shape` through `p`.
    fn edge_at(model: &mut Model, shape: Ref, p: Point) -> Ref {
        let v = make::vertex(model, p);
        let near: Vec<Ref> = model.occurrences(&shape, Kind::Edge).unwrap().into_iter().filter(|&e| crate::distance::distance(model, v, e).unwrap().value < 1e-9).collect();
        assert_eq!(near.len(), 1, "one edge at {p:?}");
        near[0]
    }

    /// An L prism's convex corner beside a short step rounded first, then the concave corner
    /// at the step's other end by a radius wider than what the step leaves: the concave
    /// round's ball, outside the solid, would touch the step's line past the first round's
    /// edge, so it rolls over onto the first round (which bulges out of the solid), the two
    /// making an S-curve. The prism on the loop that leaves, its circles worked in the plane:
    /// the concave one's centre 2.8 from the wall and 2.8 + 1.5 from the convex one's.
    #[test]
    fn a_concave_round_rolls_onto_an_earlier_convex_round() {
        let (w, t, arm, top, h) = (9.0, 4.0, 5.5, 10.0, 4.0);
        let (ro, ri) = (1.5, 2.8);
        let mut model = Model::new();
        let l = prism(&mut model, &[[0.0, 0.0], [w, 0.0], [w, t], [arm, t], [arm, top], [0.0, top]], h);
        let outer = edge_at(&mut model, l, Point::new(w, t, 1.0));
        let l = crate::blend::fillet(&mut model, l, &[outer], ro).unwrap();
        let inner = edge_at(&mut model, l, Point::new(arm, t, 1.0));
        let rounded = crate::blend::fillet(&mut model, l, &[inner], ri).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        // The circles: the convex one about (w − ro, t − ro), the concave one about
        // (arm + ri, yc), touching it.
        let (convex, x) = ([w - ro, t - ro], arm + ri);
        let yc = convex[1] + ((ro + ri).powi(2) - (x - convex[0]).powi(2)).sqrt();
        let turn = (yc - convex[1]).atan2(x - convex[0]);
        let (area, length) = measured(&[
            Piece::Line([0.0, 0.0], [w, 0.0]),
            Piece::Line([w, 0.0], [w, t - ro]),
            Piece::Arc { center: convex, radius: ro, from: 0.0, sweep: turn },
            Piece::Arc { center: [x, yc], radius: ri, from: turn + PI, sweep: -turn },
            Piece::Line([arm, yc], [arm, top]),
            Piece::Line([arm, top], [0.0, top]),
            Piece::Line([0.0, top], [0.0, 0.0]),
        ]);
        let (volume, surface) = (area * h, 2.0 * area + length * h);
        let v = crate::properties::volume(&model, rounded).mass;
        let a = crate::properties::area(&model, rounded).mass;
        assert!((v - volume).abs() < 1e-7 * volume, "{v} against {volume}");
        assert!((a - surface).abs() < 1e-7 * surface, "{a} against {surface}");
    }

    /// A house `w × d × 3` under a slab 2 thick grown by `g` all round, the slab's lower rim
    /// along one side rounded 0.45 first, then the eave along that side (where the wall meets
    /// the slab's underside) by 0.9: the gap is narrower than the two rounds' reach, so the
    /// eave's ball rolls onto the rim's round. The slab goes on past the eave's ends, beside
    /// what the eave's round adds, which ends flush with the house's end walls. In the section
    /// across the side (u out from the wall, z up), the eave's circle touches the wall and the
    /// rim's circle about (g − 0.45, 0.45); the solid is the slab and house with the rim's
    /// round all along and the eave's section over the house's length.
    #[test]
    fn an_eave_rolls_onto_the_round_of_a_rim_the_slab_carries_on_past() {
        use crate::primitives::Cuboid;
        let (w, d, tall, g, thick) = (11.0, 8.0, 3.0, 1.1, 2.0);
        let (r_rim, r_eave) = (0.45, 0.9);
        let mut model = Model::new();
        let house = Cuboid::from_corners(Point::new(0.0, 0.0, -tall), Point::new(w, d, 0.0)).build(&mut model).unwrap();
        let slab = Cuboid::from_corners(Point::new(-g, -g, 0.0), Point::new(w + g, d + g, thick)).build(&mut model).unwrap();
        let base = boolean::union(&mut model, house, slab).unwrap();
        let rim = edge_at(&mut model, base, Point::new(w / 2.0, -g, 0.0));
        let base = crate::blend::fillet(&mut model, base, &[rim], r_rim).unwrap();
        let eave = edge_at(&mut model, base, Point::new(w / 2.0, 0.0, 0.0));
        let rounded = crate::blend::fillet(&mut model, base, &[eave], r_eave).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        // The section's circles, u out from the wall: the rim's about (g − r_rim, r_rim), the
        // eave's about (r_eave, zc) touching the wall and the rim's circle, at the angle
        // `turn` about the rim's centre (and turn + π about the eave's).
        let rim_center = [g - r_rim, r_rim];
        let zc = rim_center[1] - ((r_eave + r_rim).powi(2) - (r_eave - rim_center[0]).powi(2)).sqrt();
        let turn = (zc - rim_center[1]).atan2(r_eave - rim_center[0]);
        // What the eave adds: from the wall's foot down the wall, round the eave's arc onto the
        // rim's circle, back along it to the underside and along that to the wall.
        let (added, _) = measured(&[
            Piece::Line([0.0, 0.0], [0.0, zc]),
            Piece::Arc { center: [r_eave, zc], radius: r_eave, from: PI, sweep: turn },
            Piece::Arc { center: rim_center, radius: r_rim, from: turn, sweep: -FRAC_PI_2 - turn },
            Piece::Line([g - r_rim, 0.0], [0.0, 0.0]),
        ]);
        let added = added.abs();
        // The section's changes: the rim's round (area and boundary), then the eave's (its arc
        // for the wall's piece, the underside left by the rim and the rim's arc to the contact).
        let (da_rim, dp_rim) = (-(1.0 - PI / 4.0) * r_rim * r_rim, (FRAC_PI_2 - 2.0) * r_rim);
        let dp_eave = r_eave * turn.abs() - zc.abs() - (g - r_rim) - r_rim * (turn + FRAC_PI_2);
        let v0 = w * d * tall + (w + 2.0 * g) * (d + 2.0 * g) * thick;
        let a0 = 2.0 * (w + 2.0 * g) * (d + 2.0 * g) + 2.0 * (w + d + 4.0 * g) * thick + 2.0 * (w + d) * tall;
        // (The rim's round along the slab's whole side, w + 2g, its ends on the slab's end
        // faces; the eave's along the house's w, its ends faces of what it adds.)
        let volume = v0 + (w + 2.0 * g) * da_rim + w * added;
        let surface = a0 + (w + 2.0 * g) * dp_rim + 2.0 * da_rim + w * dp_eave + 2.0 * added;
        let v = crate::properties::volume(&model, rounded).mass;
        let a = crate::properties::area(&model, rounded).mass;
        assert!((v - volume).abs() < 1e-7 * volume, "{v} against {volume}");
        assert!((a - surface).abs() < 1e-7 * surface, "{a} against {surface}");
    }

    /// A prism on a 2 × 10 rectangle, the corner B = (2, 0) rounded 1.2 and then A = (0, 0)
    /// by 1.5: A's ball would touch AB past where B's round leaves it. B's round curves the
    /// same way as A's, so A's runs on as if AB did (its circle still tangent to AB's line
    /// and DA) and is trimmed against B's along the crease where the two circles cross; it
    /// does not roll onto B's round. The loop is DA down to A's circle, round it to the
    /// crossing, round B's circle to BC.
    #[test]
    fn a_convex_round_runs_on_past_an_earlier_convex_round_and_is_trimmed() {
        let (len, tall, h) = (2.0, 10.0, 3.0);
        let (rb, ra) = (1.2, 1.5);
        let mut model = Model::new();
        let block = prism(&mut model, &[[0.0, 0.0], [len, 0.0], [len, tall], [0.0, tall]], h);
        let b = edge_at(&mut model, block, Point::new(len, 0.0, 1.0));
        let block = crate::blend::fillet(&mut model, block, &[b], rb).unwrap();
        let a = edge_at(&mut model, block, Point::new(0.0, 0.0, 1.0));
        let rounded = crate::blend::fillet(&mut model, block, &[a], ra).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        // The circles about (ra, ra) and (len − rb, rb) cross below the line between their
        // centres: P, along that line from A's centre by m and off it by q.
        let (ca, cb) = ([ra, ra], [len - rb, rb]);
        let (dx, dy) = (cb[0] - ca[0], cb[1] - ca[1]);
        let dist = dx.hypot(dy);
        let m = (dist * dist + ra * ra - rb * rb) / (2.0 * dist);
        let q = (ra * ra - m * m).sqrt();
        let (ux, uy) = (dx / dist, dy / dist);
        // (Of the two crossings, the one nearer AB.)
        let p = [[ca[0] + ux * m + uy * q, ca[1] + uy * m - ux * q], [ca[0] + ux * m - uy * q, ca[1] + uy * m + ux * q]];
        let p = if p[0][1] < p[1][1] { p[0] } else { p[1] };
        let (ta, tb) = ((p[1] - ca[1]).atan2(p[0] - ca[0]).rem_euclid(2.0 * PI), (p[1] - cb[1]).atan2(p[0] - cb[0]).rem_euclid(2.0 * PI));
        let (area, length) = measured(&[
            Piece::Arc { center: ca, radius: ra, from: PI, sweep: ta - PI },
            Piece::Arc { center: cb, radius: rb, from: tb, sweep: 2.0 * PI - tb },
            Piece::Line([len, rb], [len, tall]),
            Piece::Line([len, tall], [0.0, tall]),
            Piece::Line([0.0, tall], [0.0, ra]),
        ]);
        let (volume, surface) = (area * h, 2.0 * area + length * h);
        let v = crate::properties::volume(&model, rounded).mass;
        let a = crate::properties::area(&model, rounded).mass;
        assert!((v - volume).abs() < 1e-7 * volume, "{v} against {volume}");
        assert!((a - surface).abs() < 1e-7 * surface, "{a} against {surface}");
    }

    /// The eave of a house under a wider slab rounded 0.8 first, then the slab's lower rim on
    /// that side by 0.4: the gap 1 is under the two rounds' reach, so the rim's ball rolls onto
    /// the eave's round, a concave one curving toward it. Past the eave's ends the round it
    /// rolled on ends at a sharp convex edge, which a ball within the solid cannot ride, so the
    /// rim runs on to the slab's ends with the section it has over the eave, its circle there
    /// crossing the underside. In the section across the side (u out from the wall, z up): the
    /// eave's circle about (0.8, −0.8), the rim's touching it and the slab's side.
    #[test]
    fn a_rim_rolls_onto_an_eave_and_runs_on_past_its_ends() {
        use crate::primitives::Cuboid;
        let (w, d, tall, thick) = (11.0, 8.0, 3.0, 2.0);
        let (r_eave, r_rim) = (0.8, 0.4);
        let g = r_eave + 0.5 * r_rim;
        let mut model = Model::new();
        let house = Cuboid::from_corners(Point::new(0.0, 0.0, -tall), Point::new(w, d, 0.0)).build(&mut model).unwrap();
        let slab = Cuboid::from_corners(Point::new(-g, -g, 0.0), Point::new(w + g, d + g, thick)).build(&mut model).unwrap();
        let base = boolean::union(&mut model, house, slab).unwrap();
        let eave = edge_at(&mut model, base, Point::new(w / 2.0, 0.0, 0.0));
        let base = crate::blend::fillet(&mut model, base, &[eave], r_eave).unwrap();
        let rim = edge_at(&mut model, base, Point::new(w / 2.0, -g, 0.0));
        let rounded = crate::blend::fillet(&mut model, base, &[rim], r_rim).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        // The rim's circle about (g − r_rim, zr), r_eave + r_rim from the eave's centre; its
        // contact with the eave's at the angle `down` about its own centre (`up` about the
        // eave's), and its crossing of the underside at `cross`.
        let eave_center = [r_eave, -r_eave];
        let rx = g - r_rim;
        let zr = eave_center[1] + ((r_eave + r_rim).powi(2) - (rx - eave_center[0]).powi(2)).sqrt();
        let down = (eave_center[1] - zr).atan2(eave_center[0] - rx);
        let up = down + PI;
        let cross = -(zr / r_rim).asin();
        // What the rim's round takes away, over the eave (from the slab's corner up the side,
        // round the rim's arc to the eave's, back along that to the underside) and past it
        // (round the rim's arc to the underside).
        let (over, _) = measured(&[
            Piece::Line([g, 0.0], [g, zr]),
            Piece::Arc { center: [rx, zr], radius: r_rim, from: 0.0, sweep: down },
            Piece::Arc { center: eave_center, radius: r_eave, from: up, sweep: FRAC_PI_2 - up },
            Piece::Line([r_eave, 0.0], [g, 0.0]),
        ]);
        let (end, _) = measured(&[
            Piece::Line([g, 0.0], [g, zr]),
            Piece::Arc { center: [rx, zr], radius: r_rim, from: 0.0, sweep: cross },
            Piece::Line([rx + r_rim * cross.cos(), 0.0], [g, 0.0]),
        ]);
        let (over, end) = (over.abs(), end.abs());
        let k = 1.0 - PI / 4.0;
        let da_over = k * r_eave * r_eave - over;
        let dp_over = (FRAC_PI_2 - 2.0) * r_eave - zr - (g - r_eave) - r_eave * (up - FRAC_PI_2) + r_rim * down.abs();
        let da_end = -end;
        let dp_end = -zr - (g - (rx + r_rim * cross.cos())) + r_rim * cross.abs();
        let v0 = w * d * tall + (w + 2.0 * g) * (d + 2.0 * g) * thick;
        let a0 = 2.0 * (w + 2.0 * g) * (d + 2.0 * g) + 2.0 * (w + d + 4.0 * g) * thick + 2.0 * (w + d) * tall;
        let volume = v0 + w * da_over + 2.0 * g * da_end;
        let surface = a0 + w * dp_over + 2.0 * g * dp_end + 2.0 * da_over;
        let v = crate::properties::volume(&model, rounded).mass;
        let a = crate::properties::area(&model, rounded).mass;
        assert!((v - volume).abs() < 1e-7 * volume, "{v} against {volume}");
        assert!((a - surface).abs() < 1e-7 * surface, "{a} against {surface}");
    }

    /// A house with its upright corners rounded 1.2 under a slab grown by 1.1 all round (its
    /// corners rounded 2.3), the slab's lower rim rounded 0.45 all round first, then the eaves
    /// (one chain round the house) by 0.9: the eaves' ball, outside the solid, rolls onto the
    /// rim's round all round. Its section across a side (s out from a corner's axis, z up) is
    /// worked in the plane, and the solid by Pappus's theorems: the section along the straight
    /// runs and a quarter turn of it about each corner's axis.
    #[test]
    fn eaves_round_a_house_roll_onto_the_slabs_rounded_rim_all_round() {
        use crate::primitives::Cuboid;
        let (w, d, rho, tall, g, thick) = (12.0, 8.0, 1.2, 3.0, 1.1, 2.0);
        let (r_rim, r_eave) = (0.45, 0.9);
        let mut model = Model::new();
        let house = Cuboid::from_corners(Point::new(0.0, 0.0, -tall), Point::new(w, d, 0.0)).build(&mut model).unwrap();
        let uprights: Vec<Ref> = [[0.0, 0.0], [w, 0.0], [w, d], [0.0, d]].iter().map(|c| edge_at(&mut model, house, Point::new(c[0], c[1], -1.0))).collect();
        let house = crate::blend::fillet(&mut model, house, &uprights, rho).unwrap();
        let slab = Cuboid::from_corners(Point::new(-g, -g, 0.0), Point::new(w + g, d + g, thick)).build(&mut model).unwrap();
        let uprights: Vec<Ref> = [[-g, -g], [w + g, -g], [w + g, d + g], [-g, d + g]].iter().map(|c| edge_at(&mut model, slab, Point::new(c[0], c[1], 1.0))).collect();
        let slab = crate::blend::fillet(&mut model, slab, &uprights, rho + g).unwrap();
        let base = boolean::union(&mut model, house, slab).unwrap();
        let rim = edge_at(&mut model, base, Point::new(w / 2.0, -g, 0.0));
        let base = crate::blend::fillet(&mut model, base, &[rim], r_rim).unwrap();
        let eave = edge_at(&mut model, base, Point::new(w / 2.0, 0.0, 0.0));
        let rounded = crate::blend::fillet(&mut model, base, &[eave], r_eave).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        // The section: the rim's circle about (rho + g − r_rim, r_rim), the eave's about
        // (rho + r_eave, zc) touching the wall and it, at the angle `turn` about the rim's
        // centre.
        let rim_center = [rho + g - r_rim, r_rim];
        let zc = rim_center[1] - ((r_eave + r_rim).powi(2) - (rho + r_eave - rim_center[0]).powi(2)).sqrt();
        let turn = (zc - rim_center[1]).atan2(rho + r_eave - rim_center[0]);
        let section = [
            Piece::Line([0.0, -tall], [rho, -tall]),
            Piece::Line([rho, -tall], [rho, zc]),
            Piece::Arc { center: [rho + r_eave, zc], radius: r_eave, from: PI, sweep: turn },
            Piece::Arc { center: rim_center, radius: r_rim, from: turn, sweep: -turn },
            Piece::Line([rho + g, r_rim], [rho + g, thick]),
            Piece::Line([rho + g, thick], [0.0, thick]),
            Piece::Line([0.0, thick], [0.0, -tall]),
        ];
        let (area, _) = measured(&section);
        let (moment, pieces) = moments(&section);
        let (core, runs) = ((w - 2.0 * rho) * (d - 2.0 * rho), 2.0 * (w - 2.0 * rho + d - 2.0 * rho));
        let volume = core * (thick + tall) + runs * area + 2.0 * PI * moment;
        // (Every piece but the axis, the last.)
        let surface = 2.0 * core + pieces[..pieces.len() - 1].iter().map(|&(len, x)| runs * len + 2.0 * PI * x).sum::<f64>();
        let v = crate::properties::volume(&model, rounded).mass;
        let a = crate::properties::area(&model, rounded).mass;
        assert!((v - volume).abs() < 1e-7 * volume, "{v} against {volume}");
        assert!((a - surface).abs() < 1e-7 * surface, "{a} against {surface}");
    }

    /// A disc of radius 11.1 and 6 thick with a boss of radius 8.1 and 1.75 tall on it, the
    /// boss's top rim rounded 1.747: the ball, its contact on the boss's side short of its
    /// reach, rides the boss's foot all round. The volume less the corner the round takes,
    /// turned: `2π ∫ x·(top − z(x)) dx` over the corner by Pappus, worked by the midpoint
    /// rule, `z(x)` the ball's arc clipped to the boss.
    #[test]
    fn a_turned_bosss_top_round_rides_its_foot_all_round() {
        use crate::primitives::Cylinder;
        let (disc, boss, top, r) = (11.103399388087883, 8.103399388087883, 7.746984912704014, 1.746986659690674);
        let g = top - 6.0;
        let mut model = Model::new();
        let plate = Cylinder::new(disc, 6.0).build(&mut model).unwrap();
        let post = Cylinder::new(boss, g).with_frame(Frame::new(Point::new(0.0, 0.0, 6.0), Direction::Z, Direction::X)).build(&mut model).unwrap();
        let s = boolean::union(&mut model, plate, post).unwrap();
        let rim = edge_through(&mut model, s, Point::new(0.0, boss, top));
        let rounded = crate::blend::fillet(&mut model, s, &[rim], r).unwrap();
        assert!(crate::validity::check(&model, rounded).is_valid());
        let h = (r * r - (r - g) * (r - g)).sqrt();
        let n = 200_000;
        let moment: f64 = (0..n)
            .map(|i| {
                let x = boss - h + h * (i as f64 + 0.5) / n as f64;
                let dx = x - (boss - h);
                let arc = top - r + (r * r - dx * dx).max(0.0).sqrt();
                (top - (top - g).max(arc.min(top))) * x * h / n as f64
            })
            .sum();
        let want = PI * disc * disc * 6.0 + PI * boss * boss * g - 2.0 * PI * moment;
        let v = crate::properties::volume(&model, rounded).mass;
        assert!((v - want).abs() < 1e-7 * want, "{v} against {want}");
    }
}
