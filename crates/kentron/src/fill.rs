//! Filling surfaces: a face spanning a closed loop of edges, through given points within it.
//!
//! The surface is the plate of least bending energy over the loop's mean plane: its height
//! above the plane interpolates the loop (sampled densely along each edge) and the points,
//! a polyharmonic spline (for an energy of order `m`, the kernel `r^(2m-2) ln r` with
//! polynomials of degree `m - 1`; `m = 2` the thin plate). It is fitted by a bicubic
//! B-spline whose parameters are the plane's own coordinates, so that each edge's curve on
//! it is the edge projected onto the plane. The loop must project onto the plane as a simple
//! loop (the face a graph over it).

use crate::error::{Error, Result};
use crate::geometry::curve2::Curve2;
use crate::geometry::fit;
use crate::geometry::surface::{BSplineSurface, KnotVector, Surface};
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Point, Point2, Vector};
use crate::topo::{LoopRole, Model, Ref, TypedId, WireId};

/// How a filling surface is made.
#[derive(Debug, Clone)]
pub struct FillingOptions {
    /// The order of the bending energy minimized (2: the thin plate).
    pub order: usize,
    /// Points within the loop the surface passes through.
    pub points: Vec<Point>,
    /// How many points along each edge the surface passes through (at least 32, fewer where
    /// the loop has many edges): between them it may stray from the edge, the face's tolerance
    /// covering that.
    pub points_per_edge: usize,
}

impl Default for FillingOptions {
    fn default() -> Self {
        FillingOptions { order: 3, points: Vec::new(), points_per_edge: LEAST_PER_EDGE }
    }
}

/// Grid lines each way for the B-spline fitting the plate.
const GRID: usize = 41;
/// The fewest points along an edge the plate passes through: with these it keeps to edges as
/// it does with many more (evenly spread, half as many let it stray near the corners).
const LEAST_PER_EDGE: usize = 32;
/// The most points along the loop the plate passes through.
const BUDGET: usize = 480;

/// A face spanning the closed loop of `edges` (in any order and direction), passing through
/// `options.points`.
pub fn n_sided(model: &mut Model, edges: &[Ref], options: &FillingOptions) -> Result<Ref> {
    // (An edge shorter than the gap ends may meet over can be lost in joining them: where the
    // loop fails with such edges, it is tried without them.)
    let given = given_edges(model, edges)?;
    filled(model, &given, options).or_else(|error| {
        let kept: Vec<Ref> = given.iter().copied().filter(|&e| !within(model, e, GAP)).collect();
        if kept.is_empty() || kept.len() == given.len() { Err(error) } else { filled(model, &kept, options).map_err(|_| error) }
    })
}

/// How far apart the ends of a loop's edges may be and still meet.
const GAP: f64 = 1e-5;

/// Whether all of `edge` is within `reach` of its start.
fn within(model: &Model, edge: Ref, reach: f64) -> bool {
    let Ok(Some((curve, (first, last)))) = model.placed_curve(&Ref { reversed: false, ..edge }) else { return false };
    let start = curve.point(first);
    (1..=4).all(|k| curve.point(first + (last - first) * k as f64 / 4.0).distance(start) <= reach)
}

/// [`n_sided`] on exactly these `edges`.
fn filled(model: &mut Model, edges: &[Ref], options: &FillingOptions) -> Result<Ref> {
    let loop_edges = ordered(model, edges)?;
    let wire = crate::make::wire_within(model, &loop_edges, GAP)?;
    let wire_id = WireId::from_any(wire.id).ok_or_else(|| Error::InvalidInput("not a wire".into()))?;
    if !model.wire_is_closed(wire_id)? {
        return Err(Error::InvalidInput("the edges of a filling do not close a loop".into()));
    }
    // The loop's edges in order, each with its curve and the way the loop runs along it.
    let sides = model.wire(wire_id)?.edges().to_vec();
    let mut runs = Vec::with_capacity(sides.len());
    for d in sides {
        let (edge, o) = (d.id, d.reversed ^ wire.reversed);
        let (curve, (first, last)) = model.placed_curve(&Ref::to(edge))?.ok_or_else(|| Error::InvalidInput("a degenerate edge in a filling's loop".into()))?;
        runs.push((edge, o, curve, first, last));
    }
    face_on_loop(model, &runs, options)
}

/// A filling face bounded by `runs` (edges, each with the way the loop runs along it, its
/// curve and range; `true` where the loop runs against the edge), in order around a closed loop, through `options.points`: on the edges
/// themselves (as a solid's cap shares its edges with the faces beside it), running the way
/// given (the face reversed where its surface faces the other way).
pub(crate) fn face_on_loop(model: &mut Model, runs: &[(crate::topo::EdgeId, bool, crate::geometry::curve::Curve, f64, f64)], options: &FillingOptions) -> Result<Ref> {
    let order = options.order.clamp(2, 4);
    // The loop as a polygon, and the plane to see it from ([`crate::pieces::set38::facing`]).
    const ALONG: usize = 32;
    let mut polygon = Vec::new();
    for (_, o, curve, first, last) in runs {
        let (from, to) = if *o { (last, first) } else { (first, last) };
        polygon.extend((0..ALONG).map(|k| curve.point(from + (to - from) * k as f64 / ALONG as f64)));
    }
    let center = Point::ORIGIN + polygon.iter().fold(Vector::new(0.0, 0.0, 0.0), |s, p| s + (*p - Point::ORIGIN)) * (1.0 / polygon.len() as f64);
    let listed = |points: &[Point]| -> Vec<[f64; 3]> { points.iter().map(|p| [p.x, p.y, p.z]).collect() };
    let axes = crate::pieces::set38::facing(&listed(&polygon), &listed(&options.points)).ok_or_else(|| Error::InvalidInput("a filling's loop encloses no area, or crosses itself from wherever it is seen".into()))?;
    let [e1, e2, normal] = axes.map(|a| Vector::new(a[0], a[1], a[2]));
    let flat = |p: Point| Point2::new((p - center).dot(e1), (p - center).dot(e2));
    let height = |p: Point| (p - center).dot(normal);
    // The constraints: points along the edges and the points given.
    let size = polygon.iter().map(|p| p.distance(center)).fold(0.0, f64::max);
    let lengths: Vec<f64> = polygon.chunks(ALONG).map(|c| c.windows(2).map(|w| w[0].distance(w[1])).sum()).collect();
    let samples = crate::pieces::set38::rim_samples(&lengths, options.points_per_edge.max(LEAST_PER_EDGE), BUDGET);
    let along: Vec<Point> = runs.iter().zip(&samples).flat_map(|((_, _, curve, first, last), ss)| ss.iter().map(move |s| curve.point(first + (last - first) * s))).collect();
    let mut sites: Vec<(Point2, f64)> = Vec::new();
    for p in along.iter().chain(&options.points) {
        let (q, h) = (flat(*p), height(*p));
        if !sites.iter().any(|(s, _)| (s.x - q.x).hypot(s.y - q.y) <= 1e-9 * size) {
            sites.push((q, h));
        }
    }
    let plate = Plate::through(&sites, order, size)?;
    let at = |q: Point2| center + e1 * q.x + e2 * q.y + normal * plate.at(q);
    // The surface fitted as a bicubic B-spline over the loop's box in the plane (a little
    // larger), its parameters the plane's coordinates.
    let (mut lo, mut hi) = (Point2::new(f64::INFINITY, f64::INFINITY), Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
    for (s, _) in &sites {
        lo = Point2::new(lo.x.min(s.x), lo.y.min(s.y));
        hi = Point2::new(hi.x.max(s.x), hi.y.max(s.y));
    }
    let margin = 0.02 * (hi.x - lo.x).max(hi.y - lo.y);
    let (lo, hi) = (Point2::new(lo.x - margin, lo.y - margin), Point2::new(hi.x + margin, hi.y + margin));
    let fitted = |grid: usize| -> Result<Surface> {
        let us: Vec<f64> = (0..grid).map(|i| lo.x + (hi.x - lo.x) * i as f64 / (grid - 1) as f64).collect();
        let vs: Vec<f64> = (0..grid).map(|j| lo.y + (hi.y - lo.y) * j as f64 / (grid - 1) as f64).collect();
        // Points interpolated along u on each grid line, then the poles along v.
        let rows: Vec<crate::geometry::curve::BSplineCurve> = vs
            .iter()
            .map(|&v| fit::interpolate_with_parameters(&us.iter().map(|&u| at(Point2::new(u, v))).collect::<Vec<_>>(), &us))
            .collect::<Result<_>>()?;
        let nu = rows[0].poles().len();
        let columns: Vec<crate::geometry::curve::BSplineCurve> = (0..nu)
            .map(|i| fit::interpolate_with_parameters(&rows.iter().map(|r| r.poles()[i]).collect::<Vec<_>>(), &vs))
            .collect::<Result<_>>()?;
        let poles: Vec<Vec<Point>> = columns.iter().map(|c| c.poles().to_vec()).collect();
        let knots = |c: &crate::geometry::curve::BSplineCurve| KnotVector::new(c.knots().to_vec(), c.multiplicities().to_vec(), c.degree());
        Ok(Surface::BSpline(BSplineSurface::try_new(poles, knots(&rows[0]), knots(&columns[0]))?))
    };
    // (A finer grid where the coarse one strays from the plate at its sites by more than
    // 5e-4 of the loop's size: a plate turning sharply between them, as a star's through
    // points dipping between its tips (1.6e-3 on the coarse grid). Lattice cells' plates fit
    // within about 1.2e-4 and are left as they are.)
    let strays = |surface: &Surface| sites.iter().map(|(q, h)| surface.point(q.x, q.y).distance(center + e1 * q.x + e2 * q.y + normal * *h)).fold(0.0, f64::max);
    let mut grid = GRID;
    let mut surface = fitted(grid)?;
    while grid < 4 * GRID && strays(&surface) > 5e-4 * size {
        grid = 2 * grid - 1;
        surface = fitted(grid)?;
    }
    // The face: each edge's curve on the surface its projection onto the plane; the loop
    // counter-clockwise about the normal (else reversed), and its edges' tolerances raised to
    // how far they stray from the surface.
    let area: f64 = (0..polygon.len()).map(|i| {
        let (a, b) = (flat(polygon[i]), flat(polygon[(i + 1) % polygon.len()]));
        a.x * b.y - b.x * a.y
    }).sum();
    let mut uses = Vec::with_capacity(runs.len());
    let mut worst: f64 = 0.0;
    for (edge, o, curve, first, last) in runs {
        let k = 96;
        let ts: Vec<f64> = (0..=k).map(|i| first + (last - first) * i as f64 / k as f64).collect();
        let on_plane: Vec<Point2> = ts.iter().map(|&t| flat(curve.point(t))).collect();
        for (t, q) in ts.iter().zip(&on_plane) {
            worst = worst.max(surface.point(q.x, q.y).distance(curve.point(*t)));
        }
        let pcurve = Curve2::BSpline(fit::interpolate_with_parameters(&on_plane, &ts)?);
        uses.push((*edge, *o, pcurve, *first, *last));
    }
    let flipped = area < 0.0;
    if flipped {
        uses.reverse();
        for u in &mut uses {
            u.1 = !u.1;
        }
    }
    let tolerance = (1.5 * worst).max(crate::tolerance::LINEAR);
    let mut coedges = Vec::with_capacity(uses.len());
    for (edge, o, pcurve, first, last) in uses {
        if model.edge(edge)?.tolerance() < tolerance {
            model.set_edge_tolerance(edge, tolerance)?;
        }
        let c = model.add_edge_use(edge, o, Some(pcurve))?;
        if model.edge(edge)?.range() != (first, last) {
            model.set_edge_use_curve2_range(c, Some((first, last)))?;
        }
        coedges.push(c);
    }
    let outer = model.add_loop(&coedges, LoopRole::Outer)?;
    let face = Ref::to(model.add_face(surface, tolerance, false, &[outer])?);
    for v in model.distinct::<crate::topo::VertexId>(&face)? {
        if model.vertex(v)?.tolerance() < tolerance {
            model.set_vertex_tolerance(v, tolerance)?;
        }
    }
    Ok(if flipped { face.flipped() } else { face })
}

/// The bilinearly blended Coons patch of the four `edges` (or the edges of a wire) closing a
/// loop, in any order and direction: a face on its surface, bounded by copies of the edges.
///
/// The surface over the unit square is the blend of the first edge and the one opposite it plus
/// that of the other two, less the bilinear blend of the corners (see [`coons_surface`]).
pub fn coons(model: &mut Model, edges: &[Ref]) -> Result<Ref> {
    let given: Vec<Ref> = given_edges(model, edges)?;
    let [a, b, c, d] = given[..] else {
        return Err(Error::InvalidInput(format!("a Coons patch has four edges, not {}", given.len())));
    };
    let mut curves = Vec::with_capacity(4);
    for edge in [a, b, c, d] {
        let forward = Ref { reversed: false, ..edge };
        let (curve, (first, last)) = model.placed_curve(&forward)?.ok_or_else(|| Error::InvalidInput("a degenerate edge in a Coons patch's loop".into()))?;
        let trimmed = crate::geometry::curve::Curve::Trimmed(crate::geometry::curve::TrimmedCurve::new(curve, first, last));
        let spline = crate::geometry::convert::curve_to_bspline(&trimmed).ok_or_else(|| Error::InvalidInput("an edge of a Coons patch has no B-spline form".into()))?;
        curves.push(spline.clamped());
    }
    let surface = coons_surface(&curves)?;
    let loop_edges = ordered(model, &given)?;
    let wire = crate::make::wire_within(model, &loop_edges, GAP)?;
    crate::make::face_bounded_on(model, Surface::BSpline(surface), &[wire])
}

/// The B-spline surface of the bilinearly blended Coons patch of four B-spline `curves`
/// closing a loop (in any order and direction).
///
/// Over the unit square: the first curve at v = 0, u running along it; the others are its
/// neighbours and its opposite by their ends, of several ways to join them the one with
/// opposite sides closest together. With rational curves the patch is rational, with these sides.
///
/// `Error::InvalidInput` unless there are four curves joining end to end (within
/// `tolerance::LINEAR`); `Error::Failed` where they give no surface.
pub fn coons_surface(curves: &[crate::geometry::curve::BSplineCurve]) -> Result<BSplineSurface> {
    use crate::pieces::set38::{coons, CoonsError, Spline};
    let pieces: Vec<Spline> = curves
        .iter()
        .map(|c| Spline {
            degree: c.degree(),
            knots: c.knots().to_vec(),
            multiplicities: c.multiplicities().to_vec(),
            poles: c.poles().iter().map(|p| [p.x, p.y, p.z]).collect(),
            weights: c.weights().map(|w| w.to_vec()),
        })
        .collect();
    let [a, b, c, d] = &pieces[..] else {
        return Err(Error::InvalidInput("a Coons patch needs four curves".into()));
    };
    let net = coons([a, b, c, d]).map_err(|e| match e {
        CoonsError::NotALoop => Error::InvalidInput("a Coons patch needs four curves joining end to end".into()),
        CoonsError::NoSurface => Error::Failed("the curves of a Coons patch give no surface".into()),
    })?;
    let poles: Vec<Vec<Point>> = net.poles.iter().map(|row| row.iter().map(|p| Point::new(p[0], p[1], p[2])).collect()).collect();
    let surface = BSplineSurface::try_new(poles, KnotVector::new(net.u_knots, net.u_multiplicities, net.u_degree), KnotVector::new(net.v_knots, net.v_multiplicities, net.v_degree))?;
    Ok(match net.weights {
        Some(w) if w.iter().flatten().any(|&x| !(x > 0.0)) => return Err(Error::Failed("a Coons patch's blended weights are not all positive".into())),
        Some(w) => surface.with_weights(w),
        None => surface,
    })
}

/// `edges`, a wire given standing for its edges in its order (each oriented and placed as the
/// wire runs it).
fn given_edges(model: &Model, edges: &[Ref]) -> Result<Vec<Ref>> {
    let mut out = Vec::with_capacity(edges.len());
    for &e in edges {
        match WireId::from_any(e.id) {
            Some(w) => {
                let mut sides: Vec<Ref> = model.wire(w)?.edges().iter().map(|d| Ref { reversed: d.reversed ^ e.reversed, placement: e.placement, ..Ref::to(d.id) }).collect();
                if e.reversed {
                    sides.reverse();
                }
                out.extend(sides);
            }
            None => out.push(e),
        }
    }
    Ok(out)
}

/// Copies of `edges` (each placed where it is: the face's own, joined at their ends without
/// changing the edges given, which other faces may share) in order end to end, by their end
/// points.
fn ordered(model: &mut Model, edges: &[Ref]) -> Result<Vec<Ref>> {
    let mut placed = Vec::with_capacity(edges.len());
    for x in given_edges(model, edges)? {
        placed.push(crate::modify::copy(model, x, false)?);
    }
    let ends = |model: &Model, e: Ref| {
        let (a, b) = model.placed_ends(&e).expect("an edge");
        (model.placed_point(&a).expect("a vertex"), model.placed_point(&b).expect("a vertex"))
    };
    let size = placed.iter().map(|&e| { let (a, b) = ends(model, e); a.distance(b) }).fold(0.0, f64::max);
    // (Ends a little apart, as edges of sections crossing a seam may leave them, still meet.)
    let near = (1e-6 * size).max(1e-5);
    // The nearest end to `tip` of those that meet it: its edge, and whether that starts there.
    let next = |model: &Model, placed: &[Ref], tip: Point| {
        let gaps = placed.iter().enumerate().flat_map(|(i, &e)| { let (a, b) = ends(model, e); [(a.distance(tip), i, true), (b.distance(tip), i, false)] });
        gaps.filter(|g| g.0 <= near).min_by(|x, y| x.0.total_cmp(&y.0))
    };
    let mut out = vec![placed.remove(0)];
    let (first, mut tip) = ends(model, out[0]);
    while !placed.is_empty() {
        let Some((_, i, starts)) = next(model, &placed, tip) else {
            // (The first edge the other way round, its start the loop's tip.)
            if out.len() == 1 && next(model, &placed, first).is_some() {
                tip = first;
                continue;
            }
            return Err(Error::InvalidInput("the edges of a filling do not join end to end".into()));
        };
        let e = placed.remove(i);
        let (a, b) = ends(model, e);
        tip = if starts { b } else { a };
        out.push(e);
    }
    Ok(out)
}

/// A polyharmonic spline over the plane: heights interpolating the sites, of least energy
/// of its order.
struct Plate {
    sites: Vec<Point2>,
    weights: Vec<f64>,
    /// The polynomial's coefficients, over monomials `x^a y^b` with `a + b < order`.
    polynomial: Vec<f64>,
    order: usize,
    /// Uniform (isotropic) coordinate scale factor for numerical conditioning.
    scale: f64,
}

impl Plate {
    fn through(sites: &[(Point2, f64)], order: usize, size: f64) -> Result<Plate> {
        let scale = 1.0 / size.max(1e-300);
        let at: Vec<Point2> = sites.iter().map(|(p, _)| Point2::new(p.x * scale, p.y * scale)).collect();
        let n = at.len();
        let monomials = Self::monomials(order);
        let m = monomials.len();
        if n < m + 1 {
            return Err(Error::InvalidInput("too few constraints for a filling".into()));
        }
        // [K P; Pᵀ 0] [w; c] = [h; 0]
        let size = n + m;
        let mut a = vec![vec![0.0; size]; size];
        let mut b = vec![0.0; size];
        for i in 0..n {
            for j in 0..n {
                a[i][j] = Self::kernel(at[i], at[j], order);
            }
            for (k, &(px, py)) in monomials.iter().enumerate() {
                let v = at[i].x.powi(px as i32) * at[i].y.powi(py as i32);
                a[i][n + k] = v;
                a[n + k][i] = v;
            }
            b[i] = sites[i].1;
        }
        let x = solve(a, b).ok_or_else(|| Error::Failed("a filling's plate could not be solved (constraints all on a curve of low degree?)".into()))?;
        Ok(Plate { sites: at, weights: x[..n].to_vec(), polynomial: x[n..].to_vec(), order, scale })
    }

    fn monomials(order: usize) -> Vec<(usize, usize)> {
        (0..order).flat_map(|d| (0..=d).map(move |b| (d - b, b))).collect()
    }

    fn kernel(p: Point2, q: Point2, order: usize) -> f64 {
        let r2 = (p.x - q.x).powi(2) + (p.y - q.y).powi(2);
        if r2 <= 0.0 {
            return 0.0;
        }
        // r^(2m-2) ln r = r2^(m-1) ln(r2) / 2
        r2.powi(order as i32 - 1) * 0.5 * r2.ln()
    }

    fn at(&self, p: Point2) -> f64 {
        let p = Point2::new(p.x * self.scale, p.y * self.scale);
        let mut h: f64 = self.sites.iter().zip(&self.weights).map(|(s, w)| w * Self::kernel(p, *s, self.order)).sum();
        for (k, &(px, py)) in Self::monomials(self.order).iter().enumerate() {
            h += self.polynomial[k] * p.x.powi(px as i32) * p.y.powi(py as i32);
        }
        h
    }
}

/// The solution of the dense system `a x = b` (LU with partial pivoting), if not singular.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    let largest = a.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))?;
        if a[p][k].abs() <= 1e-300 * largest.max(1.0) || !a[p][k].is_finite() {
            return None;
        }
        a.swap(k, p);
        b.swap(k, p);
        for i in k + 1..n {
            let f = a[i][k] / a[k][k];
            if f != 0.0 {
                for j in k..n {
                    a[i][j] -= f * a[k][j];
                }
                b[i] -= f * b[k];
            }
        }
    }
    let mut x = vec![0.0; n];
    for k in (0..n).rev() {
        let s: f64 = (k + 1..n).map(|j| a[k][j] * x[j]).sum();
        x[k] = (b[k] - s) / a[k][k];
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topo::Kind;

    fn square(model: &mut Model, lift: f64) -> Vec<Ref> {
        let corners = [Point::new(0.0, 0.0, 0.0), Point::new(10.0, 0.0, lift), Point::new(10.0, 10.0, 0.0), Point::new(0.0, 10.0, lift)];
        // (Given out of order, one the other way round.)
        [(0, 1), (2, 3), (2, 1), (3, 0)].iter().map(|&(i, j)| crate::make::edge_between(model, corners[i], corners[j]).unwrap()).collect()
    }

    /// A 20 x 10 rectangle's filling through a point 3 above its middle: an isotropic
    /// polyharmonic plate passes through the interior point, stays symmetric in both x and y,
    /// and has area strictly greater than the flat 200 rectangle.
    #[test]
    fn a_long_loop_fills_by_an_isotropic_plate() {
        let mut model = Model::new();
        let corners = [Point::new(0.0, 0.0, 0.0), Point::new(20.0, 0.0, 0.0), Point::new(20.0, 10.0, 0.0), Point::new(0.0, 10.0, 0.0)];
        let edges: Vec<Ref> = (0..4).map(|i| crate::make::edge_between(&mut model, corners[i], corners[(i + 1) % 4]).unwrap()).collect();
        let options = FillingOptions { points: vec![Point::new(10.0, 5.0, 3.0)], ..Default::default() };
        let face = n_sided(&mut model, &edges, &options).unwrap();
        let surface = model.placed_surface(&face).unwrap();
        let (_, _, d) = crate::geometry::extrema::nearest_on_surface(Point::new(10.0, 5.0, 3.0), &surface, None);
        assert!(d < 2e-4, "interior point miss: {d}");
        let area = crate::properties::area(&model, face).mass;
        assert!(area > 205.0 && area < 250.0, "{area}");
    }

    /// A 10 x 10 square filled through the points of a 5 x 5 square 10 above it (as
    /// CadQuery's `fill` passes along a curve, sampled): the points spread across the square
    /// less than along its normal, so the plate's plane is the square's own (in the plane
    /// they spread least across, the square lay edge on, and the face came out inside out).
    #[test]
    fn a_loop_fills_through_points_far_above_it() {
        let mut model = Model::new();
        let edges = square(&mut model, 0.0);
        let corners = [(2.5, 2.5), (7.5, 2.5), (7.5, 7.5), (2.5, 7.5)];
        let points: Vec<Point> = (0..4).flat_map(|i| {
            let ((x0, y0), (x1, y1)) = (corners[i], corners[(i + 1) % 4]);
            (0..=16).map(move |k| Point::new(x0 + (x1 - x0) * k as f64 / 16.0, y0 + (y1 - y0) * k as f64 / 16.0, 10.0))
        }).collect();
        let face = n_sided(&mut model, &edges, &FillingOptions { points, ..Default::default() }).unwrap();
        assert!(crate::validity::check(&model, face).is_valid(), "{:?}", crate::validity::check(&model, face));
        let area = crate::properties::area(&model, face).mass;
        assert!(area > 100.0, "area {area}");
    }

    #[test]
    fn a_flat_loop_fills_with_its_plane() {
        let mut model = Model::new();
        let edges = square(&mut model, 0.0);
        let face = n_sided(&mut model, &edges, &FillingOptions::default()).unwrap();
        assert!(crate::validity::check(&model, face).is_valid());
        let area = crate::properties::area(&model, face).mass;
        assert!((area - 100.0).abs() < 1e-6, "{area}");
    }

    #[test]
    fn fillings_pass_through_their_points_and_edges() {
        let mut model = Model::new();
        let edges = square(&mut model, 2.0);
        let top = Point::new(5.0, 5.0, 4.0);
        let face = n_sided(&mut model, &edges, &FillingOptions { points: vec![top], ..Default::default() }).unwrap();
        assert!(crate::validity::check(&model, face).is_valid());
        let surface = model.placed_surface(&face).unwrap();
        let (u, v, d) = crate::geometry::extrema::nearest_on_surface(top, &surface, None);
        assert!(d < 1e-4, "{d} at {u} {v}");
        // The edges lie on it, within the face's tolerance.
        assert!(model.tolerance_of(face.id).unwrap().unwrap() < 1e-4, "{:?}", model.tolerance_of(face.id));
    }

    #[test]
    fn loops_with_tiny_edges_fill() {
        // A square with a corner cut by one edge as short as a gap or longer, or by two.
        let cut = |size: f64, c: f64| vec![(0.0, 0.0), (size - c, 0.0), (size, c), (size, size), (0.0, size)];
        let mut loops: Vec<(f64, Vec<(f64, f64)>)> = [(10.0, 4e-6), (100.0, 5e-5), (1000.0, 5e-5), (1000.0, 5e-4)].map(|(size, c)| (size, cut(size, c))).to_vec();
        loops.push((10.0, vec![(0.0, 0.0), (10.0 - 6e-6, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]));
        loops.push((10.0, vec![(0.0, 0.0), (10.0 - 8e-6, 0.0), (10.0, 0.0), (10.0, 8e-6), (10.0, 10.0), (0.0, 10.0)]));
        for (size, corners) in loops {
            let n = corners.len();
            for step in [1, n - 1] {
                let mut model = Model::new();
                let at = |i: usize| Point::new(corners[i % n].0, corners[i % n].1, 0.0);
                let edges: Vec<Ref> = (0..n).map(|k| (k * step) % n).map(|i| crate::make::edge_between(&mut model, at(i), at(i + 1)).unwrap()).collect();
                let face = n_sided(&mut model, &edges, &FillingOptions::default()).unwrap_or_else(|e| panic!("{corners:?}: {e}"));
                let area = crate::properties::area(&model, face).mass;
                assert!((area / (size * size) - 1.0).abs() < 1e-5, "{corners:?}: {area}");
            }
        }
    }

    /// The Coons patch of four straight edges closing a skew quadrilateral, from (0, 0, 5) to
    /// (10, 0, 5), (10, 10, 15) and (0, 10, 5), given out of order and one the other way
    /// round: the hyperbolic paraboloid z = 5 + xy/10, its area over the square
    /// 100 (√3/3 + (2/3) ln(2 + √3) − π/18).
    #[test]
    fn coons_patch_of_four_lines_is_the_saddle() {
        let mut model = Model::new();
        let corners = [Point::new(0.0, 0.0, 5.0), Point::new(10.0, 0.0, 5.0), Point::new(10.0, 10.0, 15.0), Point::new(0.0, 10.0, 5.0)];
        let edges: Vec<Ref> = [(0, 1), (2, 3), (2, 1), (3, 0)].iter().map(|&(i, j)| crate::make::edge_between(&mut model, corners[i], corners[j]).unwrap()).collect();
        let face = coons(&mut model, &edges).unwrap();
        assert!(crate::validity::check(&model, face).is_valid(), "{:?}", crate::validity::check(&model, face));
        let surface = model.placed_surface(&face).unwrap();
        for (u, v) in [(0.25, 0.5), (0.7, 0.1), (0.5, 0.5)] {
            let p = surface.point(u * 10.0, v * 10.0);
            assert!((p.z - (5.0 + p.x * p.y / 10.0)).abs() < 1e-12, "{p:?}");
        }
        let exact = 100.0 * (3f64.sqrt() / 3.0 + (2.0 / 3.0) * (2.0 + 3f64.sqrt()).ln() - std::f64::consts::PI / 18.0);
        let area = crate::properties::area(&model, face).mass;
        assert!((area - exact).abs() < 1e-9 * exact, "{area} against {exact}");
    }

    /// The Coons patch of four parabolic arcs (quadratic Bézier curves) over the square from
    /// (0, 0) to (10, 10): the saddle of height 10 + 8u(1 − u)(1 − 2v) + 8v(1 − v)(1 − 2u) at
    /// (10u, 10v), and the block it caps down to z = 0 of volume 1000 (its rise and fall
    /// cancel).
    #[test]
    fn coons_patch_of_four_parabolas_caps_a_block() {
        use crate::geometry::curve::{BezierCurve, Curve};
        let mut model = Model::new();
        let p = Point::new;
        let arcs = [
            [p(0.0, 0.0, 10.0), p(5.0, 0.0, 14.0), p(10.0, 0.0, 10.0)],
            [p(10.0, 0.0, 10.0), p(10.0, 5.0, 6.0), p(10.0, 10.0, 10.0)],
            [p(10.0, 10.0, 10.0), p(5.0, 10.0, 6.0), p(0.0, 10.0, 10.0)],
            [p(0.0, 10.0, 10.0), p(0.0, 5.0, 14.0), p(0.0, 0.0, 10.0)],
        ];
        let edges: Vec<Ref> = arcs.iter().map(|a| crate::make::edge_from_curve(&mut model, Curve::Bezier(BezierCurve::new(a.to_vec()))).unwrap()).collect();
        let top = coons(&mut model, &edges).unwrap();
        let surface = model.placed_surface(&top).unwrap();
        for (u, v) in [(0.25, 0.5), (0.7, 0.1), (0.5, 0.5), (0.9, 0.3)] {
            let q = surface.point(u, v);
            let height = 10.0 + 8.0 * u * (1.0 - u) * (1.0 - 2.0 * v) + 8.0 * v * (1.0 - v) * (1.0 - 2.0 * u);
            assert!(q.distance(p(10.0 * u, 10.0 * v, height)) < 1e-12, "{q:?}");
        }
        // The four sides under the arcs and the floor, sewn with the patch.
        let mut faces = vec![top];
        for a in &arcs {
            let (start, end) = (a[0], a[2]);
            let (end_low, start_low) = (p(end.x, end.y, 0.0), p(start.x, start.y, 0.0));
            let arc = crate::make::edge_from_curve(&mut model, Curve::Bezier(BezierCurve::new(a.to_vec()))).unwrap();
            let rest: Vec<Ref> = [(end, end_low), (end_low, start_low), (start_low, start)].iter().map(|&(x, y)| crate::make::edge_between(&mut model, x, y).unwrap()).collect();
            let wire = crate::make::wire(&mut model, &[arc, rest[0], rest[1], rest[2]]).unwrap();
            faces.push(crate::make::planar_face(&mut model, wire).unwrap());
        }
        let floor: Vec<Ref> = (0..4).map(|i| {
            let c = [p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), p(10.0, 10.0, 0.0), p(0.0, 10.0, 0.0)];
            crate::make::edge_between(&mut model, c[i], c[(i + 1) % 4]).unwrap()
        }).collect();
        let wire = crate::make::wire(&mut model, &floor).unwrap();
        faces.push(crate::make::planar_face(&mut model, wire).unwrap());
        let sewn = crate::sew::sew(&mut model, &faces, &crate::sew::SewOptions { tolerance: 1e-6, ..Default::default() }).unwrap();
        let shells = model.occurrences(&sewn, Kind::Shell).unwrap();
        assert_eq!(shells.len(), 1);
        let shell = crate::topo::kernel::child_of::<crate::topo::ShellId>(&shells[0]).unwrap();
        let solid = Ref::to(model.add_solid(&[shell]).unwrap());
        let volume = crate::properties::volume(&model, solid).mass.abs();
        assert!((volume - 1000.0).abs() < 1e-9 * 1000.0, "{volume}");
    }

    #[test]
    fn coons_surfaces_of_mixed_curves_keep_their_boundaries() {
        use crate::geometry::curve::BSplineCurve;
        let p = Point::new;
        // A cubic with an inner knot on [0, 2] against a line on [0, 1]; a quadratic Bézier
        // against a line, given reversed and out of order.
        let bottom = BSplineCurve::new(vec![p(0.0, 0.0, 0.0), p(1.0, -0.5, 0.2), p(2.0, 0.3, 0.0), p(3.0, -0.2, 0.1), p(4.0, 0.0, 0.0)], vec![0.0, 0.7, 2.0], vec![4, 1, 4], 3);
        let right = BSplineCurve::new(vec![p(4.0, 0.0, 0.0), p(4.5, 1.5, 0.5), p(4.0, 3.0, 0.0)], vec![0.0, 1.0], vec![3, 3], 2);
        let top = BSplineCurve::new(vec![p(0.0, 3.0, 0.0), p(4.0, 3.0, 0.0)], vec![5.0, 6.0], vec![2, 2], 1);
        let left = BSplineCurve::new(vec![p(0.0, 3.0, 0.0), p(0.0, 0.0, 0.0)], vec![0.0, 3.0], vec![2, 2], 1);
        let surface = coons_surface(&[bottom.clone(), top.clone(), left.clone(), right.clone()]).unwrap();
        let (u0, u1, v0, v1) = surface.bounds();
        assert_eq!((u0, u1, v0, v1), (0.0, 1.0, 0.0, 1.0));
        for i in 0..=10 {
            let f = i as f64 / 10.0;
            let u = u0 + (u1 - u0) * f;
            assert!(surface.point(u, v0).distance(bottom.point(2.0 * f)) < 1e-12);
            assert!(surface.point(u, v1).distance(p(4.0 * f, 3.0, 0.0)) < 1e-12);
            let v = v0 + (v1 - v0) * f;
            assert!(surface.point(u1, v).distance(right.point(right.first_parameter() + f)) < 1e-12);
            assert!(surface.point(u0, v).distance(p(0.0, 3.0 * f, 0.0)) < 1e-12);
        }
        // Not four curves, or not joining.
        assert!(matches!(coons_surface(&[bottom.clone(), top.clone(), left.clone()]), Err(Error::InvalidInput(_))));
        let apart = BSplineCurve::new(vec![p(0.0, 3.0, 1.0), p(4.0, 3.0, 1.0)], vec![0.0, 1.0], vec![2, 2], 1);
        assert!(matches!(coons_surface(&[bottom, right, apart, left]), Err(Error::InvalidInput(_))));
    }
}
