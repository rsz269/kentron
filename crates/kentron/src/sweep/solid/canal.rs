//! A torus under a general rigid motion: the points within its tube's radius of the surface its
//! core circle sweeps.
//!
//! A torus is the union of the balls of its tube's radius `r` about the points of its core
//! circle; so the solid it sweeps is the union of the balls about the points of the surface
//! `Γ(t, u) = M(t)·c(u)` that the core circle `c` sweeps: the points within `r` of `Γ`. Where
//! the motion grazes the torus, at each instant, is where the normal of `Γ` points: the tube's
//! point `Γ ± r·N` (the velocity of the core's point and the circle's tangent both square to
//! `N`), two curves that move over the torus as the motion changes. Their sweeps are the two
//! offsets of `Γ`, the envelope, and with the half of the tube behind the motion at its start
//! and the half ahead at its end they close a shell, the "product".
//!
//! The four bands, all round the core circle (`u`), are B-spline surfaces through their exact
//! points on a grid of `u` and `t`, of degree five, the halves of the tube at the ends exact
//! circles across (rational): the offsets `Γ ± r·N`, and `Γ + r·(−cos θ·τ + sin θ·N)` at the
//! start, `Γ + r·(cos θ·τ + sin θ·N)` at the end (`τ` the unit part of the core's velocity
//! square to the circle), `θ` from `−π/2` to `π/2` and back. The grid's `u` is closer where
//! `N` turns faster round the circle, and the grid is refined until the surfaces lie within a
//! billionth of the size of their exact points between it. Each band is cut into patches,
//! faces sharing their edges along the grid's lines.
//!
//! The product runs into itself: where `Γ` curves more tightly than `r` the offsets fold into
//! swallowtails, where parts of `Γ` far apart on it come within `2r` the offsets cross, and the
//! half tubes cross the offsets. The swept solid's boundary is the product's points no nearer
//! `Γ` than `r`, so the product's faces are divided along the curves where it runs through
//! itself and the pieces kept whose inner point is no nearer `Γ` than `r` (the rest lies
//! inside). Those curves are found from pairs of points of a grid on the product that are near
//! in space but apart on it, put onto a curve by Newton's steps and traced both ways from there
//! (a predictor and corrector on the exact product, the steps' lengths kept in space across
//! the junctions of its pieces, where they meet tangent at different speeds), each to where it
//! closes (on itself, or with its two sheets swapped) or to where its two points meet, a
//! swallowtail's point, approached in steps shorter than what is left. A curve's two sides
//! there are one curve in space: the face holding the point is cut from it along its
//! parameters' line leaving the curve's inside, so that the faces either side are sewn along
//! it (where the point is on a side of its face, that side stands for the cut). Each run of a
//! curve over a face is fitted through points put between its traced ones until the fit lies
//! within a billionth of the size of them, and the pieces kept are sewn within a millionth of
//! it (near a swallowtail's point the sheets are nearly tangent, and a curve's points there are
//! found only to about the gap over the sine of the sheets' angle).
//!
//! Taken where `Γ` is regular (the core's velocity never along the circle, where the motion
//! grazes the tube all round: the core's sweep folds there, as under a ring carried upright
//! along a level curve, or has a cross cap): elsewhere `None`, left to the caller's refusal. An
//! error where a curve is not followed to its end, a face not divided along one, or the pieces
//! kept do not close into shells, one round the solid and any others round voids within it (a
//! motion coming back near where it started may leave one).

use std::f64::consts::{FRAC_1_SQRT_2, TAU};

use crate::error::{Error, Result};
use crate::geometry::curve2::{Curve2, Line2};
use crate::geometry::fit;
use crate::geometry::surface::{BSplineSurface, KnotVector, Surface};
use crate::geometry::ParametricSurface;
use crate::math::{Direction2, Point, Point2, Transform, Transformable, Vector};
use crate::tolerance;
use crate::topology::{EdgeId, Model, NodeKind, Orientation, Shape, VertexId};

/// The torus a solid is: its centre, axis, the core circle's radius and the tube's.
#[derive(Debug, Clone, Copy)]
pub(super) struct Ring {
    centre: Point,
    x: Vector,
    y: Vector,
    big: f64,
    r: f64,
}

impl Ring {
    fn core(&self, u: f64) -> Point {
        self.centre + (self.x * u.cos() + self.y * u.sin()) * self.big
    }

    fn core_tangent(&self, u: f64) -> Vector {
        (self.y * u.cos() - self.x * u.sin()) * self.big
    }
}

/// The torus `solid` is (all its faces on one torus, holding its whole volume).
pub(super) fn recognised(model: &Model, solid: Shape) -> Option<Ring> {
    use crate::geometry::surface::Torus;
    let mut found: Option<Torus> = None;
    for face in model.unique_subshapes(solid, NodeKind::Face) {
        let Some(Surface::Torus(t)) = model.surface(face) else { return None };
        let t = t.transformed(&face.placement);
        match &found {
            None => found = Some(t),
            Some(f) => {
                let (a, b) = (f.frame(), t.frame());
                let same = a.origin().distance(b.origin()) <= 1e-12 * f.major_radius()
                    && Vector::from(a.z()).cross(Vector::from(b.z())).length() <= 1e-12
                    && (f.major_radius() - t.major_radius()).abs() <= 1e-12 * f.major_radius()
                    && (f.minor_radius() - t.minor_radius()).abs() <= 1e-12 * f.major_radius();
                if !same {
                    return None;
                }
            }
        }
    }
    let t = found?;
    let (big, r) = (t.major_radius(), t.minor_radius());
    if !(r > 0.0 && big > r) {
        return None;
    }
    let volume = crate::properties::volume(model, solid).mass;
    let whole = TAU * std::f64::consts::PI * big * r * r;
    if !((volume - whole).abs() <= 1e-6 * whole) {
        return None;
    }
    let frame = t.frame();
    Some(Ring { centre: frame.origin(), x: Vector::from(frame.x()), y: Vector::from(frame.y()), big, r })
}

/// The places of the motion at a row of instants, and their rates (per unit of `t`), from
/// differences of the places of fourth order (one-sided at the ends of `[0, 1]`).
struct Places {
    at: Transform,
    /// The places the differences take, with their weights (over the step).
    stencil: Vec<(Transform, f64)>,
    step: f64,
}

impl Places {
    fn new(place: &(dyn Fn(f64) -> Transform + Send + Sync), t: f64) -> Places {
        let h = 1e-3;
        let (offsets, weights): ([f64; 5], [f64; 5]) = if t - 2.0 * h < 0.0 {
            ([0.0, 1.0, 2.0, 3.0, 4.0], [-25.0, 48.0, -36.0, 16.0, -3.0])
        } else if t + 2.0 * h > 1.0 {
            ([0.0, -1.0, -2.0, -3.0, -4.0], [25.0, -48.0, 36.0, -16.0, 3.0])
        } else {
            ([-2.0, -1.0, 0.0, 1.0, 2.0], [1.0, -8.0, 0.0, 8.0, -1.0])
        };
        let stencil = offsets.iter().zip(weights).filter(|(_, w)| *w != 0.0).map(|(&o, w)| (place(t + o * h), w / 12.0)).collect();
        Places { at: place(t), stencil, step: h }
    }

    /// Where the place puts `p`, and its velocity there.
    fn moved(&self, p: Point) -> (Point, Vector) {
        let mut v = Vector::new(0.0, 0.0, 0.0);
        for (m, w) in &self.stencil {
            v = v + (p.transformed(m) - Point::ORIGIN) * *w;
        }
        (p.transformed(&self.at), v * (1.0 / self.step))
    }
}

/// The frame of the swept core surface at a point: the point, `N`, `τ`.
#[derive(Clone, Copy)]
struct Local {
    point: Point,
    normal: Vector,
    across: Vector,
    /// How far from singular: the sine of the angle between the core's velocity and tangent.
    sine: f64,
}

fn local(ring: &Ring, places: &Places, u: f64) -> Local {
    let (point, velocity) = places.moved(ring.core(u));
    let tangent = ring.core_tangent(u).transformed(&places.at);
    let n = tangent.cross(velocity);
    let sine = n.length() / (tangent.length() * velocity.length()).max(1e-300);
    let normal = n * (1.0 / n.length().max(1e-300));
    let e = tangent * (1.0 / tangent.length());
    let a = velocity - e * velocity.dot(e);
    let across = a * (1.0 / a.length().max(1e-300));
    Local { point, normal, across, sine }
}

/// The swept solid of the torus under `place`, `t` from 0 to 1; `None` where it is not taken
/// (see the module's notes).
pub(super) fn sweep(model: &mut Model, ring: Ring, place: &(dyn Fn(f64) -> Transform + Send + Sync)) -> Option<Result<Shape>> {
    // The grid: first as fine as the motion's travel against the tube, then refined.
    let probe: Vec<Places> = (0..=64).map(|j| Places::new(place, j as f64 / 64.0)).collect();
    let mut travel = 0.0f64;
    let mut low = Point::new(f64::MAX, f64::MAX, f64::MAX);
    let mut high = Point::new(f64::MIN, f64::MIN, f64::MIN);
    for (j, p) in probe.iter().enumerate() {
        for i in 0..16 {
            let l = local(&ring, p, TAU * i as f64 / 16.0);
            if !(l.sine > 1e-3) {
                return None;
            }
            low = Point::new(low.x.min(l.point.x), low.y.min(l.point.y), low.z.min(l.point.z));
            high = Point::new(high.x.max(l.point.x), high.y.max(l.point.y), high.z.max(l.point.z));
            if j > 0 {
                let before = local(&ring, &probe[j - 1], TAU * i as f64 / 16.0);
                travel = travel.max(l.normal.cross(before.normal).length().asin().abs() * 64.0);
            }
        }
    }
    // (A point where the core's velocity runs along the circle between the probe's points:
    // `Γ` has a cross cap there, which no refinement of the grid fits.)
    if has_cross_cap(&ring, place) {
        return None;
    }
    let size = (high - low).length() + 2.0 * ring.r;
    let tolerance = 1e-9 * size;
    // (The grid's u closer where the swept core surface's normal turns faster round the
    // circle: its points spread evenly in the length of the circle plus that turning.)
    let warp = {
        let n = 512;
        let mut density = vec![1.0f64; n];
        for p in &probe {
            let row: Vec<Local> = (0..=n).map(|i| local(&ring, p, TAU * i as f64 / n as f64)).collect();
            for i in 0..n {
                let turning = row[i + 1].normal.cross(row[i].normal).length().asin() * n as f64 / TAU;
                density[i] = density[i].max(1.0 + turning);
            }
        }
        Warp::new(&density)
    };
    let mut nu = 64usize;
    let mut nt = ((travel / 0.1).ceil() as usize).clamp(16, 1024).next_multiple_of(8);
    loop {
        match bands(&ring, place, &warp, nu, nt, tolerance) {
            Fit::Done(bands) => {
                let mut along = 0.0f64;
                for j in 0..256 {
                    let (a, b) = (place(j as f64 / 256.0), place((j + 1) as f64 / 256.0));
                    for i in 0..16 {
                        let c = ring.core(TAU * i as f64 / 16.0);
                        along = along.max(c.transformed(&a).distance(c.transformed(&b)) * 256.0);
                    }
                }
                return Some(build(model, &bands, size, &Exact::new(ring, place, along)));
            }
            Fit::Singular => return None,
            Fit::Finer { u, t } => {
                if u {
                    nu *= 2;
                }
                if t {
                    nt *= 2;
                }
                if nu > 1024 || nt > 8192 {
                    return None;
                }
            }
        }
    }
}

/// Whether `Γ` is singular at an isolated point, a cross cap: where the core's velocity, seen
/// from the torus, runs along the core circle. Seen from the torus, the velocity's part square
/// to the circle at `u`, in the plane of the circle's radius and the torus's axis there, is a
/// field `F(u, t)` of plane vectors over the cylinder of `u` round the circle and `t` along the
/// motion; `Γ` is singular exactly where `F` vanishes. A zero is found by the turning number
/// of `F` round a cell of a grid on the cylinder: not zero, `F` vanishes inside the cell (a
/// continuous field turning round a loop vanishes within it). The turning is followed along
/// the cell's sides, each halved until `F` turns less than a right angle over each piece; a
/// cell is not judged where that takes more than a few dozen halvings or `F` is found to
/// vanish on a side but for rounding. (Zeros of opposite turning in one cell cancel, and are
/// not found: as before, the fit of the grid is left to find them.)
pub(super) fn has_cross_cap(ring: &Ring, place: &(dyn Fn(f64) -> Transform + Send + Sync)) -> bool {
    let axis = ring.x.cross(ring.y);
    let field = |places: &Places, u: f64| -> [f64; 2] {
        let (_, velocity) = places.moved(ring.core(u));
        // (Seen from the torus: turned back by the place's rotation.)
        let local = velocity.transformed(&places.at.inverse());
        let radial = ring.x * u.cos() + ring.y * u.sin();
        [local.dot(radial), local.dot(axis)]
    };
    const N: usize = 64;
    let us: Vec<f64> = (0..=N).map(|i| TAU * i as f64 / N as f64).collect();
    let ts: Vec<f64> = (0..=N).map(|j| j as f64 / N as f64).collect();
    let rows: Vec<Vec<[f64; 2]>> = ts
        .iter()
        .map(|&t| {
            let places = Places::new(place, t);
            us.iter().map(|&u| field(&places, u)).collect()
        })
        .collect();
    let largest = rows.iter().flatten().map(|v| v[0].hypot(v[1])).fold(0.0, f64::max);
    if !(largest > 0.0) {
        return false;
    }
    let at = |u: f64, t: f64| field(&Places::new(place, t), u);
    let small = 1e-12 * largest;
    for j in 0..N {
        for i in 0..N {
            // The cell's corners counter-clockwise in (u, t), with F there.
            let corners = [((us[i], ts[j]), rows[j][i]), ((us[i + 1], ts[j]), rows[j][i + 1]), ((us[i + 1], ts[j + 1]), rows[j + 1][i + 1]), ((us[i], ts[j + 1]), rows[j + 1][i])];
            let mut total = Some(0.0);
            for k in 0..4 {
                let (a, b) = (corners[k], corners[(k + 1) % 4]);
                total = total.and_then(|sum| Some(sum + turned(&at, a, b, small, 40)?));
            }
            if total.is_some_and(|x: f64| x.abs() > std::f64::consts::PI) {
                return true;
            }
        }
    }
    false
}

/// A point of `(u, t)` with the field's value there.
type Sampled = ((f64, f64), [f64; 2]);

/// The angle the field `at` turns through from `a` to `b` along the segment between them:
/// halved until it turns less than a right angle over each piece. `None` where the field is
/// found within `small` of vanishing, or that takes more than `depth` halvings.
fn turned(at: &dyn Fn(f64, f64) -> [f64; 2], a: Sampled, b: Sampled, small: f64, depth: usize) -> Option<f64> {
    let (va, vb) = (a.1, b.1);
    if va[0].hypot(va[1]) <= small || vb[0].hypot(vb[1]) <= small {
        return None;
    }
    let (cross, dot) = (va[0] * vb[1] - va[1] * vb[0], va[0] * vb[0] + va[1] * vb[1]);
    if dot > 0.0 {
        return Some(cross.atan2(dot));
    }
    if depth == 0 {
        return None;
    }
    let m = (0.5 * (a.0 .0 + b.0 .0), 0.5 * (a.0 .1 + b.0 .1));
    let mid = (m, at(m.0, m.1));
    Some(turned(at, a, mid, small, depth - 1)? + turned(at, mid, b, small, depth - 1)?)
}

/// A map of `[0, 1]` onto `[0, 2π]` spreading points evenly in a density given on equal
/// steps of the circle (piecewise linear between them).
struct Warp {
    /// The density's integral at the steps' ends, over its whole.
    cumulative: Vec<f64>,
}

impl Warp {
    fn new(density: &[f64]) -> Warp {
        let mut cumulative = vec![0.0];
        for d in density {
            cumulative.push(cumulative.last().unwrap() + d);
        }
        let total = *cumulative.last().unwrap();
        Warp { cumulative: cumulative.into_iter().map(|c| c / total).collect() }
    }

    fn at(&self, s: f64) -> f64 {
        let n = self.cumulative.len() - 1;
        if s <= 0.0 {
            return 0.0;
        }
        if s >= 1.0 {
            return TAU;
        }
        let i = self.cumulative.partition_point(|&c| c <= s).clamp(1, n) - 1;
        let (a, b) = (self.cumulative[i], self.cumulative[i + 1]);
        TAU * (i as f64 + (s - a) / (b - a)) / n as f64
    }
}

/// The four bands' surfaces over the whole circle and motion: the start's half tube, the
/// offset along `N`, the end's half tube, the offset against `N`; and the grid's `t`.
struct Bands {
    start: BSplineSurface,
    plus: BSplineSurface,
    end: BSplineSurface,
    minus: BSplineSurface,
    ts: Vec<f64>,
}

enum Fit {
    Done(Bands),
    Singular,
    /// Not within the tolerance: finer along `u`, `t`.
    Finer { u: bool, t: bool },
}

const DEGREE: usize = 5;

fn bands(ring: &Ring, place: &(dyn Fn(f64) -> Transform + Send + Sync), warp: &Warp, nu: usize, nt: usize, tolerance: f64) -> Fit {
    let us: Vec<f64> = (0..=nu).map(|i| warp.at(i as f64 / nu as f64)).collect();
    let ts: Vec<f64> = (0..=nt).map(|j| j as f64 / nt as f64).collect();
    // The exact frames on the grid, and between its lines (for the check).
    let frames = |t: f64, us: &[f64]| -> Vec<Local> {
        let p = Places::new(place, t);
        let mut row: Vec<Local> = us.iter().map(|&u| local(ring, &p, u)).collect();
        // (Closed round the circle exactly.)
        if (us[us.len() - 1] - TAU).abs() < 1e-15 && us[0] == 0.0 {
            let first = row[0];
            *row.last_mut().unwrap() = first;
        }
        row
    };
    let grid: Vec<Vec<Local>> = ts.iter().map(|&t| frames(t, &us)).collect();
    if grid.iter().flatten().any(|l| !(l.sine > 1e-6)) {
        return Fit::Singular;
    }
    let r = ring.r;
    // data[i][j]: u index i, t index j.
    let sheet = |sign: f64| -> Vec<Vec<Point>> { (0..=nu).map(|i| (0..=nt).map(|j| grid[j][i].point + grid[j][i].normal * (sign * r)).collect()).collect() };
    let Ok(plus) = tensor(&sheet(1.0), &us, &ts) else { return Fit::Singular };
    let Ok(minus) = tensor(&sheet(-1.0), &us, &ts) else { return Fit::Singular };
    // The half tubes: across, the rational quarter circles from −N (or N) through ∓τ.
    let half = |row: &[Local], ahead: bool| -> Result<BSplineSurface> {
        let columns: Vec<Vec<Point>> = row
            .iter()
            .map(|l| {
                let (c, n) = (l.point, l.normal * r);
                if ahead {
                    let a = l.across * r;
                    vec![c + n, c + n + a, c + a, c + a - n, c - n]
                } else {
                    let a = -l.across * r;
                    vec![c - n, c - n + a, c + a, c + a + n, c + n]
                }
            })
            .collect();
        let weights = vec![1.0, FRAC_1_SQRT_2, 1.0, FRAC_1_SQRT_2, 1.0];
        let mut poles: Vec<Vec<Point>> = Vec::new();
        let mut u_knots = None;
        let mut by_k: Vec<Vec<Point>> = Vec::with_capacity(5);
        for k in 0..5 {
            let points: Vec<Point> = columns.iter().map(|c| c[k]).collect();
            let curve = fit::interpolate_with_parameters_of_degree(&points, &us, DEGREE)?;
            u_knots = Some(KnotVector::new(curve.knots().to_vec(), curve.multiplicities().to_vec(), curve.degree()));
            by_k.push(curve.poles().to_vec());
        }
        let n = by_k[0].len();
        for i in 0..n {
            poles.push((0..5).map(|k| by_k[k][i]).collect());
        }
        let v = KnotVector::new(vec![0.0, 1.0, 2.0], vec![3, 2, 3], 2);
        let surface = BSplineSurface::try_new(poles, u_knots.expect("columns"), v)?;
        Ok(surface.with_weights(vec![weights; n]))
    };
    let Ok(start) = half(&grid[0], false) else { return Fit::Singular };
    let Ok(end) = half(&grid[nt], true) else { return Fit::Singular };
    // The check: the offsets between the grid's lines along u and along t.
    let mid_us: Vec<f64> = (0..nu).map(|i| warp.at((i as f64 + 0.5) / nu as f64)).collect();
    let mut off_u = 0.0f64;
    let mut off_t = 0.0f64;
    for j in (0..=nt).step_by(1.max(nt / 64)) {
        let row = frames(ts[j], &mid_us);
        for (i, l) in row.iter().enumerate() {
            for (sign, s) in [(1.0, &plus), (-1.0, &minus)] {
                off_u = off_u.max(s.point(mid_us[i], ts[j]).distance(l.point + l.normal * (sign * r)));
            }
        }
        if j == 0 || j == nt {
            let s = if j == 0 { &start } else { &end };
            for (i, l) in row.iter().enumerate() {
                let c = l.point;
                let mid = s.point(mid_us[i], 1.0);
                let exact = if j == 0 { c - l.across * r } else { c + l.across * r };
                off_u = off_u.max(mid.distance(exact));
            }
        }
    }
    for j in 0..nt {
        let t = 0.5 * (ts[j] + ts[j + 1]);
        let picked: Vec<f64> = us.iter().copied().step_by(1.max(nu / 32)).collect();
        let row = frames(t, &picked);
        for (i, l) in row.iter().enumerate() {
            for (sign, s) in [(1.0, &plus), (-1.0, &minus)] {
                off_t = off_t.max(s.point(picked[i], t).distance(l.point + l.normal * (sign * r)));
            }
        }
    }
    if off_u > tolerance || off_t > tolerance {
        return Fit::Finer { u: off_u > tolerance, t: off_t > tolerance };
    }
    Fit::Done(Bands { start, plus, end, minus, ts })
}

/// The surface of degree five through `data[i][j]` at `(us[i], ws[j])`.
fn tensor(data: &[Vec<Point>], us: &[f64], ws: &[f64]) -> Result<BSplineSurface> {
    // Each row along u, then each column of their poles along w.
    let mut rows = Vec::with_capacity(ws.len());
    let mut u_knots = None;
    for j in 0..ws.len() {
        let points: Vec<Point> = data.iter().map(|c| c[j]).collect();
        let curve = fit::interpolate_with_parameters_of_degree(&points, us, DEGREE)?;
        u_knots = Some(KnotVector::new(curve.knots().to_vec(), curve.multiplicities().to_vec(), curve.degree()));
        rows.push(curve.poles().to_vec());
    }
    let n = rows[0].len();
    let mut poles = Vec::with_capacity(n);
    let mut w_knots = None;
    for i in 0..n {
        let points: Vec<Point> = rows.iter().map(|r| r[i]).collect();
        let curve = fit::interpolate_with_parameters_of_degree(&points, ws, DEGREE)?;
        w_knots = Some(KnotVector::new(curve.knots().to_vec(), curve.multiplicities().to_vec(), curve.degree()));
        poles.push(curve.poles().to_vec());
    }
    BSplineSurface::try_new(poles, u_knots.expect("rows"), w_knots.expect("columns"))
}

/// The product's faces from the bands, cut into patches, and the swept solid's boundary
/// taken from them (see [`trimmed`]).
fn build(model: &mut Model, bands: &Bands, size: f64, exact: &Exact) -> Result<Shape> {
    let nt = bands.ts.len() - 1;
    let sectors = 8;
    let stretch = (nt / 16).max(8);
    // The stretches' ends along t.
    let mut cuts: Vec<f64> = (0..=nt).step_by(stretch).map(|j| bands.ts[j]).collect();
    if *cuts.last().unwrap() < 1.0 {
        cuts.push(1.0);
    }
    let k = cuts.len() - 1;
    let sector = |s: usize| TAU * s as f64 / sectors as f64;
    // The rows round the loop: the start's half tube (between rows 0 and 1), the offset
    // along N (rows 1 to k + 1), the end's half tube, the offset against N back (rows k + 2
    // to 2k + 2, the last row 0's again).
    let rows = 2 * k + 2;
    // Each row as a line of an offset at t.
    let row_line = |q: usize| -> (&BSplineSurface, f64) {
        if q == 0 {
            (&bands.minus, 0.0)
        } else if q <= k + 1 {
            (&bands.plus, cuts[q - 1])
        } else {
            (&bands.minus, cuts[k - (q - k - 2)])
        }
    };
    // Each patch between rows q and q + 1: its band, its range along the band's second
    // parameter (low to high), and whether the loop runs that way.
    let patch = |q: usize| -> (&BSplineSurface, f64, f64, bool) {
        if q == 0 {
            (&bands.start, 0.0, 2.0, true)
        } else if q <= k {
            (&bands.plus, cuts[q - 1], cuts[q], true)
        } else if q == k + 1 {
            (&bands.end, 0.0, 2.0, true)
        } else {
            let a = k - (q - k - 2);
            (&bands.minus, cuts[a - 1], cuts[a], false)
        }
    };
    let tol = tolerance::LINEAR.max(1e-9 * size);
    // (Each band cut into its sectors first, then each sector into its rows' stretches.)
    let mut pieces: Vec<Vec<Option<BSplineSurface>>> = (0..sectors).map(|_| (0..rows).map(|_| None).collect()).collect();
    for band in [&bands.start, &bands.plus, &bands.end, &bands.minus] {
        let (_, _, v0, v1) = band.bounds();
        for (s, column) in pieces.iter_mut().enumerate() {
            let mut slice = band.clone();
            slice.segment(sector(s), sector(s + 1), v0, v1);
            for (q, slot) in column.iter_mut().enumerate() {
                let (surface, lo, hi, _) = patch(q);
                if !std::ptr::eq(surface, band) {
                    continue;
                }
                let mut piece = slice.clone();
                piece.segment(sector(s), sector(s + 1), lo, hi);
                *slot = Some(piece);
            }
        }
    }
    // (Row q is the low end of patch q's range, or its high end where the patch runs against
    // its band.)
    let row_end = |q: usize| -> f64 {
        let (_, lo, hi, forward) = patch(q);
        if forward { lo } else { hi }
    };
    let piece = |s: usize, q: usize| pieces[s][q].as_ref().expect("cut out");
    // The vertices at (sector, row).
    let mut vertices: Vec<Vec<VertexId>> = Vec::with_capacity(sectors);
    for s in 0..sectors {
        let mut column = Vec::with_capacity(rows);
        for q in 0..rows {
            column.push(model.add_vertex(piece(s, q).point(sector(s), row_end(q)), tol));
        }
        vertices.push(column);
    }
    let v_at = |s: usize, q: usize| vertices[s % sectors][q % rows];
    // The edges along rows (over a sector), and across (at a sector's start, between rows).
    let mut along: Vec<Vec<EdgeId>> = Vec::with_capacity(sectors);
    for s in 0..sectors {
        let mut column = Vec::with_capacity(rows);
        for q in 0..rows {
            let e = model.add_edge(v_at(s, q), v_at(s + 1, q), tol)?;
            model.set_edge_curve(e.into(), piece(s, q).v_iso(row_end(q)), tol)?;
            model.set_edge_range(e.into(), sector(s), sector(s + 1))?;
            column.push(e);
        }
        along.push(column);
    }
    let mut across: Vec<Vec<EdgeId>> = Vec::with_capacity(sectors);
    for s in 0..sectors {
        let mut column = Vec::with_capacity(rows);
        for q in 0..rows {
            let (_, lo, hi, forward) = patch(q);
            let (a, b) = if forward { (v_at(s, q), v_at(s, q + 1)) } else { (v_at(s, q + 1), v_at(s, q)) };
            let e = model.add_edge(a, b, tol)?;
            model.set_edge_curve(e.into(), piece(s, q).u_iso(sector(s)), tol)?;
            model.set_edge_range(e.into(), lo, hi)?;
            column.push(e);
        }
        across.push(column);
    }
    // Each row's place round the loop (see [`Exact::point`]).
    let row_w = |q: usize| -> f64 {
        if q == 0 {
            0.0
        } else if q <= k + 1 {
            2.0 + cuts[q - 1]
        } else {
            6.0 - cuts[k - (q - k - 2)]
        }
    };
    let mut patches = Vec::with_capacity(sectors * rows);
    let shell = model.new_empty(NodeKind::Shell);
    for s in 0..sectors {
        for q in 0..rows {
            let (_, lo, hi, forward) = patch(q);
            let (u1, u2) = (sector(s), sector(s + 1));
            let piece = pieces[s][q].take().expect("each patch once");
            // The rows at the low and high ends of the patch's range.
            let (low_row, high_row) = if forward { (q, q + 1) } else { (q + 1, q) };
            let line = |x: f64, y: f64, dx: f64, dy: f64| Curve2::Line(Line2::new(Point2::new(x, y), Direction2::new(dx, dy)));
            let f = Orientation::Forward;
            let rv = Orientation::Reversed;
            let uses = vec![
                (along[s][low_row % rows], f, line(0.0, lo, 1.0, 0.0), u1, u2),
                (across[(s + 1) % sectors][q], f, line(u2, 0.0, 0.0, 1.0), lo, hi),
                (along[s][high_row % rows], rv, line(0.0, hi, 1.0, 0.0), u1, u2),
                (across[s][q], rv, line(u1, 0.0, 0.0, 1.0), lo, hi),
            ];
            let face = model.new_empty(NodeKind::Face);
            model.set_face_surface(face, Surface::BSpline(piece), tol)?;
            let mut coedges = Vec::with_capacity(4);
            for (edge, o, pcurve, first, last) in uses {
                let c = model.add_coedge(edge, o)?;
                model.set_pcurve_with_range(c, pcurve, first, last)?;
                coedges.push(c);
            }
            let wire = model.add_wire(&coedges)?;
            model.add(face, wire.into())?;
            let shape = Shape { orientation: if forward { f } else { rv }, ..face };
            model.add(shell, shape)?;
            let w2 = if q + 1 == rows { LOOP } else { row_w(q + 1) };
            patches.push(Patch { face: shape, u1, u2, w1: row_w(q), w2 });
        }
    }
    let row_ws: Vec<f64> = (0..rows).map(row_w).chain(std::iter::once(LOOP)).collect();
    trimmed(model, exact, &patches, sectors, &row_ws, bands, size)
}

/// The length of the loop round the tube: see [`Exact::point`].
const LOOP: f64 = 6.0;

/// The product's boundary exactly, in `(u, w)`: `u` round the core circle, `w` round the
/// loop: `[0, 2)` the start's half tube (its rational parameter across), `[2, 3)` the offset
/// along `N` (`t = w − 2`), `[3, 5)` the end's half tube, `[5, 6)` the offset against `N`
/// (`t = 6 − w`), periodic in both.
pub(super) struct Exact<'a> {
    ring: Ring,
    place: &'a (dyn Fn(f64) -> Transform + Send + Sync),
    /// How far the core's points move at most, per unit of `t`.
    along: f64,
    /// The places at the instants last asked for (a point's derivatives, and Newton's steps
    /// onto a crossing, ask for one instant several times over; the half tubes for the ends'),
    /// kept as they were found: the same instant, the same places.
    recent: std::cell::RefCell<Vec<(f64, std::rc::Rc<Places>)>>,
}

impl<'a> Exact<'a> {
    fn new(ring: Ring, place: &'a (dyn Fn(f64) -> Transform + Send + Sync), along: f64) -> Exact<'a> {
        Exact { ring, place, along, recent: Default::default() }
    }

    /// The places at `t`: [`Places::new`], kept for the ends and the last few instants.
    fn places(&self, t: f64) -> std::rc::Rc<Places> {
        let mut recent = self.recent.borrow_mut();
        if let Some((_, p)) = recent.iter().find(|(s, _)| s.to_bits() == t.to_bits()) {
            return p.clone();
        }
        let p = std::rc::Rc::new(Places::new(self.place, t));
        // (The ends kept; of the others, the last four.)
        let end = |s: f64| s == 0.0 || s == 1.0;
        if !end(t) && recent.iter().filter(|(s, _)| !end(*s)).count() >= 4 {
            let oldest = recent.iter().position(|(s, _)| !end(*s)).expect("one");
            recent.remove(oldest);
        }
        recent.push((t, p.clone()));
        p
    }
}

/// A face of the product: its place in `(u, w)`.
struct Patch {
    face: Shape,
    u1: f64,
    u2: f64,
    w1: f64,
    w2: f64,
}

/// The rational quarter circles of a half tube at `s` in `[0, 2]`.
fn arc(poles: &[Point; 5], s: f64) -> Point {
    let (p, s) = if s <= 1.0 { (&poles[0..3], s) } else { (&poles[2..5], s - 1.0) };
    let c = FRAC_1_SQRT_2;
    let (b0, b1, b2) = ((1.0 - s) * (1.0 - s), 2.0 * s * (1.0 - s) * c, s * s);
    let w = b0 + b1 + b2;
    Point::ORIGIN + ((p[0] - Point::ORIGIN) * b0 + (p[1] - Point::ORIGIN) * b1 + (p[2] - Point::ORIGIN) * b2) * (1.0 / w)
}

/// The poles across a half tube about `l`: behind the motion from `−N` to `N` or, `ahead`,
/// from `N` to `−N`.
fn half_poles(l: &Local, r: f64, ahead: bool) -> [Point; 5] {
    let (c, n) = (l.point, l.normal * r);
    if ahead {
        let a = l.across * r;
        [c + n, c + n + a, c + a, c + a - n, c - n]
    } else {
        let a = -l.across * r;
        [c - n, c - n + a, c + a, c + a + n, c + n]
    }
}

/// [`Exact::spread`], of the product of `ring` whose core's points move at most `along` per
/// unit of `t`.
fn spread(ring: &Ring, along: f64, a: [f64; 2], b: [f64; 2]) -> f64 {
    let du = (a[0] - b[0]).rem_euclid(TAU);
    let dw = (a[1] - b[1]).rem_euclid(LOOP);
    let (du, dw) = (du.min(TAU - du), dw.min(LOOP - dw));
    // (Along w: a quarter of the tube's circle to a unit across the half tubes, the
    // motion's travel along the offsets.)
    let w = a[1].rem_euclid(LOOP);
    let across = if (2.0..3.0).contains(&w) || w >= 5.0 { along } else { std::f64::consts::FRAC_PI_2 * ring.r };
    (du * (ring.big + ring.r)).hypot(dw * across)
}

impl Exact<'_> {
    /// About how far apart on the product two of its points are (by the lengths of the
    /// parameters' steps), round both periods.
    fn spread(&self, a: [f64; 2], b: [f64; 2]) -> f64 {
        spread(&self.ring, self.along, a, b)
    }

    fn local(&self, t: f64, u: f64) -> Local {
        local(&self.ring, &self.places(t), u)
    }

    /// The core circle's point at `u` carried to `t`.
    fn core(&self, t: f64, u: f64) -> Point {
        self.ring.core(u).transformed(&(self.place)(t))
    }

    fn point(&self, u: f64, w: f64) -> Point {
        let w = w.rem_euclid(LOOP);
        let piece = Self::piece_of(w);
        self.point_on(piece, u, w)
    }

    /// Which of the loop's four pieces `w` (in `[0, 6)`) is on: the start's half tube, the
    /// offset along `N`, the end's half tube, the offset against `N`.
    fn piece_of(w: f64) -> usize {
        if w < 2.0 {
            0
        } else if w < 3.0 {
            1
        } else if w < 5.0 {
            2
        } else {
            3
        }
    }

    /// The point at `(u, w)` by the formula of `piece` (`w` near its range, in `[0, 6)` but
    /// for the first piece's start, which may run a little below 0, and the last's end).
    fn point_on(&self, piece: usize, u: f64, w: f64) -> Point {
        let r = self.ring.r;
        match piece {
            0 => arc(&half_poles(&self.local(0.0, u), r, false), w),
            1 => {
                let l = self.local((w - 2.0).clamp(0.0, 1.0), u);
                l.point + l.normal * r
            }
            2 => arc(&half_poles(&self.local(1.0, u), r, true), w - 3.0),
            _ => {
                let l = self.local((6.0 - w).clamp(0.0, 1.0), u);
                l.point - l.normal * r
            }
        }
    }

    /// `w` moved by `dw` at `u`, the part past a junction of two pieces scaled by their speeds
    /// along `w` there (the pieces meet tangent but at different speeds: a step's length in
    /// space kept across the junction).
    fn moved_w(&self, u: f64, w: f64, dw: f64) -> f64 {
        let target = w + dw;
        let base = (w / LOOP).floor() * LOOP;
        let local = w - base;
        let junctions = [0.0, 2.0, 3.0, 5.0, 6.0];
        let b = if dw > 0.0 {
            junctions.iter().copied().find(|&b| b > local)
        } else {
            junctions.iter().rev().copied().find(|&b| b < local)
        };
        let Some(b) = b else { return target };
        let b = base + b;
        if (dw > 0.0 && target <= b) || (dw < 0.0 && target >= b) {
            return target;
        }
        let speed = |w: f64, forward: bool| -> f64 {
            let h = 1e-6;
            let wl = w.rem_euclid(LOOP);
            // (The piece on the side asked for.)
            let piece = Self::piece_of(if forward { (wl + 0.5 * h).rem_euclid(LOOP) } else { (wl - 0.5 * h).rem_euclid(LOOP) });
            let wl = if piece == 3 && wl < 1.0 { wl + LOOP } else if piece == 0 && wl > 5.0 { wl - LOOP } else { wl };
            let sign = if forward { 1.0 } else { -1.0 };
            self.point_on(piece, u, wl + sign * h).distance(self.point_on(piece, u, wl)) / h
        };
        let (here, there) = (speed(b, dw < 0.0), speed(b, dw > 0.0));
        if !(here > 0.0 && there > 0.0) {
            return target;
        }
        b + (target - b) * here / there
    }

    /// The point and its derivatives along `u` and `w` (central differences, one-sided at the
    /// ends of the piece `w` is on: the pieces meet only tangent, not with equal speeds).
    fn d1(&self, u: f64, w: f64) -> (Point, Vector, Vector) {
        let h = 1e-6;
        let w = w.rem_euclid(LOOP);
        let piece = Self::piece_of(w);
        let (lo, hi) = [(0.0, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 6.0)][piece];
        let at = |w: f64| self.point_on(piece, u, w);
        let p = at(w);
        let du = (self.point_on(piece, u + h, w) - self.point_on(piece, u - h, w)) * (0.5 / h);
        let dw = if w - h < lo {
            ((at(w + h) - p) * 4.0 - (at(w + 2.0 * h) - p)) * (0.5 / h)
        } else if w + h >= hi {
            ((p - at(w - h)) * 4.0 - (p - at(w - 2.0 * h))) * (0.5 / h)
        } else {
            (at(w + h) - at(w - h)) * (0.5 / h)
        };
        (p, du, dw)
    }
}

/// A point of a curve where the product runs through itself: `(u, w)` on one sheet and on
/// the other.
type Pair = [f64; 4];

/// The parameters' distance, round both periods.
fn apart(a: [f64; 2], b: [f64; 2]) -> f64 {
    let du = (a[0] - b[0]).rem_euclid(TAU);
    let dw = (a[1] - b[1]).rem_euclid(LOOP);
    du.min(TAU - du).hypot(dw.min(LOOP - dw))
}

/// Points of space in cells of a grid.
struct Cells<T> {
    side: f64,
    map: crate::hashing::FastMap<(i64, i64, i64), Vec<(Point, T)>>,
}

impl<T: Copy> Cells<T> {
    fn new(side: f64) -> Self {
        Cells { side, map: Default::default() }
    }

    fn key(&self, p: Point) -> (i64, i64, i64) {
        ((p.x / self.side).floor() as i64, (p.y / self.side).floor() as i64, (p.z / self.side).floor() as i64)
    }

    fn insert(&mut self, p: Point, item: T) {
        let k = self.key(p);
        self.map.entry(k).or_default().push((p, item));
    }

    /// The items within `radius` (at most the side) of `p`.
    fn near(&self, p: Point, radius: f64) -> impl Iterator<Item = &(Point, T)> + '_ {
        let k = self.key(p);
        (-1..=1).flat_map(move |i| (-1..=1).flat_map(move |j| (-1..=1).map(move |l| (k.0 + i, k.1 + j, k.2 + l)))).filter_map(move |c| self.map.get(&c)).flatten().filter(move |(q, _)| q.distance(p) <= radius)
    }
}

/// A curve where the product runs through itself, traced: its pairs in order (each sheet's
/// `(u, w)` unwrapped, continuous).
struct Crossing {
    pairs: Vec<Pair>,
    /// How it closes: back on itself, on itself with the sheets swapped, or at both ends
    /// where its points meet.
    closing: Closing,
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Closing {
    Same,
    Swapped,
    Met,
}

impl Crossing {
    /// The closed curves it is on the product's sheets, each in its sheet's parameters
    /// first (unwrapped, continuous, its last point its first's, or that round a period).
    fn loops(&self) -> Vec<Vec<Pair>> {
        let swap = |x: &Pair| [x[2], x[3], x[0], x[1]];
        let loops = match self.closing {
            Closing::Same => vec![self.pairs.clone(), self.pairs.iter().map(swap).collect()],
            Closing::Swapped => {
                let mut l = self.pairs.clone();
                l.extend(self.pairs.iter().skip(1).map(swap));
                vec![l]
            }
            Closing::Met => {
                let mut l = self.pairs.clone();
                l.extend(self.pairs.iter().rev().skip(1).map(swap));
                vec![l]
            }
        };
        // (Each point unwrapped to the one before.)
        let unwrap = |v: f64, at: f64, period: f64| v + period * ((at - v) / period).round();
        loops
            .into_iter()
            .map(|mut l| {
                for i in 1..l.len() {
                    let p = l[i - 1];
                    let x = &mut l[i];
                    *x = [unwrap(x[0], p[0], TAU), unwrap(x[1], p[1], LOOP), unwrap(x[2], p[2], TAU), unwrap(x[3], p[3], LOOP)];
                }
                l
            })
            .collect()
    }
}

impl Exact<'_> {
    fn residual(&self, x: &Pair) -> Vector {
        self.point(x[0], x[1]) - self.point(x[2], x[3])
    }

    /// The residual's derivatives: along each sheet's `u` and `w` (the second's negated).
    fn jacobian(&self, x: &Pair) -> [Vector; 4] {
        let (_, au, aw) = self.d1(x[0], x[1]);
        let (_, bu, bw) = self.d1(x[2], x[3]);
        [au, aw, -bu, -bw]
    }

    /// Newton's steps of least change back onto the crossing (with `pin`, keeping one
    /// parameter at a value).
    fn correct(&self, mut x: Pair, pin: Option<(usize, f64)>, tolerance: f64) -> Option<Pair> {
        for _it in 0..12 {
            let g = self.residual(&x);
            let off = pin.map_or(0.0, |(i, v)| x[i] - v);
            if g.length() <= tolerance && off.abs() <= 1e-13 {
                return Some(x);
            }
            let j = self.jacobian(&x);
            let mut rows = vec![[j[0].x, j[1].x, j[2].x, j[3].x], [j[0].y, j[1].y, j[2].y, j[3].y], [j[0].z, j[1].z, j[2].z, j[3].z]];
            let mut rhs = vec![g.x, g.y, g.z];
            if let Some((i, _)) = pin {
                let mut e = [0.0; 4];
                e[i] = 1.0;
                rows.push(e);
                rhs.push(off);
            }
            // The least step: J^T (J J^T)^-1 g.
            let n = rows.len();
            let mut m = vec![vec![0.0; n]; n];
            for a in 0..n {
                for b in 0..n {
                    m[a][b] = (0..4).map(|k| rows[a][k] * rows[b][k]).sum();
                }
            }
            let y = solve(m, rhs)?;
            let d: Vec<f64> = (0..4).map(|k| (0..n).map(|a| rows[a][k] * y[a]).sum::<f64>()).collect();
            // (A pinned w moved as it is asked to; others across a junction by its speeds.)
            let pinned = |k: usize| pin.is_some_and(|(i, _)| i == k);
            x = [
                x[0] - d[0],
                if pinned(1) { x[1] - d[1] } else { self.moved_w(x[0], x[1], -d[1]) },
                x[2] - d[2],
                if pinned(3) { x[3] - d[3] } else { self.moved_w(x[2], x[3], -d[3]) },
            ];
            if x.iter().any(|v| !v.is_finite()) {
                return None;
            }
        }
        let g = self.residual(&x);
        let off = pin.map_or(0.0, |(i, v)| x[i] - v);
        (g.length() <= tolerance * 10.0 && off.abs() <= 1e-12).then_some(x)
    }

    /// The crossing's point near `x`: each sheet's point moved within its tangent plane to
    /// where the planes meet nearest their middle, again and again (each sheet's point stays
    /// on it, near where it was: not drawn onto the other's).
    fn refine(&self, mut x: Pair, tolerance: f64) -> Option<Pair> {
        let reach = {
            let g = self.residual(&x).length();
            (4.0 * g).max(1e3 * tolerance)
        };
        for _ in 0..24 {
            let (pa, au, aw) = self.d1(x[0], x[1]);
            let (pb, bu, bw) = self.d1(x[2], x[3]);
            if pa.distance(pb) <= tolerance {
                return Some(x);
            }
            let (na, nb) = (au.cross(aw), bu.cross(bw));
            let (na, nb) = (na * (1.0 / na.length()), nb * (1.0 / nb.length()));
            let c = na.dot(nb);
            if !(1.0 - c * c > 1e-10) {
                return None;
            }
            // x = m + λ na + μ nb on both planes.
            let m = pa + (pb - pa) * 0.5;
            let (ea, eb) = (na.dot(pa - m), nb.dot(pb - m));
            let det = 1.0 - c * c;
            let (lambda, mu) = ((ea - c * eb) / det, (eb - c * ea) / det);
            let target = m + na * lambda + nb * mu;
            let step = |p: Point, su: Vector, sw: Vector| -> Option<(f64, f64)> {
                let d = target - p;
                let (a11, a12, a22) = (su.dot(su), su.dot(sw), sw.dot(sw));
                let (b1, b2) = (d.dot(su), d.dot(sw));
                let det = a11 * a22 - a12 * a12;
                (det.abs() > 1e-300).then(|| ((b1 * a22 - b2 * a12) / det, (a11 * b2 - a12 * b1) / det))
            };
            // (Not far from where it started: a step much longer than the gap was is lost.)
            if target.distance(pa) > reach || target.distance(pb) > reach {
                return None;
            }
            let (dua, dwa) = step(pa, au, aw)?;
            let (dub, dwb) = step(pb, bu, bw)?;
            x = [x[0] + dua, x[1] + dwa, x[2] + dub, x[3] + dwb];
            if x.iter().any(|v| !v.is_finite()) {
                return None;
            }
        }
        None
    }

    /// The crossing's point a step `h` on from `x` along `d` (the direction along it, in the
    /// parameters): Newton's steps on the crossing's equations and the plane of the
    /// parameters a step `h` along `d` from `x` (a predictor and corrector).
    fn advance(&self, x: Pair, d: [f64; 4], along: Vector, h: f64, tolerance: f64) -> Option<Pair> {
        let mut y = [x[0] + h * d[0], self.moved_w(x[0], x[1], h * d[1]), x[2] + h * d[2], self.moved_w(x[2], x[3], h * d[3])];
        let start = self.point(x[0], x[1]);
        for _ in 0..16 {
            let (pa, au, aw) = self.d1(y[0], y[1]);
            let (pb, bu, bw) = self.d1(y[2], y[3]);
            let g = pa - pb;
            let plane = (pa - start).dot(along) - h;
            if g.length() <= tolerance && plane.abs() <= 1e-9 * h {
                return Some(y);
            }
            // (Far from the step asked for: lost.)
            if pa.distance(start) > 4.0 * h {
                return None;
            }
            let m = vec![vec![au.x, aw.x, -bu.x, -bw.x], vec![au.y, aw.y, -bu.y, -bw.y], vec![au.z, aw.z, -bu.z, -bw.z], vec![au.dot(along), aw.dot(along), 0.0, 0.0]];
            let step = solve(m, vec![g.x, g.y, g.z, plane])?;
            y = [y[0] - step[0], self.moved_w(y[0], y[1], -step[1]), y[2] - step[2], self.moved_w(y[2], y[3], -step[3])];
            if y.iter().any(|v| !v.is_finite()) {
                return None;
            }
        }
        (self.residual(&y).length() <= tolerance * 10.0).then_some(y)
    }

    /// The direction along the crossing (in the parameters, unit speed in space), and that
    /// speed's direction in space.
    fn tangent(&self, x: &Pair) -> Option<([f64; 4], Vector)> {
        let j = self.jacobian(x);
        // The null vector of the 3×4 matrix: its signed 3×3 minors.
        let det = |a: Vector, b: Vector, c: Vector| a.dot(b.cross(c));
        let n = [det(j[1], j[2], j[3]), -det(j[0], j[2], j[3]), det(j[0], j[1], j[3]), -det(j[0], j[1], j[2])];
        let space = j[0] * n[0] + j[1] * n[1];
        let speed = space.length();
        if !(speed > 0.0) || !speed.is_finite() {
            return None;
        }
        Some((n.map(|v| v / speed), space * (1.0 / speed)))
    }
}

/// `m y = b` by elimination with pivoting.
fn solve(mut m: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    let scale = m.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs()))?;
        if !(m[p][c].abs() > 1e-14 * scale) {
            return None;
        }
        m.swap(c, p);
        b.swap(c, p);
        for i in c + 1..n {
            let f = m[i][c] / m[c][c];
            for k in c..n {
                m[i][k] -= f * m[c][k];
            }
            b[i] -= f * b[c];
        }
    }
    let mut y = vec![0.0; n];
    for c in (0..n).rev() {
        y[c] = (b[c] - (c + 1..n).map(|k| m[c][k] * y[k]).sum::<f64>()) / m[c][c];
    }
    Some(y)
}

/// How a trace ended.
#[derive(PartialEq)]
enum End {
    /// Back where it started (or at the start with its sheets swapped).
    Closed(bool),
    /// Where its two points meet (a swallowtail's point, the product folding).
    Met,
}

impl Exact<'_> {
    /// The crossing through `seed`, both ways from it: `None` where the trace fails.
    fn trace(&self, seed: Pair, step: f64, tolerance: f64) -> Option<Crossing> {
        let (forward, end) = self.walk(seed, 1.0, step, tolerance)?;
        if let End::Closed(swapped) = end {
            return Some(Crossing { pairs: forward, closing: if swapped { Closing::Swapped } else { Closing::Same } });
        }
        let (backward, end) = self.walk(seed, -1.0, step, tolerance)?;
        if end != End::Met {
            return None;
        }
        let mut pairs: Vec<Pair> = backward.into_iter().rev().collect();
        pairs.pop();
        pairs.extend(forward);
        // (Where its points meet, the sheets touch: the points the steps there come to, ever
        // shorter as its points come together, are found only as nearly as the sheets part
        // there, and wander about the point they meet at, back and forth along the curve (a
        // curve fitted through them overshooting wildly). Those within a twentieth of a step
        // of either end are left out; the ends kept.)
        let n = pairs.len();
        let ends = [self.point(pairs[0][0], pairs[0][1]), self.point(pairs[n - 1][0], pairs[n - 1][1])];
        let wandering = |x: &Pair| {
            let p = self.point(x[0], x[1]);
            ends.iter().any(|e| p.distance(*e) <= 0.05 * step)
        };
        let kept: Vec<Pair> = pairs.iter().enumerate().filter(|&(i, x)| i == 0 || i == n - 1 || !wandering(x)).map(|(_, x)| *x).collect();
        let pairs = if kept.len() >= 3 { kept } else { pairs };
        Some(Crossing { pairs, closing: Closing::Met })
    }

    /// The pair at the middle of `x`'s two points (the second unwrapped to the first).
    fn met(x: &Pair) -> Pair {
        let unwrap = |v: f64, at: f64, period: f64| v + period * ((at - v) / period).round();
        let (u2, w2) = (unwrap(x[2], x[0], TAU), unwrap(x[3], x[1], LOOP));
        let m = [0.5 * (x[0] + u2), 0.5 * (x[1] + w2)];
        // (Each sheet's point at the middle, in its own unwrapping.)
        [m[0], m[1], m[0] + (x[2] - u2), m[1] + (x[3] - w2)]
    }

    fn walk(&self, seed: Pair, way: f64, step: f64, tolerance: f64) -> Option<(Vec<Pair>, End)> {
        let mut out = vec![seed];
        let mut x = seed;
        let (_, mut along) = self.tangent(&x)?;
        along = along * way;
        let mut h = step;
        let mut travelled = 0.0;
        let start = self.point(seed[0], seed[1]);
        for _ in 0..200_000 {
            let Some((mut d, space)) = self.tangent(&x) else {
                return None;
            };
            if space.dot(along) < 0.0 {
                d = d.map(|v| -v);
            }
            let space = if space.dot(along) < 0.0 { -space } else { space };
            let (y, s, moved) = loop {
                let guess = [x[0] + h * d[0], x[1] + h * d[1], x[2] + h * d[2], x[3] + h * d[3]];
                let corrected = self.advance(x, d, space, h, tolerance).and_then(|y| {
                    let (_, s) = self.tangent(&y)?;
                    let s = if s.dot(space) < 0.0 { -s } else { s };
                    let moved = self.point(y[0], y[1]).distance(self.point(x[0], x[1]));
                    // (Not drawn onto the pairs of a point with itself, which the equations
                    // hold for too: its points coming together no faster than its steps.)
                    let (before, after) = (self.spread([x[0], x[1]], [x[2], x[3]]), self.spread([y[0], y[1]], [y[2], y[3]]));
                    let together = after < 0.3 * before && after < 1e-3 * step;
                    (s.dot(space) > 0.95 && moved <= 2.0 * h && !together).then_some((y, s, moved))
                });
                match corrected {
                    Some(c) => break c,
                    None if h > 1e-6 * step => h *= 0.5,
                    // (Near where they meet, the sheets nearly tangent: met.)
                    None if self.spread([x[0], x[1]], [x[2], x[3]]) <= 0.05 * step => {
                        out.pop();
                        out.push(Self::met(&x));
                        return Some((out, End::Met));
                    }
                    None => {
                        return None;
                    }
                }
            };
            travelled += moved;
            along = s;
            out.push(y);
            x = y;
            // Its two points meeting: a swallowtail's point, the sheets folding into each
            // other. (Approached in steps shorter than what is left, and both taken to their
            // middle where it is a thousandth of a step.)
            let spread = self.spread([y[0], y[1]], [y[2], y[3]]);
            h = (h * 1.5).min(step).min(0.25 * spread.max(1e-4 * step));
            if spread <= 1e-3 * step {
                out.pop();
                out.push(Self::met(&y));
                return Some((out, End::Met));
            }
            // Back at the start, or at it with the sheets swapped.
            if travelled > 3.0 * step && self.point(y[0], y[1]).distance(start) <= 0.75 * step {
                let near = |a: [f64; 2], b: [f64; 2]| self.spread(a, b) <= 2.0 * step;
                let same = near([y[0], y[1]], [seed[0], seed[1]]) && near([y[2], y[3]], [seed[2], seed[3]]);
                let swapped = near([y[0], y[1]], [seed[2], seed[3]]) && near([y[2], y[3]], [seed[0], seed[1]]);
                if same || swapped {
                    // (Ending exactly where it started, unwrapped.)
                    let target = if same { seed } else { [seed[2], seed[3], seed[0], seed[1]] };
                    let unwrap = |v: f64, at: f64, period: f64| v + period * ((at - v) / period).round();
                    let last = [unwrap(target[0], y[0], TAU), unwrap(target[1], y[1], LOOP), unwrap(target[2], y[2], TAU), unwrap(target[3], y[3], LOOP)];
                    *out.last_mut().unwrap() = last;
                    return Some((out, End::Closed(!same)));
                }
            }
        }
        None
    }
}

/// The swept solid's boundary from the product's faces: the curves along which the product
/// runs through itself traced (from pairs of points of a grid on it that come together,
/// apart on it), each face divided along them, the pieces lying within `r` of no point of `Γ`
/// but their own (the rest is covered: inside) sewn together.
#[allow(clippy::too_many_arguments)]
fn trimmed(model: &mut Model, exact: &Exact, patches: &[Patch], sectors: usize, row_ws: &[f64], bands: &Bands, size: f64) -> Result<Shape> {
    let failed = |what: &str| Error::Failed(format!("a torus's sweep: {what}"));
    let tolerance = 1e-11 * size;
    let r = exact.ring.r;
    // The grid: about a 150th of the size apart in space.
    let spacing = (size / 150.0).min(r);
    let nu = ((TAU * (exact.ring.big + r) * 1.5 / spacing).ceil() as usize).clamp(64, 1024);
    // Along t: as far apart as the core's points move.
    let mut travel = 0.0f64;
    let probe = 256;
    for j in 0..probe {
        let (a, b) = (j as f64 / probe as f64, (j + 1) as f64 / probe as f64);
        for i in 0..8 {
            let u = TAU * i as f64 / 8.0;
            travel = travel.max(exact.core(a, u).distance(exact.core(b, u)) * probe as f64);
        }
    }
    let nt = ((travel * 1.5 / spacing).ceil() as usize).clamp(16, 2048);
    let ncap = ((std::f64::consts::PI * r / spacing).ceil() as usize).clamp(8, 256);
    // The w of the grid round the loop.
    let mut ws: Vec<f64> = Vec::new();
    ws.extend((0..ncap).map(|j| 2.0 * j as f64 / ncap as f64));
    ws.extend((0..nt).map(|j| 2.0 + j as f64 / nt as f64));
    ws.extend((0..ncap).map(|j| 3.0 + 2.0 * j as f64 / ncap as f64));
    ws.extend((0..nt).map(|j| 5.0 + j as f64 / nt as f64));
    let nw = ws.len();
    let us: Vec<f64> = (0..nu).map(|i| TAU * i as f64 / nu as f64).collect();
    let samples: Vec<Point> = {
        // (Each row of the offsets from its places at once.)
        let mut out = Vec::with_capacity(nu * nw);
        for &w in &ws {
            let row: Vec<Point> = if (2.0..3.0).contains(&w) || w >= 5.0 {
                let (t, sign) = if w < 3.0 { (w - 2.0, 1.0) } else { (6.0 - w, -1.0) };
                let p = Places::new(exact.place, t);
                us.iter().map(|&u| {
                    let l = local(&exact.ring, &p, u);
                    l.point + l.normal * (sign * r)
                }).collect()
            } else {
                us.iter().map(|&u| exact.point(u, w)).collect()
            };
            out.extend(row);
        }
        out
    };
    let mut gap = 0.0f64;
    for j in 0..nw {
        for i in 0..nu {
            let p = samples[j * nu + i];
            gap = gap.max(p.distance(samples[j * nu + (i + 1) % nu])).max(p.distance(samples[((j + 1) % nw) * nu + i]));
        }
    }
    // Pairs of grid points near one another, apart on the grid.
    let reach = 1.5 * gap;
    let mut cells: Cells<usize> = Cells::new(reach);
    for (k, &p) in samples.iter().enumerate() {
        cells.insert(p, k);
    }
    // (The nearest pair only, of each pair of blocks of the grid four points a side: a
    // crossing through them is found from it, and traced whole. Nearest by distance, then by
    // the pair's places on the grid: the same pair however the rows are shared out.)
    type Nearest = crate::hashing::FastMap<(usize, usize), (f64, usize, usize)>;
    let keep = |nearest: &mut Nearest, key: (usize, usize), found: (f64, usize, usize)| {
        let entry = nearest.entry(key).or_insert(found);
        if found.0.total_cmp(&entry.0).then((found.1, found.2).cmp(&(entry.1, entry.2))).is_lt() {
            *entry = found;
        }
    };
    let (ring, along) = (exact.ring, exact.along);
    let rows: Vec<usize> = (0..nw).collect();
    let by_row = crate::parallel::map(&rows, |&j| {
        let mut nearest = Nearest::default();
        for i in 0..nu {
            let k = j * nu + i;
            let p = samples[k];
            for &(q, l) in cells.near(p, reach) {
                if l <= k {
                    continue;
                }
                let (jl, il) = (l / nu, l % nu);
                // (Close on the grid: not apart.)
                let di = (i as isize - il as isize).rem_euclid(nu as isize).min((il as isize - i as isize).rem_euclid(nu as isize));
                let dj = (j as isize - jl as isize).rem_euclid(nw as isize).min((jl as isize - j as isize).rem_euclid(nw as isize));
                if di <= 2 && dj <= 2 {
                    continue;
                }
                if spread(&ring, along, [us[i], ws[j]], [us[il], ws[jl]]) <= 6.0 * gap {
                    continue;
                }
                let key = ((j / 4) * (nu / 4 + 1) + i / 4, (jl / 4) * (nu / 4 + 1) + il / 4);
                keep(&mut nearest, key, (p.distance(q), k, l));
            }
        }
        nearest
    });
    let mut nearest = Nearest::default();
    for row in by_row {
        for (key, found) in row {
            keep(&mut nearest, key, found);
        }
    }
    let mut candidates: Vec<(f64, usize, usize)> = nearest.into_values().collect();
    candidates.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    // Each traced curve's points, to skip the seeds on it.
    let mut traced: Cells<Pair> = Cells::new(4.0 * gap);
    let mut crossings: Vec<Crossing> = Vec::new();
    let step = (gap * 0.5).min(size / 200.0);
    for &(_, k, l) in &candidates {
        let seed = [us[k % nu], ws[k / nu], us[l % nu], ws[l / nu]];
        // (On a curve traced already: near a point of it, on both sheets.)
        let near = |a: [f64; 2], b: [f64; 2]| exact.spread(a, b) <= 8.0 * gap;
        let known = |seed: &Pair, at: Point| {
            traced.near(at, 4.0 * gap).any(|(_, x)| {
                (near([x[0], x[1]], [seed[0], seed[1]]) && near([x[2], x[3]], [seed[2], seed[3]])) || (near([x[0], x[1]], [seed[2], seed[3]]) && near([x[2], x[3]], [seed[0], seed[1]]))
            })
        };
        if known(&seed, samples[k]) {
            continue;
        }
        let Some(x) = exact.refine(seed, tolerance) else { continue };
        // (Drawn onto the pair of a point with itself.)
        if exact.spread([x[0], x[1]], [x[2], x[3]]) <= 4.0 * gap {
            continue;
        }
        // (Drawn onto a curve traced already.)
        if known(&x, exact.point(x[0], x[1])) {
            continue;
        }
        let Some(crossing) = exact.trace(x, step, tolerance) else {
            return Err(failed("a curve where it runs through itself not followed"));
        };
        for y in &crossing.pairs {
            traced.insert(exact.point(y[0], y[1]), *y);
        }
        crossings.push(crossing);
    }
    // (The tolerance the faces are sewn with: the curves where the product runs through
    // itself are found on each sheet within about the residual over the sine of the sheets'
    // angle, which near where a crossing's points meet is small.)
    let sewing = (1e-6 * size).max(tolerance::LINEAR);
    // Each branch of each crossing cut into runs, one to a face.
    let rows = row_ws.len() - 1;
    let du = TAU / sectors as f64;
    let mut cuts: Vec<Vec<crate::divide::Cut>> = (0..patches.len()).map(|_| Vec::new()).collect();
    for crossing in &crossings {
        for branch in crossing.loops() {
            for (cell, run, open_start, open_end) in loop_runs(exact, &branch, du, sectors, row_ws, tolerance) {
                // (A run along a side of its face, within the tolerance the faces are sewn
                // with, divides off nothing but a sliver: the face's side stands for it.)
                let hugs = run.iter().all(|x| side_distance(exact, x, cell, du, row_ws) <= 0.25 * sewing);
                if hugs {
                    continue;
                }
                let (su, q, k6) = cell;
                let s = su.rem_euclid(sectors as i64) as usize;
                let patch = &patches[s * rows + q];
                let shift_u = (su - s as i64) as f64 * du;
                let shift_w = k6 as f64 * LOOP;
                let band_param = |w: f64| -> f64 {
                    let w = w - shift_w;
                    if w < 2.0 + 1e-12 && patch.w2 <= 2.0 + 1e-12 {
                        w
                    } else if patch.w1 >= 2.0 - 1e-12 && patch.w2 <= 3.0 + 1e-12 {
                        w - 2.0
                    } else if patch.w1 >= 3.0 - 1e-12 && patch.w2 <= 5.0 + 1e-12 {
                        w - 3.0
                    } else {
                        6.0 - w
                    }
                };
                let run = densified(exact, run, 1e-9 * size, tolerance);
                let flat: Vec<Point2> = run.iter().map(|x| Point2::new(x[0] - shift_u, band_param(x[1]))).collect();
                let space: Vec<Point> = run.iter().map(|x| exact.point(x[0], x[1])).collect();
                if let Some(cut) = cut_of(flat, space, open_start, open_end) {
                    cuts[s * rows + q].push(cut);
                }
            }
        }
    }
    let _ = bands;
    // Where a crossing's points meet (a swallowtail's point), the two sides of the curve
    // traced round it on the sheet are one curve in space, which the faces either side must
    // meet along: the face there cut from that point, along its parameters' line leaving
    // the curve's inside, to its side.
    for crossing in crossings.iter().filter(|c| c.closing == Closing::Met) {
        let lp = &crossing.loops()[0];
        let n = lp.len();
        let period = [lp[n - 1][0] - lp[0][0], lp[n - 1][1] - lp[0][1]];
        if period[0].abs() > 1.0 || period[1].abs() > 1.0 {
            continue;
        }
        let polygon: Vec<[f64; 2]> = lp[..n - 1].iter().map(|x| [x[0], x[1]]).collect();
        let m = polygon.len();
        if m < 3 {
            continue;
        }
        for i in [0, crossing.pairs.len() - 1] {
            let at = polygon[i];
            // (Not where it is on a side of its face, within the tolerance the faces are sewn
            // with: the face's side, between the two sides of the curve, stands for the cut.)
            let cell = cell_at(at[0], at[1], du, row_ws);
            if side_distance(exact, &[at[0], at[1], 0.0, 0.0], cell, du, row_ws) <= sewing {
                continue;
            }
            // (Its way there from points a little way off either side: closer, the two sides
            // of the curve may run through each other.)
            let off = |way: isize| -> [f64; 2] {
                let mut j = i as isize;
                for _ in 0..m {
                    j += way;
                    let q = polygon[j.rem_euclid(m as isize) as usize];
                    let q = [q[0] + period[0] * (j.div_euclid(m as isize)) as f64, q[1] + period[1] * (j.div_euclid(m as isize)) as f64];
                    if (q[0] - at[0]).hypot(q[1] - at[1]) >= 1e-3 {
                        return q;
                    }
                }
                at
            };
            let (prev, next) = (off(-1), off(1));
            let tangent = [next[0] - prev[0], next[1] - prev[1]];
            // (The parameters' line most across the curve; its way out of the inside.)
            let axis = if tangent[1].abs() >= tangent[0].abs() { 0 } else { 1 };
            // (Into the inside a little, to cross the curve there.)
            let inside = 1e-4;
            // (Nor where a side of its face is nearer it along that line than that: the cut
            // would run past the side, leaving a sliver between them; the side stands for it.)
            let to_side = if axis == 0 {
                let x = at[0] / du;
                (x - x.round()).abs() * du
            } else {
                let w = at[1].rem_euclid(LOOP);
                row_ws.iter().map(|&b| (w - b).abs()).fold(f64::INFINITY, f64::min)
            };
            if to_side < inside {
                continue;
            }
            let reach = tangent[0].hypot(tangent[1]) * 1e-2;
            let mut probe = at;
            probe[axis] += reach;
            let sign = if winding(&polygon, probe) != 0 { -1.0 } else { 1.0 };
            let (su, q, k6) = cell_at(at[0] + sign * 1e-9 * (axis == 0) as i64 as f64, at[1] + sign * 1e-9 * (axis == 1) as i64 as f64, du, row_ws);
            let sector = su.rem_euclid(sectors as i64) as usize;
            let k = sector * rows + q;
            let patch = &patches[k];
            let shift_u = (su - sector as i64) as f64 * du;
            let shift_w = k6 as f64 * LOOP;
            let Some(surface) = model.surface(patch.face).cloned() else { continue };
            let (u1, u2, v1, v2) = model.face_uv_bounds(patch.face);
            let w = at[1] - shift_w;
            let (v, flips) = match Exact::piece_of(w.rem_euclid(LOOP)) {
                0 => (w, false),
                1 => (w - 2.0, false),
                2 => (w - 3.0, false),
                _ => (6.0 - w, true),
            };
            let u = at[0] - shift_u;
            let over = 1e-6;
            let cut = if axis == 0 {
                let (a, b) = if sign > 0.0 { (u - inside, u2 + over * (u2 - u1)) } else { (u1 - over * (u2 - u1), u + inside) };
                crate::divide::Cut { pcurve: Curve2::Line(Line2::new(Point2::new(0.0, v), Direction2::new(1.0, 0.0))), curve: surface.v_iso(v), first: a, last: b }
            } else {
                let up = (sign > 0.0) != flips;
                let (a, b) = if up { (v - inside, v2 + over * (v2 - v1)) } else { (v1 - over * (v2 - v1), v + inside) };
                crate::divide::Cut { pcurve: Curve2::Line(Line2::new(Point2::new(u, 0.0), Direction2::new(0.0, 1.0))), curve: surface.u_iso(u), first: a, last: b }
            };
            cuts[k].push(cut);
        }
    }
    // The faces divided, and the pieces on the boundary kept.
    let mut pieces: Vec<Shape> = Vec::new();
    for (k, patch) in patches.iter().enumerate() {
        if cuts[k].is_empty() {
            pieces.push(patch.face);
            continue;
        }
        let divided = crate::divide::divide_face(model, patch.face, &cuts[k]).map_err(|e| failed(&format!("a face not divided along where it runs through itself: {e}")))?;
        pieces.extend(divided);
    }
    let near_core = NearCore::new(exact, gap);
    let mut kept = Vec::new();
    for &piece in &pieces {
        let Some(polygons) = super::contour::loop_polygons(model, piece) else { return Err(failed("a piece without pcurves")) };
        let polylines: Vec<Vec<[f64; 2]>> = polygons.iter().map(|p| p.iter().map(|q| [q.x, q.y]).collect()).collect();
        let [a, b] = crate::boolean::interior_uv(&polylines);
        let surface = model.surface(piece).ok_or_else(|| failed("a piece without a surface"))?;
        let x = surface.point(a, b);
        let d = near_core.distance(exact, x) - r;
        if d >= -1e-7 * size {
            kept.push(piece);
        }
    }
    // (The edges cutting made, along the curves where the product runs through itself, are
    // only as accurate as those curves are found: within the sewing tolerance. So that the
    // two sides of a crease closing up where it ends in a smooth surface are sewn as one.)
    let original: std::collections::HashSet<EdgeId> = patches.iter().flat_map(|p| model.unique_subshapes(p.face, NodeKind::Edge)).filter_map(|e| EdgeId::try_from(e.node).ok()).collect();
    for &piece in &kept {
        for edge in model.unique_subshapes(piece, NodeKind::Edge) {
            let Ok(id) = EdgeId::try_from(edge.node) else { continue };
            if !original.contains(&id) && model.tolerance(edge) < sewing {
                model.set_edge_tolerance(id, sewing)?;
                let (a, b) = model.edge_end_vertices(id);
                for v in [a, b] {
                    if model.tolerance(Shape::from(v)) < sewing {
                        model.set_vertex_tolerance(v, sewing)?;
                    }
                }
            }
        }
    }
    let sewn = crate::sew::sew(model, &kept, &crate::sew::SewOptions { tolerance: sewing, cutting: true, non_manifold: false })?;
    // (A connected body carried by a connected motion sweeps a connected solid: one shell
    // round it, the largest, and any others round voids within it.)
    let shells = model.unique_subshapes(sewn, NodeKind::Shell);
    let mut measured = Vec::with_capacity(shells.len());
    for &shell in &shells {
        // (Closed, each edge used once each way: else pieces were missed or misjudged.)
        if !crate::validity::shell_closed(model, shell) {
            return Err(failed("its boundary not closed where it runs through itself"));
        }
        covering_tolerances(model, shell)?;
        let volume = crate::properties::closed_shell_volume(model, shell);
        if !(volume.abs() > 0.0) {
            return Err(failed("a shell of its boundary enclosing nothing"));
        }
        measured.push((shell, volume));
    }
    measured.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
    let outer = crate::properties::bounding_box(model, measured[0].0);
    let solid = model.new_empty(NodeKind::Solid);
    for (i, &(shell, volume)) in measured.iter().enumerate() {
        if i > 0 {
            let b = crate::properties::bounding_box(model, shell);
            let within = b.min.x >= outer.min.x && b.min.y >= outer.min.y && b.min.z >= outer.min.z && b.max.x <= outer.max.x && b.max.y <= outer.max.y && b.max.z <= outer.max.z;
            if !within {
                return Err(failed("its boundary sewn into shells apart"));
            }
        }
        // (The outer shell facing out, the voids' in.)
        let out = (i == 0) == (volume > 0.0);
        model.add(solid, if out { shell } else { shell.reversed() })?;
    }
    if !(crate::properties::volume(model, solid).mass > 0.0) {
        return Err(failed("its boundary encloses nothing"));
    }
    Ok(solid)
}

/// Each edge's tolerance raised to cover how far its faces' pcurves, on their surfaces, are
/// from its curve at equal parameters (the curves where the product runs through itself,
/// fitted on each sheet, and joined by sewing), and its vertices' to cover the edge's.
fn covering_tolerances(model: &mut Model, shell: Shape) -> Result<()> {
    use crate::geometry::ParametricCurve;
    use crate::topology::CoEdgeId;
    let mut raised: Vec<(EdgeId, f64)> = Vec::new();
    for face in model.unique_subshapes(shell, NodeKind::Face) {
        let Some(surface) = model.surface(face).cloned() else { continue };
        for wire in model.children(Shape { orientation: Orientation::Forward, ..face }) {
            for coedge in model.children(wire) {
                let Ok(id) = CoEdgeId::try_from(coedge.node) else { continue };
                let edge: EdgeId = model[id].edge;
                let Some((pcurve, first, last)) = model.effective_pcurve(id) else { continue };
                // (A degenerate edge: its vertex.)
                let curve = model.edge_curve(Shape::from(edge)).map(|c| c.0);
                let pole = model.point(Shape::from(model.edge_end_vertices(edge).0));
                let mut gap = 0.0f64;
                for i in 0..=32 {
                    let t = first + (last - first) * i as f64 / 32.0;
                    let uv = ParametricCurve::point(&pcurve, t);
                    gap = gap.max(surface.point(uv.x, uv.y).distance(curve.as_ref().map_or(pole, |c| c.point(t))));
                }
                if gap > model.tolerance(Shape::from(edge)) {
                    raised.push((edge, gap * 1.5));
                }
            }
        }
    }
    for (edge, tolerance) in raised {
        if tolerance > model.tolerance(Shape::from(edge)) {
            model.set_edge_tolerance(edge, tolerance)?;
            let (a, b) = model.edge_end_vertices(edge);
            for v in [a, b] {
                if model.tolerance(Shape::from(v)) < tolerance {
                    model.set_vertex_tolerance(v, tolerance)?;
                }
            }
        }
    }
    Ok(())
}

/// A face of the product (in `(sector unwrapped, row, loop unwrapped)`).
type Cell = (i64, usize, i64);

/// A branch of a crossing cut where it crosses the faces' sides: each run with its face,
/// and whether it starts and ends on a side (not at a point where the crossing closes or its
/// points meet).
fn runs(exact: &Exact, branch: &[Pair], du: f64, sectors: usize, row_ws: &[f64], tolerance: f64) -> Vec<(Cell, Vec<Pair>, bool, bool)> {
    let rows = row_ws.len() - 1;
    let cell_of = |x: &Pair, dir: [f64; 2]| -> Cell {
        // (On a side, the face the branch goes into.)
        let nudge = 1e-9;
        let (u, w) = (x[0] + dir[0] * nudge, x[1] + dir[1] * nudge);
        let su = (u / du).floor() as i64;
        let k6 = (w / LOOP).floor() as i64;
        let wl = w - k6 as f64 * LOOP;
        let q = row_ws.partition_point(|&v| v <= wl).saturating_sub(1).min(rows - 1);
        (su, q, k6)
    };
    let bounds = |c: Cell| -> (f64, f64, f64, f64) {
        let (su, q, k6) = c;
        (su as f64 * du, (su + 1) as f64 * du, k6 as f64 * LOOP + row_ws[q], k6 as f64 * LOOP + row_ws[q + 1])
    };
    let _ = sectors;
    let mut out = Vec::new();
    if branch.len() < 2 {
        return out;
    }
    let first_dir = [branch[1][0] - branch[0][0], branch[1][1] - branch[0][1]];
    let mut cell = cell_of(&branch[0], first_dir);
    let mut current = vec![branch[0]];
    let mut open_start = false;
    for i in 1..branch.len() {
        let target = branch[i];
        let mut from = *current.last().unwrap();
        loop {
            let (u1, u2, w1, w2) = bounds(cell);
            let (dx, dy) = (target[0] - from[0], target[1] - from[1]);
            // The fraction of the step where it leaves the face, and across which side.
            let mut exit: Option<(f64, usize, f64, (i64, i64))> = None;
            let mut consider = |f: f64, axis: usize, value: f64, step: (i64, i64)| {
                if f > 1e-12 && f <= 1.0 && exit.is_none_or(|e| f < e.0) {
                    exit = Some((f, axis, value, step));
                }
            };
            if dx > 0.0 {
                consider((u2 - from[0]) / dx, 0, u2, (1, 0));
            } else if dx < 0.0 {
                consider((u1 - from[0]) / dx, 0, u1, (-1, 0));
            }
            if dy > 0.0 {
                consider((w2 - from[1]) / dy, 1, w2, (0, 1));
            } else if dy < 0.0 {
                consider((w1 - from[1]) / dy, 1, w1, (0, -1));
            }
            let Some((f, axis, value, (su_step, q_step))) = exit else {
                current.push(target);
                break;
            };
            let guess = [from[0] + f * dx, from[1] + f * dy, from[2] + f * (target[2] - from[2]), from[3] + f * (target[3] - from[3])];
            // (Corrected onto the crossing, but not where the sheets are so nearly tangent
            // that the correction runs off along them: within the step.)
            let reach = (dx.hypot(dy)).max(1e-9);
            let mut crossing = match exact.correct(guess, Some((axis, value)), tolerance) {
                Some(c) if (c[0] - guess[0]).hypot(c[1] - guess[1]) <= reach && (c[2] - guess[2]).hypot(c[3] - guess[3]) <= reach => c,
                _ => guess,
            };
            crossing[axis] = value;
            current.push(crossing);
            out.push((cell, std::mem::take(&mut current), open_start, true));
            open_start = true;
            let (su, q, k6) = cell;
            cell = if q_step == 0 {
                (su + su_step, q, k6)
            } else if q_step > 0 {
                if q + 1 == rows { (su, 0, k6 + 1) } else { (su, q + 1, k6) }
            } else if q == 0 {
                (su, rows - 1, k6 - 1)
            } else {
                (su, q - 1, k6)
            };
            current.push(crossing);
            from = crossing;
        }
    }
    if current.len() >= 2 {
        out.push((cell, current, open_start, false));
    }
    out
}

/// How far in space `x`'s point (its first sheet's) is from the nearest side of `cell`.
fn side_distance(exact: &Exact, x: &Pair, cell: Cell, du: f64, row_ws: &[f64]) -> f64 {
    let (su, q, k6) = cell;
    let (u1, u2) = (su as f64 * du, (su + 1) as f64 * du);
    let (w1, w2) = (k6 as f64 * LOOP + row_ws[q], k6 as f64 * LOOP + row_ws[q + 1]);
    let p = exact.point(x[0], x[1]);
    [exact.point(u1, x[1]), exact.point(u2, x[1]), exact.point(x[0], w1), exact.point(x[0], w2)].iter().map(|q| q.distance(p)).fold(f64::INFINITY, f64::min)
}

/// The face of the product holding `(u, w)`.
fn cell_at(u: f64, w: f64, du: f64, row_ws: &[f64]) -> Cell {
    let rows = row_ws.len() - 1;
    let su = (u / du).floor() as i64;
    let k6 = (w / LOOP).floor() as i64;
    let wl = w - k6 as f64 * LOOP;
    let q = row_ws.partition_point(|&v| v <= wl).saturating_sub(1).min(rows - 1);
    (su, q, k6)
}

/// How often a closed polygon winds round a point.
fn winding(polygon: &[[f64; 2]], p: [f64; 2]) -> i32 {
    let mut wn = 0;
    for i in 0..polygon.len() {
        let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
        let cross = (b[0] - a[0]) * (p[1] - a[1]) - (p[0] - a[0]) * (b[1] - a[1]);
        if a[1] <= p[1] {
            if b[1] > p[1] && cross > 0.0 {
                wn += 1;
            }
        } else if b[1] <= p[1] && cross < 0.0 {
            wn -= 1;
        }
    }
    wn
}

/// [`runs`] of a closed curve: the runs at its two ends one, where it crosses a face's sides.
fn loop_runs(exact: &Exact, closed: &[Pair], du: f64, sectors: usize, row_ws: &[f64], tolerance: f64) -> Vec<(Cell, Vec<Pair>, bool, bool)> {
    let mut out = runs(exact, closed, du, sectors, row_ws, tolerance);
    if out.len() < 2 {
        return out;
    }
    let (first, last) = (closed[0], closed[closed.len() - 1]);
    let periods = [((last[0] - first[0]) / TAU).round(), ((last[1] - first[1]) / LOOP).round()];
    let last_run = out.pop().unwrap();
    let first_run = out.remove(0);
    let sectors_per = sectors as i64;
    let shifted = (first_run.0 .0 + periods[0] as i64 * sectors_per, first_run.0 .1, first_run.0 .2 + periods[1] as i64);
    if shifted != last_run.0 {
        // (Not the same face: the curve closes on a side between them, which both end on.)
        out.insert(0, (first_run.0, first_run.1, true, first_run.3));
        out.push((last_run.0, last_run.1, last_run.2, true));
        return out;
    }
    let mut run = last_run.1;
    run.extend(first_run.1.iter().skip(1).map(|x| [x[0] + periods[0] * TAU, x[1] + periods[1] * LOOP, x[2], x[3]]));
    out.push((last_run.0, run, last_run.2, first_run.3));
    out
}

/// `run` with points of the crossing put between its points until the curve through them
/// (as [`cut_of`] fits it) lies within `within` of the crossing's points between them.
fn densified(exact: &Exact, mut run: Vec<Pair>, within: f64, tolerance: f64) -> Vec<Pair> {
    use crate::geometry::ParametricCurve;
    for _ in 0..12 {
        let space: Vec<Point> = run.iter().map(|x| exact.point(x[0], x[1])).collect();
        // (Through the face's parameters' lengths along it, as [`cut_of`] fits it.)
        let mut params = vec![0.0];
        for i in 1..space.len() {
            params.push(params[i - 1] + (run[i][0] - run[i - 1][0]).hypot(run[i][1] - run[i - 1][1]).max(1e-15));
        }
        let Ok(curve) = fit::interpolate_with_parameters(&space, &params) else { return run };
        let mut out = vec![run[0]];
        let mut added = false;
        for i in 1..run.len() {
            let (a, b) = (run[i - 1], run[i]);
            if space[i].distance(space[i - 1]) > 1e3 * tolerance || (a[0] - b[0]).hypot(a[1] - b[1]) > 1e-6 {
                let guess = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2]), 0.5 * (a[3] + b[3])];
                // (Near where the crossing's points meet the sheets are nearly tangent, and the
                // guess, close enough, is taken as it is.)
                let corrected = exact.correct(guess, None, tolerance).or_else(|| (exact.residual(&guess).length() <= 0.1 * within).then_some(guess));
                if let Some(m) = corrected {
                    // (Its distance from the curve: the foot by Newton's steps from the middle.)
                    let p = exact.point(m[0], m[1]);
                    let mut t = 0.5 * (params[i - 1] + params[i]);
                    for _ in 0..8 {
                        let (c, d) = curve.d1(t);
                        let dd = d.dot(d);
                        if !(dd > 0.0) {
                            break;
                        }
                        t = (t - (c - p).dot(d) / dd).clamp(params[i - 1], params[i]);
                    }
                    if curve.point(t).distance(p) > within {
                        out.push(m);
                        added = true;
                    }
                }
            }
            out.push(b);
        }
        run = out;
        if !added {
            break;
        }
    }
    run
}

/// A cut along a run: its points in the face's parameters and in space, through both with
/// the same parameters (the length along it in space), lengthened a little past the face's
/// sides where it crosses them.
fn cut_of(mut flat: Vec<Point2>, mut space: Vec<Point>, open_start: bool, open_end: bool) -> Option<crate::divide::Cut> {
    use crate::geometry::curve::Curve;
    // (Points closer than a hair dropped.)
    let mut keep = vec![true; flat.len()];
    for i in 1..flat.len() {
        if space[i].distance(space[i - 1]) <= 1e-12 && flat[i].distance(flat[i - 1]) <= 1e-12 {
            keep[i] = false;
        }
    }
    let mut k = 0;
    flat.retain(|_| {
        k += 1;
        keep[k - 1]
    });
    k = 0;
    space.retain(|_| {
        k += 1;
        keep[k - 1]
    });
    if flat.len() < 2 {
        return None;
    }
    let lengthen = |flat: &mut Vec<Point2>, space: &mut Vec<Point>, at_end: bool| {
        let n = flat.len();
        let (a, b) = if at_end { (n - 2, n - 1) } else { (1, 0) };
        let d2 = flat[b] - flat[a];
        let d3 = space[b] - space[a];
        let length = d2.length();
        if !(length > 0.0) {
            return;
        }
        let f = 1e-5 / length;
        let (p2, p3) = (flat[b] + d2 * f, space[b] + d3 * f);
        if at_end {
            flat.push(p2);
            space.push(p3);
        } else {
            flat.insert(0, p2);
            space.insert(0, p3);
        }
    };
    if open_start {
        lengthen(&mut flat, &mut space, false);
    }
    if open_end {
        lengthen(&mut flat, &mut space, true);
    }
    // (Through the lengths along it in the face's parameters: the curve in space may turn
    // back where it runs through a point where a crossing's points meet.)
    let mut params = vec![0.0];
    for i in 1..space.len() {
        params.push(params[i - 1] + flat[i].distance(flat[i - 1]).max(1e-15));
    }
    let pcurve = fit::interpolate_with_parameters(&flat, &params).ok()?;
    let curve = fit::interpolate_with_parameters(&space, &params).ok()?;
    Some(crate::divide::Cut { pcurve: Curve2::BSpline(pcurve), curve: Curve::BSpline(curve), first: params[0], last: *params.last().unwrap() })
}

/// The distance from points to `Γ`, from a grid on it refined by Newton's steps.
struct NearCore {
    cells: Cells<(f64, f64)>,
    side: f64,
}

impl NearCore {
    fn new(exact: &Exact, gap: f64) -> NearCore {
        let r = exact.ring.r;
        let side = r + 4.0 * gap;
        let mut cells = Cells::new(side);
        let nu = ((TAU * exact.ring.big / gap).ceil() as usize).clamp(64, 2048);
        let mut travel = 0.0f64;
        for j in 0..64 {
            let (a, b) = (j as f64 / 64.0, (j + 1) as f64 / 64.0);
            for i in 0..8 {
                let u = TAU * i as f64 / 8.0;
                travel = travel.max(exact.core(a, u).distance(exact.core(b, u)) * 64.0);
            }
        }
        let nt = ((travel / gap).ceil() as usize).clamp(16, 4096);
        for j in 0..=nt {
            let t = j as f64 / nt as f64;
            let m = (exact.place)(t);
            for i in 0..nu {
                let u = TAU * i as f64 / nu as f64;
                cells.insert(exact.ring.core(u).transformed(&m), (t, u));
            }
        }
        NearCore { cells, side }
    }

    fn distance(&self, exact: &Exact, x: Point) -> f64 {
        let mut near: Vec<(f64, (f64, f64))> = self.cells.near(x, self.side).map(|(p, tu)| (p.distance(x), *tu)).collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut best = near.first().map_or(f64::INFINITY, |n| n.0);
        // (The nearest few, apart from one another, refined.)
        let mut starts: Vec<(f64, f64)> = Vec::new();
        for &(_, (t, u)) in &near {
            if starts.len() >= 6 {
                break;
            }
            if starts.iter().any(|&(t2, u2)| (t - t2).abs() < 0.02 && apart([u, 0.0], [u2, 0.0]) < 0.1) {
                continue;
            }
            starts.push((t, u));
        }
        for (mut t, mut u) in starts {
            for _ in 0..30 {
                let p = Places::new(exact.place, t);
                let (g, gt) = p.moved(exact.ring.core(u));
                let gu = exact.ring.core_tangent(u).transformed(&p.at);
                let e = x - g;
                // Gauss-Newton on |x − Γ|², t kept within [0, 1].
                let (a11, a12, a22) = (gt.dot(gt), gt.dot(gu), gu.dot(gu));
                let (b1, b2) = (e.dot(gt), e.dot(gu));
                let det = a11 * a22 - a12 * a12;
                if !(det.abs() > 1e-300) {
                    break;
                }
                let (dt, du) = ((b1 * a22 - b2 * a12) / det, (a11 * b2 - a12 * b1) / det);
                let (nt, nu) = ((t + dt).clamp(0.0, 1.0), u + du);
                let done = (nt - t).abs() < 1e-14 && du.abs() < 1e-14;
                t = nt;
                u = nu;
                if done {
                    break;
                }
            }
            best = best.min(exact.core(t, u).distance(x));
        }
        best
    }
}
