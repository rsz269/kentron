//! Local differential properties of curves and surfaces: tangents, curvature, normals.

use crate::math::{Direction, Direction2, Point2, Vector2};

use super::curve2::Curve2;
use super::parametric::{ParametricCurve, ParametricSurface};
use super::surface::Surface;

/// Where `f` changes sign over the curve's domain (a window round 0 for unbounded
/// curves), each with the sampling step; none if `f` vanishes everywhere.
fn roots(curve: &Curve2, f: &dyn Fn(f64) -> f64) -> Vec<(f64, f64)> {
    let (mut a, mut b) = (curve.first_parameter(), curve.last_parameter());
    if !(a.is_finite() && a.abs() < 1e50) {
        a = -60.0;
    }
    if !(b.is_finite() && b.abs() < 1e50) {
        b = 60.0;
    }
    let period = curve.period().filter(|_| curve.is_periodic());
    const N: usize = 720;
    let h = (b - a) / N as f64;
    // A periodic curve is sampled half a step off, so that roots at its origin fall
    // between samples.
    let shift = if period.is_some() { -0.5 * h } else { 0.0 };
    let (lo, hi) = (a + shift, b + shift);
    let mut ts: Vec<f64> = (0..=N).map(|i| lo + h * i as f64).collect();
    // The knots are sampled too: `f` (from derivatives) may jump there, changing sign at
    // the knot itself, where a root is then reported exactly.
    let mut knots: Vec<f64> = Vec::new();
    for k in curve.breaks() {
        match period.filter(|&p| p > 0.0) {
            Some(p) => {
                let mut t = k + ((lo - k) / p).ceil() * p;
                while t < hi {
                    if t > lo {
                        knots.push(t);
                    }
                    t += p;
                }
            }
            None if k > lo && k < hi => knots.push(k),
            None => {}
        }
    }
    ts.extend(&knots);
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    let n = ts.len() - 1;
    let fs: Vec<f64> = ts.iter().map(|&t| f(t)).collect();
    let scale = fs.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    if !(scale > 1e-12) {
        return Vec::new();
    }
    let mut out: Vec<(f64, f64)> = Vec::new();
    for i in 0..=n {
        // A root right at a sample (where the sign changes across it).
        if fs[i] == 0.0 && i > 0 && i < n && fs[i - 1] * fs[i + 1] < 0.0 {
            out.push((ts[i], h));
            continue;
        }
        if i == n {
            break;
        }
        let (f0, f1) = (fs[i], fs[i + 1]);
        if !(f0 * f1 < 0.0) {
            continue;
        }
        let (mut s, mut t, mut fs0) = (ts[i], ts[i + 1], f0);
        for _ in 0..100 {
            let m = 0.5 * (s + t);
            let fm = f(m);
            if fm == 0.0 {
                (s, t) = (m, m);
                break;
            }
            if (fm < 0.0) == (fs0 < 0.0) {
                (s, fs0) = (m, fm);
            } else {
                t = m;
            }
        }
        // Converged onto an end of a curve that is not periodic: `f` there is evaluated
        // beyond a knot at the end (a trimmed B-spline's), on the side the curve does not
        // run, and its sign change is no root.
        let near = |x: f64, e: f64| (x - e).abs() <= 4.0 * f64::EPSILON * e.abs().max(1.0);
        if period.is_none() && ((s == a && near(t, a)) || (t == b && near(s, b))) {
            continue;
        }
        // Converged onto a knot: the sign changes there.
        let mut root = knots.iter().copied().find(|&k| s <= k && k <= t).unwrap_or(0.5 * (s + t));
        if let Some(p) = period {
            root = a + (root - a).rem_euclid(p);
            if (root - (a + p)).abs() <= 1e-12 * p {
                root = a;
            }
        }
        // Exactly at a domain end, a root is at the end.
        if root.abs() <= 1e-12 {
            root = 0.0;
        }
        out.push((root, h));
    }
    out.sort_by(|x, y| x.0.total_cmp(&y.0));
    out.dedup_by(|x, y| (x.0 - y.0).abs() <= 1e-9);
    out
}

/// Local properties of a 2D curve at one parameter. Quantities that are undefined there
/// (a tangent where the derivatives vanish, a normal or center of curvature where the
/// curvature is zero) are `None`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurvePoint2 {
    pub parameter: f64,
    pub point: Point2,
    pub d1: Vector2,
    pub d2: Vector2,
    /// The unit tangent, from the first non-vanishing derivative.
    pub tangent: Option<Direction2>,
    /// Unsigned curvature (0 if the tangent is undefined).
    pub curvature: f64,
    /// The principal normal, pointing towards the center of curvature.
    pub normal: Option<Direction2>,
    pub center_of_curvature: Option<Point2>,
}

/// A surface normal, possibly estimated.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SurfaceNormal {
    /// The normal from the first derivatives.
    Regular(Direction),
    /// The first derivatives are parallel or vanish there (e.g. at the pole of a sphere);
    /// the normal is the limit from higher derivatives or nearby points.
    Singular(Direction),
}

impl SurfaceNormal {
    pub fn direction(&self) -> Direction {
        match *self {
            Self::Regular(d) | Self::Singular(d) => d,
        }
    }
}

/// The normal of `surface` at `(u, v)`, estimated at singular points; `None` if it cannot
/// be determined. Derivatives shorter than `tolerance` count as vanishing.
pub fn surface_normal(surface: &Surface, u: f64, v: f64, tolerance: f64) -> Option<SurfaceNormal> {
    let (_, du, dv) = surface.d1(u, v);
    let n = du.cross(dv);
    if du.length() > tolerance && dv.length() > tolerance && n.length() > tolerance * du.length().max(dv.length()) {
        return Direction::try_from_vector(n).map(SurfaceNormal::Regular);
    }
    // Singular: the normal of nearby points, stepping into the domain.
    let (u0, u1, v0, v1) = surface.bounds();
    let inward = |x: f64, lo: f64, hi: f64, h: f64| if x + h <= hi || !hi.is_finite() { x + h } else if x - h >= lo { x - h } else { x };
    for h in [1e-8, 1e-6, 1e-4, 1e-3] {
        let (un, vn) = (inward(u, u0, u1, h), inward(v, v0, v1, h));
        for (uu, vv) in [(u, vn), (un, v), (un, vn)] {
            let (_, a, b) = surface.d1(uu, vv);
            let m = a.cross(b);
            if m.length() > tolerance * a.length().max(b.length()) && m.length() > 0.0 {
                return Direction::try_from_vector(m).map(SurfaceNormal::Singular);
            }
        }
    }
    None
}

/// The unit normal of `surface` at `(u, v)`; where the parametrisation is singular, its limit
/// from inside the domain, `None` where there is none (a cone's apex).
pub fn estimated_normal(surface: &Surface, u: f64, v: f64) -> Option<Direction> {
    struct View<'a>(&'a Surface);
    impl crate::pieces::set36::LocalSurface for View<'_> {
        fn bounds(&self) -> (f64, f64, f64, f64) {
            // (No bounds where the surface closes on itself: it goes on there.)
            let (u0, u1, v0, v1) = self.0.bounds();
            let side = |bound: f64, periodic: bool, end: f64| if periodic { end } else { super::ranged::unbounded(bound) };
            let (pu, pv) = (self.0.is_u_periodic(), self.0.is_v_periodic());
            (side(u0, pu, f64::NEG_INFINITY), side(u1, pu, f64::INFINITY), side(v0, pv, f64::NEG_INFINITY), side(v1, pv, f64::INFINITY))
        }
        fn d1(&self, u: f64, v: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
            let (p, a, b) = self.0.d1(u, v);
            ([p.x, p.y, p.z], [a.x, a.y, a.z], [b.x, b.y, b.z])
        }
    }
    // (Where the two derivatives are of like size and well apart, simply across them.)
    let (_, a, b) = surface.d1(u, v);
    let (la, lb) = (a.length(), b.length());
    if la.min(lb) > 1e-6 * la.max(lb).max(1.0) && a.cross(b).length() > 1e-6 * la * lb {
        return Direction::try_from_vector(a.cross(b));
    }
    let n = crate::pieces::set36::limit_normal(&View(surface), u, v)?;
    Direction::try_from_vector(crate::math::Vector::new(n[0], n[1], n[2]))
}

/// The principal curvatures of a surface at a point, with their directions: signed along
/// the surface's normal `S_u × S_v` (positive where the surface bends towards it).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceCurvatures {
    pub max: f64,
    pub min: f64,
    pub max_direction: Direction,
    pub min_direction: Direction,
    pub mean: f64,
    pub gaussian: f64,
}

/// Local properties of a surface at one parameter pair, to the second derivatives.
/// Quantities undefined there are `None`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfacePoint {
    pub u: f64,
    pub v: f64,
    pub derivatives: super::SurfaceD2,
    /// The unit normal along `S_u × S_v`: none where a first derivative vanishes or the two
    /// are parallel.
    pub normal: Option<Direction>,
    /// None where the normal is undefined.
    pub curvatures: Option<SurfaceCurvatures>,
}

/// The local differential properties of `surface` at `(u, v)`: its derivatives to the
/// second order, the unit normal `S_u × S_v` (none where a first derivative vanishes or the
/// two are parallel within `tolerance`), and the principal curvatures with their directions
/// and the mean and Gaussian curvature from the first and second fundamental forms,
/// signed along the normal (none where the normal or a tangent along u or v is undefined).
/// Where the surface bends alike all ways the two directions are any two square to each other.
pub fn surface_point(surface: &Surface, u: f64, v: f64, tolerance: f64) -> SurfacePoint {
    let d = surface.d2(u, v);
    let xyz = |q: crate::math::Vector| [q.x, q.y, q.z];
    let direction = |a: [f64; 3]| Direction::try_from_vector(crate::math::Vector::new(a[0], a[1], a[2]));
    let (normal, curvatures) = crate::pieces::set6::normal_and_curvatures(xyz(d.du), xyz(d.dv), xyz(d.duu), xyz(d.duv), xyz(d.dvv), tolerance);
    let curvatures = curvatures.and_then(|c| {
        Some(SurfaceCurvatures { max: c.max, min: c.min, max_direction: direction(c.max_direction)?, min_direction: direction(c.min_direction)?, mean: c.mean, gaussian: c.gaussian })
    });
    SurfacePoint { u, v, derivatives: d, normal: normal.and_then(direction), curvatures }
}

