//! B-spline curves through or near given points.

use crate::error::{Error, Result};

use super::bspline::BSplineCurve;
use super::control::ControlPoint;
use super::parametric::ParametricCurve;
use super::Continuity;

/// Solves the square system `rows · x = rhs` (three right-hand sides) by Gaussian
/// elimination with partial pivoting; `None` if it is singular.
fn solve_dense(rows: Vec<Vec<f64>>, rhs: Vec<[f64; 3]>) -> Option<Vec<[f64; 3]>> {
    let n = rhs.len();
    let mut many = solve_dense_many(rows, vec![rhs])?;
    debug_assert_eq!(many[0].len(), n);
    many.pop()
}

/// [`solve_dense`] for several sets of three right-hand sides at once (`rhs[s][row]`), the
/// matrix eliminated once: each set's solution the same as solved alone. (Each pivot row is
/// subtracted only as far as its last non-zero entry: past it, it changes nothing, which
/// makes banded systems, as least-squares B-spline fits give, cheap.)
fn solve_dense_many(mut rows: Vec<Vec<f64>>, mut rhs: Vec<Vec<[f64; 3]>>) -> Option<Vec<Vec<[f64; 3]>>> {
    let n = rows.len();
    for col in 0..n {
        let pivot = (col..n).max_by(|&a, &b| rows[a][col].abs().total_cmp(&rows[b][col].abs()))?;
        if rows[pivot][col].abs() < 1e-300 {
            return None;
        }
        rows.swap(col, pivot);
        for set in &mut rhs {
            set.swap(col, pivot);
        }
        let end = (col..n).rev().find(|&k| rows[col][k] != 0.0).map_or(col + 1, |k| k + 1);
        for r in col + 1..n {
            let f = rows[r][col] / rows[col][col];
            if f == 0.0 {
                continue;
            }
            let (above, below) = rows.split_at_mut(r);
            let (pivot_row, row) = (&above[col], &mut below[0]);
            for k in col..end {
                row[k] -= f * pivot_row[k];
            }
            for set in &mut rhs {
                let from = set[col];
                for d in 0..3 {
                    set[r][d] -= f * from[d];
                }
            }
        }
    }
    let mut solutions = Vec::with_capacity(rhs.len());
    for set in &rhs {
        let mut x = vec![[0.0; 3]; n];
        for r in (0..n).rev() {
            for d in 0..3 {
                let s: f64 = (r + 1..n).map(|k| rows[r][k] * x[k][d]).sum();
                x[r][d] = (set[r][d] - s) / rows[r][r];
            }
        }
        solutions.push(x);
    }
    Some(solutions)
}

/// The least-squares B-spline of `degree` with `m` poles through the first and last of
/// `q` (at `params`, from 0 to 1) and near the others (The NURBS Book, A9.7).
fn least_squares<P: ControlPoint>(q: &[[f64; 3]], params: &[f64], degree: usize, m: usize) -> Option<BSplineCurve<P>> {
    least_squares_with_knots(q, params, degree, knots_for(params, degree, m))
}

/// The least-squares B-spline of `degree` on flat knots `flat` (clamped, spanning
/// `params`) through the first and last of `q` and near the others.
pub(crate) fn least_squares_with_knots<P: ControlPoint>(q: &[[f64; 3]], params: &[f64], degree: usize, flat: Vec<f64>) -> Option<BSplineCurve<P>> {
    faired_least_squares(q, params, degree, flat, &[])
}

/// The least-squares B-spline of [`least_squares_with_knots`], faired: plus, for each
/// `(order, weight)` of `fairing`, `weight` times the integral of the square of the curve's
/// derivative of that order (as a share of the fit's own size: 1 weighs them alike).
fn faired_least_squares<P: ControlPoint>(q: &[[f64; 3]], params: &[f64], degree: usize, flat: Vec<f64>, fairing: &[(usize, f64)]) -> Option<BSplineCurve<P>> {
    let system = Normal::new(&params[..q.len().min(params.len())], degree, &flat)?;
    let (m, p) = (system.m, degree);
    let first = q[0];
    let last = q[q.len() - 1];
    let mut a = system.a.clone();
    let mut b = system.rhs(q);
    let inner = m - 2;
    let interior = if inner > 0 {
        let fit_size: f64 = (0..inner).map(|i| a[i][i]).sum();
        for &(order, weight) in fairing {
            if weight <= 0.0 || order > p {
                continue;
            }
            let gram = derivative_gram(&flat, p, order);
            let size: f64 = (1..m - 1).map(|i| gram[i][i]).sum();
            if !(size > 0.0) {
                continue;
            }
            let w = weight * fit_size / size;
            for i in 0..inner {
                for j in 0..inner {
                    a[i][j] += w * gram[i + 1][j + 1];
                }
                for c in 0..3 {
                    b[i][c] -= w * (gram[i + 1][0] * first[c] + gram[i + 1][m - 1] * last[c]);
                }
            }
        }
        solve_dense(a, b)?
    } else {
        Vec::new()
    };
    curve_of(first, interior, last, &flat, p)
}

/// The curve of degree `p` on flat knots `flat` with poles `first`, `interior` and `last`.
fn curve_of<P: ControlPoint>(first: [f64; 3], interior: Vec<[f64; 3]>, last: [f64; 3], flat: &[f64], p: usize) -> Option<BSplineCurve<P>> {
    let mut poles = Vec::with_capacity(interior.len() + 2);
    poles.push(first);
    poles.extend(interior);
    poles.push(last);
    let (knots, multiplicities) = super::knots::group(flat);
    BSplineCurve::try_new(poles.into_iter().map(P::from_coords).collect(), knots, multiplicities, p).ok()
}

/// The normal equations of a least-squares B-spline fit at `params` (degree `p`, flat knots,
/// `m` poles, the end ones fixed at the end points): the basis functions at each interior
/// parameter (non-zero over `p + 1` poles from its span's first) and the matrix of the
/// interior poles, alike for every set of points fitted at those parameters.
struct Normal {
    m: usize,
    /// For each parameter, the index of the first pole its basis functions reach, and them.
    bases: Vec<(usize, Vec<f64>)>,
    a: Vec<Vec<f64>>,
}

impl Normal {
    fn new(params: &[f64], p: usize, flat: &[f64]) -> Option<Normal> {
        let m = flat.len().checked_sub(p + 1)?;
        if flat.windows(2).any(|w| w[1] < w[0]) || m < 2 {
            return None;
        }
        let n = params.len();
        let bases: Vec<(usize, Vec<f64>)> = params
            .iter()
            .map(|&t| {
                let span = (p..m).rev().find(|&k| flat[k] <= t && flat[k] < flat[k + 1]).unwrap_or(p).min(m - 1);
                let mut b = crate::geometry::bspline::basis_derivatives(flat, span, t, p, 0);
                (span - p, b.swap_remove(0))
            })
            .collect();
        // (Each product added only where both basis functions are non-zero: zero ones add
        // nothing.)
        let inner = m - 2;
        let mut a = vec![vec![0.0; inner]; inner];
        for (from, values) in bases.iter().take(n.saturating_sub(1)).skip(1) {
            for (x, &ni) in values.iter().enumerate() {
                let Some(i) = (from + x).checked_sub(1).filter(|&i| i < inner) else { continue };
                if ni == 0.0 {
                    continue;
                }
                for (y, &nj) in values.iter().enumerate() {
                    if let Some(j) = (from + y).checked_sub(1).filter(|&j| j < inner) {
                        a[i][j] += ni * nj;
                    }
                }
            }
        }
        Some(Normal { m, bases, a })
    }

    /// The right-hand sides for the points `q` (one at each parameter).
    fn rhs(&self, q: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let (m, n) = (self.m, q.len());
        let inner = m - 2;
        let (first, last) = (q[0], q[n - 1]);
        let mut b = vec![[0.0; 3]; inner];
        for (k, (from, values)) in self.bases.iter().enumerate().take(n - 1).skip(1) {
            let at = |pole: usize| pole.checked_sub(*from).and_then(|x| values.get(x)).copied().unwrap_or(0.0);
            let r: [f64; 3] = std::array::from_fn(|c| q[k][c] - at(0) * first[c] - at(m - 1) * last[c]);
            for (x, &ni) in values.iter().enumerate() {
                let Some(i) = (from + x).checked_sub(1).filter(|&i| i < inner) else { continue };
                if ni == 0.0 {
                    continue;
                }
                for c in 0..3 {
                    b[i][c] += ni * r[c];
                }
            }
        }
        b
    }
}

/// [`least_squares_with_knots`] for several sets of points at the same parameters: the
/// normal equations made and eliminated once, each curve the same as fitted alone.
fn least_squares_alike<P: ControlPoint>(rows: &[Vec<[f64; 3]>], params: &[f64], degree: usize, flat: &[f64]) -> Option<Vec<BSplineCurve<P>>> {
    let count = rows.iter().map(Vec::len).min()?;
    let system = Normal::new(&params[..count.min(params.len())], degree, flat)?;
    let interiors = if system.m > 2 {
        solve_dense_many(system.a.clone(), rows.iter().map(|q| system.rhs(q)).collect())?
    } else {
        vec![Vec::new(); rows.len()]
    };
    rows.iter().zip(interiors).map(|(q, interior)| curve_of(q[0], interior, q[q.len() - 1], flat, degree)).collect()
}

/// The integrals over the knots' range of the products of the B-spline basis functions'
/// derivatives of `order` (degree `p`, flat knots `flat`).
fn derivative_gram(flat: &[f64], p: usize, order: usize) -> Vec<Vec<f64>> {
    let m = flat.len() - p - 1;
    let mut gram = vec![vec![0.0; m]; m];
    for span in p..m {
        let (a, b) = (flat[span], flat[span + 1]);
        if b <= a {
            continue;
        }
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        for &(x, w) in &super::measure::GAUSS {
            let d = crate::geometry::bspline::basis_derivatives(flat, span, mid + half * x, p, order);
            for i in 0..=p {
                for j in 0..=p {
                    gram[span - p + i][span - p + j] += w * half * d[order][i] * d[order][j];
                }
            }
        }
    }
    gram
}

/// The B-spline curve passing exactly through `points`, in order (periodic: closing back
/// to the first point smoothly). Points closer than `tolerance` to each other make the
/// problem fail.
pub fn interpolate<P: ControlPoint>(points: &[P], periodic: bool, tolerance: f64) -> Result<BSplineCurve<P>> {
    // Chord-length parameters.
    let mut params = Vec::with_capacity(points.len());
    let mut t = 0.0;
    for (i, p) in points.iter().enumerate() {
        if i > 0 {
            let step = distance(points[i - 1], *p);
            if step <= tolerance {
                return Err(Error::InvalidInput(format!("interpolation points {} and {i} coincide", i - 1)));
            }
            t += step;
        }
        params.push(t);
    }
    if periodic {
        let closing = distance(points[points.len() - 1], points[0]);
        if closing <= tolerance {
            return Err(Error::InvalidInput("the last interpolation point repeats the first".into()));
        }
        return interpolate_periodic_with_parameters(points, &params, t + closing);
    }
    interpolate_with_parameters(points, &params)
}

/// The periodic cubic B-spline curve passing through `points[i]` at parameter
/// `params[i]` and closing back to the first point smoothly (C2) after `period`; the
/// parameters must increase within less than a period, and the first point is not
/// repeated at the end. The knots are the parameters.
pub fn interpolate_periodic_with_parameters<P: ControlPoint>(points: &[P], params: &[f64], period: f64) -> Result<BSplineCurve<P>> {
    let n = points.len();
    if n < 4 || params.len() != n || params.windows(2).any(|w| !(w[0] < w[1])) || !(params[n - 1] < params[0] + period) {
        return Err(Error::InvalidInput("periodic interpolation needs four or more points with increasing parameters within a period".into()));
    }
    let p = 3;
    let mut knots = params.to_vec();
    knots.push(params[0] + period);
    let multiplicities = vec![1; n + 1];
    let flat = crate::geometry::bspline::periodic_flatten(&knots, &multiplicities, p);
    // At knot k the non-zero basis functions are those of poles k, k + 1 and k + 2
    // (cyclically): with unknown x[c] for pole c + 1 the system is cyclic tridiagonal.
    let (mut below, mut diagonal, mut above) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for k in 0..n {
        let b = crate::geometry::bspline::basis_derivatives(&flat, p + k, params[k], p, 0);
        (below[k], diagonal[k], above[k]) = (b[0][0], b[0][1], b[0][2]);
    }
    let rhs: Vec<[f64; 3]> = points.iter().map(|q| q.coords()).collect();
    let x = solve_cyclic_tridiagonal(&below, &diagonal, &above, rhs).ok_or_else(|| Error::InvalidInput("singular interpolation problem".into()))?;
    let poles = (0..n).map(|j| P::from_coords(x[(j + n - 1) % n])).collect();
    BSplineCurve::try_new_periodic(poles, knots, multiplicities, p)
}

/// Solves the cyclic tridiagonal system whose row `i` is `below[i] x[i-1] + diagonal[i]
/// x[i] + above[i] x[i+1] = rhs[i]` (indices modulo the size); `None` if it is singular.
fn solve_cyclic_tridiagonal(below: &[f64], diagonal: &[f64], above: &[f64], rhs: Vec<[f64; 3]>) -> Option<Vec<[f64; 3]>> {
    crate::pieces::set8::solve_cyclic_tridiagonal(below, diagonal, above, rhs)
}

/// A cubic B-spline through points of `at` (a curve given by its points) over `[lo, hi]`,
/// at their own parameters, the points (64 at first, evenly spaced) doubled until the
/// spline stays within `relative` of the size of the points (their largest distance from
/// the origin, at least 1) of `at` halfway between them, or 4096 are reached.
pub fn interpolate_function(at: &dyn Fn(f64) -> crate::math::Point, lo: f64, hi: f64, relative: f64) -> Result<BSplineCurve<crate::math::Point>> {
    let mut n = 64;
    loop {
        let params: Vec<f64> = (0..=n).map(|i| lo + (hi - lo) * i as f64 / n as f64).collect();
        let points: Vec<crate::math::Point> = params.iter().map(|&t| at(t)).collect();
        let curve = interpolate_with_parameters(&points, &params)?;
        let size = points.iter().fold(1.0f64, |m, p| m.max((*p - crate::math::Point::ORIGIN).length()));
        let error = params.windows(2).map(|w| {
            let t = 0.5 * (w[0] + w[1]);
            curve.point(t).distance(at(t))
        }).fold(0.0, f64::max);
        if error <= relative * size || n >= 4096 {
            return Ok(curve);
        }
        n *= 2;
    }
}

/// The cubic (lower degree for fewer than four points) B-spline curve passing through
/// `points[i]` at parameter `params[i]`; parameters must increase. Its knots depend on the
/// parameters alone, and it is C2.
pub fn interpolate_with_parameters<P: ControlPoint>(points: &[P], params: &[f64]) -> Result<BSplineCurve<P>> {
    interpolate_with_parameters_of_degree(points, params, 3)
}

/// [`interpolate_with_parameters`] of `degree` (1 to 7; lower for fewer than `degree + 1`
/// points): the curve C^(degree − 1). Through points sampled off a smooth curve, its error
/// falls as the spacing to the power `degree + 1` ([`crate::pieces::set44::curves_through`]).
pub fn interpolate_with_parameters_of_degree<P: ControlPoint>(points: &[P], params: &[f64], degree: usize) -> Result<BSplineCurve<P>> {
    let row: Vec<[f64; 3]> = points.iter().map(|p| p.coords()).collect();
    let made = crate::pieces::set44::curves_through(&[&row], params, degree).map_err(Error::InvalidInput)?;
    made.into_iter().next().map(from_piece).unwrap_or_else(|| Err(Error::Failed("no curve through the points".into())))
}

/// A clean-room spline as a curve.
fn from_piece<P: ControlPoint>(s: crate::pieces::set44::Spline) -> Result<BSplineCurve<P>> {
    let poles: Vec<P> = s.poles.into_iter().map(P::from_coords).collect();
    if s.periodic {
        BSplineCurve::try_new_periodic(poles, s.knots, s.multiplicities, s.degree)
    } else {
        BSplineCurve::try_new(poles, s.knots, s.multiplicities, s.degree)
    }
}

fn distance<P: ControlPoint>(a: P, b: P) -> f64 {
    let (a, b) = (a.coords(), b.coords());
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

/// A cubic B-spline through `points` at `params` (or at the lengths of the polygon through
/// them), running along `tangents[i]` at the points where given (an empty slice: nowhere),
/// open or periodic. With `directions_only` the tangents count by direction, and their lengths
/// are chosen to suit the points; else they are the derivatives there
/// ([`crate::pieces::set44::curve_with_tangents`]). An open curve of four or more points
/// without any tangent uses standard not-a-knot cubic B-spline interpolation
/// ([`crate::pieces::set44::curve_through`]).
///
/// Fails for fewer than two points, neighbouring points closer than `tolerance`, parameters
/// not increasing or not one per point (one more, closing the loop, if periodic), and tangents
/// not one per point or not longer than [`crate::tolerance::RESOLUTION`].
pub fn interpolate_with_tangents<P: ControlPoint>(
    points: &[P],
    params: Option<&[f64]>,
    tangents: &[Option<P::Vector>],
    periodic: bool,
    directions_only: bool,
    tolerance: f64,
) -> Result<BSplineCurve<P>> {
    let coords: Vec<[f64; 3]> = points.iter().map(|&p| p.coords()).collect();
    let given: Vec<Option<[f64; 3]>> = tangents.iter().map(|t| t.map(P::vector_coords)).collect();
    if given.iter().flatten().any(|t| !(t.iter().map(|x| x * x).sum::<f64>().sqrt() > crate::tolerance::RESOLUTION)) {
        return Err(Error::InvalidInput("a tangent has zero length".into()));
    }
    if !given.is_empty() && given.len() != points.len() {
        return Err(Error::InvalidInput(format!("{} tangents for {} points", given.len(), points.len())));
    }
    if !periodic && given.iter().all(Option::is_none) {
        let steps: Vec<f64> = points.windows(2).map(|w| distance(w[0], w[1])).collect();
        if steps.iter().any(|&d| d <= tolerance) {
            return Err(Error::InvalidInput("neighbouring interpolation points coincide".into()));
        }
        let along: Vec<f64> = std::iter::once(0.0).chain(steps.iter().scan(0.0, |t, d| { *t += d; Some(*t) })).collect();
        return crate::pieces::set44::curve_through(&coords, params.unwrap_or(&along)).map_err(Error::InvalidInput).and_then(from_piece);
    }
    crate::pieces::set44::curve_with_tangents(&coords, params, &given, periodic, directions_only, tolerance).map_err(Error::InvalidInput).and_then(from_piece)
}

/// Options for [`approximate_with`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ApproximationOptions {
    pub min_degree: usize,
    pub max_degree: usize,
    pub continuity: Continuity,
    /// Largest allowed distance from the points.
    pub tolerance: f64,
    /// Weights of the curve's length, bending and twisting to keep small besides (its first,
    /// second and third derivatives' squares integrated), for a fair curve: then of the
    /// greatest degree, and as fair as it may be while near enough the points.
    pub smoothing: Option<[f64; 3]>,
}

impl Default for ApproximationOptions {
    fn default() -> Self {
        let d = crate::pieces::set14::FitOptions::default();
        let continuity = match d.continuity {
            crate::pieces::set14::Continuity::C0 => Continuity::C0,
            crate::pieces::set14::Continuity::C1 => Continuity::C1,
            crate::pieces::set14::Continuity::C2 => Continuity::C2,
            crate::pieces::set14::Continuity::C3 => Continuity::C3,
        };
        ApproximationOptions { min_degree: d.min_degree, max_degree: d.max_degree, continuity, tolerance: d.tolerance, smoothing: d.smoothing }
    }
}

/// A smooth B-spline curve passing near `points` (within 1e-3, degree 3 to 8, C2).
pub fn approximate<P: ControlPoint>(points: &[P]) -> Result<BSplineCurve<P>> {
    approximate_with(points, ApproximationOptions::default())
}

pub fn approximate_with<P: ControlPoint>(points: &[P], options: ApproximationOptions) -> Result<BSplineCurve<P>> {
    let n = points.len();
    if n < 2 {
        return Err(Error::InvalidInput("approximation needs two or more points".into()));
    }
    // Chord-length parameters over [0, 1].
    let mut params = vec![0.0];
    for i in 1..n {
        params.push(params[i - 1] + distance(points[i - 1], points[i]));
    }
    let total = params[n - 1];
    if total <= 0.0 {
        return Err(Error::InvalidInput("approximation points coincide".into()));
    }
    params.iter_mut().for_each(|t| *t /= total);
    let q: Vec<[f64; 3]> = points.iter().map(|p| p.coords()).collect();
    if let Some(weights) = options.smoothing {
        return smoothed(points, &q, &params, weights, options);
    }
    let degree = options.min_degree.max(1).min(n - 1).min(options.max_degree.max(1));
    let top = options.max_degree.max(degree).min(n - 1);
    // Prefer lower degree first, increasing pole count up to n before raising degree.
    for d in degree..=top {
        for m in (d + 1)..=n {
            let Some(curve) = least_squares::<P>(&q, &params, d, m) else { continue };
            let worst = params.iter().zip(&q).map(|(&t, target)| {
                let c = curve.point(t).coords();
                (0..3).map(|k| (c[k] - target[k]).powi(2)).sum::<f64>().sqrt()
            }).fold(0.0, f64::max);
            if worst <= options.tolerance && tame(&curve, &q, &params, options.tolerance) {
                return Ok(curve);
            }
        }
    }
    // (None near enough without swinging away between the points: faired a little, as
    // much as stays near enough.)
    if let Ok(curve) = smoothed(points, &q, &params, [1e-4, 1e-4, 1e-4], options) {
        if tame(&curve, &q, &params, options.tolerance) {
            return Ok(curve);
        }
    }
    interpolate_with_parameters(points, &params)
}

/// Whether `curve`, passing near the points `q` at `params`, keeps near them between them
/// too: halfway between each two, within half the chord between them (and the tolerance) of
/// it, not swinging away where few points hold it.
fn tame<P: ControlPoint>(curve: &BSplineCurve<P>, q: &[[f64; 3]], params: &[f64], tolerance: f64) -> bool {
    params.windows(2).zip(q.windows(2)).all(|(t, p)| {
        let c = curve.point(0.5 * (t[0] + t[1])).coords();
        let (a, b) = (p[0], p[1]);
        let ab: Vec<f64> = (0..3).map(|k| b[k] - a[k]).collect();
        let len2: f64 = ab.iter().map(|x| x * x).sum();
        let s = if len2 > 0.0 { ((0..3).map(|k| (c[k] - a[k]) * ab[k]).sum::<f64>() / len2).clamp(0.0, 1.0) } else { 0.0 };
        let off = (0..3).map(|k| (c[k] - a[k] - s * ab[k]).powi(2)).sum::<f64>().sqrt();
        off <= 0.5 * len2.sqrt() + tolerance
    })
}

/// [`approximate_with`] with smoothing: of the greatest degree, with the fewest poles (as
/// near as a search finds) that, faired as much as may be, pass near enough the points.
fn smoothed<P: ControlPoint>(points: &[P], q: &[[f64; 3]], params: &[f64], weights: [f64; 3], options: ApproximationOptions) -> Result<BSplineCurve<P>> {
    let n = q.len();
    let least = match options.continuity {
        Continuity::C0 => 1,
        Continuity::C1 | Continuity::G1 => 2,
        _ => 3,
    };
    let degree = options.max_degree.max(least).min(n - 1).max(1);
    let near = |curve: &BSplineCurve<P>| {
        params.iter().zip(q).all(|(&t, target)| {
            let c = curve.point(t).coords();
            (0..3).map(|k| (c[k] - target[k]).powi(2)).sum::<f64>().sqrt() <= options.tolerance
        })
    };
    // (Fairing ever less, down to none: the fairest near enough.)
    let with = |m: usize| -> Option<BSplineCurve<P>> {
        for share in [1e-2, 1e-4, 1e-6, 1e-8, 0.0] {
            let fairing: Vec<(usize, f64)> = weights.iter().enumerate().map(|(k, &w)| (k + 1, w * share)).collect();
            let flat = knots_for(params, degree, m);
            if let Some(curve) = faired_least_squares::<P>(q, params, degree, flat, &fairing) {
                if near(&curve) {
                    return Some(curve);
                }
            }
        }
        None
    };
    // Poles growing by half until near enough, then the fewest between.
    let (mut lo, mut hi) = (degree, None);
    let mut m = degree + 1;
    while m < n {
        if let Some(curve) = with(m) {
            hi = Some((m, curve));
            break;
        }
        lo = m;
        m = (m + m / 2).max(m + 1).min(n);
    }
    let Some((mut m_hi, mut best)) = hi else {
        return with(n).ok_or(()).or_else(|_| interpolate_with_parameters(points, params));
    };
    while m_hi - lo > 1 {
        let mid = (lo + m_hi) / 2;
        match with(mid) {
            Some(curve) => (m_hi, best) = (mid, curve),
            None => lo = mid,
        }
    }
    Ok(best)
}

/// A B-spline surface passing near a grid of points (`points[i][j]`, `i` along u and `j`
/// along v), within `options.tolerance`: of degree 3 in each direction where the options
/// allow it (else the nearest they allow, and less where there are too few points), with
/// as few poles as a search finds. Each column of points fitted along u on common knots,
/// then each row of those curves' poles along v.
pub fn approximate_surface(points: &[Vec<crate::math::Point>], options: ApproximationOptions) -> Result<super::bspline::BSplineSurface> {
    use crate::math::Point;
    let (nu, nv) = (points.len(), points.first().map_or(0, Vec::len));
    if nu < 2 || nv < 2 || points.iter().any(|r| r.len() != nv) {
        return Err(Error::InvalidInput("surface approximation needs a grid of two or more points each way".into()));
    }
    // Chord-length parameters, averaged across the grid, over [0, 1].
    let average = |count: usize, other: usize, at: &dyn Fn(usize, usize) -> Point| -> Result<Vec<f64>> {
        let mut params = vec![0.0; count];
        for k in 0..other {
            let mut t = vec![0.0];
            for i in 1..count {
                t.push(t[i - 1] + at(i - 1, k).distance(at(i, k)));
            }
            let total = t[count - 1];
            if total > 0.0 {
                for i in 0..count {
                    params[i] += t[i] / total / other as f64;
                }
            } else {
                for i in 0..count {
                    params[i] += i as f64 / (count - 1) as f64 / other as f64;
                }
            }
        }
        params[0] = 0.0;
        params[count - 1] = 1.0;
        if params.windows(2).any(|w| !(w[1] > w[0])) {
            return Err(Error::InvalidInput("surface approximation points coincide".into()));
        }
        Ok(params)
    };
    let us = average(nu, nv, &|i, j| points[i][j])?;
    let vs = average(nv, nu, &|j, i| points[i][j])?;
    // (A way with no more points than a span of the greatest degree has poles: that one
    // span through all of them, exactly, so that faces fitted to grids sharing a
    // row of points share the curve through it.)
    let whole = |n: usize| n <= options.max_degree.max(1) + 1;
    let degree = |n: usize| if whole(n) { n - 1 } else { 3usize.clamp(options.min_degree.max(1), options.max_degree.max(1)).min(n - 1) };
    let (p, q) = (degree(nu), degree(nv));
    // The poles of every column fitted along u with `mu` poles, then every row of those along
    // v with `mv`: the surface, or `None` where a fit fails.
    let fit = |mu: usize, mv: usize| -> Option<super::bspline::BSplineSurface> {
        let (ku, kv) = (knots_for(&us, p, mu), knots_for(&vs, q, mv));
        let mut columns: Vec<Vec<Point>> = Vec::with_capacity(nv);
        for j in 0..nv {
            let q3: Vec<[f64; 3]> = (0..nu).map(|i| points[i][j].coords()).collect();
            let curve: BSplineCurve<Point> = least_squares_with_knots(&q3, &us, p, ku.clone())?;
            columns.push(curve.poles().to_vec());
        }
        let mut rows: Vec<Vec<Point>> = Vec::with_capacity(mu);
        for i in 0..mu {
            let q3: Vec<[f64; 3]> = (0..nv).map(|j| columns[j][i].coords()).collect();
            let curve: BSplineCurve<Point> = least_squares_with_knots(&q3, &vs, q, kv.clone())?;
            rows.push(curve.poles().to_vec());
        }
        let (ku_knots, ku_mults) = super::knots::group(&ku);
        let (kv_knots, kv_mults) = super::knots::group(&kv);
        super::bspline::BSplineSurface::try_new(
            rows,
            super::bspline::KnotVector::new(ku_knots, ku_mults, p),
            super::bspline::KnotVector::new(kv_knots, kv_mults, q),
        )
        .ok()
    };
    let near = |surface: &super::bspline::BSplineSurface| {
        use super::ParametricSurface;
        (0..nu).all(|i| (0..nv).all(|j| surface.point(us[i], vs[j]).distance(points[i][j]) <= options.tolerance))
    };
    // Poles each way growing by half until near enough (or as many as points), then the
    // fewest each way between.
    let grow = |m: usize, n: usize| (m + m / 2).max(m + 1).min(n);
    let (mut mu, mut mv) = (p + 1, q + 1);
    let mut found = None;
    loop {
        if let Some(surface) = fit(mu, mv).filter(|s| near(s)) {
            found = Some((mu, mv, surface));
            break;
        }
        if mu == nu && mv == nv {
            break;
        }
        (mu, mv) = (grow(mu, nu), grow(mv, nv));
    }
    let Some((mut mu, mut mv, mut best)) = found else {
        return fit(nu, nv).ok_or_else(|| Error::Failed("no surface through the points".into()));
    };
    for side in 0..2 {
        let mut lo = if side == 0 { p } else { q };
        loop {
            let hi = if side == 0 { mu } else { mv };
            if hi - lo <= 1 {
                break;
            }
            let mid = (lo + hi) / 2;
            let (a, b) = if side == 0 { (mid, mv) } else { (mu, mid) };
            match fit(a, b).filter(|s| near(s)) {
                Some(surface) => {
                    best = surface;
                    if side == 0 { mu = mid } else { mv = mid }
                }
                None => lo = mid,
            }
        }
    }
    Ok(best)
}

/// Curves of `degree` sharing one knot vector, each within `tolerance` of the cubic through
/// its points (at `params`, shared), at them and midway between: as few poles as do, those
/// cubics themselves at most.
pub(crate) fn approximate_alike(points: &[Vec<crate::math::Point>], params: &[f64], degree: usize, tolerance: f64) -> Result<Vec<BSplineCurve>> {
    use crate::math::Point;
    let n = params.len();
    if points.iter().any(|p| p.len() != n) || n < 2 {
        return Err(Error::InvalidInput("curves fitted alike need as many points each".into()));
    }
    let p = degree.min(n - 1);
    let rows: Vec<Vec<[f64; 3]>> = points.iter().map(|row| row.iter().map(|q| q.coords()).collect()).collect();
    let fit = |m: usize| -> Option<Vec<BSplineCurve>> { least_squares_alike::<Point>(&rows, params, p, &knots_for(params, p, m)) };
    // (Near the curves through the points, at them and between: a curve near them only at
    // the points may swing between, where they turn sharply.)
    let through: Vec<BSplineCurve> = points.iter().map(|row| interpolate_with_parameters(row, params)).collect::<Result<_>>()?;
    let near = |curves: &[BSplineCurve]| {
        curves.iter().zip(&through).all(|(c, t)| {
            (0..2 * n - 1).all(|k| {
                let u = if k % 2 == 0 { params[k / 2] } else { 0.5 * (params[k / 2] + params[k / 2 + 1]) };
                c.point(u).distance(t.point(u)) <= tolerance
            })
        })
    };
    let mut m = p + 1;
    loop {
        if let Some(curves) = fit(m).filter(|c| near(c)) {
            return Ok(curves);
        }
        if m >= n {
            return Ok(through);
        }
        m = (m + m / 2).max(m + 1).min(n);
    }
}

/// Clamped flat knots for `m` poles of `degree`, spread so that every span holds parameters
/// (The NURBS Book, eq. 9.69).
fn knots_for(params: &[f64], degree: usize, m: usize) -> Vec<f64> {
    let (n, p) = (params.len(), degree);
    let mut flat = vec![0.0; p + 1];
    let d = n as f64 / (m - p) as f64;
    for j in 1..m - p {
        let i = (j as f64 * d).floor() as usize;
        let alpha = j as f64 * d - i as f64;
        flat.push((1.0 - alpha) * params[i.saturating_sub(1).min(n - 1)] + alpha * params[i.min(n - 1)]);
    }
    flat.extend(std::iter::repeat(1.0).take(p + 1));
    flat
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;
    use crate::geometry::surface::Surface;
    use crate::geometry::ParametricCurve;
    use crate::math::Point;

    /// Points round a thin ellipse, closer near its ends (as an airfoil's), approximated
    /// within 1e-6 from degree 2: the curve keeps near them between them too, as long as the
    /// points' polyline (within a tenth of a percent), not swinging away where a low degree
    /// with nearly as many poles as points leaves pieces unheld.
    #[test]
    fn a_tight_approximation_keeps_between_the_points() {
        let points: Vec<Point> = (0..81)
            .map(|i| {
                let s = i as f64 / 80.0;
                let t = 2.0 * PI * (s - 0.08 * (2.0 * PI * s).sin());
                Point::new(t.cos(), 0.06 * t.sin(), 0.0)
            })
            .collect();
        let options = ApproximationOptions { min_degree: 2, max_degree: 6, tolerance: 1e-6, ..Default::default() };
        let curve = approximate_with(&points, options).unwrap();
        let (a, b) = (curve.first_parameter(), curve.last_parameter());
        let along: f64 = (0..4000).map(|k| curve.point(a + (b - a) * k as f64 / 4000.0).distance(curve.point(a + (b - a) * (k + 1) as f64 / 4000.0))).sum();
        let polyline: f64 = points.windows(2).map(|w| w[0].distance(w[1])).sum();
        assert!((along - polyline).abs() < 1e-3 * polyline, "{along} vs {polyline}");
    }

    #[test]
    fn interpolation_with_tangents_keeps_them() {
        use crate::math::Vector;
        let points = [Point::new(0.0, 0.0, 0.0), Point::new(3.0, 1.0, 0.5), Point::new(4.0, 3.0, 0.0), Point::new(2.0, 5.0, 1.0)];
        let tangents = [Some(Vector::new(2.0, 0.0, 0.0)), None, Some(Vector::new(0.0, 0.5, 0.0)), None];
        for periodic in [false, true] {
            let params: Vec<f64> = (0..if periodic { 5 } else { 4 }).map(f64::from).collect();
            for directions_only in [false, true] {
                let c = interpolate_with_tangents(&points, Some(&params), &tangents, periodic, directions_only, 1e-6).unwrap();
                for (i, (&p, t)) in points.iter().zip(&tangents).enumerate() {
                    let (at, d) = c.d1(params[i]);
                    assert!(at.distance(p) < 1e-12);
                    let Some(t) = *t else { continue };
                    assert!(d.cross(t).length() < 1e-12 && d.dot(t) > 0.0, "{d:?}");
                    assert!(directions_only || (d - t).length() < 1e-12, "{d:?}");
                }
            }
        }
        // A tangent shorter than the spatial point tolerance is still valid, while a zero-length tangent fails.
        assert!(interpolate_with_tangents(&points, None, &tangents, false, true, 1.0).is_ok());
        let zero_tangent = [Some(Vector::ZERO), None, Some(Vector::new(0.0, 0.5, 0.0)), None];
        assert!(interpolate_with_tangents(&points, None, &zero_tangent, false, true, 1e-6).is_err());
    }

    #[test]
    fn periodic_interpolation_closes_smoothly() {
        // Uneven spacing round a whole circle.
        let angles: Vec<f64> = (0..24).map(|i| 2.0 * std::f64::consts::PI * (i as f64 + 0.3 * (i % 3) as f64) / 24.0).collect();
        let points: Vec<Point> = angles.iter().map(|a| Point::new(a.cos(), a.sin(), 0.0)).collect();
        let curve = interpolate_periodic_with_parameters(&points, &angles, 2.0 * std::f64::consts::PI).unwrap();
        assert!(curve.is_periodic());
        for (a, q) in angles.iter().zip(&points) {
            assert!(curve.point(*a).distance(*q) < 1e-12);
        }
        for i in 0..=300 {
            let p = curve.point(2.0 * std::f64::consts::PI * i as f64 / 300.0);
            assert!(((p - Point::ORIGIN).length() - 1.0).abs() < 1e-3, "{p:?}");
        }
        let (t0, t1) = (curve.first_parameter(), curve.last_parameter());
        let ((p0, v0, a0), (p1, v1, a1)) = (curve.d2(t0), curve.d2(t1));
        assert!(p0.distance(p1) < 1e-12 && (v0 - v1).length() < 1e-9 && (a0 - a1).length() < 1e-9, "a jump at the seam");
        let chord = interpolate(&points, true, 1e-9).unwrap();
        assert!(chord.point(chord.first_parameter()).distance(points[0]) < 1e-12);
    }

    #[test]
    fn periodic_curves_and_surfaces_reverse() {
        use crate::geometry::bspline::{BSplineSurface, KnotVector};
        use crate::geometry::{ParametricSurface, curve::Curve};
        let angles: Vec<f64> = (0..7).map(|i| 0.9 * i as f64).collect();
        let points: Vec<Point> = angles.iter().map(|a| Point::new(a.cos(), (2.0 * a).sin(), 0.1 * a)).collect();
        let fitted = interpolate_periodic_with_parameters(&points, &angles, 6.5).unwrap();
        // (A whole circle: rational, double knots.)
        let circle = crate::geometry::convert::curve_to_bspline(&Curve::Circle(crate::geometry::curve::Circle::new(crate::math::Frame::WORLD, 2.0))).unwrap();
        for curve in [fitted.clone(), circle] {
            let mut reversed = curve.clone();
            reversed.reverse();
            for i in 0..=20 {
                let t = curve.first_parameter() + (curve.last_parameter() - curve.first_parameter()) * i as f64 / 20.0;
                assert!(reversed.point(curve.reversed_parameter(t)).distance(curve.point(t)) < 1e-12);
            }
        }
        let rows: Vec<Vec<Point>> = fitted.poles().iter().map(|&q| vec![q, q + crate::math::Vector::new(0.0, 0.0, 1.0)]).collect();
        let u = KnotVector::periodic(fitted.knots().to_vec(), fitted.multiplicities().to_vec(), 3);
        let surface = BSplineSurface::try_new(rows, u, KnotVector::new(vec![0.0, 1.0], vec![2, 2], 1)).unwrap();
        // The same surface with u and v swapped.
        let columns: Vec<Vec<Point>> = (0..2).map(|k| (0..fitted.poles().len()).map(|i| surface.poles()[i][k]).collect()).collect();
        let swapped = BSplineSurface::try_new(columns, KnotVector::new(vec![0.0, 1.0], vec![2, 2], 1), KnotVector::periodic(fitted.knots().to_vec(), fitted.multiplicities().to_vec(), 3)).unwrap();
        let mut reversed = surface.clone();
        reversed.u_reverse();
        for i in 0..=20 {
            let u = 6.5 * i as f64 / 20.0;
            assert!(reversed.point(surface.u_reversed_parameter(u), 0.3).distance(surface.point(u, 0.3)) < 1e-12);
        }
        let mut reversed = swapped.clone();
        reversed.v_reverse();
        for i in 0..=20 {
            let v = 6.5 * i as f64 / 20.0;
            assert!(reversed.point(0.3, swapped.v_reversed_parameter(v)).distance(swapped.point(0.3, v)) < 1e-12);
        }
    }

    #[test]
    fn smoothed_approximation_passes_near_the_points() {
        // Three turns of a helix (5 across, 4 high) sampled densely: within the tolerance of
        // every point, of the greatest degree, with far fewer poles than points; its length
        // the helix's own.
        let at = |t: f64| Point::new(5.0 * (6.0 * PI * t).cos(), 5.0 * (6.0 * PI * t).sin(), 4.0 * t);
        let points: Vec<Point> = (0..=400).map(|i| at(i as f64 / 400.0)).collect();
        let options = ApproximationOptions { min_degree: 1, max_degree: 6, tolerance: 1e-6, smoothing: Some([1.0, 1.0, 1.0]), ..Default::default() };
        let curve = approximate_with(&points, options).unwrap();
        assert_eq!(curve.degree(), 6);
        assert!(curve.poles().len() < 100, "{} poles", curve.poles().len());
        for q in &points {
            let found = crate::geometry::extrema::nearest_on_curve(*q, &crate::geometry::curve::Curve::BSpline(curve.clone()), 0.0, 1.0);
            assert!(found.distance <= 1e-6, "{q:?} {}", found.distance);
        }
        let length = crate::geometry::measure::length(&crate::geometry::curve::Curve::BSpline(curve));
        assert!((length - ((30.0 * PI).powi(2) + 16.0).sqrt()).abs() < 1e-5, "{length}");
    }

    /// A grid of five points one way: the surface passes through every point exactly (one
    /// span of degree four that way), so that faces fitted to grids sharing
    /// a row of points meet along it (gear teeth's faces, sewn).
    #[test]
    fn short_ways_of_grids_are_interpolated() {
        let at = |u: f64, v: f64| Point::new(u, 0.5 * (0.6 * v).sin() + 0.3 * u, v + 0.2 * (u * 1.3).cos());
        let grid: Vec<Vec<Point>> = (0..12).map(|i| (0..5).map(|j| at(-4.0 + 4.0 * i as f64 / 11.0, j as f64)).collect()).collect();
        let options = ApproximationOptions { min_degree: 3, max_degree: 8, tolerance: 1e-2, ..Default::default() };
        let surface = Surface::BSpline(approximate_surface(&grid, options).unwrap());
        for row in [&grid[0], &grid[11]] {
            for p in row {
                let (_, _, d) = crate::geometry::extrema::nearest_on_surface(*p, &surface, None);
                assert!(d < 1e-9, "{d} from {p:?}");
            }
        }
    }

    /// Points along cubics (sampled 65 times): fitted alike by one span each, four poles;
    /// points along a curve no polynomial of few spans follows (a circle's quarter, sharply
    /// turned through its samples): more poles, within the tolerance of the cubics through
    /// the points, between them too.
    #[test]
    fn curves_fitted_alike_are_compact() {
        let params: Vec<f64> = (0..=64).map(|i| i as f64 / 64.0).collect();
        let cubic = |a: f64| params.iter().map(|&t| Point::new(t, a * t * t * t - t, 2.0 * t * t)).collect::<Vec<_>>();
        let curves = approximate_alike(&[cubic(1.0), cubic(-3.0)], &params, 3, 1e-8).unwrap();
        assert!(curves.iter().all(|c| c.poles().len() == 4));
        let arc: Vec<Point> = params.iter().map(|&t| Point::new((t * PI / 2.0).cos(), (t * PI / 2.0).sin(), 0.0)).collect();
        let through = interpolate_with_parameters(&arc, &params).unwrap();
        let fitted = approximate_alike(&[arc], &params, 3, 1e-8).unwrap();
        assert!(fitted[0].poles().len() < 65);
        for k in 0..=640 {
            let t = k as f64 / 640.0;
            assert!(fitted[0].point(t).distance(through.point(t)) < 1e-7);
        }
    }

    /// A quintic through points on an arc lies far closer to it between them than the cubic
    /// through the same points, and its error falls as the spacing to the sixth power (halved
    /// spacing, a sixty-fourth of the error, roughly), not the fourth; degree 3 is the cubic
    /// interpolation itself.
    #[test]
    fn quintics_through_samples_follow_a_curve_closer() {
        let at = |t: f64| Point::new(4.5 * (5.0 * t).cos(), 4.5 * (5.0 * t).sin(), 0.0);
        let fits = |n: usize| {
            let params: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
            let points: Vec<Point> = params.iter().map(|&t| at(t)).collect();
            let cubic = interpolate_with_parameters(&points, &params).unwrap();
            let same = interpolate_with_parameters_of_degree(&points, &params, 3).unwrap();
            assert_eq!(cubic.poles(), same.poles());
            let quintic = interpolate_with_parameters_of_degree(&points, &params, 5).unwrap();
            assert_eq!((quintic.degree(), quintic.poles().len()), (5, n + 1));
            for (&t, &p) in params.iter().zip(&points) {
                assert!(quintic.point(t).distance(p) < 1e-12);
            }
            assert!(interpolate_with_parameters_of_degree(&points, &params, 8).is_err());
            let error = |c: &BSplineCurve| (0..4 * n).map(|k| (k as f64 + 0.5) / (4 * n) as f64).map(|t| c.point(t).distance(at(t))).fold(0.0, f64::max);
            (error(&cubic), error(&quintic))
        };
        let ((c32, q32), (c64, q64)) = (fits(32), fits(64));
        assert!(q32 < 0.02 * c32 && q64 < 0.02 * c64, "quintic {q32:e} {q64:e}, cubic {c32:e} {c64:e}");
        assert!(q64 < q32 / 40.0 && c64 > c32 / 20.0, "quintic {q32:e} {q64:e}, cubic {c32:e} {c64:e}");
    }

    #[test]
    fn surfaces_pass_near_their_grids() {
        use crate::geometry::ParametricSurface;
        // A saddle sampled on a 30 x 20 grid: within the tolerance at every point, between
        // them too, with fewer poles than points.
        let at = |x: f64, y: f64| Point::new(x, y, 0.3 * x * y - 0.1 * x * x + (y * 0.7).sin());
        let points: Vec<Vec<Point>> = (0..30).map(|i| (0..20).map(|j| at(i as f64 * 0.2, j as f64 * 0.25)).collect()).collect();
        let options = ApproximationOptions { min_degree: 3, max_degree: 8, tolerance: 1e-3, ..Default::default() };
        let surface = approximate_surface(&points, options).unwrap();
        assert!(surface.poles().len() < 30 && surface.poles()[0].len() < 20, "{} x {} poles", surface.poles().len(), surface.poles()[0].len());
        for row in &points {
            for &p in row {
                let (u, v, _) = crate::geometry::extrema::nearest_on_surface(p, &Surface::BSpline(surface.clone()), None);
                assert!(surface.point(u, v).distance(p) <= 1e-3, "{p:?}");
            }
        }
        let mid = at(2.9, 2.1);
        let (u, v, _) = crate::geometry::extrema::nearest_on_surface(mid, &Surface::BSpline(surface.clone()), None);
        assert!(surface.point(u, v).distance(mid) <= 1e-2);
    }

    #[test]
    fn interpolated_circle_stays_close() {
        let points: Vec<Point> = (0..=32)
            .map(|i| {
                let a = std::f64::consts::PI * i as f64 / 32.0;
                Point::new(a.cos(), a.sin(), 0.0)
            })
            .collect();
        let curve = interpolate(&points, false, 1e-9).unwrap();
        assert_eq!(curve.degree(), 3);
        let (t0, t1) = (curve.first_parameter(), curve.last_parameter());
        for i in 0..=200 {
            let p = curve.point(t0 + (t1 - t0) * i as f64 / 200.0);
            assert!(((p - Point::ORIGIN).length() - 1.0).abs() < 1e-5, "{p:?}");
        }
        for (p, q) in [(curve.point(t0), points[0]), (curve.point(t1), points[32])] {
            assert!(p.distance(q) < 1e-12);
        }
        // Derivatives against finite differences.
        let t = 0.3 * (t1 - t0);
        let (_, d1, d2) = curve.d2(t);
        let h = 1e-5;
        let fd1 = (curve.point(t + h) - curve.point(t - h)) * (0.5 / h);
        assert!((d1 - fd1).length() < 1e-6);
        let (_, d1h) = curve.d1(t + h);
        let (_, d1m) = curve.d1(t - h);
        assert!((d2 - (d1h - d1m) * (0.5 / h)).length() < 1e-5);
    }

    #[test]
    fn rational_quarter_circle_is_exact() {
        // The classic quadratic rational arc.
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let curve = BSplineCurve::new(
            vec![Point::new(1.0, 0.0, 0.0), Point::new(1.0, 1.0, 0.0), Point::new(0.0, 1.0, 0.0)],
            vec![0.0, 1.0],
            vec![3, 3],
            2,
        )
        .with_weights(vec![1.0, w, 1.0]);
        for i in 0..=10 {
            let p = curve.point(i as f64 / 10.0);
            assert!(((p - Point::ORIGIN).length() - 1.0).abs() < 1e-14);
        }
    }

    /// The band-limited elimination solves as the full one does (the old way), bit for bit,
    /// with row swaps by pivoting; several right-hand sides at once as each alone.
    #[test]
    fn eliminating_within_the_band_solves_as_the_full_elimination() {
        fn full(mut rows: Vec<Vec<f64>>, mut rhs: Vec<[f64; 3]>) -> Option<Vec<[f64; 3]>> {
            let n = rows.len();
            for col in 0..n {
                let pivot = (col..n).max_by(|&a, &b| rows[a][col].abs().total_cmp(&rows[b][col].abs()))?;
                if rows[pivot][col].abs() < 1e-300 {
                    return None;
                }
                rows.swap(col, pivot);
                rhs.swap(col, pivot);
                for r in col + 1..n {
                    let f = rows[r][col] / rows[col][col];
                    if f == 0.0 {
                        continue;
                    }
                    for k in col..n {
                        rows[r][k] -= f * rows[col][k];
                    }
                    for d in 0..3 {
                        rhs[r][d] -= f * rhs[col][d];
                    }
                }
            }
            let mut x = vec![[0.0; 3]; n];
            for r in (0..n).rev() {
                for d in 0..3 {
                    let s: f64 = (r + 1..n).map(|k| rows[r][k] * x[k][d]).sum();
                    x[r][d] = (rhs[r][d] - s) / rows[r][r];
                }
            }
            Some(x)
        }
        // A banded matrix whose sub-diagonal entries outweigh the diagonal (pivoting swaps
        // rows, widening the band), and three sets of right-hand sides.
        let n: usize = 40;
        let mut seed = 12345u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let rows: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| if i.abs_diff(j) <= 2 { if j + 1 == i { 3.0 + next() } else { next() } } else { 0.0 }).collect()).collect();
        let sets: Vec<Vec<[f64; 3]>> = (0..3).map(|_| (0..n).map(|_| [next(), next(), next()]).collect()).collect();
        let many = solve_dense_many(rows.clone(), sets.clone()).unwrap();
        for (set, got) in sets.iter().zip(&many) {
            let want = full(rows.clone(), set.clone()).unwrap();
            assert_eq!(got.iter().flatten().map(|x| x.to_bits()).collect::<Vec<_>>(), want.iter().flatten().map(|x| x.to_bits()).collect::<Vec<_>>());
            assert_eq!(&solve_dense(rows.clone(), set.clone()).unwrap(), got);
        }
    }

    /// Curves fitted alike (one system for all) are those fitted one by one, bit for bit.
    #[test]
    fn curves_fitted_alike_are_those_fitted_alone() {
        let params: Vec<f64> = (0..=30).map(|i| (i as f64 / 30.0).powf(1.3)).collect();
        let rows: Vec<Vec<[f64; 3]>> = (0..4)
            .map(|r| params.iter().map(|&t| [t, (3.0 * t + r as f64).sin(), (r as f64 * t * t).cos()]).collect())
            .collect();
        for m in [4, 7, 12, 31] {
            let flat = knots_for(&params, 3, m);
            let alike = least_squares_alike::<Point>(&rows, &params, 3, &flat).unwrap();
            for (row, curve) in rows.iter().zip(&alike) {
                let alone = least_squares_with_knots::<Point>(row, &params, 3, flat.clone()).unwrap();
                let bits = |c: &BSplineCurve<Point>| c.poles().iter().flat_map(|p| [p.x, p.y, p.z]).map(f64::to_bits).collect::<Vec<_>>();
                assert_eq!(bits(curve), bits(&alone), "{m} poles");
            }
        }
    }
}
