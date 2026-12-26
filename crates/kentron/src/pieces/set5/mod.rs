//! Numerical pieces (B-spline derivatives, roots, closest points on triangles), written in a clean room from
//! behavioural requirements (2026-12-21).

// `!(x > y)` is used on purpose throughout: it is also true for NaN, which is the safe
// branch in every place it appears.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

mod bspline;
mod closest;
mod roots;
mod vec3;

#[cfg(test)]
mod tests;

// ---------------------------------------------------------------------------------------
// Q. B-spline curves
// ---------------------------------------------------------------------------------------

/// A B-spline curve as the kernel stores it for evaluation.
///
/// - `degree` p ≥ 1; `poles`: n ≥ p + 1 control points; `weights`: `None` (polynomial) or
///   n positive weights (rational: the curve is Σ wᵢ Nᵢ Pᵢ / Σ wᵢ Nᵢ).
/// - `flat`: the knots, each repeated by its multiplicity, non-decreasing.
///   - Not periodic: `flat.len() == n + p + 1`; the parameter range is `flat[p] … flat[n]`;
///     basis function i (0 ≤ i < n) is the usual one on `flat[i] … flat[i + p + 1]` and
///     multiplies pole i.
///   - Periodic: the knots are extended by a period on both sides so that
///     `flat.len() == n + 2p + 1`; the range is `flat[p] … flat[n + p]` (one period);
///     basis function i (0 ≤ i < n + p) multiplies pole `i mod n`.
pub struct BSpline<'a> {
    pub degree: usize,
    pub poles: &'a [[f64; 3]],
    pub weights: Option<&'a [f64]>,
    pub flat: &'a [f64],
    pub periodic: bool,
}

/// Q1. The curve's value and derivatives of orders `0 ..= order` at `t` (`order + 1`
/// entries; orders above what the curve has are zero for a polynomial curve, and the true
/// derivatives of the quotient for a rational one).
///
/// - `span: None`: the polynomial piece containing `t`: the last index `s` in
///   `p ..= last − 1` (last = n, or n + p if periodic) with `flat[s] ≤ t`, clamped to that
///   range. A periodic curve first brings `t` into its range by a whole number of periods.
///   Outside the range of a non-periodic curve, the end piece's polynomial is evaluated
///   there (extrapolation), not clamped.
/// - `span: Some(s)` (p ≤ s < last, `flat[s] < flat[s + 1]`): the polynomial of the piece
///   from `flat[s]` to `flat[s + 1]`, evaluated at `t` as given (no wrapping), wherever
///   `t` is.
///
/// Accuracy: within a few ulps times the size of the terms, at any knot multiplicity and
/// any order (high orders included).
pub fn bspline_derivatives(curve: &BSpline, t: f64, order: usize, span: Option<usize>) -> Vec<[f64; 3]> {
    let p = curve.degree;
    let mut ctrl = vec![[0.0f64; 4]; p + 1];
    let mut basis_a = vec![0.0f64; p + 1];
    let mut basis_b = vec![0.0f64; p + 1];
    let mut hom = vec![[0.0f64; 4]; order + 1];
    let mut out = vec![[0.0f64; 3]; order + 1];
    bspline::eval_core(curve, t, span, &mut ctrl, &mut basis_a, &mut basis_b, &mut hom, &mut out);
    out
}

/// Q2. As `bspline_derivatives(curve, t, order, None)` for `order ≤ 3`, entries above
/// `order` zero; without heap allocation when `curve.degree < N`. Must give exactly the
/// same values (bit for bit) as Q1. For `curve.degree ≥ N` it may allocate.
pub fn bspline_derivatives_upto3<const N: usize>(curve: &BSpline, t: f64, order: usize) -> [[f64; 3]; 4] {
    let ord = order.min(3);
    let mut out = [[0.0f64; 3]; 4];
    if curve.degree < N {
        let mut ctrl = [[0.0f64; 4]; N];
        let mut basis_a = [0.0f64; N];
        let mut basis_b = [0.0f64; N];
        let mut hom = [[0.0f64; 4]; 4];
        bspline::eval_core(
            curve,
            t,
            None,
            &mut ctrl,
            &mut basis_a,
            &mut basis_b,
            &mut hom[..=ord],
            &mut out[..=ord],
        );
    } else {
        let v = bspline_derivatives(curve, t, ord, None);
        out[..=ord].copy_from_slice(&v);
    }
    out
}

// ---------------------------------------------------------------------------------------
// R. Roots
// ---------------------------------------------------------------------------------------

/// Where a polynomial is zero.
#[derive(Clone, Debug, PartialEq)]
pub enum RealRoots {
    /// At these, a multiple root repeated by its multiplicity, in any order.
    At(Vec<f64>),
    /// Everywhere: every coefficient is zero.
    Everywhere,
    /// Not found: a coefficient is not finite, or the computation overflows.
    Overflow,
}

/// R1. The real roots of `a x⁴ + b x³ + c x² + d x + e`.
///
/// - Each root accurate to about the rounding level its polynomial allows (a simple root
///   to a few ulps of its size where the coefficients are exact; a double root to about
///   the square root of that).
/// - A double root (discriminant zero within its own rounding) is reported twice, not
///   lost; a pair of complex roots close to the real axis is not reported.
/// - A leading coefficient negligible next to the others (`|a|` within a few hundred ulps
///   of the largest of `|b| … |e|`; not merely small in absolute terms) is dropped and the
///   cubic (and so on down) solved instead.
/// - Coefficients of any scale (1e-200 … 1e200) work as well as those near 1 (scale the
///   variable); `Overflow` only where that is impossible.
pub fn quartic(a: f64, b: f64, c: f64, d: f64, e: f64) -> RealRoots {
    roots::quartic(a, b, c, d, e)
}

/// R2. A root of `f` between `lo` and `hi`, where `f(lo) = flo` and `f(hi) = fhi` lie on
/// opposite sides of zero (or one is zero). Errors from `f` are passed on.
///
/// - As exact as halving the bracket until it closes to adjacent floating-point numbers
///   (or a value is exactly zero), but in far fewer evaluations of `f` for smooth `f`
///   (superlinear convergence, not one bit per step).
/// - Never leaves the bracket; never stalls with one end fixed (the bracket must keep
///   shrinking from both sides).
/// - `lo` may be greater than `hi`.
pub fn bracketed_root<E>(f: &dyn Fn(f64) -> Result<f64, E>, lo: f64, hi: f64, flo: f64, fhi: f64) -> Result<f64, E> {
    roots::enclose(f, lo, hi, flo, fhi, 0.0)
}

/// R3. A root of `f` on `[0, 1]`, where `fa = f(0)` and `fb = f(1)` lie on opposite sides of
/// zero (or one is zero).
///
/// - The bracket must shrink however flat `f` is at the rounding level near an end (it at
///   least halves every two evaluations).
/// - Done where the bracket has closed to adjacent floating-point numbers, or where `f` is
///   zero but for rounding (`|f|` at the rounding level of its values at the bracket's
///   ends).
/// - Superlinear for smooth `f`, as R2.
pub fn root(f: &dyn Fn(f64) -> f64, fa: f64, fb: f64) -> f64 {
    roots::root01(f, fa, fb)
}

// ---------------------------------------------------------------------------------------
// S. Closest points and normals
// ---------------------------------------------------------------------------------------

/// S1. The point of the (filled) triangle `tri` closest to `p`. Degenerate triangles
/// (two or three corners equal, or all three on a line) give the closest point of the
/// segment or point they are.
pub fn closest_on_triangle(p: [f64; 3], tri: [[f64; 3]; 3]) -> [f64; 3] {
    closest::closest_on_triangle(p, tri)
}
