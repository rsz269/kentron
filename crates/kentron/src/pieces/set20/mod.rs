//! Pieces: the extrema of the distance between two curves, written in a clean room from
//! behavioural requirements (2026-12-22).

#[cfg(test)]
mod blossom;
mod extrema;
mod vector;

#[cfg(test)]
mod tests;

pub type P3 = [f64; 3];

// ---------------------------------------------------------------------------------------
// E. Extrema between two curves
// ---------------------------------------------------------------------------------------

/// A parametric curve (2D curves have z = 0).
pub trait CurveView {
    /// The parameter range; a bound of magnitude at least 1e100 is unbounded (only lines
    /// have unbounded ranges).
    fn range(&self) -> (f64, f64);
    /// Point, first and second derivatives at `t` (any `t` within the range).
    fn d2(&self, t: f64) -> (P3, P3, P3);
}

/// What is known of a curve in closed form.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Form {
    /// `origin + t · direction` (unit direction).
    Line { origin: P3, direction: P3 },
    /// `center + radius (cos t · x + sin t · y)`, `x`, `y`, `normal` orthonormal.
    Circle { center: P3, x: P3, y: P3, normal: P3, radius: f64 },
    Other,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Extremum {
    pub distance: f64,
    pub t1: f64,
    pub p1: P3,
    pub t2: f64,
    pub p2: P3,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Extrema {
    /// The isolated extrema, by increasing distance.
    Isolated(Vec<Extremum>),
    /// Infinitely many extrema, all at `distance`.
    Parallel { distance: f64 },
}

/// E1. Every extremum of the distance between a point of `a` and a point of `b` over their
/// ranges: pairs whose connecting segment is square to both curves (to each one's tangent),
/// strictly inside both ranges or at their ends only where square there too; where the
/// curves touch, the touching pair (distance 0). `Parallel` where the distance is
/// stationary over a whole stretch: two parallel lines (their distance), a line along a
/// circle's axis (the distance from the line to the circle), two circles about one axis
/// (the distance between them, the nearest pair of their points, when the axis is common;
/// an extremum pair by pair is not reported). Each extremum once (pairs within 1e-9 of the
/// ranges' sizes of each other count as one); parameters located to about 1e-12 relative
/// to the ranges and points to 1e-9 of the curves' size. Unbounded ranges only on lines
/// (`form` Line): their extrema with the other curve must still be found.
pub fn curve_extrema(a: &dyn CurveView, form_a: &Form, b: &dyn CurveView, form_b: &Form) -> Extrema {
    extrema::run(a, form_a, b, form_b)
}
