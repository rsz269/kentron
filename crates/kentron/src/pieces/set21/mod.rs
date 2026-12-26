//! Pieces: bounded nonlinear least squares, written in a clean room from behavioural requirements
//! (2026-12-22).

mod least;

// ---------------------------------------------------------------------------------------
// L. Bounded nonlinear least squares
// ---------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct Settings {
    /// Most steps tried (taken or not).
    pub max_steps: usize,
    /// Stop (Step) once a step moves the variables by less than `step_relative` times their
    /// size (Euclidean) plus `step_absolute`.
    pub step_relative: f64,
    pub step_absolute: f64,
    /// Stop (Cost) once the sum of squares is at most this.
    pub cost: f64,
    /// Stop (Gradient) once no component of the gradient of half the sum of squares (over
    /// the variables not held at a bound by it) exceeds this.
    pub gradient: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    Cost,
    Gradient,
    Step,
    /// `max_steps` steps tried.
    Steps,
}

/// The residuals at some variables, and the Jacobian by rows: row k lists the nonzero
/// partial derivatives of residual k as (variable index, value).
pub struct Evaluation {
    pub residuals: Vec<f64>,
    pub rows: Vec<Vec<(usize, f64)>>,
}

#[derive(Clone, Debug)]
pub struct Outcome {
    pub variables: Vec<f64>,
    /// The sum of squares of the residuals at `variables`.
    pub cost: f64,
    /// Steps tried, and calls of `evaluate`.
    pub steps: usize,
    pub evaluations: usize,
    pub stop: Stop,
}

/// L1. Variables near `start` making the sum of squares of `evaluate`'s residuals least,
/// each kept within `lower[i] ..= upper[i]` (bounds may be infinite; `start` is first
/// clamped into them), by Levenberg–Marquardt steps: each solves `(JᵀJ + μI) h = −Jᵀr`; the
/// trial point `x + h` is clamped into the bounds; it is taken when the sum of squares
/// falls, and μ is adapted by the ratio of the actual to the foretold fall (smaller after
/// good agreement, growing ever faster after successive failures), starting from 1e-3
/// times the largest diagonal entry of `JᵀJ` at the start. Stops as `Settings` says, tested
/// before each step (Cost first, then Gradient) and after each step tried (Step). The
/// Jacobian may be rank-deficient (free directions): the damping keeps the system
/// solvable. No variables: Cost or Gradient at once.
pub fn least_squares(start: &[f64], lower: &[f64], upper: &[f64], evaluate: &mut dyn FnMut(&[f64]) -> Evaluation, settings: Settings) -> Outcome {
    least::minimise(start, lower, upper, evaluate, settings)
}

// ---------------------------------------------------------------------------------------
// V. The grid a face is divided by
// ---------------------------------------------------------------------------------------
