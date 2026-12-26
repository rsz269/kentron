//! Newton's method for an unconstrained minimum, as CadQuery's assembly solver poses its
//! problem: where the minimum is not unique (a part free to turn about an axis), it ends
//! where CadQuery's does.
//!
//! Each iteration solves (H + δI) d = −g. δ is 0 if H is positive definite;
//! else, the inertia corrected: the first time 1e-4, multiplied by 100 until H + δI is
//! positive definite; afterwards a third of the last δ, multiplied by 8 until it is. The step
//! is d, halved until the objective falls by at least 1e-8 of what the gradient foretells
//! (Armijo). It stops once no gradient component exceeds `tolerance`, or, the "acceptable"
//! level, once none exceeds `acceptable` and the objective changed by at most
//! `acceptable_change` (relative to it, or to 1 if less) over the last iteration.
//!
//! The method is published: A. Wächter and L. T. Biegler, *On the implementation of an
//! interior-point filter line-search algorithm for large-scale nonlinear programming*,
//! Mathematical Programming 106(1), 2006, 25-57 (read in its preprint of March 2004). Its
//! Algorithm IC gives the shift's rule and its constants (1e-4 first, times 100, then a third
//! of the last and times 8), and its line search the halving of the step and the form of the
//! sufficient-decrease test. The test's constant, 1e-8, and the "acceptable" level's rule are
//! not the paper's (which has 1e-4, and no such level): they are the
//! defaults of IPOPT, the solver CadQuery's assemblies are solved with (see THIRD-PARTY.md).

/// When to stop (CadQuery's options: tol 1e-14, acceptable_tol 1e-6 by default,
/// acceptable_obj_change_tol 1e-12, acceptable_iter 1).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Settings {
    pub tolerance: f64,
    pub acceptable: f64,
    pub acceptable_change: f64,
    pub max_iterations: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Stop {
    /// The gradient vanished within `tolerance`.
    Optimal,
    /// Within `acceptable` and no longer changing ("Solved_To_Acceptable_Level").
    Acceptable,
    /// `max_iterations` taken.
    Iterations,
    /// No step along the direction lowered the objective.
    LineSearch,
}

#[derive(Debug, Clone)]
pub(crate) struct Outcome {
    pub variables: Vec<f64>,
    pub objective: f64,
    pub iterations: usize,
    pub evaluations: usize,
    pub stop: Stop,
    /// The regularization δ of each iteration.
    pub regularizations: Vec<f64>,
}

/// The objective, its gradient and its Hessian (dense, row-major) at some variables.
pub(crate) struct Evaluation {
    pub objective: f64,
    pub gradient: Vec<f64>,
    pub hessian: Vec<f64>,
}

pub(crate) fn minimize(start: &[f64], mut evaluate: impl FnMut(&[f64]) -> Evaluation, settings: Settings) -> Outcome {
    use crate::pieces::set19;
    let mut adapted = |x: &[f64]| {
        let e = evaluate(x);
        set19::Evaluation { objective: e.objective, gradient: e.gradient, hessian: e.hessian }
    };
    let settings = set19::Settings { tolerance: settings.tolerance, acceptable: settings.acceptable, acceptable_change: settings.acceptable_change, max_iterations: settings.max_iterations };
    let out = set19::minimize(start, &mut adapted, settings);
    let stop = match out.stop {
        set19::Stop::Optimal => Stop::Optimal,
        set19::Stop::Acceptable => Stop::Acceptable,
        set19::Stop::Iterations => Stop::Iterations,
        set19::Stop::Stalled => Stop::LineSearch,
    };
    Outcome { variables: out.variables, objective: out.objective, iterations: out.iterations, evaluations: out.evaluations, stop, regularizations: out.regularizations }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Rosenbrock's function (1 − x)² + 100(y − x²)² from (−1.2, 1): its minimum (1, 1).
    #[test]
    fn rosenbrock() {
        let out = minimize(&[-1.2, 1.0], |v| {
            let (x, y) = (v[0], v[1]);
            Evaluation {
                objective: (1.0 - x).powi(2) + 100.0 * (y - x * x).powi(2),
                gradient: vec![-2.0 * (1.0 - x) - 400.0 * x * (y - x * x), 200.0 * (y - x * x)],
                hessian: vec![2.0 - 400.0 * y + 1200.0 * x * x, -400.0 * x, -400.0 * x, 200.0],
            }
        }, Settings { tolerance: 1e-12, acceptable: 0.0, acceptable_change: 0.0, max_iterations: 200 });
        assert!(out.stop == Stop::Optimal && (out.variables[0] - 1.0).abs() < 1e-9 && (out.variables[1] - 1.0).abs() < 1e-9, "{out:?}");
    }
}
