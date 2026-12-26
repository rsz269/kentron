//! Levenberg–Marquardt least squares: the variables that make the sum of squares of some
//! residuals least, from a start, within bounds on each variable.
//!
//! Each step solves the normal equations of the residuals' linearization, damped by μ:
//! (JᵀJ + μI) h = −Jᵀr. μ shrinks after a step that gains about what the linearization
//! foretold and grows after one that does not, so the method runs as
//! Gauss–Newton near a solution (quadratically, where the residuals vanish there) and as
//! steepest descent far from one. Steps leaving the bounds are cut back onto them.

/// When to stop.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Settings {
    /// Most steps tried (taken or not).
    pub max_steps: usize,
    /// Stop once a step moves the variables less than `step_relative` times their size plus
    /// `step_absolute`.
    pub step_relative: f64,
    pub step_absolute: f64,
    /// Stop once the sum of squares is at most this.
    pub cost: f64,
    /// Stop once no component of the gradient (of half the sum of squares) exceeds this.
    pub gradient: f64,
}

/// Why the minimization stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Stop {
    /// The sum of squares fell to `Settings::cost`.
    Cost,
    /// The gradient vanished (within `Settings::gradient`).
    Gradient,
    /// Steps became too small to move the variables (within `Settings::step_*`).
    Step,
    /// `Settings::max_steps` steps were tried.
    Steps,
}

#[derive(Debug, Clone)]
pub(crate) struct Outcome {
    pub variables: Vec<f64>,
    /// The sum of squares of the residuals at `variables`.
    pub cost: f64,
    /// The steps tried and the residual evaluations made.
    pub steps: usize,
    pub evaluations: usize,
    pub stop: Stop,
}

/// The residuals at some variables, and the Jacobian's rows: each row the nonzero partial
/// derivatives of one residual, by variable index.
pub(crate) struct Evaluation {
    pub residuals: Vec<f64>,
    pub rows: Vec<Vec<(usize, f64)>>,
}

/// The variables making the sum of squares of `evaluate`'s residuals least, from `start`,
/// each kept within `lower[i]..=upper[i]`.
pub(crate) fn minimize(start: &[f64], lower: &[f64], upper: &[f64], mut evaluate: impl FnMut(&[f64]) -> Evaluation, settings: Settings) -> Outcome {
    use crate::pieces::set21;
    let mut adapted = |x: &[f64]| {
        let e = evaluate(x);
        set21::Evaluation { residuals: e.residuals, rows: e.rows }
    };
    let settings = set21::Settings { max_steps: settings.max_steps, step_relative: settings.step_relative, step_absolute: settings.step_absolute, cost: settings.cost, gradient: settings.gradient };
    let out = set21::least_squares(start, lower, upper, &mut adapted, settings);
    let stop = match out.stop {
        set21::Stop::Cost => Stop::Cost,
        set21::Stop::Gradient => Stop::Gradient,
        set21::Stop::Step => Stop::Step,
        set21::Stop::Steps => Stop::Steps,
    };
    Outcome { variables: out.variables, cost: out.cost, steps: out.steps, evaluations: out.evaluations, stop }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn settings() -> Settings {
        Settings { max_steps: 1000, step_relative: 1e-15, step_absolute: 1e-15, cost: 1e-30, gradient: 0.0 }
    }

    /// Rosenbrock's valley as residuals (10(y − x²), 1 − x), from (−1.2, 1): its least at (1, 1).
    #[test]
    fn rosenbrock_valley() {
        let out = minimize(&[-1.2, 1.0], &[f64::NEG_INFINITY; 2], &[f64::INFINITY; 2], |x| Evaluation {
            residuals: vec![10.0 * (x[1] - x[0] * x[0]), 1.0 - x[0]],
            rows: vec![vec![(0, -20.0 * x[0]), (1, 10.0)], vec![(0, -1.0)]],
        }, settings());
        assert!((out.variables[0] - 1.0).abs() < 1e-10 && (out.variables[1] - 1.0).abs() < 1e-10, "{out:?}");
    }

    /// A residual x + 1 with x kept at or above 0: the least within the bound is at 0.
    #[test]
    fn a_bound_holds_the_least_on_it() {
        let out = minimize(&[2.0], &[0.0], &[f64::INFINITY], |x| Evaluation { residuals: vec![x[0] + 1.0], rows: vec![vec![(0, 1.0)]] }, settings());
        assert_eq!(out.variables[0], 0.0, "{out:?}");
        assert!((out.cost - 1.0).abs() < 1e-12);
    }
}
