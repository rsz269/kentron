//! Searches along one parameter.

/// The place in [a, b] where `f` is lowest, and its value there, if `f` falls and then rises.
/// Values that are not numbers count as high.
pub(crate) fn lowest(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> (f64, f64) {
    let value = |t: f64| {
        let v = f(t);
        if v.is_nan() {
            f64::INFINITY
        } else {
            v
        }
    };
    let mut best = 0.5 * (a + b);
    let mut least = value(best);
    let mut step = 0.25 * (b - a);
    for _ in 0..45 {
        // The lowest place is never further from `best` than two steps.
        let centre = best;
        for t in [centre - step, centre + step] {
            let v = value(t);
            if v < least {
                (best, least) = (t, v);
            }
        }
        step *= 0.5;
    }
    (best, least)
}

/// A place between `a` and `b` where `f` changes sign, given that its signs there differ.
pub(crate) fn sign_change(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let rising = f(a) < 0.0;
    let (mut before, mut after) = (a, b);
    for _ in 0..64 {
        let middle = 0.5 * (before + after);
        if middle == before || middle == after {
            break;
        }
        let v = f(middle);
        if v == 0.0 {
            return middle;
        }
        if (v < 0.0) == rising {
            before = middle;
        } else {
            after = middle;
        }
    }
    0.5 * (before + after)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_lowest_places_and_sign_changes() {
        let (t, v) = lowest(&|t| (t - 0.3).abs(), 0.0, 1.0);
        assert!((t - 0.3).abs() < 1e-12 && v < 1e-12);
        let (t, _) = lowest(&|t| t, 2.0, 3.0);
        assert!((t - 2.0).abs() < 1e-12);
        assert!((sign_change(&|t| t * t - 2.0, 0.0, 2.0) - 2f64.sqrt()).abs() < 1e-15);
        assert!((sign_change(&|t| 1.0 - t, 0.0, 5.0) - 1.0).abs() < 1e-15);
    }
}
