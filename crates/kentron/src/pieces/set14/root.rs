//! Locating a sign change known to lie in an interval.

/// Rounds in which a Newton point is always taken when it lies in the bracket; after them
/// every other round halves the bracket, which bounds the total.
const FREE_ROUNDS: usize = 12;
const MAX_ROUNDS: usize = 160;

/// The parameter in `[lo, hi]` where a function negative near `lo` and positive near `hi`
/// crosses zero. `f` gives the value, the slope and the size of the value's rounding error.
///
/// The signs at the ends are taken on trust and never evaluated: if the function has one
/// sign throughout, the result tends to the end where the change would be. If the function
/// vanishes at an end without that being the root wanted, `start` must not be that end.
pub fn crossing(mut lo: f64, mut hi: f64, start: f64, mut f: impl FnMut(f64) -> (f64, f64, f64)) -> f64 {
    let span = hi - lo;
    if span.is_nan() || span <= 0.0 {
        return lo;
    }
    let mut x = if start >= lo && start <= hi { start } else { lo + 0.5 * span };
    for round in 0..MAX_ROUNDS {
        let (value, slope, noise) = f(x);
        let step = value / slope;
        let target = x - step;
        if value.abs() <= noise {
            // Indistinguishable from zero: one last correction if it is a small one.
            let usable = step.abs() <= 1e-6 * span && target >= lo && target <= hi;
            return if usable { target } else { x };
        }
        if value < 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        let inside = target >= lo && target <= hi;
        if inside && step.abs() <= f64::EPSILON * x.abs() {
            return target;
        }
        let middle = lo + 0.5 * (hi - lo);
        if middle <= lo || middle >= hi {
            return x;
        }
        x = if inside && (round < FREE_ROUNDS || round % 2 == 0) { target } else { middle };
    }
    x
}
