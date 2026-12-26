use crate::pieces::set40::spacing;

/// A place and the value there.
type Sample = (f64, f64);

/// A place where `f` changes sign between `a` and `b`: within `width` of it (or within the spacing of numbers at the
/// larger end, if that is more), or exactly zero. If the signs at the ends do not differ or a value is not finite,
/// the place seen with the smallest `|f|`.
pub fn zero_between(f: &mut dyn FnMut(f64) -> f64, a: f64, fa: f64, b: f64, fb: f64, width: f64) -> f64 {
    let mut best = if fa.is_nan() || fb.abs() < fa.abs() { (b, fb) } else { (a, fa) };
    let usable = [a, fa, b, fb].iter().all(|x| x.is_finite());
    if !usable || best.1 == 0.0 || (fa >= 0.0) == (fb >= 0.0) {
        return best.0;
    }
    let width = width.max(spacing(a.abs().max(b.abs())));
    let (mut lo, mut hi) = if a < b { ((a, fa), (b, fb)) } else { ((b, fb), (a, fa)) };
    let mut dropped: Option<Sample> = None;
    let mut half = f64::INFINITY;
    let mut tries = 0; // evaluations since the interval was last halved
    loop {
        let length = hi.0 - lo.0;
        let nearer_end = if lo.1.abs() <= hi.1.abs() { lo.0 } else { hi.0 };
        if length <= width {
            return nearer_end;
        }
        if length <= half {
            half = length / 2.0;
            tries = 0;
        }
        let middle = if length.is_finite() { lo.0 + length / 2.0 } else { lo.0 / 2.0 + hi.0 / 2.0 };
        let inside = |x: &f64| lo.0 < *x && *x < hi.0;
        // Every third evaluation at the latest halves the interval, whatever `f` does.
        let guess = if tries < 2 { just_past_zero(lo, hi, dropped, width, tries > 0) } else { None };
        let x = guess.filter(inside).unwrap_or(middle);
        if !inside(&x) {
            return nearer_end; // no number is left between the ends
        }
        let y = f(x);
        if !y.is_finite() {
            return best.0;
        }
        if y.abs() < best.1.abs() {
            best = (x, y);
        }
        if y == 0.0 {
            return x;
        }
        tries += 1;
        if (y > 0.0) == (lo.1 >= 0.0) {
            dropped = Some(lo);
            lo = (x, y);
        } else {
            dropped = Some(hi);
            hi = (x, y);
        }
    }
}

/// A place expected to lie a little beyond the zero as seen from the end nearer to it, and never beyond the middle, so
/// that the zero is enclosed in a short interval. `None` where the samples give no sensible estimate.
fn just_past_zero(lo: Sample, hi: Sample, third: Option<Sample>, width: f64, missed: bool) -> Option<f64> {
    let (base, other) = if lo.1.abs() <= hi.1.abs() { (lo, hi) } else { (hi, lo) };
    let span = other.0 - base.0;
    // The place as a function of the value, taken at value 0: a straight line, and what a parabola adds to it.
    let straight = base.1 / (base.1 - other.1) * span;
    let bend = third.map_or(0.0, |third| {
        let line = span / (other.1 - base.1);
        let next_line = (third.0 - other.0) / (third.1 - other.1);
        base.1 * (next_line - line) * (other.1 / (third.1 - base.1))
    });
    let share = (straight + bend) / span;
    if !(share > 0.0 && share < 1.0) {
        return None;
    }
    let (near, far, distance) =
        if share <= 0.5 { (base.0, other.0, share * span.abs()) } else { (other.0, base.0, (1.0 - share) * span.abs()) };
    // The bend is the error of the straight line; a fraction of it covers the much smaller error of the parabola.
    let margin = (bend.abs() / 8.0).max(width / 2.0) * if missed { 8.0 } else { 1.0 };
    let step = (distance + margin).max(width).min(span.abs() / 2.0);
    Some(if near < far { near + step } else { near - step })
}

#[cfg(test)]
mod tests {
    use super::zero_between;

    /// The answer and the number of evaluations; panics if `f` is asked outside the interval.
    fn run(f: &dyn Fn(f64) -> f64, a: f64, b: f64, width: f64) -> (f64, usize) {
        let mut count = 0;
        let mut counted = |x: f64| {
            assert!(x >= a.min(b) && x <= a.max(b));
            count += 1;
            f(x)
        };
        let zero = zero_between(&mut counted, a, f(a), b, f(b), width);
        (zero, count)
    }

    #[test]
    fn smooth_functions_take_about_a_dozen() {
        let cases: [(&dyn Fn(f64) -> f64, f64, f64, f64); 7] = [
            (&|x: f64| x * x - 2.0, 0.0, 2.0, 2f64.sqrt()),
            (&|x: f64| x * x * x - 2.0, 0.0, 2.0, 2f64.cbrt()),
            (&|x: f64| x.exp() - 5.0, 0.0, 4.0, 5f64.ln()),
            (&|x: f64| x.ln(), 0.1, 5.0, 1.0),
            (&|x: f64| x.sin(), 2.0, 4.0, std::f64::consts::PI),
            (&|x: f64| x.atan() - 0.5, -3.0, 8.0, 0.5f64.tan()),
            (&|x: f64| x.sinh() + 0.1 * x, -1.0, 2.0, 0.0),
        ];
        let mut total = 0;
        for (i, (f, a, b, zero)) in cases.iter().enumerate() {
            for (a, b) in [(*a, *b), (*b, *a)] {
                let (x, count) = run(f, a, b, 0.0);
                assert!((x - zero).abs() < 4e-15, "case {i}: {x}");
                assert!(count <= 18, "case {i}: {count} evaluations");
                total += count;
            }
        }
        assert!(total <= 13 * 14, "{total} evaluations for 14 zeros");
    }

    #[test]
    fn any_function_stays_within_three_times_bisection() {
        let jump = |at: f64| move |x: f64| if x < at { -1.0 } else { 1.0 };
        let lopsided = |at: f64| move |x: f64| if x < at { -1e-12 } else { 1e9 };
        let flat = |at: f64| move |x: f64| (x - at).powi(9);
        let steep = |at: f64| move |x: f64| (x - at).cbrt();
        for at in [1e-9, 0.1, 0.5, 0.77, 0.999999] {
            let functions: [&dyn Fn(f64) -> f64; 4] = [&jump(at), &lopsided(at), &flat(at), &steep(at)];
            for f in functions {
                for bits in [10, 30, 52] {
                    let width = 0.5f64.powi(bits);
                    let (x, count) = run(f, 0.0, 1.0, width);
                    assert!((x - at).abs() <= width * 1.000001 || f(x) == 0.0);
                    assert!(count <= 3 * bits as usize + 6, "{count} evaluations for {bits} halvings");
                }
            }
        }
    }

    #[test]
    fn zero_at_the_origin_needs_no_more_than_the_spacing_at_the_ends() {
        let (x, count) = run(&|x| if x < 1e-300 { -1.0 } else { 1.0 }, -1.0, 1.0, 0.0);
        assert!(x.abs() <= f64::EPSILON && count <= 3 * 53 + 6);
    }

    #[test]
    fn adjacent_signs() {
        let (x, _) = run(&|x| x * x * x - 3.0 * x + 1.0, 0.0, 1.0, 0.0);
        let f = |x: f64| x * x * x - 3.0 * x + 1.0;
        // A few spacings away, so that the rounding of f itself does not count.
        let away = 4.0 * f64::EPSILON;
        assert!(f(x - away) > 0.0 && f(x + away) < 0.0);
    }

    #[test]
    fn no_change_of_sign_or_bad_numbers() {
        assert_eq!(run(&|x| x + 1.0, 0.0, 1.0, 0.0), (0.0, 0));
        assert_eq!(run(&|x| x - 1.0, 0.0, 1.0, 0.0), (1.0, 0));
        assert_eq!(run(&|x| x, 0.0, 1.0, 0.0), (0.0, 0));
        assert_eq!(zero_between(&mut |x| x, f64::NAN, 1.0, 1.0, -0.5, 0.0), 1.0);
        assert_eq!(zero_between(&mut |x| x, 0.0, f64::NAN, 1.0, -0.5, 0.0), 1.0);
        assert_eq!(zero_between(&mut |x| x, 0.0, 0.5, 1.0, f64::NEG_INFINITY, 0.0), 0.0);
        assert_eq!(zero_between(&mut |_| f64::NAN, 0.0, -2.0, 1.0, 1.0, 0.0), 1.0);
        let (x, _) = run(&|x| x - 0.3, 0.0, 1.0, f64::NAN);
        assert!((x - 0.3).abs() < 1e-15);
    }

    #[test]
    fn enormous_interval() {
        let (x, count) = run(&|x| if x < 3e307 { -1.0 } else { 1.0 }, -1.7e308, 1.7e308, 0.0);
        assert!((x / 3e307 - 1.0).abs() < 1e-14 && count <= 3 * 55 + 6);
    }
}
