/// The parameter in `[first, last)` of the place that `u` has on a closed curve with the period `last - first`.
/// A `u` already there, and any `u` for which there is no answer, comes back unchanged.
pub fn wrap(u: f64, first: f64, last: f64) -> f64 {
    let answerable = u.is_finite() && first.is_finite() && last.is_finite() && first < last;
    if !answerable || (first <= u && u < last) {
        return u;
    }
    // Half size keeps the differences of enormous numbers finite.
    let scale = if (last - first).is_finite() && (u - first).is_finite() { 1.0 } else { 0.5 };
    let start = first * scale;
    let place = (start + (u * scale - start).rem_euclid(last * scale - start)) / scale;
    // Just below `last` the sum can round up to `last`, which is the same place as `first`.
    if place < last {
        place
    } else {
        first
    }
}

#[cfg(test)]
mod tests {
    use super::wrap;
    use std::f64::consts::TAU;

    #[test]
    fn inside_is_untouched() {
        for u in [0.0, 0.1, 1.0 / 3.0, 6.28] {
            assert_eq!(wrap(u, 0.0, TAU).to_bits(), u.to_bits());
        }
        assert_eq!(wrap(-0.0, 0.0, 1.0).to_bits(), (-0.0f64).to_bits());
    }

    #[test]
    fn whole_periods_are_removed_exactly_on_binary_fractions() {
        for turns in -50..=50 {
            for step in 0..16 {
                let expected = -1.5 + step as f64 * 0.25;
                assert_eq!(wrap(expected + turns as f64 * 4.0, -1.5, 2.5), expected);
            }
        }
        assert_eq!(wrap(2.5, -1.5, 2.5), -1.5);
    }

    #[test]
    fn result_is_in_range_and_at_the_same_place() {
        for i in -2000..2000 {
            let u = i as f64 * 0.377;
            let w = wrap(u, 1.1, 1.1 + TAU);
            assert!(w >= 1.1 && w < 1.1 + TAU);
            assert!((w.sin() - u.sin()).abs() < 1e-11 && (w.cos() - u.cos()).abs() < 1e-11);
        }
        for u in [-1e-20, -5e-324, -1e-17, 1.0, 1e300, -1e300] {
            let w = wrap(u, 0.0, 1.0);
            assert!((0.0..1.0).contains(&w), "{u} gave {w}");
        }
    }

    #[test]
    fn no_answer_gives_the_input() {
        assert!(wrap(f64::NAN, 0.0, 1.0).is_nan());
        assert_eq!(wrap(f64::INFINITY, 0.0, 1.0), f64::INFINITY);
        assert_eq!(wrap(7.0, 1.0, 1.0), 7.0);
        assert_eq!(wrap(7.0, 2.0, 1.0), 7.0);
        assert_eq!(wrap(7.0, f64::NAN, 1.0), 7.0);
        assert_eq!(wrap(7.0, 0.0, f64::INFINITY), 7.0);
    }

    #[test]
    fn enormous_numbers() {
        let w = wrap(1.7e308, -1e308, 1e308);
        assert!((w / -3e307 - 1.0).abs() < 1e-12);
        let w = wrap(1.5e308, -1e308, 0.0);
        assert!((w / -5e307 - 1.0).abs() < 1e-12);
    }
}
