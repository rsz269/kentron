use crate::pieces::set40::spacing;
use crate::tolerance::PARAMETRIC;

/// A part `lo < hi` of a parameter direction; `reversed` when it is to be run through from `hi` to `lo`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Range {
    pub lo: f64,
    pub hi: f64,
    pub reversed: bool,
}

/// The part of the basis surface's parameter that one direction of an ISO 10303-42 rectangular trimmed surface
/// covers. `None` when the bounds coincide, leave a basis that does not repeat, or are not usable numbers.
pub fn trimmed_range(b1: f64, b2: f64, along: bool, period: Option<f64>, first: f64, last: f64) -> Option<Range> {
    if ![b1, b2, first, last].iter().all(|x| x.is_finite()) || (b2 - b1).abs() <= PARAMETRIC {
        return None;
    }
    let (lo, hi) = match period {
        None => (b1.min(b2), b1.max(b2)),
        Some(period) => cyclic_part(b1, b2, period, first)?,
    };
    if period.is_none() && (first - lo > PARAMETRIC || hi - last > PARAMETRIC) {
        return None;
    }
    // Numbers so large that a period vanishes in their rounding leave nothing between the bounds.
    (lo < hi && hi.is_finite()).then_some(Range { lo, hi, reversed: !along })
}

/// The part from `b1` upwards to `b2`, beginning in `[first, first + period)`.
fn cyclic_part(b1: f64, b2: f64, period: f64, first: f64) -> Option<(f64, f64)> {
    if !(period.is_finite() && period > PARAMETRIC) {
        return None;
    }
    let end = first + period;
    let mut lo = b1;
    if b1 < first || b1 >= end {
        lo = first + (b1 - first).rem_euclid(period);
        if lo >= end {
            lo = first;
        }
    }
    let mut length = (b2 - b1).rem_euclid(period);
    let mut b2_fits = b2 > lo && b2 - lo <= period;
    if length <= PARAMETRIC || period - length <= PARAMETRIC {
        length = period;
        // Only a bound that is the full turn to the last digits may stay.
        b2_fits = b2_fits && (lo + period - b2).abs() <= 4.0 * spacing(lo.abs().max(period));
    }
    if b2_fits {
        return Some((lo, b2));
    }
    let hi = lo + length;
    Some((lo, if hi - lo > period { hi - spacing(hi) } else { hi }))
}

#[cfg(test)]
mod tests {
    use super::{trimmed_range, Range};
    use std::f64::consts::{PI, TAU};

    fn range(lo: f64, hi: f64, reversed: bool) -> Option<Range> {
        Some(Range { lo, hi, reversed })
    }

    #[test]
    fn open_direction() {
        assert_eq!(trimmed_range(0.2, 0.7, true, None, 0.0, 1.0), range(0.2, 0.7, false));
        assert_eq!(trimmed_range(0.7, 0.2, false, None, 0.0, 1.0), range(0.2, 0.7, true));
        // The flag contradicts the order of the bounds.
        assert_eq!(trimmed_range(0.2, 0.7, false, None, 0.0, 1.0), range(0.2, 0.7, true));
        assert_eq!(trimmed_range(0.7, 0.2, true, None, 0.0, 1.0), range(0.2, 0.7, false));
    }

    #[test]
    fn open_direction_limits() {
        assert_eq!(trimmed_range(-5e-10, 1.0 + 5e-10, true, None, 0.0, 1.0), range(-5e-10, 1.0 + 5e-10, false));
        assert_eq!(trimmed_range(-2e-9, 0.5, true, None, 0.0, 1.0), None);
        assert_eq!(trimmed_range(0.5, 1.0 + 2e-9, true, None, 0.0, 1.0), None);
    }

    #[test]
    fn closed_direction() {
        for along in [true, false] {
            assert_eq!(trimmed_range(1.0, 2.0, along, Some(TAU), 0.0, TAU), range(1.0, 2.0, !along));
            let over_seam = trimmed_range(5.0, 1.0, along, Some(TAU), 0.0, TAU).unwrap();
            assert_eq!((over_seam.lo, over_seam.reversed), (5.0, !along));
            assert!((over_seam.hi - (1.0 + TAU)).abs() < 1e-14);
        }
        let from_minus = trimmed_range(-PI / 2.0, PI / 2.0, true, Some(TAU), 0.0, TAU).unwrap();
        assert!((from_minus.lo - 1.5 * PI).abs() < 1e-14 && (from_minus.hi - 2.5 * PI).abs() < 1e-14);
    }

    #[test]
    fn full_turns() {
        assert_eq!(trimmed_range(0.0, TAU, true, Some(TAU), 0.0, TAU), range(0.0, TAU, false));
        assert_eq!(trimmed_range(TAU, 0.0, false, Some(TAU), 0.0, TAU), range(0.0, TAU, true));
        for (b1, b2) in [(1.0, 1.0 + TAU), (1.0, 1.0 - 3.0 * TAU), (1.0, 1.0 + TAU + 5e-10), (1.0, 1.0 + TAU - 5e-10)] {
            let full = trimmed_range(b1, b2, true, Some(TAU), 0.0, TAU).unwrap();
            assert_eq!(full.lo, 1.0);
            assert!(full.hi - full.lo <= TAU && full.hi - full.lo > TAU - 1e-14);
        }
    }

    #[test]
    fn closed_direction_covers_what_walking_covers() {
        // On a period of 8 with integer bounds the walk can be done by counting.
        for b1 in -20..20 {
            for b2 in -20..20 {
                let answer = trimmed_range(b1 as f64, b2 as f64, true, Some(8.0), 3.0, 11.0);
                if b1 == b2 {
                    assert_eq!(answer, None);
                    continue;
                }
                let lo = (3..11).find(|x| (x - b1) % 8 == 0).unwrap();
                let hi = (lo + 1..=lo + 8).find(|x| (x - b2) % 8 == 0).unwrap();
                assert_eq!(answer, range(lo as f64, hi as f64, false));
            }
        }
    }

    #[test]
    fn unusable() {
        for period in [None, Some(TAU)] {
            assert_eq!(trimmed_range(1.0, 1.0 + 5e-10, true, period, 0.0, TAU), None);
            assert_eq!(trimmed_range(f64::NAN, 1.0, true, period, 0.0, TAU), None);
            assert_eq!(trimmed_range(1.0, f64::INFINITY, true, period, 0.0, TAU), None);
            assert_eq!(trimmed_range(1.0, 2.0, true, period, 0.0, f64::NAN), None);
        }
        for period in [0.0, 1e-9, -1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(trimmed_range(1.0, 2.0, true, Some(period), 0.0, 1.0), None);
        }
        assert_eq!(trimmed_range(1e300, 2e300, true, Some(1.0), 1e300, 1e300), None);
    }
}
