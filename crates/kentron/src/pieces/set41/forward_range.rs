/// The range an edge covers on a curve over `[low, high]` that closes but does not repeat, given the parameters found for its ends.
///
/// An end at the closing place becomes exactly `low` as the start and exactly `high` as the end; any other end is given as it came.
/// So both ends there give the whole curve. With a number that is not finite, or `high <= low`, both ends are given as they came.
pub fn forward_range(start: f64, end: f64, low: f64, high: f64) -> (f64, f64) {
    if ![start, end, low, high].into_iter().all(f64::is_finite) || high <= low {
        return (start, end);
    }
    // 1e-9 of the length, by way of half the length, which cannot overflow.
    let same_within = 2e-9 * (0.5 * high - 0.5 * low);
    let at_closing_place = |t: f64| (t - low).abs() <= same_within || (t - high).abs() <= same_within;
    (
        if at_closing_place(start) { low } else { start },
        if at_closing_place(end) { high } else { end },
    )
}

#[cfg(test)]
mod tests {
    use super::forward_range;

    fn assert_bits(got: (f64, f64), expected: (f64, f64)) {
        let bits = |(a, b): (f64, f64)| (a.to_bits(), b.to_bits());
        assert_eq!(bits(got), bits(expected), "{got:?} is not {expected:?}");
    }

    const DOMAINS: [(f64, f64); 4] = [(0.0, 1.0), (-3.0, 5.0), (0.0, std::f64::consts::TAU), (100.0, 100.5)];

    /// All the parameters the look-up may give for a place: near either side at the closing place, itself elsewhere.
    fn looked_up(t: f64, low: f64, high: f64) -> Vec<f64> {
        if t != low && t != high {
            return vec![t];
        }
        let slack = 0.9e-9 * (high - low);
        [low, high].into_iter().flat_map(|side| [side - slack, side, side + slack]).collect()
    }

    /// Every range between grid points is found again, whichever side the look-up gave.
    #[test]
    fn finds_the_range_again() {
        for (low, high) in DOMAINS {
            let grid: Vec<f64> = (0..=16).map(|i| if i == 16 { high } else { low + (high - low) * i as f64 / 16.0 }).collect();
            for (i, &from) in grid.iter().enumerate() {
                for &to in &grid[i + 1..] {
                    for start in looked_up(from, low, high) {
                        for end in looked_up(to, low, high) {
                            assert_bits(forward_range(start, end, low, high), (from, to));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn ends_elsewhere_stay_as_they_came() {
        for (start, end) in [(0.2, 0.7), (0.7, 0.2), (0.4, 0.4), (-0.0, 0.5), (0.5, -0.0)] {
            assert_bits(forward_range(start, end, -1.0, 1.0), (start, end));
        }
    }

    #[test]
    fn same_place_is_a_part_of_the_length() {
        for (low, high) in DOMAINS {
            let near = 0.9e-9 * (high - low);
            let far = 1.1e-9 * (high - low);
            let middle = 0.5 * (low + high);
            assert_bits(forward_range(high - near, middle, low, high), (low, middle));
            assert_bits(forward_range(high - far, middle, low, high), (high - far, middle));
            assert_bits(forward_range(middle, low + near, low, high), (middle, high));
            assert_bits(forward_range(middle, low + far, low, high), (middle, low + far));
        }
    }

    #[test]
    fn bad_numbers_stay_as_they_came() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_bits(forward_range(bad, 0.0, 0.0, 1.0), (bad, 0.0));
            assert_bits(forward_range(1.0, bad, 0.0, 1.0), (1.0, bad));
            assert_bits(forward_range(1.0, 0.0, bad, 1.0), (1.0, 0.0));
            assert_bits(forward_range(1.0, 0.0, 0.0, bad), (1.0, 0.0));
        }
        assert_bits(forward_range(1.0, 0.0, 1.0, 0.0), (1.0, 0.0));
        assert_bits(forward_range(1.0, 1.0, 1.0, 1.0), (1.0, 1.0));
    }

    #[test]
    fn huge_domain_does_not_overflow() {
        assert_bits(forward_range(f64::MAX, 0.0, f64::MIN, f64::MAX), (f64::MIN, 0.0));
        assert_bits(forward_range(1.0, 2.0, f64::MIN, f64::MAX), (1.0, 2.0));
    }
}
