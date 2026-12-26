//! A pipe swept round corners, written in a clean room from behavioural requirements (2026-12-22).

// ---------------------------------------------------------------------------------------
// K. A pipe round corners
// ---------------------------------------------------------------------------------------

/// What a corner of a pipe swept round corners needs: the section at the corner reaches
/// `inside` past the corner's axis into the corner (positive: it does), `along` and `back`
/// past the plane square to the incoming tangent there, forwards and backwards; `straight`
/// whether the spine pieces before and after are straight.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CornerReach {
    pub inside: f64,
    pub along: f64,
    pub back: f64,
    pub straight: [bool; 2],
}

/// K1. (trimmed, in_plane): the pieces' sweeps are trimmed at the corner where the section
/// reaches inside it; they meet in the plane bisecting the corner where both pieces are
/// straight and the section reaches neither along nor back (it lies square to them).
pub(crate) fn corner_kind(reach: CornerReach) -> (bool, bool) {
    // Any positive reach counts, however small.
    let reaches = |distance: f64| distance > 0.0;
    let square = !reaches(reach.along) && !reaches(reach.back);
    let both_straight = reach.straight[0] && reach.straight[1];
    (reaches(reach.inside), both_straight && square)
}

/// K2. A length the whole construction fits in, with room: four times the sum of the
/// section's box diagonal and the spine's length (the sum of `pieces`' chord lengths), at
/// least `4e-9`.
pub(crate) fn working_size(section_diagonal: f64, chords: &[f64]) -> f64 {
    let spine: f64 = chords.iter().sum();
    (4.0 * (section_diagonal + spine)).max(4e-9)
}

#[cfg(test)]
mod tests {
    use super::*;

    // K1

    fn reach(inside: f64, along: f64, back: f64, straight: [bool; 2]) -> CornerReach {
        CornerReach { inside, along, back, straight }
    }

    #[test]
    fn corner_is_trimmed_where_reached_inside() {
        let both = [true, true];
        assert_eq!(corner_kind(reach(1.0, 0.0, 0.0, both)), (true, true));
        assert_eq!(corner_kind(reach(0.0, 0.0, 0.0, both)), (false, true));
        assert_eq!(corner_kind(reach(-1.0, 0.0, 0.0, both)), (false, true));
    }

    #[test]
    fn corner_meets_in_plane_only_if_straight_and_square() {
        let both = [true, true];
        for straight in [[true, false], [false, true], [false, false]] {
            assert_eq!(corner_kind(reach(1.0, 0.0, 0.0, straight)), (true, false));
        }
        assert_eq!(corner_kind(reach(1.0, 0.5, 0.0, both)), (true, false));
        assert_eq!(corner_kind(reach(1.0, 0.0, 0.5, both)), (true, false));
        assert_eq!(corner_kind(reach(1.0, 0.5, 0.5, both)), (true, false));
    }

    #[test]
    fn corner_counts_any_reach_above_zero() {
        let both = [true, true];
        assert_eq!(corner_kind(reach(1e-12, 0.0, 0.0, both)), (true, true));
        assert_eq!(corner_kind(reach(0.0, 1e-12, 0.0, both)), (false, false));
        assert_eq!(corner_kind(reach(0.0, 0.0, 1e-12, both)), (false, false));
        assert_eq!(corner_kind(reach(-1e-12, -1e-12, -1e-12, both)), (false, true));
    }

    // K2

    #[test]
    fn working_size_is_four_times_the_sum_with_a_floor() {
        assert_eq!(working_size(1.0, &[2.0, 3.0]), 24.0);
        assert_eq!(working_size(1.0, &[]), 4.0);
        assert_eq!(working_size(0.0, &[]), 4e-9);
        assert_eq!(working_size(1e-10, &[1e-10]), 4e-9);
    }
}
