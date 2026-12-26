//! How far a form feature is swept, and which parts of the swept space are its body.

use super::LINEAR;

/// How far a feature goes from its profile.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Extent<F> {
    /// To this distance; negative goes against the direction.
    Length(f64),
    /// To the first meeting with the face, on whichever side it lies.
    Until(F),
    /// Between two faces, in any order.
    Between(F, F),
    /// This far towards the face, but not past it.
    UntilLength(F, f64),
    /// Along the direction to the end of the base.
    ToEnd,
    /// Through the whole base, both ways.
    Through,
}

/// Whether the feature adds material to the base or takes it away.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    Add,
    Remove,
}

/// What can be asked about the sweep's surroundings. Distances are along the direction from the
/// profile's plane; `at` may lie outside the profile. They carry rounding errors.
pub trait Surroundings<F> {
    /// The least and greatest distance at which the base has any point.
    fn base_reach(&self) -> (f64, f64);
    /// Finite bounds, perhaps a little wide, on the distances at which lines of the sweep meet the face; None if none can.
    fn face_reach(&self, face: &F) -> Option<(f64, f64)>;
    /// Where the line through the profile's point `at` meets the face, in increasing order.
    fn meets(&self, at: [f64; 2], face: &F) -> Vec<f64>;
    /// Where that line enters and leaves the base's material, as increasing pairs.
    fn material(&self, at: [f64; 2]) -> Vec<(f64, f64)>;
}

/// The span (least, greatest distance) to sweep so that it holds every point that may belong to the feature.
/// It ends exactly at the profile or at a given length, and a little beyond a face or the base.
/// Err tells why the extent describes nothing. The mode makes no difference to the span.
pub fn span<F>(extent: &Extent<F>, _mode: Mode, around: &dyn Surroundings<F>) -> Result<(f64, f64), String> {
    match extent {
        Extent::Length(length) => {
            check_length(*length)?;
            Ok((length.min(0.0), length.max(0.0)))
        }
        Extent::Until(face) => {
            let (low, high) = reach_off_profile(face, around)?;
            let (low, high) = (low.min(0.0), high.max(0.0));
            let extra = overshoot(high - low);
            let start = if low < -LINEAR { low - extra } else { 0.0 };
            let end = if high > LINEAR { high + extra } else { 0.0 };
            Ok((start, end))
        }
        Extent::Between(one, other) => {
            let (low, high) = joint_reach(one, other, around)?;
            if high - low <= LINEAR {
                return Err("the two faces coincide: there is nothing between them".to_string());
            }
            let extra = overshoot(high - low);
            Ok((low - extra, high + extra))
        }
        Extent::UntilLength(face, length) => {
            check_length(*length)?;
            let length = length.abs();
            let (low, high) = reach_off_profile(face, around)?;
            let ahead = mostly_ahead((low, high));
            // Lines that miss the face go the whole length to the main side; only lines that meet it go to the other.
            let other_side = if ahead { -low } else { high };
            let other_end = if other_side <= LINEAR {
                0.0
            } else if other_side < length {
                other_side + overshoot(other_side)
            } else {
                length
            };
            Ok(if ahead { (0.0 - other_end, length) } else { (-length, other_end) })
        }
        Extent::ToEnd => {
            let (_, high) = base_reach(around)?;
            if high <= LINEAR {
                return Err("the base has nothing ahead of the profile".to_string());
            }
            Ok((0.0, high + overshoot(high)))
        }
        Extent::Through => {
            let (low, high) = base_reach(around)?;
            let extra = overshoot(high - low);
            Ok((low - extra, high + extra))
        }
    }
}

/// Whether the point at distance `t` on the line through `at` belongs to the feature's body;
/// None where that cannot be told because the line misses a face it needs.
pub fn belongs<F>(at: [f64; 2], t: f64, extent: &Extent<F>, mode: Mode, around: &dyn Surroundings<F>) -> Option<bool> {
    let (one_end, other_end) = match (extent, mode) {
        (Extent::Length(length), _) => (0.0, *length),
        (Extent::Until(face), _) => (0.0, first_meeting(at, face, around)?),
        (Extent::Between(one, other), _) => stretch_between(at, one, other, around)?,
        (Extent::UntilLength(face, length), _) => {
            let length = length.abs();
            let end = match first_meeting(at, face, around) {
                Some(meeting) => meeting.clamp(-length.max(0.0), length.max(0.0)),
                None if mostly_ahead(reach_off_profile(face, around).ok()?) => length,
                None => -length,
            };
            (0.0, end)
        }
        (Extent::ToEnd, Mode::Remove) => (0.0, f64::INFINITY),
        (Extent::ToEnd, Mode::Add) => (0.0, material_ends(at, around).1.max(0.0)),
        (Extent::Through, Mode::Remove) => (f64::NEG_INFINITY, f64::INFINITY),
        (Extent::Through, Mode::Add) => material_ends(at, around),
    };
    Some(one_end.min(other_end) < t && t < one_end.max(other_end))
}

/// How far to go past a face that will cut the sweep, for a sweep of this length.
fn overshoot(length: f64) -> f64 {
    (length * 1e-3).max(100.0 * LINEAR)
}

fn check_length(length: f64) -> Result<(), String> {
    if length.is_finite() && length.abs() >= LINEAR {
        Ok(())
    } else {
        Err(format!("a length of {length} describes nothing"))
    }
}

fn base_reach<F>(around: &dyn Surroundings<F>) -> Result<(f64, f64), String> {
    let (low, high) = around.base_reach();
    if low.is_finite() && high.is_finite() && low <= high {
        Ok((low, high))
    } else {
        Err("the base is empty or has no finite reach".to_string())
    }
}

fn face_reach<F>(face: &F, around: &dyn Surroundings<F>) -> Result<(f64, f64), String> {
    match around.face_reach(face) {
        Some((low, high)) if low.is_finite() && high.is_finite() => Ok((low.min(high), low.max(high))),
        _ => Err("no line of the sweep can meet the face".to_string()),
    }
}

/// The face's reach, refused where the face lies in the profile's own plane and so on neither side.
fn reach_off_profile<F>(face: &F, around: &dyn Surroundings<F>) -> Result<(f64, f64), String> {
    let (low, high) = face_reach(face, around)?;
    if low >= -LINEAR && high <= LINEAR {
        return Err("the face lies in the profile's plane".to_string());
    }
    Ok((low, high))
}

fn joint_reach<F>(one: &F, other: &F, around: &dyn Surroundings<F>) -> Result<(f64, f64), String> {
    let (first, second) = (face_reach(one, around)?, face_reach(other, around)?);
    Ok((first.0.min(second.0), first.1.max(second.1)))
}

/// Whether a reach lies more ahead of the profile than behind it; ahead if equally.
fn mostly_ahead((low, high): (f64, f64)) -> bool {
    low + high >= -LINEAR
}

/// Which side a line takes that could go either way: the one where the reach ends sooner, ahead if equal.
/// The reach is the same for all lines, so they all agree.
fn undecided_goes_ahead(reach: Result<(f64, f64), String>) -> bool {
    reach.map_or(true, |(low, high)| low + high <= LINEAR)
}

/// The signed distance at which the line first meets the face, away from the profile.
fn first_meeting<F>(at: [f64; 2], face: &F, around: &dyn Surroundings<F>) -> Option<f64> {
    let meetings = finite_meetings(at, face, around);
    let ahead = meetings.iter().copied().filter(|&s| s > LINEAR).reduce(f64::min);
    let behind = meetings.iter().copied().filter(|&s| s < -LINEAR).reduce(f64::max);
    if ahead.is_some() && behind.is_some() {
        return if undecided_goes_ahead(face_reach(face, around)) { ahead } else { behind };
    }
    ahead.or(behind)
}

fn finite_meetings<F>(at: [f64; 2], face: &F, around: &dyn Surroundings<F>) -> Vec<f64> {
    around.meets(at, face).into_iter().filter(|s| s.is_finite()).collect()
}

/// The place on a line where it meets one of two faces, or both at once.
struct Crossing {
    distance: f64,
    of_one: bool,
    of_other: bool,
}

/// The stretch of the line nearest the profile that has one face at each end and neither within.
/// None if the line misses a face; an empty stretch if it meets both only in the same place.
fn stretch_between<F>(at: [f64; 2], one: &F, other: &F, around: &dyn Surroundings<F>) -> Option<(f64, f64)> {
    let (on_one, on_other) = (finite_meetings(at, one, around), finite_meetings(at, other, around));
    if on_one.is_empty() || on_other.is_empty() {
        return None;
    }
    let mut meetings: Vec<(f64, bool)> = on_one.into_iter().map(|s| (s, true)).collect();
    meetings.extend(on_other.into_iter().map(|s| (s, false)));
    meetings.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut crossings: Vec<Crossing> = Vec::new();
    for (distance, is_one) in meetings {
        match crossings.last_mut() {
            Some(last) if distance - last.distance <= LINEAR => {
                last.of_one |= is_one;
                last.of_other |= !is_one;
            }
            _ => crossings.push(Crossing { distance, of_one: is_one, of_other: !is_one }),
        }
    }
    let stretches: Vec<(f64, f64)> = crossings
        .windows(2)
        .filter(|pair| (pair[0].of_one && pair[1].of_other) || (pair[0].of_other && pair[1].of_one))
        .map(|pair| (pair[0].distance, pair[1].distance))
        .collect();

    let from_profile = |&(low, high): &(f64, f64)| low.max(-high).max(0.0);
    let least = stretches.iter().map(from_profile).fold(f64::INFINITY, f64::min);
    let mut nearest = stretches.iter().copied().filter(|stretch| from_profile(stretch) <= least + LINEAR);
    let chosen = if undecided_goes_ahead(joint_reach(one, other, around)) { nearest.last() } else { nearest.next() };
    Some(chosen.unwrap_or((0.0, 0.0)))
}

/// The first and last distance at which the line has material of the base; equal if it has none.
fn material_ends<F>(at: [f64; 2], around: &dyn Surroundings<F>) -> (f64, f64) {
    // A line that only grazes the base has pieces of no length, which its neighbours lack.
    let pieces = around.material(at).into_iter().filter(|(enter, leave)| leave - enter > LINEAR);
    pieces.reduce(|all, piece| (all.0.min(piece.0), all.1.max(piece.1))).unwrap_or((0.0, 0.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use Extent::*;

    /// Half the side of the square profile the scenes are made for.
    const HALF: f64 = 1.0;
    const PLACES: [f64; 5] = [-0.93, -0.41, 0.07, 0.38, 0.89];

    #[derive(Clone, Copy, Debug)]
    enum Face {
        /// The plane t = height + slope . at
        Plane([f64; 2], f64),
        /// Centre (u, v, t) and radius
        Ball([f64; 3], f64),
        Nowhere,
    }

    /// A base of boxes, each from one corner (u, v, t) to the other.
    struct Scene(Vec<([f64; 3], [f64; 3])>);

    impl Surroundings<Face> for Scene {
        fn base_reach(&self) -> (f64, f64) {
            let start = (f64::INFINITY, f64::NEG_INFINITY);
            self.0.iter().fold(start, |reach, (low, high)| (reach.0.min(low[2]), reach.1.max(high[2])))
        }
        fn face_reach(&self, face: &Face) -> Option<(f64, f64)> {
            match *face {
                Face::Plane(slope, height) => {
                    let rise = HALF * (slope[0].abs() + slope[1].abs());
                    Some((height - rise, height + rise))
                }
                Face::Ball(centre, radius) => Some((centre[2] - radius, centre[2] + radius)),
                Face::Nowhere => None,
            }
        }
        fn meets(&self, at: [f64; 2], face: &Face) -> Vec<f64> {
            match *face {
                Face::Plane(slope, height) => vec![height + slope[0] * at[0] + slope[1] * at[1]],
                Face::Ball(centre, radius) => {
                    let left = radius * radius - (at[0] - centre[0]).powi(2) - (at[1] - centre[1]).powi(2);
                    if left < 0.0 { Vec::new() } else { vec![centre[2] - left.sqrt(), centre[2] + left.sqrt()] }
                }
                Face::Nowhere => Vec::new(),
            }
        }
        fn material(&self, at: [f64; 2]) -> Vec<(f64, f64)> {
            let over = |low: &[f64; 3], high: &[f64; 3]| (0..2).all(|i| low[i] < at[i] && at[i] < high[i]);
            let mut pieces: Vec<(f64, f64)> = self.0.iter().filter(|(l, h)| over(l, h)).map(|(l, h)| (l[2], h[2])).collect();
            pieces.sort_by(|a, b| a.0.total_cmp(&b.0));
            pieces
        }
    }

    fn level(height: f64) -> Face {
        Face::Plane([0.0, 0.0], height)
    }

    /// Two plates with a gap; the upper one covers only u > 0.
    fn plates() -> Scene {
        Scene(vec![([-5.0, -5.0, 1.0], [5.0, 5.0, 2.0]), ([0.0, -5.0, 4.0], [5.0, 5.0, 6.0])])
    }

    fn grid() -> Vec<[f64; 2]> {
        PLACES.iter().flat_map(|&u| PLACES.iter().map(move |&v| [u, v])).collect()
    }

    fn body(extent: Extent<Face>, mode: Mode, at: [f64; 2], t: f64) -> Option<bool> {
        belongs(at, t, &extent, mode, &plates())
    }

    fn swept(extent: Extent<Face>) -> Result<(f64, f64), String> {
        let add = span(&extent, Mode::Add, &plates());
        assert_eq!(add, span(&extent, Mode::Remove, &plates()));
        add
    }

    /// Past `edge`, by clearly more than rounding and by little of the whole.
    fn just_past(value: f64, edge: f64, whole: f64) -> bool {
        let extra = (value - edge) * edge.signum();
        extra > 5e-6 && extra < (0.02 * whole).max(2e-5)
    }

    /// Which side of the face a point is on, straight from the face's equation.
    fn side(face: Face, at: [f64; 2], t: f64) -> bool {
        match face {
            Face::Plane(slope, height) => t > height + slope[0] * at[0] + slope[1] * at[1],
            Face::Ball(c, r) => (at[0] - c[0]).powi(2) + (at[1] - c[1]).powi(2) + (t - c[2]).powi(2) > r * r,
            Face::Nowhere => true,
        }
    }

    const STEP: f64 = 0.005;

    /// Walks from `t` by `step` until the side of the face changes, up to 2000 steps.
    fn walk(face: Face, at: [f64; 2], t: f64, step: f64) -> Option<f64> {
        let here = side(face, at, t);
        (1..=2000).map(|i| t + step * i as f64).find(|&s| side(face, at, s) != here)
    }

    #[test]
    fn length_goes_from_the_profile_either_way() {
        assert_eq!(swept(Length(3.0)), Ok((0.0, 3.0)));
        assert_eq!(swept(Length(-3.0)), Ok((-3.0, 0.0)));
        for bad in [0.0, 5e-8, -5e-8, f64::NAN, f64::INFINITY] {
            assert!(swept(Length(bad)).is_err());
            assert!(swept(UntilLength(level(5.0), bad)).is_err());
        }
        for (t, ahead, behind) in [(-3.1, false, false), (-2.9, false, true), (2.9, true, false), (3.1, false, false)] {
            assert_eq!(body(Length(3.0), Mode::Add, [0.0, 0.0], t), Some(ahead));
            assert_eq!(body(Length(-3.0), Mode::Remove, [0.0, 0.0], t), Some(behind));
        }
    }

    #[test]
    fn until_agrees_with_walking_to_the_face() {
        let faces = [
            level(3.0),
            level(-3.0),
            Face::Plane([1.5, 0.4], 0.0),
            Face::Plane([0.3, -0.7], 4.0),
            Face::Ball([0.0, 0.0, 5.0], 1.1),
            Face::Ball([0.2, 0.0, -5.0], 2.0),
        ];
        for face in faces {
            for at in grid() {
                let end = walk(face, at, 0.0, STEP).or_else(|| walk(face, at, 0.0, -STEP));
                for i in -80..80 {
                    let t = 0.1 * i as f64 + 0.05;
                    if end.map_or(false, |end| (t - end).abs() < 2.5 * STEP) {
                        continue;
                    }
                    let expected = end.map(|end| t * end > 0.0 && t.abs() < end.abs());
                    assert_eq!(body(Until(face), Mode::Add, at, t), expected, "{face:?} {at:?} {t}");
                }
            }
        }
    }

    #[test]
    fn until_ignores_the_face_at_the_profile() {
        for noise in [0.0, 1e-11, -1e-11] {
            assert_eq!(body(Until(level(noise)), Mode::Add, [0.3, 0.3], 1.0), None);
            assert!(swept(Until(level(noise))).is_err());
        }
        // A ball through the profile's origin: the other meeting counts.
        let ball = Face::Ball([0.0, 0.0, 2.0], 2.0);
        assert_eq!(body(Until(ball), Mode::Add, [0.0, 0.0], 3.9), Some(true));
        assert_eq!(body(Until(ball), Mode::Add, [0.0, 0.0], 4.1), Some(false));
        assert!(swept(Until(Face::Nowhere)).is_err());
    }

    #[test]
    fn lines_with_the_face_on_both_sides_agree() {
        // The profile lies inside the ball; each cell (ahead, behind) has one answer.
        for height in [-0.5, -1e-12, 0.0, 1e-12, 0.5] {
            let ball = Face::Ball([0.3, 0.0, height], 3.0);
            for t in [-1.0, 1.0] {
                let answers: Vec<_> = grid().iter().map(|&at| body(Until(ball), Mode::Remove, at, t)).collect();
                assert!(answers.iter().all(|answer| *answer == answers[0]), "{height} {t}");
            }
        }
    }

    #[test]
    fn cells_agree_where_the_face_crosses_the_profile() {
        // The ball cuts the profile's plane in a circle smaller than the profile, so its inside is
        // divided by the profile into two cells, and lines beyond the circle pass through one of them.
        for height in [0.5, -0.5] {
            let ball = Face::Ball([0.0, 0.0, height], 0.8);
            let (mut ahead, mut behind) = (Vec::new(), Vec::new());
            for at in grid() {
                for i in -30..30 {
                    let t = 0.05 * i as f64 + 0.025;
                    if !side(ball, at, t) {
                        let cell = if t > 0.0 { &mut ahead } else { &mut behind };
                        cell.push(body(Until(ball), Mode::Remove, at, t));
                    }
                }
            }
            for cell in [ahead, behind] {
                assert!(cell.len() > 1 && cell.iter().all(|answer| *answer == cell[0]), "{height}");
            }
        }
    }

    #[test]
    fn between_agrees_with_walking_to_both_faces() {
        let pairs = [
            (level(-1.0), level(2.0)),
            (level(0.0), level(2.0)),
            (level(3.0), level(5.0)),
            (Face::Plane([1.0, 0.0], 0.03), Face::Plane([-1.0, 0.5], 0.0)),
            (level(-1.0), Face::Ball([0.0, 0.0, 4.0], 1.2)),
        ];
        for (one, other) in pairs {
            for at in grid() {
                let misses = plates().meets(at, &one).is_empty() || plates().meets(at, &other).is_empty();
                for i in -16..28 {
                    let t = 0.25 * i as f64 + 0.06;
                    if [one, other].iter().any(|face| plates().meets(at, face).iter().any(|s| (s - t).abs() < 2.5 * STEP)) {
                        continue;
                    }
                    // Walking each way, which face comes first?
                    let first = |step: f64| match (walk(one, at, t, step), walk(other, at, t, step)) {
                        (Some(a), Some(b)) => Some((a - t).abs() < (b - t).abs()),
                        (a, b) => a.map(|_| true).or(b.map(|_| false)),
                    };
                    let inside = matches!((first(STEP), first(-STEP)), (Some(up), Some(down)) if up != down);
                    let expected = if misses { None } else { Some(inside) };
                    assert_eq!(body(Between(one, other), Mode::Add, at, t), expected, "{one:?} {other:?} {at:?} {t}");
                    assert_eq!(body(Between(other, one), Mode::Add, at, t), expected);
                }
            }
        }
    }

    #[test]
    fn between_takes_the_nearest_stretch() {
        // Shells between concentric balls: on the axis -5..-3 and 1..3 about the centre at -1.
        let (inner, outer) = (Face::Ball([0.0, 0.0, -1.0], 2.0), Face::Ball([0.0, 0.0, -1.0], 4.0));
        for (t, expected) in [(-4.0, false), (-1.0, false), (0.5, false), (2.0, true), (3.5, false)] {
            assert_eq!(body(Between(inner, outer), Mode::Add, [0.0, 0.0], t), Some(expected));
        }
        // The profile on one face, within the other: both stretches touch it; rounding must not decide.
        let ball = Face::Ball([0.0, 0.0, 0.5], 2.0);
        for noise in [0.0, 1e-11, -1e-11] {
            for at in grid() {
                assert_eq!(body(Between(level(noise), ball), Mode::Add, at, -0.3), Some(true));
                assert_eq!(body(Between(ball, level(noise)), Mode::Add, at, 0.3), Some(false));
            }
        }
        // Both faces at 1 and one of them again at 5: the stretch 1..5 has one at each end.
        let touching = Face::Ball([0.0, 0.0, 3.0], 2.0);
        assert_eq!(body(Between(level(1.0), touching), Mode::Add, [0.0, 0.0], 3.0), Some(true));
        assert_eq!(body(Between(level(1.0), level(1.0)), Mode::Add, [0.0, 0.0], 1.0), Some(false));
    }

    #[test]
    fn until_length_stops_at_the_nearer_of_the_two() {
        for sign in [1.0, -1.0] {
            for length in [2.0, -2.0, 9.0] {
                let end = 4.0_f64.min(f64::abs(length));
                for i in 0..100 {
                    let t = 0.1 * i as f64 + 0.05;
                    let extent = UntilLength(level(4.0 * sign), length);
                    assert_eq!(body(extent, Mode::Add, [0.1, 0.2], t * sign), Some(t < end));
                    assert_eq!(body(extent, Mode::Add, [0.1, 0.2], -t * sign), Some(false));
                }
            }
            // A line that misses the ball goes the whole length to the ball's side.
            let ball = Face::Ball([0.0, 0.0, 4.0 * sign], 0.5);
            assert_eq!(body(UntilLength(ball, 9.0), Mode::Add, [0.9, 0.9], 8.9 * sign), Some(true));
            assert_eq!(body(UntilLength(ball, 9.0), Mode::Add, [0.9, 0.9], 9.1 * sign), Some(false));
            assert_eq!(body(UntilLength(ball, 9.0), Mode::Add, [0.0, 0.0], 3.6 * sign), Some(false));
        }
        assert_eq!(swept(UntilLength(level(4.0), 2.0)), Ok((0.0, 2.0)));
        assert_eq!(swept(UntilLength(level(-4.0), 2.0)), Ok((-2.0, 0.0)));
        assert!(swept(UntilLength(Face::Nowhere, 2.0)).is_err());
        assert!(swept(UntilLength(level(0.0), 2.0)).is_err());
        assert_eq!(body(UntilLength(Face::Nowhere, 2.0), Mode::Add, [0.0, 0.0], 1.0), None);
        assert_eq!(body(UntilLength(level(3.0), f64::NAN), Mode::Add, [0.0, 0.0], 5.0), Some(false));
    }

    #[test]
    fn to_end_and_through_follow_the_base() {
        let (left, right) = ([-0.5, 0.0], [0.5, 0.0]);
        // t, then: to end added left, right; through added left, right; to end removed
        let table = [
            (-1.0, false, false, false, false, false),
            (0.5, true, true, false, false, true),
            (1.5, true, true, true, true, true),
            (3.0, false, true, false, true, true),
            (5.0, false, true, false, true, true),
            (7.0, false, false, false, false, true),
        ];
        for (t, end_left, end_right, through_left, through_right, removed) in table {
            assert_eq!(body(ToEnd, Mode::Add, left, t), Some(end_left), "{t}");
            assert_eq!(body(ToEnd, Mode::Add, right, t), Some(end_right), "{t}");
            assert_eq!(body(Through, Mode::Add, left, t), Some(through_left), "{t}");
            assert_eq!(body(Through, Mode::Add, right, t), Some(through_right), "{t}");
            assert_eq!(body(ToEnd, Mode::Remove, left, t), Some(removed), "{t}");
            assert_eq!(body(Through, Mode::Remove, left, t), Some(true), "{t}");
        }
        // A line past the base, and a base wholly behind the profile
        assert_eq!(body(Through, Mode::Add, [9.0, 0.0], 1.5), Some(false));
        let behind = Scene(vec![([-5.0, -5.0, -4.0], [5.0, 5.0, 0.0])]);
        assert!(span::<Face>(&ToEnd, Mode::Add, &behind).is_err());
        assert_eq!(belongs::<Face>([0.0, 0.0], -1.0, &ToEnd, Mode::Add, &behind), Some(false));
        assert!(span::<Face>(&Through, Mode::Add, &Scene(Vec::new())).is_err());
    }

    #[test]
    fn spans_go_a_little_past_what_cuts_them() {
        let (start, end) = swept(Until(level(3.0))).unwrap();
        assert!(start == 0.0 && just_past(end, 3.0, 3.0));
        let (start, end) = swept(Until(level(-3.0))).unwrap();
        assert!(end == 0.0 && just_past(start, -3.0, 3.0));
        let (start, end) = swept(Until(Face::Plane([2.0, 0.0], 0.5))).unwrap();
        assert!(just_past(start, -1.5, 4.0) && just_past(end, 2.5, 4.0));
        let (start, end) = swept(Between(level(4.0), level(-2.0))).unwrap();
        assert!(just_past(start, -2.0, 6.0) && just_past(end, 4.0, 6.0));
        let (start, end) = swept(ToEnd).unwrap();
        assert!(start == 0.0 && just_past(end, 6.0, 6.0));
        let (start, end) = swept(Through).unwrap();
        assert!(start < 1.0 - 5e-6 && start > 0.9 && just_past(end, 6.0, 5.0));
        for size in [0.1, 30000.0] {
            let (_, end) = swept(Until(level(size))).unwrap();
            assert!(just_past(end, size, size));
        }
        assert!(swept(Between(level(1.0), Face::Nowhere)).is_err());
        assert!(swept(Between(level(1.0), level(1.0))).is_err());
    }

    #[test]
    fn spans_hold_every_point_of_the_body() {
        let tilted = Face::Plane([2.0, 0.5], 0.3);
        let ball = Face::Ball([0.0, 0.0, 0.4], 0.9);
        let extents = [
            Until(tilted),
            Until(ball),
            Between(tilted, level(3.0)),
            Between(ball, level(-2.0)),
            UntilLength(tilted, 1.0),
            UntilLength(tilted, 8.0),
            UntilLength(ball, 0.7),
            UntilLength(ball, 5.0),
        ];
        for extent in extents {
            let (start, end) = swept(extent).unwrap();
            for at in grid() {
                for i in -500..500 {
                    let t = 0.02 * i as f64 + 0.01;
                    if body(extent, Mode::Add, at, t) == Some(true) {
                        assert!(start < t && t < end, "{extent:?} {at:?} {t}");
                    }
                }
            }
        }
        for extent in [ToEnd, Through] {
            let (start, end) = swept(extent).unwrap();
            for t in (0..1000).map(|i| 0.01 * i as f64 + 0.005) {
                assert!(body(extent, Mode::Add, [0.5, 0.5], t) != Some(true) || (start < t && t < end));
            }
        }
    }
}
