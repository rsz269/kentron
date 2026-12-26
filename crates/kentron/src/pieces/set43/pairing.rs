//! Which edges of the sections of a loft go together.

use super::P3;

/// An outline that turns by more than this at a joint has a corner there; up to this it runs on smoothly.
const SMOOTH_TURN_DEGREES: f64 = 1.0;

/// The places where one edge of a section ends and the next begins, in order.
///
/// A closed outline of n edges has n joints, an open one n - 1: its two ends are not joints.
#[derive(Clone, Debug, PartialEq)]
pub struct Outline {
    pub closed: bool,
    pub joints: Vec<Joint>,
}

/// The curve's derivatives just before and just after a joint; only their directions matter, and zero means there is none.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Joint {
    pub arriving: P3,
    pub leaving: P3,
}

/// How the edges of the sections are matched.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pairing {
    /// Edge by edge, in the order they come (from the start and the way round the kernel finds).
    InOrder,
    /// Points that belong together by where they lie on the outlines; edges are cut where another section needs a joint.
    ByPlace,
}

/// The way to pair the edges for a loft through all `sections`.
///
/// `InOrder` if all have the same number of edges, but for two cases where that would lose something:
/// - all have equally many corners, yet from no start and neither way round do corners come opposite corners;
/// - a section is a single closed edge without a corner, so that its seam alone would settle the twist.
///
/// Otherwise `ByPlace`. Fewer than two sections are always `InOrder`. A joint where a derivative is zero or not finite
/// counts as a corner, and so do the two ends of an open outline, together as one.
pub fn pairing(sections: &[Outline]) -> Pairing {
    if sections.len() < 2 {
        return Pairing::InOrder;
    }
    // An open outline can be laid on others in fewer ways than a closed one, so it is the one to compare with.
    let model = sections.iter().find(|section| !section.closed).unwrap_or(&sections[0]);
    let model_corners = model.corners();
    let corner_count = |corners: &[bool]| corners.iter().filter(|&&is_corner| is_corner).count();

    let mut equally_many_corners = true;
    let mut corners_can_meet = true;
    for section in sections {
        let corners = section.corners();
        let only_a_seam = section.closed && corners == [false];
        if corners.len() != model_corners.len() || only_a_seam {
            return Pairing::ByPlace;
        }
        equally_many_corners &= corner_count(&corners) == corner_count(&model_corners);
        corners_can_meet &= can_be_laid_on(&corners, section.closed, &model_corners);
    }
    if equally_many_corners && !corners_can_meet {
        Pairing::ByPlace
    } else {
        Pairing::InOrder
    }
}

/// Whether the corners fall on those of the model from some start (only a closed outline has a choice) and one way round.
fn can_be_laid_on(corners: &[bool], closed: bool, model: &[bool]) -> bool {
    let mut backwards: Vec<bool> = corners.iter().rev().copied().collect();
    // The end of the last edge stays last.
    backwards.rotate_left(corners.len().min(1));
    let starts = if closed { corners.len().max(1) } else { 1 };
    let fits = |listed: &[bool], start: usize| listed[start..].iter().chain(&listed[..start]).eq(model);
    (0..starts).any(|start| fits(corners, start) || fits(&backwards, start))
}

impl Outline {
    /// For each edge whether it ends at a corner.
    fn corners(&self) -> Vec<bool> {
        let open_end = (!self.closed).then_some(true);
        self.joints.iter().map(Joint::is_corner).chain(open_end).collect()
    }
}

impl Joint {
    fn is_corner(&self) -> bool {
        match (without_scale(self.arriving), without_scale(self.leaving)) {
            (Some(before), Some(after)) => angle_between(before, after) > SMOOTH_TURN_DEGREES.to_radians(),
            _ => true,
        }
    }
}

/// The same direction with its largest component at 1 or -1, so that products neither overflow nor vanish.
/// `None` for a vector without a direction.
fn without_scale(vector: P3) -> Option<P3> {
    if vector.iter().any(|component| !component.is_finite()) {
        return None;
    }
    let largest = vector.iter().fold(0.0_f64, |so_far, component| so_far.max(component.abs()));
    (largest > 0.0).then(|| vector.map(|component| component / largest))
}

/// The angle between two directions, from 0 to pi, accurate for small angles too.
fn angle_between(a: P3, b: P3) -> f64 {
    let along = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let across = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let across_length = across.iter().map(|component| component * component).sum::<f64>().sqrt();
    across_length.atan2(along)
}

#[cfg(test)]
mod tests {
    use super::*;
    use Pairing::{ByPlace, InOrder};

    /// A joint in the xy plane, arriving in direction `heading` and turning by `turn` (degrees).
    fn turning(heading: f64, turn: f64) -> Joint {
        let direction = |degrees: f64| [degrees.to_radians().cos(), degrees.to_radians().sin(), 0.0];
        Joint { arriving: direction(heading), leaving: direction(heading + turn) }
    }

    /// An outline that turns at its joints by the given angles (degrees), one after the other.
    fn outline(closed: bool, turns: &[f64]) -> Outline {
        let mut heading = 17.0;
        let mut joints = Vec::new();
        for &turn in turns {
            joints.push(turning(heading, turn));
            heading += turn;
        }
        Outline { closed, joints }
    }

    /// A closed polygon with equal sides and angles: it turns by 360 / n degrees at each corner.
    fn regular_polygon(sides: usize) -> Outline {
        outline(true, &vec![360.0 / sides as f64; sides])
    }

    /// A closed outline with smooth joints only, whose edges turn on their way by the given angles (degrees); 0 is a straight edge.
    fn smooth_ring(edge_turns: &[f64]) -> Outline {
        let mut heading = 0.0;
        let mut joints = Vec::new();
        for turn in edge_turns {
            heading += turn;
            joints.push(turning(heading, 0.0));
        }
        Outline { closed: true, joints }
    }

    fn circle(arcs: usize) -> Outline {
        smooth_ring(&vec![360.0 / arcs as f64; arcs])
    }

    fn rounded_rectangle() -> Outline {
        smooth_ring(&[0.0, 90.0].repeat(4))
    }

    /// Four gently bulging sides with rounded corners.
    fn pillow() -> Outline {
        smooth_ring(&[20.0, 70.0].repeat(4))
    }

    fn rounded_u() -> Outline {
        smooth_ring(&[90.0, 90.0, 90.0, -90.0, -90.0, 90.0, 90.0, 90.0].map(|turn| [0.0, turn]).concat())
    }

    fn slot() -> Outline {
        smooth_ring(&[0.0, 180.0, 0.0, 180.0])
    }

    fn walked_backwards(section: &Outline) -> Outline {
        let negated = |v: P3| v.map(|component| -component);
        let joints = section.joints.iter().rev();
        let mut joints: Vec<Joint> = joints.map(|joint| Joint { arriving: negated(joint.leaving), leaving: negated(joint.arriving) }).collect();
        if section.closed && !joints.is_empty() {
            // The joint of the last edge with the first stays the last one.
            joints.rotate_left(1);
        }
        Outline { closed: section.closed, joints }
    }

    fn started_later(section: &Outline, by: usize) -> Outline {
        let mut moved = section.clone();
        moved.joints.rotate_left(by);
        moved
    }

    /// The section from every start and both ways round.
    fn all_listings(section: &Outline) -> Vec<Outline> {
        let starts = if section.closed { section.joints.len().max(1) } else { 1 };
        let both_ways = [section.clone(), walked_backwards(section)];
        both_ways.iter().flat_map(|way| (0..starts).map(move |by| started_later(way, by))).collect()
    }

    fn in_another_plane(section: &Outline) -> Outline {
        let mut moved = section.clone();
        for joint in &mut moved.joints {
            joint.arriving.rotate_left(1);
            joint.leaving.rotate_left(1);
        }
        moved
    }

    fn at_other_speeds(section: &Outline, before: f64, after: f64) -> Outline {
        let mut changed = section.clone();
        for joint in &mut changed.joints {
            joint.arriving = joint.arriving.map(|component| component * before);
            joint.leaving = joint.leaving.map(|component| component * after);
        }
        changed
    }

    /// Every outline with up to four edges and each joint a corner or smooth, closed and open.
    fn all_small_outlines() -> Vec<Outline> {
        let mut all = Vec::new();
        for (closed, most_joints) in [(true, 4), (false, 3)] {
            for joint_count in 0..=most_joints {
                for pattern in 0..1_u32 << joint_count {
                    let turns: Vec<f64> = (0..joint_count).map(|i| if pattern >> i & 1 == 1 { 80.0 } else { 0.0 }).collect();
                    all.push(outline(closed, &turns));
                }
            }
        }
        all
    }

    fn edge_count(section: &Outline) -> usize {
        if section.closed { section.joints.len() } else { section.joints.len() + 1 }
    }

    /// Asserts the answer for the two sections, whatever the start and the way round of the second.
    fn assert_pairing(first: &Outline, second: &Outline, expected: Pairing) {
        for listing in all_listings(second) {
            assert_eq!(pairing(&[first.clone(), listing]), expected, "{first:?} and {second:?}");
        }
    }

    #[test]
    fn fewer_than_two_sections_are_in_order() {
        assert_eq!(pairing(&[]), InOrder);
        for section in all_small_outlines() {
            assert_eq!(pairing(&[section]), InOrder);
        }
    }

    #[test]
    fn polygons_pair_in_order_exactly_when_they_have_equally_many_sides() {
        for first in 3..12 {
            for second in 3..12 {
                let expected = if first == second { InOrder } else { ByPlace };
                assert_eq!(pairing(&[regular_polygon(first), regular_polygon(second)]), expected, "{first} and {second} sides");
            }
        }
    }

    #[test]
    fn a_rounded_rectangle_goes_in_order_with_a_pillow() {
        assert_pairing(&rounded_rectangle(), &pillow(), InOrder);
        assert_eq!(pairing(&[rounded_rectangle(), rounded_rectangle(), pillow()]), InOrder);
    }

    #[test]
    fn slots_and_rounded_us_go_in_order_with_their_like() {
        assert_pairing(&slot(), &slot(), InOrder);
        assert_pairing(&rounded_u(), &in_another_plane(&rounded_u()), InOrder);
    }

    #[test]
    fn equally_many_edges_go_in_order_where_corners_cannot_all_meet_anyway() {
        // Cut corners opposite rounded ones; a square opposite a circle cut in four; a half disc with its arc in three opposite a square.
        assert_pairing(&regular_polygon(8), &rounded_rectangle(), InOrder);
        assert_pairing(&regular_polygon(4), &circle(4), InOrder);
        assert_pairing(&regular_polygon(4), &outline(true, &[90.0, 0.0, 0.0, 90.0]), InOrder);
    }

    #[test]
    fn corners_that_only_meet_by_place_go_by_place() {
        // Squares with two smooth joints more: both in one side, in neighbouring sides, in opposite sides.
        let in_one_side = outline(true, &[90.0, 90.0, 90.0, 90.0, 0.0, 0.0]);
        let in_neighbours = outline(true, &[90.0, 90.0, 90.0, 0.0, 90.0, 0.0]);
        let in_opposite = outline(true, &[90.0, 90.0, 0.0, 90.0, 90.0, 0.0]);
        let squares = [in_one_side, in_neighbours, in_opposite];
        for (i, first) in squares.iter().enumerate() {
            for (j, second) in squares.iter().enumerate() {
                assert_pairing(first, second, if i == j { InOrder } else { ByPlace });
            }
        }
    }

    #[test]
    fn open_outlines_meet_end_to_end() {
        // Read as rings, with the ends as one more corner, these would fit each other. But an open outline has no other start.
        let first = outline(false, &[90.0, 90.0, 0.0]);
        let second = outline(false, &[90.0, 0.0, 90.0]);
        assert_pairing(&first, &second, ByPlace);
        assert_pairing(&first, &first, InOrder);
        assert_pairing(&second, &second, InOrder);
    }

    #[test]
    fn a_seam_nobody_drew_does_not_decide() {
        let drop = outline(true, &[120.0]);
        assert_eq!(pairing(&[circle(1), circle(1)]), ByPlace);
        assert_eq!(pairing(&[circle(1), drop.clone()]), ByPlace);
        assert_eq!(pairing(&[circle(1), outline(false, &[])]), ByPlace);
        assert_eq!(pairing(&[drop.clone(), drop]), InOrder);
    }

    #[test]
    fn sections_without_joints() {
        let single_edge = outline(false, &[]);
        let nothing = outline(true, &[]);
        assert_eq!(pairing(&[single_edge.clone(), single_edge.clone()]), InOrder);
        assert_eq!(pairing(&[single_edge, outline(false, &[90.0])]), ByPlace);
        assert_eq!(pairing(&[nothing.clone(), regular_polygon(3)]), ByPlace);
        assert_eq!(pairing(&[nothing.clone(), nothing]), InOrder);
    }

    #[test]
    fn one_section_with_another_number_of_edges_is_enough_for_by_place() {
        for place in 0..4 {
            let mut sections = vec![slot(); 4];
            assert_eq!(pairing(&sections), InOrder);
            sections[place] = circle(5);
            assert_eq!(pairing(&sections), ByPlace);
        }
    }

    #[test]
    fn agrees_with_trying_every_listing_on_all_small_outlines() {
        let turns = |section: &Outline| section.joints.iter().map(Joint::is_corner).collect::<Vec<bool>>();
        let count = |section: &Outline| turns(section).into_iter().filter(|&corner| corner).count();
        let is_seam_only = |section: &Outline| section.closed && turns(section) == [false];
        let all = all_small_outlines();
        for first in &all {
            for second in &all {
                let answer = pairing(&[first.clone(), second.clone()]);
                if edge_count(first) != edge_count(second) || is_seam_only(first) || is_seam_only(second) {
                    assert_eq!(answer, ByPlace, "{first:?} and {second:?}");
                } else if first.closed == second.closed {
                    let corners_can_meet = all_listings(second).iter().any(|listing| turns(listing) == turns(first));
                    let expected = if count(first) != count(second) || corners_can_meet { InOrder } else { ByPlace };
                    assert_eq!(answer, expected, "{first:?} and {second:?}");
                }
            }
        }
    }

    #[test]
    fn start_way_round_and_speed_do_not_matter() {
        let all = all_small_outlines();
        for first in &all {
            for second in &all {
                let answer = pairing(&[first.clone(), second.clone()]);
                assert_pairing(first, second, answer);
                for (before, after) in [(1e-200, 1e200), (1e300, 3.0), (0.2, 1e-300)] {
                    assert_eq!(pairing(&[at_other_speeds(first, before, after), second.clone()]), answer);
                }
            }
        }
    }

    #[test]
    fn the_order_of_three_sections_does_not_matter() {
        let mut all = all_small_outlines();
        all.retain(|section| edge_count(section) == 4);
        for a in &all {
            for b in &all {
                for c in &all {
                    let answer = pairing(&[a.clone(), b.clone(), c.clone()]);
                    assert_eq!(pairing(&[b.clone(), c.clone(), a.clone()]), answer);
                    assert_eq!(pairing(&[c.clone(), b.clone(), a.clone()]), answer);
                }
            }
        }
    }

    /// Two corners side by side. An outline whose two corners lie across from each other cannot meet them.
    fn neighbouring_corners() -> Outline {
        outline(true, &[90.0, 90.0, 0.0, 0.0])
    }

    #[test]
    fn a_turn_above_one_degree_is_a_corner_in_every_plane_and_either_way() {
        for (turn, expected) in [(0.9, InOrder), (-0.9, InOrder), (1.1, ByPlace), (-1.1, ByPlace), (180.0, ByPlace)] {
            let mut section = outline(true, &[90.0, 0.0, turn, 0.0]);
            for _ in 0..3 {
                assert_eq!(pairing(&[neighbouring_corners(), section.clone()]), expected, "turn {turn}");
                section = in_another_plane(&section);
            }
        }
    }

    #[test]
    fn a_joint_without_direction_is_a_corner() {
        for bad in [[0.0; 3], [f64::NAN, 1.0, 0.0], [f64::INFINITY, 0.0, 0.0]] {
            let good = [1.0, 0.0, 0.0];
            for joint in [
                Joint { arriving: bad, leaving: good },
                Joint { arriving: good, leaving: bad },
                Joint { arriving: bad, leaving: bad },
            ] {
                let mut section = outline(true, &[90.0, 0.0, 0.0, 0.0]);
                assert_eq!(pairing(&[neighbouring_corners(), section.clone()]), InOrder);
                section.joints[2] = joint;
                assert_eq!(pairing(&[neighbouring_corners(), section]), ByPlace);
            }
        }
    }
}
