//! Card 5: turning and moving a profile to where it should go.

use crate::pieces::set37::outline::{Outline, Profile, Shape};
use crate::pieces::set37::vector::{add, cross, dot, length, scale, sub, unit};
use crate::pieces::set37::{ANGULAR, LINEAR, P3};

/// A turn about (point, unit axis) by an angle, then a shift.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placement {
    pub turn: Option<(P3, P3, f64)>,
    pub shift: P3,
}

/// The centre and a unit normal of a flat profile. None for any other, and for one whose plane is not determined.
/// The centre is the centre of mass of the edges by their length.
pub fn profile_plane(profile: &Profile) -> Option<(P3, P3)> {
    let outline = Outline::new(profile)?;
    match outline.shape() {
        Shape::Flat(normal) => Some((outline.centre, normal)),
        _ => None,
    }
}

/// What brings a profile to `at`: with `square`, the smallest turn about its centre that makes a flat profile's plane
/// square to `tangent`; with `touch`, the shortest shift after it that makes the profile touch `at`.
pub fn place(at: P3, tangent: P3, profile: &Profile, square: bool, touch: bool) -> Placement {
    let mut placement = Placement { turn: None, shift: [0.0; 3] };
    let Some(outline) = Outline::new(profile) else {
        return placement;
    };
    if square {
        if let (Shape::Flat(normal), Some(tangent)) = (outline.shape(), unit(tangent)) {
            placement.turn = turn_between(normal, tangent, &outline);
        }
    }
    if touch {
        // Looked for on the profile as drawn, from where `at` is seen before the turn.
        let seen = placement.turn.map_or(at, |(centre, axis, angle)| turned(at, centre, axis, -angle));
        if let Some((nearest, distance)) = outline.nearest(profile, seen, f64::INFINITY) {
            if distance > LINEAR {
                let nearest = placement.turn.map_or(nearest, |(centre, axis, angle)| turned(nearest, centre, axis, angle));
                placement.shift = sub(at, nearest);
            }
        }
    }
    placement
}

/// The smallest turn about the outline's centre that makes `normal` parallel to `tangent`, in either sense.
fn turn_between(normal: P3, tangent: P3, outline: &Outline) -> Option<(P3, P3, f64)> {
    // At a right angle, to rounding, the normal's own sense decides.
    let normal = if dot(normal, tangent) < -ANGULAR { scale(normal, -1.0) } else { normal };
    let axis = cross(normal, tangent);
    let sine = length(axis);
    let rounding = 16.0 * f64::EPSILON * length(outline.centre) / outline.radius;
    if !(sine > ANGULAR + rounding) {
        return None;
    }
    Some((outline.centre, unit(axis)?, sine.atan2(dot(normal, tangent))))
}

/// A point turned about an axis: its part along the axis stays, the rest goes round.
fn turned(p: P3, centre: P3, axis: P3, angle: f64) -> P3 {
    let arm = sub(p, centre);
    let kept = scale(axis, dot(arm, axis));
    let spoke = sub(arm, kept);
    add(centre, add(kept, add(scale(spoke, angle.cos()), scale(cross(axis, spoke), angle.sin()))))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pieces::set37::vector::distance;
    use std::f64::consts::{FRAC_PI_2, TAU};

    type Edge<'a> = (&'a dyn Fn(f64) -> P3, (f64, f64));

    const X: P3 = [1.0, 0.0, 0.0];
    const Z: P3 = [0.0, 0.0, 1.0];

    /// Outline of the rectangle [1, 5] × [2, 4] at height 3, one side per unit of t.
    fn rectangle(t: f64) -> P3 {
        let corners = [[1.0, 2.0, 3.0], [5.0, 2.0, 3.0], [5.0, 4.0, 3.0], [1.0, 4.0, 3.0], [1.0, 2.0, 3.0]];
        let side = (t.max(0.0) as usize).min(3);
        add(corners[side], scale(sub(corners[side + 1], corners[side]), t - side as f64))
    }

    fn applied(placement: &Placement, p: P3) -> P3 {
        add(placement.turn.map_or(p, |(centre, axis, angle)| turned(p, centre, axis, angle)), placement.shift)
    }

    #[test]
    fn planes_do_not_depend_on_the_division() {
        let whole: [Edge; 1] = [(&rectangle, (0.0, 4.0))];
        let sides: [Edge; 5] = [
            (&rectangle, (2.0, 3.0)),
            (&rectangle, (0.0, 0.1)),
            (&rectangle, (3.0, 4.0)),
            (&rectangle, (0.1, 1.0)),
            (&rectangle, (1.0, 2.0)),
        ];
        for edges in [&whole[..], &sides[..]] {
            let (centre, normal) = profile_plane(&Profile { edges, vertices: &[] }).unwrap();
            assert!(distance(centre, [3.0, 3.0, 3.0]) < 1e-8, "{centre:?}");
            assert!(distance(normal, Z) < 1e-12);
        }
        let ellipse = |t: f64| [1e3 + 3.0 * t.cos(), t.sin(), 2e3 + 3.0 * t.cos()];
        let (centre, normal) = profile_plane(&Profile { edges: &[(&ellipse, (0.0, TAU))], vertices: &[] }).unwrap();
        assert!(distance(centre, [1e3, 0.0, 2e3]) < 1e-7);
        assert!(length(cross(normal, unit([1.0, 0.0, -1.0]).unwrap())) < 1e-10);
    }

    #[test]
    fn half_circle_has_the_centre_of_its_arc() {
        // The centre of mass of a half circle's arc of radius 1 lies 2/π from the middle.
        let arc = |t: f64| [t.cos(), t.sin(), 0.0];
        let (centre, _) = profile_plane(&Profile { edges: &[(&arc, (0.0, TAU / 2.0))], vertices: &[] }).unwrap();
        assert!(distance(centre, [0.0, 4.0 / TAU, 0.0]) < 1e-9);
    }

    #[test]
    fn a_kink_anywhere_in_an_edge_leaves_the_centre_exact() {
        // Two unit sides at a right angle, with middles (1/2, 0) and (1, 1/2); the kink is at t = kink.
        let spread = (1..200).map(|i| i as f64 / 200.0);
        // Just beside places where an edge is likely to be sampled, chords do not show a kink.
        let hidden = [0.23, 0.25, 0.5, 0.75, 0.78].into_iter().flat_map(|place| {
            (2..=12).flat_map(move |exponent| [-1.0, 1.0].map(|side| place + side * 10f64.powi(-exponent)))
        });
        for kink in spread.chain(hidden) {
            let bent = |t: f64| if t < kink { [t / kink, 0.0, 0.0] } else { [1.0, (t - kink) / (1.0 - kink), 0.0] };
            let (centre, _) = profile_plane(&Profile { edges: &[(&bent, (0.0, 1.0))], vertices: &[] }).unwrap();
            assert!(distance(centre, [0.75, 0.25, 0.0]) < 1e-8, "{centre:?} for a kink at {kink}");
        }
    }

    #[test]
    fn a_corner_of_any_angle_inside_an_edge_leaves_the_centre_exact() {
        // Two sides, 1 and 2 long, the second turned by `turn`: the centre is that of their middles, weighted 1 to 2.
        for turn in [0.01f64, 0.1, 0.5, 1.0, 2.0, 3.0, 3.1] {
            let along = [turn.cos(), turn.sin(), 0.0];
            let wanted = scale(add([0.5, 0.0, 0.0], scale(add(X, along), 2.0)), 1.0 / 3.0);
            for i in 1..=300 {
                // Spread evenly over [0.02, 0.98] without a pattern.
                let kink = 0.02 + 0.96 * (i as f64 * 0.618_033_988_7).fract();
                let bent = |t: f64| if t < kink { [t / kink, 0.0, 0.0] } else { add(X, scale(along, 2.0 * (t - kink) / (1.0 - kink))) };
                let (centre, _) = profile_plane(&Profile { edges: &[(&bent, (0.0, 1.0))], vertices: &[] }).unwrap();
                assert!(distance(centre, wanted) < 5e-9, "{centre:?} for a turn by {turn} at {kink}");
            }
        }
    }

    #[test]
    fn a_cusp_inside_an_edge_does_not_move_the_centre() {
        // (t², t³) turns back at t = 0; divided there, neither part has a cusp inside.
        let curve = |t: f64| [t * t, t * t * t, 0.0];
        for place in [0.1, 0.23, 0.37, 0.5, 0.78] {
            for exponent in 2..=8 {
                for side in [-1.0, 1.0] {
                    // t = 0 lies at the fraction `at` of the range.
                    let at = place + side * 10f64.powi(-exponent);
                    let whole = profile_plane(&Profile { edges: &[(&curve, (-at, 1.0 - at))], vertices: &[] }).unwrap();
                    let halves: [Edge; 2] = [(&curve, (-at, 0.0)), (&curve, (0.0, 1.0 - at))];
                    let divided = profile_plane(&Profile { edges: &halves, vertices: &[] }).unwrap();
                    assert!(distance(whole.0, divided.0) < 1e-8, "{whole:?} {divided:?} for a cusp at {at}");
                }
            }
        }
    }

    #[test]
    fn profiles_without_a_plane() {
        let bar = |t: f64| [t, 2.0 * t, 1.0];
        let coil = |t: f64| [t.cos(), t.sin(), 0.1 * t];
        let nearly = |t: f64| [t.cos(), t.sin(), 1e-7 * (5.0 * t).sin()];
        assert!(profile_plane(&Profile { edges: &[(&bar, (0.0, 1.0))], vertices: &[] }).is_none());
        assert!(profile_plane(&Profile { edges: &[(&coil, (0.0, TAU))], vertices: &[] }).is_none());
        assert!(profile_plane(&Profile { edges: &[], vertices: &[[1.0; 3]] }).is_none());
        assert!(profile_plane(&Profile { edges: &[], vertices: &[] }).is_none());
        assert!(profile_plane(&Profile { edges: &[(&nearly, (0.0, TAU))], vertices: &[] }).is_some());
    }

    #[test]
    fn square_turns_by_the_smallest_angle() {
        let edges: [Edge; 1] = [(&rectangle, (0.0, 4.0))];
        let profile = Profile { edges: &edges, vertices: &[] };
        for angle in [0.3f64, 1.2, 2.0, 3.0] {
            let tangent = [angle.sin(), 0.0, angle.cos()];
            let placement = place([0.0; 3], tangent, &profile, true, false);
            let (centre, axis, turn) = placement.turn.unwrap();
            assert!((turn - angle.min(TAU / 2.0 - angle)).abs() < 1e-12);
            assert!(distance(centre, [3.0; 3]) < 1e-8 && (length(axis) - 1.0).abs() < 1e-14);
            let across = sub(applied(&placement, rectangle(1.0)), applied(&placement, rectangle(3.0)));
            assert!(dot(across, tangent).abs() < 1e-11);
            assert_eq!(placement.shift, [0.0; 3]);
        }
        let right = place([0.0; 3], X, &profile, true, false).turn.unwrap();
        assert!((right.2 - FRAC_PI_2).abs() < 1e-12);
        for tangent in [Z, scale(Z, -1.0)] {
            assert_eq!(place([0.0; 3], tangent, &profile, true, false).turn, None);
        }
        assert_eq!(place([0.0; 3], X, &profile, false, false), Placement { turn: None, shift: [0.0; 3] });
    }

    #[test]
    fn touch_moves_no_further_than_needed() {
        let edges: [Edge; 1] = [(&rectangle, (0.0, 4.0))];
        let profile = Profile { edges: &edges, vertices: &[] };
        // Nearest point (2.3, 2, 3).
        let placement = place([2.3, 0.0, 1.0], Z, &profile, false, true);
        assert!(distance(placement.shift, [0.0, -2.0, -2.0]) < 1e-6);
        assert_eq!(place([2.3, 2.0, 3.0], Z, &profile, true, true).shift, [0.0; 3]);

        // Turned and moved: some point of the outline lies on `at`, and no shorter move would do.
        let at = [7.0, -3.0, 2.0];
        let placement = place(at, X, &profile, true, true);
        let only_turned = Placement { shift: [0.0; 3], ..placement };
        let (mut left, mut least) = (f64::INFINITY, f64::INFINITY);
        for i in 0..=40_000 {
            let p = rectangle(i as f64 * 1e-4);
            left = left.min(distance(applied(&placement, p), at));
            least = least.min(distance(applied(&only_turned, p), at));
        }
        assert!(left < 4e-4);
        assert!((length(placement.shift) - least).abs() < 1e-6);

        let dot = Profile { edges: &[], vertices: &[[1.0, 1.0, 1.0], [5.0, 0.0, 0.0]] };
        assert_eq!(place([4.0, 0.0, 0.0], Z, &dot, true, true), Placement { turn: None, shift: [-1.0, 0.0, 0.0] });
        assert_eq!(place(at, Z, &Profile { edges: &[], vertices: &[] }, true, true).shift, [0.0; 3]);
    }
}
