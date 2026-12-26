//! The neighbourhood of a feature to be removed from a solid, and the pole a file's lone
//! loop round a closed surface leaves out, written in a clean room from behavioural
//! requirements (2026-12-22).

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::FRAC_PI_2;

pub type P3 = [f64; 3];

// ---------------------------------------------------------------------------------------
// D. Removing features
// ---------------------------------------------------------------------------------------

/// A face of a solid, as the removal sees it.
#[derive(Clone, Debug, PartialEq)]
pub struct FaceInfo {
    /// Its edges' identities.
    pub edges: Vec<u64>,
    /// Its box, (least corner, greatest corner).
    pub bounds: (P3, P3),
    /// Whether it is one of the faces to remove.
    pub removed: bool,
}

/// One feature's neighbourhood.
#[derive(Clone, Debug, PartialEq)]
pub struct Neighbourhood {
    /// The faces around the feature: faces not removed sharing at least one edge with one of
    /// its faces, by index into the faces, increasing.
    pub around: Vec<usize>,
    /// The box holding the feature's faces and those around it.
    pub bounds: (P3, P3),
}

/// D1. For each feature (a group of removed faces, by index into `faces`), its
/// neighbourhood. The faces around are carried on over the feature to close the solid
/// where it was; the box tells how far they need carrying.
pub(crate) fn neighbourhoods(faces: &[FaceInfo], features: &[Vec<usize>]) -> Vec<Neighbourhood> {
    // Which kept faces carry each edge. Removed faces can never be "around", so they are
    // left out from the start.
    let mut kept_by_edge: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
    for (index, face) in faces.iter().enumerate().filter(|(_, face)| !face.removed) {
        for &edge in &face.edges {
            kept_by_edge.entry(edge).or_default().push(index);
        }
    }

    features
        .iter()
        .map(|feature| {
            let mut around: BTreeSet<usize> = feature
                .iter()
                .flat_map(|&own| &faces[own].edges)
                .filter_map(|edge| kept_by_edge.get(edge))
                .flatten()
                .copied()
                .collect();
            // Only matters if a feature lists a face not marked as removed: a face is
            // never its own neighbour.
            for own in feature {
                around.remove(own);
            }

            let bounds = feature
                .iter()
                .chain(&around)
                .fold(EMPTY_BOX, |whole, &index| joined(whole, faces[index].bounds));
            Neighbourhood {
                around: around.into_iter().collect(),
                bounds,
            }
        })
        .collect()
}

/// The box holding nothing: joining it to another box gives that other box.
const EMPTY_BOX: (P3, P3) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);

/// The least box holding both.
fn joined(a: (P3, P3), b: (P3, P3)) -> (P3, P3) {
    (
        std::array::from_fn(|axis| a.0[axis].min(b.0[axis])),
        std::array::from_fn(|axis| a.1[axis].max(b.1[axis])),
    )
}

// ---------------------------------------------------------------------------------------
// C. A cap's missing pole
// ---------------------------------------------------------------------------------------

/// Where a surface closes up to a point along its second parameter `v`, its first `u`
/// going round a period.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pole {
    /// A sphere: poles at `v = −π/2` (south) and `v = π/2` (north).
    Sphere,
    /// A cone: its apex at `v`.
    Apex(f64),
}

/// The degenerate edge a cap's boundary needs at its pole, in the surface's parameters: at
/// `v`, running from `u = from` to `u = to`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cap {
    pub v: f64,
    pub from: f64,
    pub to: f64,
}

/// C1. A file gave a face on a sphere or cone bounded by one loop that goes once round the
/// period of `u` (its parameters change by `shift_u`, ±`period`, round it, starting at
/// `start = (u, v)`): a cap with the pole inside, which the file left out. The pole closing
/// it is the one the loop faces, going round: for a loop with `u` increasing, the pole at
/// greater `v` (a sphere's north), with `u` decreasing the pole at lesser `v`. A cone has one
/// apex, used only if it lies on that side of the loop's start (`v` strictly beyond); else
/// None. The edge runs the period back, from `start.u + shift_u` to `start.u`.
/// None also where `shift_u` is 0 or not finite, or `period` not positive.
pub(crate) fn cap_pole(pole: Pole, shift_u: f64, start: [f64; 2], period: f64) -> Option<Cap> {
    let goes_round = shift_u.is_finite() && shift_u != 0.0 && period > 0.0;
    if !goes_round {
        return None;
    }

    let [start_u, start_v] = start;
    let faces_greater_v = shift_u > 0.0;
    let v = match pole {
        Pole::Sphere if faces_greater_v => FRAC_PI_2,
        Pole::Sphere => -FRAC_PI_2,
        Pole::Apex(apex) if faces_greater_v && apex > start_v => apex,
        Pole::Apex(apex) if !faces_greater_v && apex < start_v => apex,
        Pole::Apex(_) => return None,
    };
    Some(Cap {
        v,
        from: start_u + shift_u,
        to: start_u,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    fn face(edges: &[u64], least: P3, greatest: P3, removed: bool) -> FaceInfo {
        FaceInfo {
            edges: edges.to_vec(),
            bounds: (least, greatest),
            removed,
        }
    }

    /// Two separate features among kept faces:
    /// 0 kept (edges 1, 2, 9), 1 removed (1, 3), 2 removed (3, 2, 4), 3 kept (4, 9),
    /// 4 removed (5), 5 kept (5, 6), 6 kept, touching nothing removed (6).
    fn sample() -> Vec<FaceInfo> {
        vec![
            face(&[1, 2, 9], [0.0, 0.0, 0.0], [4.0, 1.0, 1.0], false),
            face(&[1, 3], [1.0, 1.0, 1.0], [2.0, 2.0, 2.0], true),
            face(&[3, 2, 4], [2.0, 1.0, 1.0], [3.0, 5.0, 2.0], true),
            face(&[4, 9], [2.0, 1.0, -3.0], [3.0, 2.0, 1.0], false),
            face(&[5], [10.0, 10.0, 10.0], [11.0, 11.0, 11.0], true),
            face(&[5, 6], [9.0, 10.0, 10.0], [10.0, 12.0, 11.0], false),
            face(&[6], [-100.0; 3], [100.0; 3], false),
        ]
    }

    #[test]
    fn each_feature_gets_its_own_faces_around_and_box() {
        let found = neighbourhoods(&sample(), &[vec![2, 1], vec![4]]);
        assert_eq!(
            found,
            vec![
                Neighbourhood {
                    around: vec![0, 3],
                    bounds: ([0.0, 0.0, -3.0], [4.0, 5.0, 2.0]),
                },
                Neighbourhood {
                    around: vec![5],
                    bounds: ([9.0, 10.0, 10.0], [11.0, 12.0, 11.0]),
                },
            ]
        );
    }

    #[test]
    fn removed_faces_of_another_feature_are_not_around() {
        let found = neighbourhoods(&sample(), &[vec![1], vec![2]]);
        assert_eq!(found[0].around, vec![0]);
        assert_eq!(found[0].bounds, ([0.0; 3], [4.0, 2.0, 2.0]));
        assert_eq!(found[1].around, vec![0, 3]);
    }

    #[test]
    fn a_kept_face_can_be_around_two_features() {
        let faces = [
            face(&[1], [0.0; 3], [1.0; 3], true),
            face(&[1, 2], [1.0; 3], [2.0; 3], false),
            face(&[2], [2.0; 3], [3.0; 3], true),
        ];
        let found = neighbourhoods(&faces, &[vec![0], vec![2]]);
        assert_eq!(found[0].around, vec![1]);
        assert_eq!(found[1].around, vec![1]);
        assert_eq!(found[0].bounds, ([0.0; 3], [2.0; 3]));
        assert_eq!(found[1].bounds, ([1.0; 3], [3.0; 3]));
    }

    #[test]
    fn repeated_edges_and_indices_change_nothing() {
        // A seam edge appears twice in its face.
        let faces = [
            face(&[7, 7, 8], [0.0; 3], [1.0; 3], false),
            face(&[8, 7, 8], [1.0; 3], [2.0; 3], true),
        ];
        let found = neighbourhoods(&faces, &[vec![1, 1]]);
        assert_eq!(found[0].around, vec![0]);
        assert_eq!(found[0].bounds, ([0.0; 3], [2.0; 3]));
    }

    #[test]
    fn a_feature_with_nothing_around_keeps_its_own_box() {
        let faces = [
            face(&[1], [-1.0; 3], [1.0; 3], true),
            face(&[2], [5.0; 3], [6.0; 3], false),
            face(&[], [0.0; 3], [2.0; 3], true),
        ];
        let found = neighbourhoods(&faces, &[vec![0], vec![2]]);
        assert!(found[0].around.is_empty());
        assert_eq!(found[0].bounds, ([-1.0; 3], [1.0; 3]));
        assert!(found[1].around.is_empty());
        assert_eq!(found[1].bounds, ([0.0; 3], [2.0; 3]));
    }

    #[test]
    fn an_empty_feature_has_an_empty_box() {
        for faces in [sample(), Vec::new()] {
            let found = neighbourhoods(&faces, &[vec![]]);
            assert_eq!(found.len(), 1);
            assert!(found[0].around.is_empty());
            assert_eq!(
                found[0].bounds,
                ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3])
            );
        }
    }

    #[test]
    fn no_features_give_no_neighbourhoods() {
        assert!(neighbourhoods(&sample(), &[]).is_empty());
    }

    #[test]
    fn a_feature_face_not_marked_removed_is_not_its_own_neighbour() {
        let faces = [
            face(&[1], [0.0; 3], [1.0; 3], false),
            face(&[1], [1.0; 3], [2.0; 3], false),
        ];
        assert_eq!(neighbourhoods(&faces, &[vec![0]])[0].around, vec![1]);
    }

    #[test]
    fn a_sphere_loop_with_u_increasing_needs_the_north_pole() {
        assert_eq!(
            cap_pole(Pole::Sphere, TAU, [0.5, -0.3], TAU),
            Some(Cap { v: FRAC_PI_2, from: 0.5 + TAU, to: 0.5 })
        );
    }

    #[test]
    fn a_sphere_loop_with_u_decreasing_needs_the_south_pole() {
        assert_eq!(
            cap_pole(Pole::Sphere, -TAU, [0.5, 0.3], TAU),
            Some(Cap { v: -FRAC_PI_2, from: 0.5 - TAU, to: 0.5 })
        );
    }

    #[test]
    fn an_apex_on_the_side_faced_is_used() {
        assert_eq!(
            cap_pole(Pole::Apex(3.0), TAU, [1.0, 2.0], TAU),
            Some(Cap { v: 3.0, from: 1.0 + TAU, to: 1.0 })
        );
        assert_eq!(
            cap_pole(Pole::Apex(-3.0), -TAU, [1.0, 2.0], TAU),
            Some(Cap { v: -3.0, from: 1.0 - TAU, to: 1.0 })
        );
    }

    #[test]
    fn an_apex_behind_or_level_with_the_start_is_not_used() {
        for (apex, shift_u) in [(1.0, TAU), (3.0, -TAU), (2.0, TAU), (2.0, -TAU)] {
            assert_eq!(cap_pole(Pole::Apex(apex), shift_u, [1.0, 2.0], TAU), None);
        }
    }

    #[test]
    fn a_loop_not_going_round_has_no_pole() {
        for pole in [Pole::Sphere, Pole::Apex(3.0)] {
            for shift_u in [0.0, -0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                assert_eq!(cap_pole(pole, shift_u, [0.0, 0.0], TAU), None);
            }
        }
    }

    #[test]
    fn a_period_not_positive_has_no_pole() {
        for pole in [Pole::Sphere, Pole::Apex(3.0)] {
            for period in [0.0, -TAU, f64::NAN] {
                assert_eq!(cap_pole(pole, TAU, [0.0, 0.0], period), None);
            }
        }
    }

    #[test]
    fn a_period_other_than_a_full_turn_is_kept() {
        assert_eq!(
            cap_pole(Pole::Sphere, 360.0, [10.0, 0.0], 360.0),
            Some(Cap { v: FRAC_PI_2, from: 370.0, to: 10.0 })
        );
    }
}
