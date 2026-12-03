//! Fillets whose contacts cross tangent seams onto the faces beyond, and concave fillets
//! meeting at a sharp outside corner.

use std::f64::consts::PI;

use crate::geometry::surface::Plane;
use crate::geometry::ParametricCurve;
use crate::math::{Direction, Point, Vector};
use crate::offset::{self, Join};
use crate::primitives::Cuboid;
use crate::topology::{Model, NodeKind, Shape};
use crate::{boolean, distance, draft, make, properties, sweep, validity};

use super::fillet;

/// A bar on z = 0, 40 high, on the foot `(-hx, -hy)`–`(hx, hy)`, its four sides drafted 2°
/// inward about z = 0, every edge then rounded to 8 (shrunk by 8 and grown again).
fn drafted_bar(model: &mut Model, hx: f64, hy: f64) -> Shape {
    let outline = [(-hx, -hy), (hx, -hy), (hx, hy), (-hx, hy)];
    let at = |x: f64, y: f64, z: f64| Point::new(x, y, z);
    let edges: Vec<Shape> = (0..4).map(|i| {
        let ((x, y), (nx, ny)) = (outline[i], outline[(i + 1) % 4]);
        make::edge_between(model, at(x, y, 0.0), at(nx, ny, 0.0)).unwrap()
    }).collect();
    let wire = make::wire(model, &edges).unwrap();
    let floor = make::planar_face(model, wire).unwrap();
    let block = sweep::extrude(model, floor, Vector::new(0.0, 0.0, 40.0)).unwrap().shape;
    let sides: Vec<draft::DraftedFace> = (0..4)
        .map(|i| {
            let ((x, y), (nx, ny)) = (outline[i], outline[(i + 1) % 4]);
            let v = make::vertex(model, at((x + nx) / 2.0, (y + ny) / 2.0, 20.0));
            let face = model.unique_subshapes(block, NodeKind::Face).into_iter().find(|&f| distance::distance(model, v, f).unwrap().value < 1e-9).unwrap();
            draft::DraftedFace { face, angle: 2f64.to_radians(), neutral: Plane::new(Point::ORIGIN, Direction::Z) }
        })
        .collect();
    let sharp = draft::draft(model, block, Direction::Z, &sides).unwrap();
    let shrunk = offset::shape(model, sharp, -8.0, Join::Arc).unwrap();
    offset::shape(model, shrunk, 8.0, Join::Arc).unwrap()
}

/// A cross of two such bars, on the feet 120 × 40 and 40 × 120, united, its twelve crease
/// edges (where the walls and the rounds of one bar meet the other's, in four creases)
/// rounded by a ball of 8. The walls lean, so the ball's contacts pass from the walls onto
/// the bottom and top rounds in sections other than those through the creases' vertices:
/// the fillets are joined where both contacts cross the walls' seams with their rounds.
///
/// Expected values computed independently of kentron (adaptive Gauss–Kronrod in one
/// variable). Each bar is its core (the bar shrunk by 8, a frustum of planes) swelled by 8:
/// Steiner's formula gives its volume and area; the bars' common part is `∫ 4w(z)² dz`, w
/// the bar's half-width at height z, and the union's area is the bars' less their sides'
/// strips `2w(z)` wide within the other bar and the shared top and bottom squares. The ball's
/// centre runs along the ridge where the cores' offsets by 16 meet, in the plane x = y round
/// the core's bottom edge, along its walls and round its top edge; each crease's fill is
/// bounded by the fillet (a canal surface about that ridge, its area element
/// `r|c'|(1 − rκ cos φ)` over the arc between the contacts) and the strips of the bars it
/// covers (from the crease to where the centre, pushed out to 16 from the bar's core, comes
/// 16 from the other's), its volume a third of the flux of the position through them.
#[test]
fn a_drafted_crosss_creases_round_across_the_seams_of_its_walls_and_rounds() {
    let mut model = Model::new();
    let a = drafted_bar(&mut model, 60.0, 20.0);
    let b = drafted_bar(&mut model, 20.0, 60.0);
    let cross = boolean::union(&mut model, a, b).unwrap();
    let creases: Vec<Shape> = model
        .unique_subshapes(cross, NodeKind::Edge)
        .into_iter()
        .filter(|&e| {
            let Some((curve, t0, t1)) = model.edge_curve(e) else { return false };
            let q = curve.point(0.5 * (t0 + t1));
            (q.x.abs() - q.y.abs()).abs() < 1e-6 && q.x.abs() > 1.0
        })
        .collect();
    assert_eq!(creases.len(), 12);
    let rounded = fillet(&mut model, cross, &creases, 8.0).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let volume = properties::volume(&model, rounded).mass;
    let area = properties::area(&model, rounded).mass;
    let want_volume = 292_043.602_080_036;
    assert!((volume - want_volume).abs() < 1e-9 * want_volume, "{volume} against {want_volume}");
    let want_area = 29_498.948_029_667;
    assert!((area - want_area).abs() < 1e-9 * want_area, "{area} against {want_area}");
}

/// A plate 40 × 40 × 2 with a box boss on it, `boss` across and 4 high.
fn boss_on_a_plate(model: &mut Model, boss: f64) -> Shape {
    let plate = Cuboid::from_corners(Point::new(-20.0, -20.0, 0.0), Point::new(20.0, 20.0, 2.0)).build(model).unwrap();
    let block = Cuboid::from_corners(Point::new(-boss / 2.0, -boss / 2.0, 2.0), Point::new(boss / 2.0, boss / 2.0, 6.0)).build(model).unwrap();
    boolean::union(model, plate, block).unwrap()
}

/// The one edge of `shape` through `at`.
fn edge_through(model: &mut Model, shape: Shape, at: Point) -> Shape {
    let v = make::vertex(model, at);
    let near: Vec<Shape> = model.unique_subshapes(shape, NodeKind::Edge).into_iter().filter(|&e| distance::distance(model, v, e).unwrap().value < 1e-7).collect();
    assert_eq!(near.len(), 1, "one edge through {at:?}");
    near[0]
}

/// Two root edges of a box boss on a plate, meeting at the boss's sharp outside corner,
/// rounded by r: the rounds run on past the corner and meet in a mitre, as CAD systems join
/// them (and as NIST's test parts have them), each filling its half of the corner square
/// under `h(max(u, w))`, `h(u) = r − √(r² − (r − u)²)`: `2(5/6 − π/4)r³` in all. (The rolling
/// ball itself swings round the boss's edge and leaves only a horn torus there, by Pappus
/// `(π/2)(5/6 − π/4)r³`; rounds cut square at the corner leave a notch.) The mitre's curve,
/// where the two cylinders cross, is fitted: within 1e-8.
#[test]
fn concave_rounds_meeting_at_a_sharp_outside_corner_are_mitred() {
    let r = 1.0;
    let mut model = Model::new();
    let part = boss_on_a_plate(&mut model, 10.0);
    let a = edge_through(&mut model, part, Point::new(0.0, 5.0, 2.0));
    let b = edge_through(&mut model, part, Point::new(5.0, 0.0, 2.0));
    let before = properties::volume(&model, part).mass;
    let rounded = fillet(&mut model, part, &[a, b], r).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let added = properties::volume(&model, rounded).mass - before;
    let want = 2.0 * 10.0 * (1.0 - PI / 4.0) * r * r + 2.0 * (5.0 / 6.0 - PI / 4.0) * r.powi(3);
    assert!((added - want).abs() < 1e-8 * want, "{added} against {want}");
}

/// All four root edges of a box boss 20 across rounded by 2 in one call: mitred at each of
/// the boss's four corners, as in
/// [`concave_rounds_meeting_at_a_sharp_outside_corner_are_mitred`].
#[test]
fn a_box_bosss_root_rounds_are_mitred_at_all_four_corners() {
    let r = 2.0;
    let mut model = Model::new();
    let part = boss_on_a_plate(&mut model, 20.0);
    let edges: Vec<Shape> = [(0.0, 10.0), (10.0, 0.0), (0.0, -10.0), (-10.0, 0.0)].map(|(x, y)| edge_through(&mut model, part, Point::new(x, y, 2.0))).to_vec();
    let before = properties::volume(&model, part).mass;
    let rounded = fillet(&mut model, part, &edges, r).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let added = properties::volume(&model, rounded).mass - before;
    let want = 4.0 * 20.0 * (1.0 - PI / 4.0) * r * r + 4.0 * 2.0 * (5.0 / 6.0 - PI / 4.0) * r.powi(3);
    assert!((added - want).abs() < 1e-8 * want, "{added} against {want}");
}
