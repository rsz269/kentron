//! Fillets whose contacts cross tangent seams onto the faces beyond, concave fillets
//! meeting at a sharp outside corner or three at a corner, a concave round of a drafted wall
//! ending on the floor, and a round whose contact ends a little way round a cone from its
//! seam.

use std::f64::consts::PI;

use crate::geometry::surface::{Plane, Surface};
use crate::geometry::ParametricCurve;
use crate::math::{Direction, Frame, Point, Vector};
use crate::offset::{self, Join};
use crate::primitives::{Cone, Cuboid, Cylinder};
use crate::topo::{Model, Kind, Ref};
use crate::{boolean, distance, draft, make, properties, sweep, validity};

use super::fillet;
use super::topo_query as tq;

/// A bar on z = 0, 40 high, on the foot `(-hx, -hy)`–`(hx, hy)`, its four sides drafted 2°
/// inward about z = 0, every edge then rounded to 8 (shrunk by 8 and grown again).
fn drafted_bar(model: &mut Model, hx: f64, hy: f64) -> Ref {
    let outline = [(-hx, -hy), (hx, -hy), (hx, hy), (-hx, hy)];
    let at = |x: f64, y: f64, z: f64| Point::new(x, y, z);
    let edges: Vec<Ref> = (0..4).map(|i| {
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
            let face = model.occurrences(&block, Kind::Face).unwrap().into_iter().find(|&f| distance::distance(model, v, f).unwrap().value < 1e-9).unwrap();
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
    let creases: Vec<Ref> = model.occurrences(&cross, Kind::Edge).unwrap()
        .into_iter()
        .filter(|&e| {
            let Some((curve, t0, t1)) = tq::curve_of(&model, &e).unwrap() else { return false };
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
fn boss_on_a_plate(model: &mut Model, boss: f64) -> Ref {
    let plate = Cuboid::from_corners(Point::new(-20.0, -20.0, 0.0), Point::new(20.0, 20.0, 2.0)).build(model).unwrap();
    let block = Cuboid::from_corners(Point::new(-boss / 2.0, -boss / 2.0, 2.0), Point::new(boss / 2.0, boss / 2.0, 6.0)).build(model).unwrap();
    boolean::union(model, plate, block).unwrap()
}

/// The one edge of `shape` through `at`.
fn edge_through(model: &mut Model, shape: Ref, at: Point) -> Ref {
    let v = make::vertex(model, at);
    let near: Vec<Ref> = model.occurrences(&shape, Kind::Edge).unwrap().into_iter().filter(|&e| distance::distance(model, v, e).unwrap().value < 1e-7).collect();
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
    let edges: Vec<Ref> = [(0.0, 10.0), (10.0, 0.0), (0.0, -10.0), (-10.0, 0.0)].map(|(x, y)| edge_through(&mut model, part, Point::new(x, y, 2.0))).to_vec();
    let before = properties::volume(&model, part).mass;
    let rounded = fillet(&mut model, part, &edges, r).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let added = properties::volume(&model, rounded).mass - before;
    let want = 4.0 * 20.0 * (1.0 - PI / 4.0) * r * r + 4.0 * 2.0 * (5.0 / 6.0 - PI / 4.0) * r.powi(3);
    assert!((added - want).abs() < 1e-8 * want, "{added} against {want}");
}

/// Two root rounds of a boss, r = 1, meeting at its sharp outside corner where one of the
/// boss's walls leans: the boss stands over x < 0, y > z tan 12.5° on a plate z < 0, both run
/// out to x = −10 and y = 10, its front root (along x) and side root (along y) rounded. The
/// front round stands closer to its edge (r cot 51.25°) than the side round, so the two
/// cylinders do not meet on the plane bisecting the corner: each carries on past the corner,
/// the material under both, as CAD parts draw them (and as NIST's CTC-05 has its block's
/// root). Added volume and area integrated independently in the rounds' cross-sections
/// (`scipy.integrate.quad`, to 1e-13): `10 A_front + (10 A_side − tan 12.5° ∫∫ z) +
/// ∫₀ʳ g(h_side(x)) dx`, `g(h)` the front round's section below height `h`; the area
/// likewise, with the sliver of the front face's plane carried on past the corner where the
/// side round stands above the front one.
#[test]
fn concave_rounds_meet_where_their_surfaces_cross_past_a_corner_with_a_leaning_wall() {
    let (w, r, lean) = (10.0, 1.0, 12.5f64.to_radians());
    let mut model = Model::new();
    let plate = Cuboid::from_corners(Point::new(-w, -w, -2.0), Point::new(w, w, 0.0)).build(&mut model).unwrap();
    let section = [(0.0, 0.0), (w, 0.0), (w, 4.0), (4.0 * lean.tan(), 4.0)].map(|(y, z)| Point::new(-w, y, z));
    let sides: Vec<Ref> = (0..4).map(|i| make::edge_between(&mut model, section[i], section[(i + 1) % 4]).unwrap()).collect();
    let wire = make::wire(&mut model, &sides).unwrap();
    let face = make::planar_face(&mut model, wire).unwrap();
    let boss = sweep::extrude(&mut model, face, Vector::new(w, 0.0, 0.0)).unwrap().shape;
    let part = boolean::union(&mut model, plate, boss).unwrap();
    let front = edge_through(&mut model, part, Point::new(-5.0, 0.0, 0.0));
    let side = edge_through(&mut model, part, Point::new(0.0, 5.0, 0.0));
    let (volume, area) = (properties::volume(&model, part).mass, properties::area(&model, part).mass);
    let rounded = fillet(&mut model, part, &[front, side], r).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let added = properties::volume(&model, rounded).mass - volume;
    let (want, want_area) = (3.462_216_537_197, -6.338_556_027_481);
    assert!((added - want).abs() < 1e-8 * want, "{added} against {want}");
    let area = properties::area(&model, rounded).mass - area;
    assert!((area - want_area).abs() < 1e-8 * want_area.abs(), "{area} against {want_area}");
}

/// Two root rounds, r = 1, of a boss whose outside corner is 135° (its walls along y = 0
/// and along the diagonal, the latter 8√2 long and ending square at a wall across it): each
/// round fills what lies beside its own wall, and past both walls, in the 45° between the
/// planes through the corner square to them, what lies under both, `h(max(u, w))` (u and w
/// the distances from the two walls' planes, `h(u) = r − √(r² − (r − u)²)`): by symmetry
/// `2 tan 22.5° ∫₀ʳ h(u) u du = 2 tan 22.5° (5/6 − π/4) r³`, beside
/// `(1 − π/4) r² (10 + 8√2)` along the walls. The area likewise: `(π/2 − 2) r` per length
/// along the walls, the two ends' sections, and past the corner `tan 22.5° (π − 3) r²`
/// (the two rounds' pieces, `2 tan 22.5° r² (π/2 − 1)`, less the floor they cover).
#[test]
fn concave_rounds_meet_past_an_obtuse_outside_corner_under_both() {
    let r = 1.0;
    let mut model = Model::new();
    let plate = Cuboid::from_corners(Point::new(-10.0, -10.0, -2.0), Point::new(10.0, 10.0, 0.0)).build(&mut model).unwrap();
    let outline = [(0.0, 0.0), (8.0, 8.0), (6.0, 10.0), (-10.0, 10.0), (-10.0, 0.0)].map(|(x, y)| Point::new(x, y, 0.0));
    let sides: Vec<Ref> = (0..5).map(|i| make::edge_between(&mut model, outline[i], outline[(i + 1) % 5]).unwrap()).collect();
    let wire = make::wire(&mut model, &sides).unwrap();
    let face = make::planar_face(&mut model, wire).unwrap();
    let boss = sweep::extrude(&mut model, face, Vector::new(0.0, 0.0, 4.0)).unwrap().shape;
    let part = boolean::union(&mut model, plate, boss).unwrap();
    let edges = [Point::new(-5.0, 0.0, 0.0), Point::new(4.0, 4.0, 0.0)].map(|p| edge_through(&mut model, part, p));
    let (volume, area) = (properties::volume(&model, part).mass, properties::area(&model, part).mass);
    let rounded = fillet(&mut model, part, &edges, r).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let (t, length) = ((PI / 8.0).tan(), 10.0 + 8.0 * 2f64.sqrt());
    let added = properties::volume(&model, rounded).mass - volume;
    let want = (1.0 - PI / 4.0) * r * r * length + 2.0 * t * (5.0 / 6.0 - PI / 4.0) * r.powi(3);
    assert!((added - want).abs() < 1e-8 * want, "{added} against {want}");
    let area = properties::area(&model, rounded).mass - area;
    let want_area = (PI / 2.0 - 2.0) * r * length + 2.0 * (1.0 - PI / 4.0) * r * r + t * (PI - 3.0) * r * r;
    assert!((area - want_area).abs() < 1e-8 * want_area.abs(), "{area} against {want_area}");
}

/// A hub of radius R = 4 (about the upright through (0, −2)) against a wall y < 0 on a plate
/// z < 0, both 3 high and run out to x = ±10, its three roots rounded by r = 1 (the wall's
/// and the hub's on the plate, the hub's on the wall): where the three meet, the ball
/// touching the plate, the wall and the hub closes the corner with a piece of sphere, as the
/// rolling ball leaves it. Closed form of the ball's closing: over the floor a column is
/// filled to `r − √(r² − D²)`, D its distance from the centres' region in the plane z = r
/// (y ≥ r outside the circle R + r), and right up where D > r (the upright round); split by
/// where that region's nearest point lies: along its line, `2(10 − x_c)(1 − π/4)r²`; round
/// its circle, `(π − 2φ)(R(1 − π/4)r² + (5/6 − π/4)r³)`, `sin φ = (r + 2)/(R + r)`; at its
/// corner (x_c, r), twice `(π/2 − φ)r³/6` and the upright round's section times its height.
/// The sphere's piece: `(π/2 − φ)r²`.
#[test]
fn three_concave_rounds_meeting_at_a_hub_against_a_wall_close_with_a_sphere() {
    let (big, a, r, w, height) = (4.0f64, 2.0f64, 1.0f64, 10.0, 3.0);
    let mut model = Model::new();
    let plate = Cuboid::from_corners(Point::new(-w, -w, -2.0), Point::new(w, w, 0.0)).build(&mut model).unwrap();
    let wall = Cuboid::from_corners(Point::new(-w, -w, -1.0), Point::new(w, 0.0, height)).build(&mut model).unwrap();
    let hub = crate::primitives::Cylinder::new(big, height + 1.0).with_frame(crate::math::Frame::from_z(Point::new(0.0, -a, -1.0), Direction::Z)).build(&mut model).unwrap();
    let part = boolean::union(&mut model, plate, wall).unwrap();
    let part = boolean::union(&mut model, part, hub).unwrap();
    let xv = (big * big - a * a).sqrt();
    let points = [Point::new(7.0, 0.0, 0.0), Point::new(-7.0, 0.0, 0.0), Point::new(0.0, big - a, 0.0), Point::new(xv, 0.0, 1.5), Point::new(-xv, 0.0, 1.5)];
    let edges: Vec<Ref> = points.iter().map(|&p| edge_through(&mut model, part, p)).collect();
    let volume = properties::volume(&model, part).mass;
    let rounded = fillet(&mut model, part, &edges, r).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let added = properties::volume(&model, rounded).mass - volume;
    // (∫ √(ρ² − u²) du.)
    let primitive = |u: f64, rho: f64| 0.5 * (u * (rho * rho - u * u).max(0.0).sqrt() + rho * rho * (u / rho).asin());
    let phi = ((r + a) / (big + r)).asin();
    let xc = (big + r) * phi.cos();
    let x_touch = big * phi.cos();
    let section = r * (xc - x_touch) + primitive(x_touch - xc, r) - (-a * (xv - x_touch) + primitive(xv, big) - primitive(x_touch, big));
    let want = 2.0 * (w - xc) * (1.0 - PI / 4.0) * r * r
        + (PI - 2.0 * phi) * (big * (1.0 - PI / 4.0) * r * r + (5.0 / 6.0 - PI / 4.0) * r.powi(3))
        + 2.0 * ((PI / 2.0 - phi) * r.powi(3) / 6.0 + height * section);
    assert!((added - want).abs() < 1e-9 * want, "{added} against {want}");
    let spheres: Vec<f64> = model.occurrences(&rounded, Kind::Face).unwrap()
        .into_iter()
        .filter(|&f| matches!(tq::surface_of(&model, &f).ok(), Some(crate::geometry::surface::Surface::Sphere(_))))
        .map(|f| properties::area(&model, f).mass)
        .collect();
    assert_eq!(spheres.len(), 2);
    for area in spheres {
        let want = (PI / 2.0 - phi) * r * r;
        assert!((area - want).abs() < 1e-9 * want, "{area} against {want}");
    }
}

/// A drum of radius 5 flattened at x = 3 standing on a plate, its root rounded by 1 all
/// round: the round along the flat (a cylinder) and the one round the drum (a torus) carry
/// on past the two outside corners until they meet, the material under both, instead of
/// stopping there capped flat. Added volume and area integrated independently over the
/// floor and along the rounds' sections (`scipy.integrate.quad`, to 1e-13): under the flat's
/// round inside the drum, under the drum's behind the flat, under the lower of the two past
/// the corners.
#[test]
fn a_round_along_a_flat_and_one_round_a_drum_meet_past_their_outside_corners() {
    let r = 1.0;
    let mut model = Model::new();
    let plate = Cuboid::from_corners(Point::new(-10.0, -10.0, -2.0), Point::new(10.0, 10.0, 0.0)).build(&mut model).unwrap();
    let drum = crate::primitives::Cylinder::new(5.0, 4.0).build(&mut model).unwrap();
    let flat = Cuboid::from_corners(Point::new(-10.0, -10.0, -1.0), Point::new(3.0, 10.0, 5.0)).build(&mut model).unwrap();
    let boss = boolean::intersection(&mut model, drum, flat).unwrap();
    let part = boolean::union(&mut model, plate, boss).unwrap();
    let edges = [Point::new(3.0, 0.0, 0.0), Point::new(-5.0, 0.0, 0.0)].map(|p| edge_through(&mut model, part, p));
    let (volume, area) = (properties::volume(&model, part).mass, properties::area(&model, part).mass);
    let rounded = fillet(&mut model, part, &edges, r).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let added = properties::volume(&model, rounded).mass - volume;
    let (want, want_area) = (6.776_475_431_587, -12.482_881_262_092);
    assert!((added - want).abs() < 1e-8 * want, "{added} against {want}");
    let area = properties::area(&model, rounded).mass - area;
    assert!((area - want_area).abs() < 1e-8 * want_area.abs(), "{area} against {want_area}");
}

/// The face of `shape` through `at`.
fn face_through(model: &mut Model, shape: Ref, at: Point) -> Ref {
    let v = make::vertex(model, at);
    let near: Vec<Ref> = model.occurrences(&shape, Kind::Face).unwrap().into_iter().filter(|&f| distance::distance(model, v, f).unwrap().value < 1e-7).collect();
    assert_eq!(near.len(), 1, "one face through {at:?}");
    near[0]
}

/// The planar face bounded by the polygon `points`.
fn polygon_face(model: &mut Model, points: &[Point]) -> Ref {
    let edges: Vec<Ref> = (0..points.len()).map(|i| make::edge_between(model, points[i], points[(i + 1) % points.len()]).unwrap()).collect();
    let wire = make::wire(model, &edges).unwrap();
    make::planar_face(model, wire).unwrap()
}

/// A block 100 × 120 × 60 with a notch in its +x side between y = 40 and 80, the notch's
/// sides leaning 10° (closing in towards its back at x = 60), its underside cut sloping 5°
/// (falling towards -x); both concave upright edges of the notch and the underside's whole
/// loop rounded by 10 in one call. Along the underside the rounds pass from the notch's walls
/// onto the concave corners' rounds and back, joined in the sections where their contacts
/// cross the tangent seams between them: the fillets carried on past their ends must stay on
/// the corners' near side, not jump to the far side of the full cylinders (whose offsets a
/// section across the axis meets twice). The part is symmetric about y = 60, so its centroid
/// lies on that plane; one joint misplaced shows there, and in the tolerance the fillets
/// then take to cover it.
#[test]
fn underside_rounds_past_a_notchs_rounded_concave_corners_stay_on_their_near_side() {
    let mut model = Model::new();
    let lean = 40.0 * 10f64.to_radians().tan();
    let outline = [(0.0, 0.0), (100.0, 0.0), (100.0, 40.0), (60.0, 40.0 + lean), (60.0, 80.0 - lean), (100.0, 80.0), (100.0, 120.0), (0.0, 120.0)];
    let plan: Vec<Point> = outline.iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect();
    let floor = polygon_face(&mut model, &plan);
    let block = sweep::extrude(&mut model, floor, Vector::new(0.0, 0.0, 60.0)).unwrap().shape;
    let under = |x: f64| 10.0 - (100.0 - x) * 5f64.to_radians().tan();
    let side = polygon_face(&mut model, &[Point::new(-10.0, -10.0, under(-10.0)), Point::new(110.0, -10.0, under(110.0)), Point::new(110.0, -10.0, 100.0), Point::new(-10.0, -10.0, 100.0)]);
    let above = sweep::extrude(&mut model, side, Vector::new(0.0, 140.0, 0.0)).unwrap().shape;
    let part = boolean::intersection(&mut model, block, above).unwrap();
    let underside = face_through(&mut model, part, Point::new(30.0, 60.0, under(30.0)));
    let mut edges = model.occurrences(&underside, Kind::Edge).unwrap();
    edges.push(edge_through(&mut model, part, Point::new(60.0, 40.0 + lean, 30.0)));
    edges.push(edge_through(&mut model, part, Point::new(60.0, 80.0 - lean, 30.0)));
    let rounded = fillet(&mut model, part, &edges, 10.0).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let worst = model.occurrences(&rounded, Kind::Edge).unwrap().iter().map(|&e| tq::tolerance_of(&model, &e).unwrap()).fold(0.0, f64::max);
    assert!(worst < 1e-4, "an edge's tolerance {worst}");
    let y = properties::volume(&model, rounded).center_of_mass.y;
    assert!((y - 60.0).abs() < 1e-7, "the centroid at y = {y}");
}

/// An L-shaped block 100 × 100 (its arms 40 wide), drafted 3° in down to 60 deep, its one
/// concave upright edge rounded by 10. The round's tool, added to the solid, ends on the
/// floor at a slant (the edge leans with the draft): its end there is merged into the floor,
/// one face, so that rounding the floor's edges next finds the round's arc in its loop.
///
/// Expected: the floor is the L inset by `60 tan 3°`, with the corner between the two walls
/// and the round's section filled. That section is an ellipse: the round's axis runs along
/// the walls' crease, whose direction has a height `k = cos α / √(1 + sin² α)`, so squeezed
/// by `k` along the diagonal it is a circle of radius 10, the walls' lines then meeting at
/// `θ`, `cos θ = (k² − 1)/(k² + 1)`; the filled corner is `r²(cot(θ/2) − (π − θ)/2)/k`.
#[test]
fn a_drafted_walls_concave_round_leaves_the_floor_one_face() {
    let (alpha, depth, r) = (3f64.to_radians(), 60.0, 10.0);
    let mut model = Model::new();
    let plan: Vec<Point> = [(0.0, 0.0), (100.0, 0.0), (100.0, 40.0), (40.0, 40.0), (40.0, 100.0), (0.0, 100.0)].iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect();
    let top = polygon_face(&mut model, &plan);
    let block = sweep::extrude_drafted(&mut model, top, Vector::new(0.0, 0.0, -depth), alpha).unwrap();
    let inset = |z: f64| -z * alpha.tan();
    let corner = edge_through(&mut model, block, Point::new(40.0 - inset(-30.0), 40.0 - inset(-30.0), -30.0));
    let rounded = fillet(&mut model, block, &[corner], r).unwrap();
    assert!(validity::check(&model, rounded).is_valid());
    let floor: Vec<Ref> = model.occurrences(&rounded, Kind::Face).unwrap()
        .into_iter()
        .filter(|&f| matches!(tq::surface_of(&model, &f).ok(), Some(Surface::Plane(p)) if Vector::from(p.normal()).z.abs() > 1.0 - 1e-12 && (p.origin().z + depth).abs() < 1e-9))
        .collect();
    assert_eq!(floor.len(), 1, "faces on the floor");
    let d = inset(-depth);
    let l_shape = (100.0 - 2.0 * d) * (40.0 - 2.0 * d) + (40.0 - 2.0 * d) * 60.0;
    let k = alpha.cos() / (1.0 + alpha.sin().powi(2)).sqrt();
    let theta = ((k * k - 1.0) / (k * k + 1.0)).acos();
    let filled = r * r * (1.0 / (theta / 2.0).tan() - (PI - theta) / 2.0) / k;
    let want = l_shape + filled;
    let area = properties::area(&model, floor[0]).mass;
    assert!((area - want).abs() < 1e-7 * want, "{area} against {want}");
    let edges = model.occurrences(&floor[0], Kind::Edge).unwrap();
    assert_eq!(edges.len(), 7, "the floor's edges");
    let floor_rounded = fillet(&mut model, rounded, &edges, 5.0).unwrap();
    assert!(validity::check(&model, floor_rounded).is_valid());
}

/// A boss tapering 3° (a cone of radius 100 at its face, axis along -y) standing 40 out of a
/// wall drafted 2°, the root rounded by 10 all round, then a counterbore of radius 60 cut 8
/// deep into the boss's face; with the cone's seam at each of four places round it. The
/// round's section at the root's vertex on the seam leans with the wall, so its contact on
/// the cone ends some 0.3 round from the seam (0.003 of a turn): it must stay there, not be
/// taken onto the seam as though it were on it, or the contact's curve on the cone strays
/// from the edge by that much, the edge's tolerance grows to cover it and the counterbore's
/// cut comes out wrong. The cut takes away `π 60² 8` wherever the seam is.
#[test]
fn a_round_ending_near_a_cones_seam_keeps_its_contact_off_the_seam() {
    let draft = 2f64.to_radians();
    for x_dir in [Direction::X, Direction::NEG_X, Direction::NEG_Z, Direction::new(0.6, 0.0, 0.8)] {
        let mut model = Model::new();
        let plan: Vec<Point> = [(-200.0, 700.0), (200.0, 700.0), (200.0, 780.0), (-200.0, 780.0)].iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect();
        let top = polygon_face(&mut model, &plan);
        let wall = sweep::extrude_drafted(&mut model, top, Vector::new(0.0, 0.0, -300.0), draft).unwrap();
        let taper = 3f64.to_radians().tan();
        let frame = Frame::new(Point::new(0.0, 820.0, -140.0), Direction::NEG_Y, x_dir);
        let boss = Cone::new(100.0, 100.0 + 60.0 * taper, 60.0).with_frame(frame).build(&mut model).unwrap();
        let body = boolean::union(&mut model, wall, boss).unwrap();
        let root: Vec<Ref> = model.occurrences(&body, Kind::Edge).unwrap()
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.ends(&e).unwrap();
                let Some((curve, t0, t1)) = tq::curve_of(&model, &e).unwrap() else { return false };
                a == b && curve.point(0.5 * (t0 + t1)).y < 800.0
            })
            .collect();
        assert_eq!(root.len(), 1, "the boss's root");
        let rounded = fillet(&mut model, body, &root, 10.0).unwrap();
        assert!(validity::check(&model, rounded).is_valid());
        let worst = model.occurrences(&rounded, Kind::Edge).unwrap().iter().map(|&e| tq::tolerance_of(&model, &e).unwrap()).fold(0.0, f64::max);
        assert!(worst < 1e-4, "an edge's tolerance {worst} with the seam along {x_dir:?}");
        let bore = Cylinder::new(60.0, 18.0).with_frame(Frame::new(Point::new(0.0, 830.0, -140.0), Direction::NEG_Y, Direction::Z)).build(&mut model).unwrap();
        let before = properties::volume(&model, rounded).mass;
        let bored = boolean::difference(&mut model, rounded, bore).unwrap();
        assert!(validity::check(&model, bored).is_valid());
        let taken = before - properties::volume(&model, bored).mass;
        let want = PI * 60.0 * 60.0 * 8.0;
        assert!((taken - want).abs() < 1e-7 * want, "{taken} against {want} with the seam along {x_dir:?}");
    }
}

/// A hole drilled through a slab whose top curves both ways, its rim chamfered by 1: the
/// chamfer's contact on the hole starts a few thousandths past the hole's seam, where the rim's
/// vertex is, so it crosses the seam just before its end (its start, one point with the end, is
/// nearest the seam of all its samples). Split there.
#[test]
fn a_chamfers_contact_crossing_the_seam_just_before_its_end_is_split_there() {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let heights = vec![vec![5.0, 6.5, 7.0, 6.5], vec![5.0, 6.5, 7.0, 6.5], vec![6.0, 7.5, 7.0, 6.0], vec![6.0, 7.5, 7.0, 6.0]];
    for (x, y) in [(14.5, 9.0), (5.5, 13.0)] {
        let mut model = Model::new();
        let slab = crate::primitives::Slab::new(20.0, 20.0, knots.clone(), knots.clone(), heights.clone()).build(&mut model).unwrap();
        let drill = Cylinder::new(3.0, 11.0).with_frame(Frame::new(Point::new(x, y, -1.0), Direction::Z, Direction::X)).build(&mut model).unwrap();
        let drilled = boolean::difference(&mut model, slab, drill).unwrap();
        let rim: Vec<Ref> = model.occurrences(&drilled, Kind::Edge).unwrap()
            .into_iter()
            .filter(|&e| {
                let (a, b) = model.ends(&e).unwrap();
                let Some((curve, t0, t1)) = tq::curve_of(&model, &e).unwrap() else { return false };
                a == b && curve.point(0.5 * (t0 + t1)).z > 3.0
            })
            .collect();
        assert_eq!(rim.len(), 1, "the hole's rim");
        let chamfered = super::chamfer(&mut model, drilled, &rim, 1.0).unwrap();
        assert!(validity::check(&model, chamfered).is_valid());
        assert!(properties::volume(&model, chamfered).mass < properties::volume(&model, drilled).mass - 5.0);
    }
}

/// A flat top and a twisted one meeting along a straight edge, convex along one half and
/// concave along the other, tangent at the middle: whatever the fillet makes of it, no panic,
/// and no unsound solid.
#[test]
fn an_edge_turning_from_convex_to_concave_is_refused_or_sound() {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    // (The top z = 10 + x y / 50, y from the middle.)
    let heights: Vec<Vec<f64>> = (0..4).map(|i| (0..4).map(|j| 10.0 + i as f64 / 1.5 * (j as f64 / 1.5 - 1.0)).collect()).collect();
    for radius in [0.5, 1.0, 2.0] {
        let mut model = Model::new();
        let block = Cuboid::new(10.0, 20.0, 10.0).with_frame(Frame::new(Point::new(-10.0, -10.0, 0.0), Direction::Z, Direction::X)).build(&mut model).unwrap();
        let twisted = crate::primitives::Slab::new(10.0, 20.0, knots.clone(), knots.clone(), heights.clone())
            .with_frame(Frame::new(Point::new(0.0, -10.0, 0.0), Direction::Z, Direction::X))
            .build(&mut model)
            .unwrap();
        let base = boolean::union(&mut model, block, twisted).unwrap();
        let edges: Vec<Ref> = model.occurrences(&base, Kind::Edge).unwrap()
            .into_iter()
            .filter(|e| tq::curve_of(&model, e).unwrap().is_some_and(|(c, a, b)| [a, 0.5 * (a + b), b].iter().all(|&t| c.point(t).x.abs() < 1e-6 && (c.point(t).z - 10.0).abs() < 1e-6)))
            .collect();
        assert!(!edges.is_empty(), "the edge between the tops");
        if let Ok(rounded) = fillet(&mut model, base, &edges[..1], radius) {
            assert!(validity::check(&model, rounded).is_valid(), "radius {radius}");
        }
    }
}
