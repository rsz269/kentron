use std::f64::consts::PI;

use super::*;
use crate::math::{Direction, Frame, Point2, Transform};
use std::f64::consts::TAU;
use crate::primitives::{Cuboid, Cylinder, Sphere, Torus};
use crate::{properties, validity};

fn measure(model: &Model, shape: Ref) -> (f64, f64) {
    (properties::volume(model, shape).mass, properties::area(model, shape).mass)
}

fn assert_close(what: &str, value: f64, expected: f64, relative: f64) {
    assert!((value - expected).abs() <= relative * expected.abs(), "{what} {value} against {expected} ({:e} off)", (value - expected) / expected);
}

fn check(model: &Model, shape: Ref) {
    let report = validity::check(model, shape);
    assert!(report.is_valid(), "{report:?}");
}

/// A ball slid is a capsule: a cylinder between two half balls.
#[test]
fn a_ball_slid_is_a_capsule() {
    let mut model = Model::new();
    let ball = Sphere::new(1.5).with_frame(Frame::from_z(Point::new(1.0, 2.0, 3.0), Direction::Z)).build(&mut model).unwrap();
    let by = Vector::new(3.0, -2.0, 4.0);
    let swept = solid(&mut model, ball, &RigidMotion::Slide { by }).unwrap();
    let (volume, area) = measure(&model, swept);
    let (r, l) = (1.5f64, by.length());
    assert_close("volume", volume, 4.0 / 3.0 * PI * r.powi(3) + PI * r * r * l, 1e-8);
    assert_close("area", area, 4.0 * PI * r * r + 2.0 * PI * r * l, 1e-8);
    check(&model, swept);
}

/// A box slid aslant fills the box and, for each axis, its face square to it times the
/// slide's reach along it.
#[test]
fn a_box_slid_aslant() {
    let mut model = Model::new();
    let (a, b, c) = (2.0, 3.0, 1.5);
    let block = Cuboid::new(a, b, c).build(&mut model).unwrap();
    let by = Vector::new(1.2, -0.7, 2.5);
    let swept = solid(&mut model, block, &RigidMotion::Slide { by }).unwrap();
    let (volume, _) = measure(&model, swept);
    assert_close("volume", volume, a * b * c + by.x.abs() * b * c + by.y.abs() * a * c + by.z.abs() * a * b, 1e-10);
    check(&model, swept);
}

/// A torus slid along its axis: itself and, for the reach, the ring between its outer and
/// inner equators.
#[test]
fn a_torus_slid_along_its_axis() {
    let mut model = Model::new();
    let (big, small) = (3.0, 1.0);
    let axis = Direction::new(0.3, -0.2, 0.9);
    let ring = Torus::new(big, small).with_frame(Frame::from_z(Point::new(0.5, 0.0, -1.0), axis)).build(&mut model).unwrap();
    let length = 5.0;
    let swept = solid(&mut model, ring, &RigidMotion::Slide { by: Vector::from(axis) * length }).unwrap();
    let (volume, area) = measure(&model, swept);
    assert_close("volume", volume, 2.0 * PI * PI * big * small * small + length * 4.0 * PI * big * small, 1e-8);
    assert_close("area", area, 4.0 * PI * PI * big * small + 4.0 * PI * big * length, 1e-8);
    check(&model, swept);
}

/// A drum turned about a line beside it and parallel to its axis sweeps the annular sector
/// between its nearest and farthest circles, and itself at each end.
#[test]
fn a_drum_turned_about_a_parallel_line() {
    let mut model = Model::new();
    let (r, h, big) = (1.0, 2.0, 4.0);
    let drum = Cylinder::new(r, h).with_frame(Frame::from_z(Point::new(big, 0.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    let angle = 1.3;
    let swept = solid(&mut model, drum, &RigidMotion::Turn { axis: Axis::new(Point::ORIGIN, Direction::Z), from: -0.4, to: angle - 0.4 }).unwrap();
    let (volume, area) = measure(&model, swept);
    let section = PI * r * r + 2.0 * big * r * angle;
    assert_close("volume", volume, section * h, 1e-8);
    assert_close("area", area, 2.0 * section + h * (2.0 * PI * r + 2.0 * big * angle), 1e-8);
    check(&model, swept);
}

/// A ball screwed sweeps a tube round the helix its centre runs, closed by half balls:
/// `πr²·L + 4/3·πr³` (its turns apart, its curvature gentler than the ball).
#[test]
fn a_ball_screwed_is_a_helical_tube() {
    let mut model = Model::new();
    let (r, big, lead) = (0.8, 4.0, 3.0);
    let ball = Sphere::new(r).with_frame(Frame::from_z(Point::new(big, 0.0, 0.0), Direction::new(0.2, 0.3, 1.0))).build(&mut model).unwrap();
    let (from, to) = (-0.5, 4.0);
    let swept = solid(&mut model, ball, &RigidMotion::Screw { axis: Axis::new(Point::ORIGIN, Direction::Z), lead, from, to }).unwrap();
    let (volume, area) = measure(&model, swept);
    let length = (to - from) * (big * big + (lead / TAU).powi(2)).sqrt();
    assert_close("volume", volume, PI * r * r * length + 4.0 / 3.0 * PI * r.powi(3), 1e-7);
    assert_close("area", area, 2.0 * PI * r * length + 4.0 * PI * r * r, 1e-7);
    check(&model, swept);
}

/// A ball carried straight, ever faster: still a capsule (the motion given by its places).
#[test]
fn a_ball_carried_straight_unevenly_is_a_capsule() {
    let mut model = Model::new();
    let ball = Sphere::new(1.0).build(&mut model).unwrap();
    let by = Vector::new(2.0, 1.0, -2.0);
    let carried = RigidMotion::Carried(Carriage(std::sync::Arc::new(move |t: f64| Transform::translation(by * (t * t)))));
    let swept = solid(&mut model, ball, &carried).unwrap();
    let (volume, area) = measure(&model, swept);
    assert_close("volume", volume, 4.0 / 3.0 * PI + PI * 3.0, 1e-8);
    assert_close("area", area, 4.0 * PI + 2.0 * PI * 3.0, 1e-8);
    check(&model, swept);
}

/// A bar carried by a screw given by its places sweeps what the screw sweeps it through.
#[test]
fn a_screw_given_by_its_places_sweeps_as_the_screw() {
    let axis = Axis::new(Point::ORIGIN, Direction::Z);
    let (lead, from, to) = (5.0, -0.3, 2.9);
    let volumes: Vec<f64> = (0..2)
        .map(|k| {
            let mut model = Model::new();
            let bar = Cuboid::new(3.0, 1.0, 1.5).with_frame(Frame::from_z(Point::new(4.0, -0.5, 0.0), Direction::Z)).build(&mut model).unwrap();
            let screw = RigidMotion::Screw { axis, lead, from, to };
            let motion = if k == 0 { screw } else { RigidMotion::Carried(Carriage(std::sync::Arc::new(move |t: f64| screw.at(t)))) };
            let swept = solid(&mut model, bar, &motion).unwrap_or_else(|e| panic!("motion {k}: {e:?}"));
            check(&model, swept);
            measure(&model, swept).0
        })
        .collect();
    assert_close("volume", volumes[1], volumes[0], 1e-8);
}

/// A box carried round a circle, turning with it, runs along its top and bottom beside faces
/// it carries out: refused; as is a ring whose contact moves over it (tumbling about one line
/// while carried along another).
#[test]
fn motions_beyond_the_product_are_refused() {
    let mut model = Model::new();
    let key = Cuboid::new(3.0, 1.6, 4.0).build(&mut model).unwrap();
    let round = RigidMotion::Carried(Carriage(std::sync::Arc::new(|t: f64| Transform::rotation(Axis::new(Point::new(0.0, 10.0, 0.0), Direction::Z), t))));
    assert!(solid(&mut model, key, &round).is_err());
    let torus = Torus::new(3.0, 1.0).build(&mut model).unwrap();
    let tumble = RigidMotion::Carried(Carriage(std::sync::Arc::new(|t: f64| {
        Transform::translation(Vector::new(0.0, 10.0 * t, 0.0)) * Transform::rotation(Axis::new(Point::ORIGIN, Direction::X), 1.2 * t)
    })));
    assert!(solid(&mut model, torus, &tumble).is_err());
}

/// A torus leaning 35° pushed straight down 8, against the volume its slide covers summed
/// column by column (each vertical line meets the torus in intervals, each reaching 8 lower),
/// on a grid fine enough for 1e-3.
#[test]
fn a_leaning_torus_pushed_down_against_its_columns() {
    leaning_torus_pushed_down(35.0);
}

/// A torus leaning 65° pushed straight down: past 54.7° (tan² of the lean past (R − r)/r) its
/// characteristic curves (where its surface runs upright) turn past the slide's direction,
/// and the sheets they sweep fold over one another, the sheets past the folds inside what the
/// torus sweeps; against its columns as at 35°.
#[test]
fn a_torus_leaning_past_its_fold_pushed_down() {
    leaning_torus_pushed_down(65.0);
}

fn leaning_torus_pushed_down(lean: f64) {
    let mut model = Model::new();
    let lean = lean.to_radians();
    let a = Vector::new(lean.sin(), 0.0, lean.cos());
    let ring = Torus::new(3.0, 1.0).with_frame(Frame::from_z(Point::new(0.0, 0.0, 4.0), Direction::from_vector(a))).build(&mut model).unwrap();
    let swept = solid(&mut model, ring, &RigidMotion::Slide { by: Vector::new(0.0, 0.0, -8.0) }).unwrap();
    check(&model, swept);
    let (volume, _) = measure(&model, swept);
    // (The torus as (|q⊥| − 3)² + (q·a)² ≤ 1, q from its centre.)
    let inside = |p: Point| {
        let q = p - Point::new(0.0, 0.0, 4.0);
        let along = q.dot(a);
        let across = (q - a * along).length();
        (across - 3.0).powi(2) + along * along - 1.0
    };
    let n = 300;
    let h = 9.0 / n as f64;
    let mut total = 0.0;
    for i in 0..n {
        for j in 0..n {
            let (x, y) = (-4.5 + h * (i as f64 + 0.5), -4.5 + h * (j as f64 + 0.5));
            let f = |z: f64| inside(Point::new(x, y, z));
            // The column's crossings, by sign changes on fine steps, each narrowed by bisection.
            let steps = 300;
            let z = |k: usize| -0.5 + 9.0 * k as f64 / steps as f64;
            let mut crossings = Vec::new();
            for k in 0..steps {
                let f0 = f(z(k));
                if (f0 < 0.0) != (f(z(k + 1)) < 0.0) {
                    let (mut l, mut r) = (z(k), z(k + 1));
                    for _ in 0..50 {
                        let m = 0.5 * (l + r);
                        if (f(m) < 0.0) == (f0 < 0.0) { l = m } else { r = m }
                    }
                    crossings.push(0.5 * (l + r));
                }
            }
            let covered: Vec<(f64, f64)> = crossings.chunks(2).filter(|c| c.len() == 2).map(|c| (c[0] - 8.0, c[1])).collect();
            total += union_length(covered);
        }
    }
    assert_close("volume", volume, total * h * h, 1e-3);
}

/// The length of a union of intervals.
fn union_length(mut intervals: Vec<(f64, f64)>) -> f64 {
    intervals.sort_by(|p, q| p.0.total_cmp(&q.0));
    let (mut total, mut end) = (0.0, f64::NEG_INFINITY);
    for (lo, hi) in intervals {
        let start = lo.max(end);
        if hi > start {
            total += hi - start;
        }
        end = end.max(hi);
    }
    total
}

/// A ball screwed two turns round a helix whose curvature is tighter than the ball (radius
/// of curvature about 1.65, the ball's 2) and whose turns lie closer than its width: the
/// sheets its characteristic circle sweeps fold along two helices, the sheet between them
/// inside the swept set. Against the points within 2 of the helix, column by column (each
/// vertical line meets the ball about each point of the helix, taken at fine steps, in an
/// interval).
#[test]
fn a_ball_screwed_round_a_helix_tighter_than_itself() {
    let mut model = Model::new();
    let (r, big, lead) = (2.0, 1.5, 3.0);
    let ball = Sphere::new(r).with_frame(Frame::from_z(Point::new(big, 0.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    let swept = solid(&mut model, ball, &RigidMotion::Screw { axis: Axis::new(Point::ORIGIN, Direction::Z), lead, from: 0.0, to: 2.0 * TAU }).unwrap();
    check(&model, swept);
    let (volume, _) = measure(&model, swept);
    let centres: Vec<Point> = (0..=4000).map(|k| 2.0 * TAU * k as f64 / 4000.0).map(|t| Point::new(big * t.cos(), big * t.sin(), lead * t / TAU)).collect();
    let n = 200;
    let reach = big + r;
    let h = 2.0 * reach / n as f64;
    let mut total = 0.0;
    for i in 0..n {
        for j in 0..n {
            let (x, y) = (-reach + h * (i as f64 + 0.5), -reach + h * (j as f64 + 0.5));
            let covered: Vec<(f64, f64)> = centres
                .iter()
                .filter_map(|c| {
                    let d2 = (x - c.x).powi(2) + (y - c.y).powi(2);
                    (d2 < r * r).then(|| {
                        let s = (r * r - d2).sqrt();
                        (c.z - s, c.z + s)
                    })
                })
                .collect();
            total += union_length(covered);
        }
    }
    assert_close("volume", volume, total * h * h, 1e-3);
}

/// The ball screwed round the helix tighter than itself (as above), ten times larger, and
/// turned rigidly so that the screw's axis is (1, 2, 2)/3: the same solid scaled and turned.
/// Where its product runs into itself, the curve the start ball's sphere meets the first
/// sheet past the fold in ends at the corner where the fold meets the sheet's start, where the
/// sheet's two directions are parallel and its normal is not found: met there all the same
/// (the larger once missed it by more than the tolerance, the turned one found the sheet's
/// normal wrongly there).
#[test]
fn a_ball_screwed_round_a_helix_tighter_than_itself_larger_and_turned() {
    let sweep = |scale: f64, w: Direction, u: Direction| {
        let mut model = Model::new();
        let centre = Point::ORIGIN + Vector::from(u) * (1.5 * scale);
        let ball = Sphere::new(2.0 * scale).with_frame(Frame::from_z(centre, w)).build(&mut model).unwrap();
        let swept = solid(&mut model, ball, &RigidMotion::Screw { axis: Axis::new(Point::ORIGIN, w), lead: 3.0 * scale, from: 0.0, to: 2.0 * TAU }).unwrap();
        check(&model, swept);
        measure(&model, swept)
    };
    let (volume, area) = sweep(1.0, Direction::Z, Direction::X);
    let (larger, larger_area) = sweep(10.0, Direction::Z, Direction::X);
    assert_close("volume ten times larger", larger, 1e3 * volume, 1e-8);
    assert_close("area ten times larger", larger_area, 1e2 * area, 1e-8);
    let (turned, turned_area) = sweep(1.0, Direction::new(1.0, 2.0, 2.0), Direction::new(2.0, -2.0, 1.0));
    assert_close("volume turned", turned, volume, 1e-8);
    assert_close("area turned", turned_area, area, 1e-8);
}

/// A torus slid square to its axis, far enough that its hole is passed over: it grazes the
/// motion along its two rims and two of its tube's circles, which cross one another, and its
/// near side and then its far side pass over its hole (the product runs into itself there).
/// The swept solid is, along each line in the motion's direction, the torus's span there and
/// the slide: `π(2rR² + πRr² + 4r³/3)` (the torus with its hole filled across the motion)
/// and the slide times the torus's shadow `4Rr + πr²`.
#[test]
fn a_torus_slid_square_to_its_axis_past_its_hole() {
    let mut model = Model::new();
    let (big, small, length) = (6.0, 2.0, 40.0);
    let ring = Torus::new(big, small).with_frame(Frame::from_z(Point::new(11.5, 0.0, -9.0), Direction::Y)).build(&mut model).unwrap();
    let swept = solid(&mut model, ring, &RigidMotion::Slide { by: Vector::new(0.0, 0.0, length) }).unwrap();
    let (volume, _) = measure(&model, swept);
    let filled = PI * (2.0 * small * big * big + PI * big * small * small + 4.0 * small.powi(3) / 3.0);
    assert_close("volume", volume, filled + length * (4.0 * big * small + PI * small * small), 1e-8);
    check(&model, swept);
}

/// A square bar screwed about a line it points at, rising faster as it turns (no screw
/// carries it), comes back over where it started: the leading half of its far end, turned
/// part of a turn, lands inside its start before it has risen past it. The product winds
/// twice round what is covered twice, and is split there. Against the volume summed column by
/// column: each line parallel to the axis meets the bar, turned by θ, for θ in intervals (where
/// its turned point lies in the bar's section), each holding the heights the bar spans risen
/// from the interval's start to its end; the line holds their union (tools/brute.py `turned`
/// the same, finer, 8841.952 ± 0.001). The area against its pieces, found apart: the start's
/// underside and the end's top (2 × 128); the sheets the bar's level edges sweep, whole
/// (∫∫ √(h′² + x²) dx dθ: 2 × 1523.9247 + 2 × 800.2243); the cylinders r = 4 (60π) and
/// r = √208 (its corners' ribbons' union, 1135.0351); the sides of the bar at the start and
/// the end and the sheets its far end's edges sweep, where no place covers them (by the
/// columns, 75.0907 and 54.0670).
#[test]
fn a_bar_screwed_at_a_growing_lead_over_its_own_start() {
    use std::f64::consts::TAU;
    let mut model = Model::new();
    let bar = Cuboid::new(8.0, 16.0, 2.0).with_frame(Frame::from_z(Point::new(4.0, -8.0, -1.0), Direction::Z)).build(&mut model).unwrap();
    let (from, to) = ((-90f64).to_radians(), 1260f64.to_radians());
    let rise = |theta: f64| {
        let s = theta / TAU;
        6.0 * s + 0.3 * s * s
    };
    let place = move |t: f64| {
        let theta = from + (to - from) * t;
        Transform::translation(Vector::new(0.0, 0.0, rise(theta))) * Transform::rotation(Axis::new(Point::ORIGIN, Direction::Z), theta)
    };
    let swept = solid(&mut model, bar, &RigidMotion::Carried(Carriage(std::sync::Arc::new(place)))).unwrap();
    check(&model, swept);
    let (volume, area) = measure(&model, swept);
    // The angles at which the circle of radius r lies in the section 4 ≤ x ≤ 12, |y| ≤ 8:
    // between where it crosses the section's sides.
    let section = [(4.0, -8.0), (12.0, -8.0), (12.0, 8.0), (4.0, 8.0)];
    let inside = |x: f64, y: f64| (4.0..=12.0).contains(&x) && (-8.0..=8.0).contains(&y);
    let arcs = |r: f64| -> Vec<(f64, f64)> {
        let mut cuts = vec![-PI, PI];
        for k in 0..4 {
            let ((ax, ay), (bx, by)) = (section[k], section[(k + 1) % 4]);
            let (dx, dy) = (bx - ax, by - ay);
            let (a, b, c) = (dx * dx + dy * dy, 2.0 * (ax * dx + ay * dy), ax * ax + ay * ay - r * r);
            let disc = b * b - 4.0 * a * c;
            if disc >= 0.0 {
                for s in [(-b - disc.sqrt()) / (2.0 * a), (-b + disc.sqrt()) / (2.0 * a)] {
                    if (0.0..=1.0).contains(&s) {
                        cuts.push((ay + s * dy).atan2(ax + s * dx));
                    }
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.windows(2).filter(|w| w[1] > w[0] && inside(r * (0.5 * (w[0] + w[1])).cos(), r * (0.5 * (w[0] + w[1])).sin())).map(|w| (w[0], w[1])).collect()
    };
    // Across r, Gauss–Legendre between the radii where the arcs change (r = 4, √80, 12,
    // √208), on r = a + (b − a)(1 − cos πs)/2, as the arcs' ends move as the square root of
    // the distance from them; around, the midpoint rule.
    let (nodes, weights) = (
        [-0.9815606342467192, -0.9041172563704749, -0.7699026741943047, -0.5873179542866175, -0.3678314989981802, -0.1252334085114689, 0.1252334085114689, 0.3678314989981802, 0.5873179542866175, 0.7699026741943047, 0.9041172563704749, 0.9815606342467192],
        [0.0471753363865118, 0.1069393259953184, 0.1600783285433462, 0.2031674267230659, 0.2334925365383548, 0.2491470458134028, 0.2491470458134028, 0.2334925365383548, 0.2031674267230659, 0.1600783285433462, 0.1069393259953184, 0.0471753363865118],
    );
    let breaks = [4.0, 80f64.sqrt(), 12.0, 208f64.sqrt()];
    let around = 20000;
    let mut total = 0.0;
    for w in breaks.windows(2) {
        for sub in 0..4 {
            // (Each stretch in four, twelve points each.)
            let (a, b) = (w[0], w[1]);
            for (x, wx) in nodes.iter().zip(weights) {
                let s = (sub as f64 + 0.5 * (x + 1.0)) / 4.0;
                let r = a + (b - a) * 0.5 * (1.0 - (PI * s).cos());
                let dr = (b - a) * 0.5 * PI * (PI * s).sin() * 0.5 * wx / 4.0;
                let arcs = arcs(r);
                let mut length = 0.0;
                for i in 0..around {
                    let phi = TAU * (i as f64 + 0.5) / around as f64;
                    let mut held: Vec<(f64, f64)> = Vec::new();
                    for &(lo, hi) in &arcs {
                        for k in -2..6 {
                            let turn = TAU * k as f64;
                            let (ta, tb) = ((phi - hi + turn).clamp(from, to), (phi - lo + turn).clamp(from, to));
                            if tb > ta {
                                held.push((rise(ta) - 1.0, rise(tb) + 1.0));
                            }
                        }
                    }
                    held.sort_by(|p, q| p.0.total_cmp(&q.0));
                    let mut end = f64::NEG_INFINITY;
                    for (lo, hi) in held {
                        let start = lo.max(end);
                        if hi > start {
                            length += hi - start;
                        }
                        end = end.max(hi);
                    }
                }
                total += dr * r * length * TAU / around as f64;
            }
        }
    }
    // (Unsplit, the product's is 9635.86: what is covered twice counted twice.)
    assert_close("volume", volume, total, 1e-6);
    assert_close("area", area, 6356.9864, 1e-6);
}

/// A drum turned partway about a parallel axis it does not meet, then cut by a box holding
/// part of its path: the faces its rims sweep are planes and its sides' sweeps cylinders (not
/// surfaces of revolution, a rim's singular where it runs along the turn), and the boolean
/// takes the sector of the annulus inside the box and the half drum at the end.
#[test]
fn a_drum_turned_partway_is_cut_by_a_box() {
    use crate::geometry::surface::Surface;
    use crate::topo::Kind;
    let mut model = Model::new();
    let drum = Cylinder::new(1.0, 1.0).with_frame(Frame::from_z(Point::new(10.0, 0.0, -0.5), Direction::Z)).build(&mut model).unwrap();
    let turn = RigidMotion::Turn { axis: crate::math::Axis::Z, from: (-140f64).to_radians(), to: 30f64.to_radians() };
    let swept = solid(&mut model, drum, &turn).unwrap();
    for face in super::super::shapes::distinct(&model, &swept, Kind::Face).unwrap() {
        assert!(matches!(super::super::shapes::surface_of(&model, &face), Ok(Surface::Plane(_) | Surface::Cylinder(_))), "{:?}", super::super::shapes::surface_of(&model, &face));
    }
    let sector = |degrees: f64| PI * (11.0f64.powi(2) - 9.0f64.powi(2)) * degrees / 360.0;
    let (volume, _) = measure(&model, swept);
    assert_close("swept volume", volume, sector(170.0) + PI, 1e-9);
    check(&model, swept);
    let block = Cuboid::new(12.0, 12.0, 2.0).with_frame(Frame::from_z(Point::new(0.0, 0.0, -1.0), Direction::Z)).build(&mut model).unwrap();
    let inside = sector(30.0) + 0.5 * PI;
    let common = crate::boolean::intersection(&mut model, block, swept).unwrap();
    assert_close("common", measure(&model, common).0, inside, 1e-9);
    let cut = crate::boolean::difference(&mut model, block, swept).unwrap();
    assert_close("cut", measure(&model, cut).0, 288.0 - inside, 1e-9);
    check(&model, cut);
}

/// The sector of the ring about the z axis between radii 8 and 12, |z| ≤ 1, polar angle 0°
/// to 60°.
fn ring_sector(model: &mut Model) -> Ref {
    let q = [Point::new(8.0, 0.0, -1.0), Point::new(12.0, 0.0, -1.0), Point::new(12.0, 0.0, 1.0), Point::new(8.0, 0.0, 1.0)];
    let edges: Vec<Ref> = (0..4).map(|i| crate::make::edge_between(model, q[i], q[(i + 1) % 4]).unwrap()).collect();
    let wire = crate::make::wire(model, &edges).unwrap();
    let face = crate::make::planar_face(model, wire).unwrap();
    crate::sweep::revolve(model, face, crate::math::Axis::Z, PI / 3.0).unwrap().shape
}

/// A pin (radius 0.5 along x from 6 to 11) turned about z through the whole of a ring
/// sector: the rim of its far end turns on the sphere about the origin through it, and both
/// halves of the rim sweep that sphere (each its own points: as surfaces of revolution of the
/// circle they would sweep the same points twice, the product not split there). In each
/// meridian half-plane the cut is r from 8 out to √(121.25 − z²), |z| ≤ 1/2: the sector less
/// π/3 · (57 + 1/6) / 2.
#[test]
fn a_pin_turned_through_a_ring_sector() {
    let mut model = Model::new();
    let pin = Cylinder::new(0.5, 5.0).with_frame(Frame::from_z(Point::new(6.0, 0.0, 0.0), Direction::X)).build(&mut model).unwrap();
    let turn = RigidMotion::Turn { axis: crate::math::Axis::Z, from: (-140f64).to_radians(), to: 140f64.to_radians() };
    let swept = solid(&mut model, pin, &turn).unwrap();
    check(&model, swept);
    let block = ring_sector(&mut model);
    let cut = crate::boolean::difference(&mut model, block, swept).unwrap();
    check(&model, cut);
    let sector = PI * (144.0 - 64.0) / 6.0 * 2.0;
    assert_close("cut", measure(&model, cut).0, sector - PI / 3.0 * (57.0 + 1.0 / 6.0) / 2.0, 1e-9);
}

/// A bar (10 ≤ x ≤ 11, |y| ≤ 1/2, |z| ≤ 0.6) turned about z from −140° to 30°, partway into a
/// ring sector: its two far corners sweep one cylinder, the product running into itself
/// between it and the bar's far face (an overlap a few degrees wide at each point, found by
/// stepping along the turn as finely as the body is sampled) and resolved. The reference: in
/// the sector, at radius r, the turn covers 30° and the bar's reach past it,
/// min(asin(1/2r), acos(10/r)), over |z| ≤ 0.6 (by quadrature).
#[test]
fn a_bar_turned_partway_into_a_ring_sector() {
    let mut model = Model::new();
    let bar = Cuboid::new(1.0, 1.0, 1.2).with_frame(Frame::from_z(Point::new(10.0, -0.5, -0.6), Direction::Z)).build(&mut model).unwrap();
    let turn = RigidMotion::Turn { axis: crate::math::Axis::Z, from: (-140f64).to_radians(), to: 30f64.to_radians() };
    let swept = solid(&mut model, bar, &turn).unwrap();
    check(&model, swept);
    let block = ring_sector(&mut model);
    let cut = crate::boolean::difference(&mut model, block, swept).unwrap();
    check(&model, cut);
    assert_close("cut", measure(&model, cut).0, 76.49537612378384, 1e-9);
}

/// A box (2.5 ≤ x ≤ 3.5, |y| ≤ 1/2, 2 ≤ z ≤ 3) screwed about z through two turns of lead 4:
/// its outer upright edges slide along themselves, each sweeping (exactly) the cylinder of
/// radius √12.5, and the product, running into itself between it and the box's outer face,
/// is resolved. The volume against tools/brute.py's `turned` (48.48010, its quadrature
/// converged to 1e-6).
#[test]
fn a_box_screwed_two_turns() {
    use crate::geometry::surface::Surface;
    use crate::topo::Kind;
    let mut model = Model::new();
    let block = Cuboid::new(1.0, 1.0, 1.0).with_frame(Frame::from_z(Point::new(2.5, -0.5, 2.0), Direction::Z)).build(&mut model).unwrap();
    let screw = RigidMotion::Screw { axis: crate::math::Axis::Z, lead: 4.0, from: 0.0, to: 4.0 * PI };
    let swept = solid(&mut model, block, &screw).unwrap();
    check(&model, swept);
    let corners = super::super::shapes::distinct(&model, &swept, Kind::Face).unwrap().into_iter().filter(|&f| matches!(super::super::shapes::surface_of(&model, &f), Ok(Surface::Cylinder(c)) if (c.radius() - 12.5f64.sqrt()).abs() < 1e-12)).count();
    assert!(corners > 0, "no cylinder swept by the outer edges");
    assert_close("volume", measure(&model, swept).0, 48.48010, 1e-6);
}

/// The box of [`a_box_screwed_two_turns`] and its screw turned rigidly so that the axis is
/// (1, 2, 2)/3, built in that frame: a corner's cylinder passes through the box's other outer
/// upright edge, and split all at once the product's pieces did not add up (it came out
/// unresolved, 2.8% too large); split one face after another, the swept volume is the
/// untilted one's.
#[test]
fn a_box_screwed_about_a_tilted_axis() {
    let (u, w) = (Direction::new(2.0, -2.0, 1.0), Direction::new(1.0, 2.0, 2.0));
    let (uv, vv, wv) = (Vector::from(u), Vector::from(w).cross(Vector::from(u)), Vector::from(w));
    let at = |x: f64, y: f64, z: f64| Point::ORIGIN + uv * x + vv * y + wv * z;
    let swept_volume = |turns: f64, tilted: bool| {
        let mut model = Model::new();
        let (frame, axis) = if tilted {
            (Frame::new(at(2.5, -0.5, 2.0), w, u), crate::math::Axis::new(Point::ORIGIN, w))
        } else {
            (Frame::from_z(Point::new(2.5, -0.5, 2.0), Direction::Z), crate::math::Axis::Z)
        };
        let block = Cuboid::new(1.0, 1.0, 1.0).with_frame(frame).build(&mut model).unwrap();
        let swept = solid(&mut model, block, &RigidMotion::Screw { axis, lead: 4.0, from: 0.0, to: turns * TAU }).unwrap();
        check(&model, swept);
        measure(&model, swept).0
    };
    for turns in [0.25, 2.0] {
        assert_close("volume", swept_volume(turns, true), swept_volume(turns, false), 1e-9);
    }
}

/// A bar carried along a fine screw (rising 1 a turn, 0.9 thick along the axis, 16 wide), its
/// tip 0.5 inside a rod of radius 5: at most radii its turns overlap their neighbours', and
/// each turn's sweep runs into itself. Over 21 turns, by turns: the rod threaded with sharp
/// crests, against the closed form (π ρf²·20 − 20·2π∫ ρ w(ρ) dρ from 4.5 to ρf, w(ρ) = 0.9 +
/// acos(4.5/ρ)/π, ρf = 4.5/cos(π/10); 1276.7029992078 by quadrature); over 2½ turns
/// (stretches of ⅚ turn), the sweep and the rod less it against tools/brute.py's `turned`
/// (1666.14910 and 1540.64197, converged to about 1e-7).
#[test]
fn a_bar_screwed_along_a_fine_thread() {
    let bar = |model: &mut Model| Cuboid::from_corners(Point::new(4.5, -8.0, -0.45), Point::new(12.0, 8.0, 0.45)).build(model).unwrap();
    let screw = |turns: f64| RigidMotion::Screw { axis: crate::math::Axis::Z, lead: 1.0, from: -PI, to: -PI + turns * TAU };
    let mut model = Model::new();
    let rod = Cylinder::new(5.0, 20.0).build(&mut model).unwrap();
    let tool = bar(&mut model);
    let swept = solid(&mut model, tool, &screw(21.0)).unwrap();
    check(&model, swept);
    let threaded = crate::boolean::difference(&mut model, rod, swept).unwrap();
    check(&model, threaded);
    assert_close("volume", measure(&model, threaded).0, 1276.7029992078067, 1e-9);
    assert_close("area", measure(&model, threaded).1, 916.12039648761102, 1e-6);

    let mut model = Model::new();
    let rod = Cylinder::new(5.0, 20.0).build(&mut model).unwrap();
    let tool = bar(&mut model);
    let swept = solid(&mut model, tool, &screw(2.5)).unwrap();
    check(&model, swept);
    assert_close("swept volume", measure(&model, swept).0, 1666.14910, 1e-6);
    let cut = crate::boolean::difference(&mut model, rod, swept).unwrap();
    assert_close("cut volume", measure(&model, cut).0, 1540.64197, 1e-6);

    // A quarter turn, met by a disc of the rod 0.3 thick at its foot: the plane z = 0 meets
    // the sheet the bar's top edge sweeps along one of its iso-lines, near where its rulings
    // turn (the part the disc and the sweep share against Monte Carlo, 400 000 points:
    // 0.5917, within 0.3%).
    let mut model = Model::new();
    let disc = Cylinder::new(5.0, 0.3).build(&mut model).unwrap();
    let tool = bar(&mut model);
    let swept = solid(&mut model, tool, &screw(0.25)).unwrap();
    let common = crate::boolean::intersection(&mut model, disc, swept).unwrap();
    assert_close("common volume", measure(&model, common).0, 0.5917, 1e-2);
}

/// What a turn about the z axis by `angle` sweeps `inside` through, summed circle by circle
/// about the axis: each circle (radius ρ, height z, the midpoints of an `n` by `n` grid over
/// `[0, reach]` by `heights`) meets the tool in runs of angles (sampled 1024 times round,
/// each end narrowed by bisection), each reaching `angle` further round; the circle holds
/// their union (all of it for a whole turn).
fn turned_volume(inside: &dyn Fn(Point) -> bool, angle: f64, reach: f64, heights: (f64, f64), n: usize) -> f64 {
    const AROUND: usize = 1024;
    let (h0, h1) = heights;
    let (dr, dz) = (reach / n as f64, (h1 - h0) / n as f64);
    let mut total = 0.0;
    for i in 0..n {
        let rho = dr * (i as f64 + 0.5);
        for j in 0..n {
            let z = h0 + dz * (j as f64 + 0.5);
            let at = |phi: f64| inside(Point::new(rho * phi.cos(), rho * phi.sin(), z));
            let step = TAU / AROUND as f64;
            let states: Vec<bool> = (0..AROUND).map(|k| at(step * k as f64)).collect();
            if !states.iter().any(|&s| s) {
                continue;
            }
            if states.iter().all(|&s| s) {
                total += TAU * rho * dr * dz;
                continue;
            }
            // Where the circle passes in or out, narrowed.
            let edge = |k: usize| {
                let (mut lo, mut hi) = (step * k as f64, step * (k + 1) as f64);
                let from = states[k];
                for _ in 0..40 {
                    let m = 0.5 * (lo + hi);
                    if at(m) == from { lo = m } else { hi = m }
                }
                0.5 * (lo + hi)
            };
            let first_in = (0..AROUND).find(|&k| !states[k] && states[(k + 1) % AROUND]).unwrap();
            let mut runs: Vec<(f64, f64)> = Vec::new();
            let mut k = first_in;
            let mut start = edge(k);
            for _ in 0..AROUND {
                let next = (k + 1) % AROUND;
                if states[k] && !states[next] {
                    let mut end = edge(k);
                    while end < start {
                        end += TAU;
                    }
                    runs.push((start, end + angle));
                } else if !states[k] && states[next] {
                    start = edge(k);
                }
                k = next;
            }
            // Their union round the circle.
            let mut pieces: Vec<(f64, f64)> = Vec::new();
            for (a, b) in runs {
                let a = a.rem_euclid(TAU);
                let b = a + (b - a.min(b)).min(TAU);
                let b = if b - a >= TAU { a + TAU } else { b };
                pieces.push((a, b));
                pieces.push((a - TAU, b - TAU));
            }
            pieces.sort_by(|p, q| p.0.total_cmp(&q.0));
            let mut length = 0.0;
            let mut end = f64::NEG_INFINITY;
            for (a, b) in pieces {
                let (a, b) = (a.max(0.0), b.min(TAU));
                let s = a.max(end);
                if b > s {
                    length += b - s;
                }
                end = end.max(b);
            }
            total += length.min(TAU) * rho * dr * dz;
        }
    }
    total
}

/// A ball reaching across the axis it is swung about: the tube its centre's arc carries is a
/// spindle torus's, passing through itself on the axis, its inner part inside the balls at the
/// ends. The ball's points on the axis stand still, and the curve where it is grazed (its
/// great circle through the axis) passes through them.
#[test]
fn a_ball_swung_across_its_own_centre_line() {
    let mut model = Model::new();
    let ball = Sphere::new(2.0).with_frame(Frame::from_z(Point::new(1.0, 0.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    let angle = 120f64.to_radians();
    let swept = solid(&mut model, ball, &RigidMotion::Turn { axis: Axis::new(Point::ORIGIN, Direction::Z), from: 0.0, to: angle }).unwrap();
    check(&model, swept);
    let (volume, _) = measure(&model, swept);
    let inside = |p: Point| p.distance(Point::new(1.0, 0.0, 0.0)) <= 2.0;
    assert_close("volume", volume, turned_volume(&inside, angle, 3.0, (-2.0, 2.0), 300), 1e-3);
}

/// A rod spun about a line square to it through it: the line pierces its side where the curves
/// it is grazed along (its ring there and its top and bottom lines) cross, and the copies of
/// its side, and the sheets the curves sweep, all touch there; the product, running into
/// itself round the axis, is split there.
#[test]
fn a_rod_spun_about_a_line_through_it() {
    let mut model = Model::new();
    let rod = Cylinder::new(0.5, 8.0).with_frame(Frame::from_z(Point::new(-3.0, 0.0, 0.0), Direction::X)).build(&mut model).unwrap();
    let angle = 120f64.to_radians();
    let swept = solid(&mut model, rod, &RigidMotion::Turn { axis: Axis::new(Point::ORIGIN, Direction::Z), from: 0.0, to: angle }).unwrap();
    check(&model, swept);
    let inside = |p: Point| p.y * p.y + p.z * p.z <= 0.25 && (-3.0..=5.0).contains(&p.x);
    assert_close("volume", measure(&model, swept).0, turned_volume(&inside, angle, 5.1, (-0.5, 0.5), 300), 1e-3);
}

/// A cube turned whole about its long diagonal: the three edges at each corner on the axis
/// sweep one cone, the three lines along which the faces there run with the turn another, and
/// the six edges skew to the axis one hyperboloid, each sheet lying on two others or five
/// (split counted once). The solid of revolution of the cube's shadow about the diagonal: two
/// cones and between them the hyperboloid of radius² 2 + 2h² at h along the diagonal, volume
/// 8π/√3 and area 4π√(8/3) + 2π√(2/3)(√2 + asinh 1); and against the volume summed circle by
/// circle.
#[test]
#[ignore = "known gap: docs/known-gaps.md, \"A cube's edges swept onto one surface, their faces' order round an edge decided by rounding\""]
fn a_cube_turned_whole_about_its_diagonal() {
    let mut model = Model::new();
    let cube = Cuboid::new(2.0, 2.0, 2.0).with_frame(Frame::from_z(Point::new(-1.0, -1.0, -1.0), Direction::Z)).build(&mut model).unwrap();
    let diagonal = Direction::new(1.0, 1.0, 1.0);
    let whole = RigidMotion::Turn { axis: Axis::new(Point::ORIGIN, diagonal), from: 0.0, to: TAU };
    let swept = solid(&mut model, cube, &whole).unwrap();
    check(&model, swept);
    let (volume, area) = measure(&model, swept);
    assert_close("volume", volume, 8.0 * PI / 3f64.sqrt(), 1e-9);
    let third: f64 = 2.0 / 3.0;
    assert_close("area", area, 4.0 * PI * (8.0f64 / 3.0).sqrt() + 2.0 * PI * third.sqrt() * (2f64.sqrt() + 1f64.asinh()), 1e-9);
    let frame = Frame::from_z(Point::ORIGIN, diagonal);
    let (x, y, z) = (Vector::from(frame.x()), Vector::from(frame.y()), Vector::from(frame.z()));
    let inside = |p: Point| {
        let r = x * p.x + y * p.y + z * p.z;
        r.x.abs() <= 1.0 && r.y.abs() <= 1.0 && r.z.abs() <= 1.0
    };
    let half = 3f64.sqrt();
    assert_close("volume", volume, turned_volume(&inside, TAU, 1.7, (-half, half), 300), 1e-3);
}

/// An end mill turned about a line through it parallel to its axis: the line pierces its flat
/// ends, which the turn runs along.
#[test]
fn an_end_mill_turned_about_a_line_through_its_ends() {
    let mut model = Model::new();
    let mill = Cylinder::new(3.0, 6.0).with_frame(Frame::from_z(Point::new(1.5, 0.0, -2.0), Direction::Z)).build(&mut model).unwrap();
    let angle = 120f64.to_radians();
    let swept = solid(&mut model, mill, &RigidMotion::Turn { axis: Axis::new(Point::ORIGIN, Direction::Z), from: 0.0, to: angle }).unwrap();
    check(&model, swept);
    let (volume, _) = measure(&model, swept);
    // (The section: the disc and, beyond 1.5 out, the turn's reach of the circle through its
    // far point, ρ ≤ 4.5, over the angles the disc's rim reaches at each radius.)
    let inside = |p: Point| (p.x - 1.5).powi(2) + p.y * p.y <= 9.0;
    assert_close("volume", volume, 6.0 * turned_volume(&|p| inside(Point::new(p.x, p.y, 0.0)), angle, 4.5, (-0.5, 0.5), 400), 1e-3);
}

/// A coin turned about a line through its rim: the line touches the rim, which is split there.
#[test]
fn a_coin_turned_about_a_line_through_its_rim() {
    let mut model = Model::new();
    let coin = Cylinder::new(2.0, 0.5).with_frame(Frame::from_z(Point::new(2.0, 0.0, 0.0), Direction::Y)).build(&mut model).unwrap();
    let angle = 90f64.to_radians();
    let swept = solid(&mut model, coin, &RigidMotion::Turn { axis: Axis::new(Point::ORIGIN, Direction::Z), from: 0.0, to: angle }).unwrap();
    check(&model, swept);
    let (volume, _) = measure(&model, swept);
    let inside = |p: Point| (p.x - 2.0).powi(2) + p.z * p.z <= 4.0 && (0.0..=0.5).contains(&p.y);
    assert_close("volume", volume, turned_volume(&inside, angle, 4.1, (-2.0, 2.0), 300), 1e-3);
}

/// A ring lying flat turned a whole turn about a line beside it: the solid of revolution of
/// its shadow in a half plane through the axis (Pappus: `2πD(4rR + πr²)`).
#[test]
fn a_ring_turned_a_whole_turn() {
    let mut model = Model::new();
    let ring = Torus::new(3.0, 1.0).with_frame(Frame::from_z(Point::new(8.0, 0.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    for turned in [TAU, 1.5 * TAU] {
        let swept = solid(&mut model, ring, &RigidMotion::Turn { axis: Axis::new(Point::ORIGIN, Direction::Z), from: 0.3, to: 0.3 + turned }).unwrap();
        check(&model, swept);
        let (volume, area) = measure(&model, swept);
        assert_close("volume", volume, TAU * 8.0 * (12.0 + PI), 1e-8);
        assert_close("area", area, 2.0 * TAU * 8.0 * (PI + 6.0), 1e-8);
    }
}

/// A tube (a cylinder less a narrower one, by a boolean difference) slid along its own leaning
/// axis: the slide runs along both its cylinders everywhere, which divide nothing. Swept, it is
/// the tube lengthened by the slide.
#[test]
fn a_tube_slid_along_its_axis() {
    let mut model = Model::new();
    let (sin, cos) = (30f64.to_radians().sin(), 30f64.to_radians().cos());
    let axis = Direction::new(sin, 0.0, cos);
    let start = Frame::from_z(Point::new(-18.0 * sin, 0.0, 2.0 - 18.0 * cos), axis);
    let outer = Cylinder::new(2.5, 12.0).with_frame(start).build(&mut model).unwrap();
    let inner = Cylinder::new(1.5, 12.0).with_frame(start).build(&mut model).unwrap();
    let tube = crate::boolean::difference(&mut model, outer, inner).unwrap();
    let swept = solid(&mut model, tube, &RigidMotion::Slide { by: Vector::from(axis) * 24.0 }).unwrap();
    check(&model, swept);
    let (volume, area) = measure(&model, swept);
    let length = 36.0;
    assert_close("volume", volume, PI * (2.5f64.powi(2) - 1.5f64.powi(2)) * length, 1e-9);
    assert_close("area", area, 2.0 * PI * (2.5 + 1.5) * length + 2.0 * PI * (2.5f64.powi(2) - 1.5f64.powi(2)), 1e-9);
}

/// A box with every edge rounded slid aslant: everything within the radius of the inner box
/// slid, a convex zonotope grown by the radius, whose volume is Steiner's `V + rS + r²M +
/// 4πr³/3`.
#[test]
fn a_rounded_block_slid_aslant() {
    let mut model = Model::new();
    let block = Cuboid::new(10.0, 6.0, 4.0).build(&mut model).unwrap();
    let edges = super::super::shapes::distinct(&model, &block, Kind::Edge).unwrap();
    let rounded = crate::blend::fillet(&mut model, block, &edges, 1.0).unwrap();
    let by = Vector::new(8.0, 5.0, 3.0);
    let swept = solid(&mut model, rounded, &RigidMotion::Slide { by }).unwrap();
    check(&model, swept);
    let (volume, _) = measure(&model, swept);
    // The inner box (8 × 4 × 2) slid by `by` is the zonotope of the generators the box's edges
    // and `by`: its volume the sum of |det| over each three generators, its area twice the sum
    // of |cross| over each two, and M (half the sum over edges of length times exterior angle)
    // π|g| for each generator (the edges parallel to it turning once round it).
    let g = [Vector::new(8.0, 0.0, 0.0), Vector::new(0.0, 4.0, 0.0), Vector::new(0.0, 0.0, 2.0), by];
    let mut v = 0.0;
    let mut s = 0.0;
    for i in 0..4 {
        for j in i + 1..4 {
            s += 2.0 * g[i].cross(g[j]).length();
            for k in j + 1..4 {
                v += g[i].cross(g[j]).dot(g[k]).abs();
            }
        }
    }
    let m: f64 = g.iter().map(|x| PI * x.length()).sum();
    let r = 1.0;
    assert_close("volume", volume, v + r * s + r * r * m + 4.0 / 3.0 * PI * r.powi(3), 1e-6);
}

/// A square bar carried round on a planet, turning against the carrier: the lines where the
/// motion grazes its sides move over them, so it is no product; it is a prism moved in the
/// plane square to it, and its sweep the region its square sweeps, extruded. Against that
/// region's area counted over a grid (a point covered where some place, of 2048, puts it in the
/// square; the boundary's cells half either way).
#[test]
fn a_square_on_a_planet_carrier() {
    let mut model = Model::new();
    let bar = Cuboid::new(2.0, 2.0, 2.0).with_frame(Frame::from_z(Point::new(4.0, -1.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    let place = |s: f64| {
        let t = s * TAU;
        Transform::rotation(Axis::new(Point::ORIGIN, Direction::Z), t) * Transform::rotation(Axis::new(Point::new(5.0, 0.0, 0.0), Direction::Z), -3.0 * t)
    };
    let swept = solid(&mut model, bar, &RigidMotion::Carried(Carriage(std::sync::Arc::new(place)))).unwrap();
    check(&model, swept);
    let (volume, _) = measure(&model, swept);
    // (Where the place at `s` takes (x, y) back to, in the square |x − 5|, |y| ≤ 1.)
    let n = 400;
    let h = 14.0 / n as f64;
    let mut area = 0.0;
    for i in 0..n {
        for j in 0..n {
            let (x, y) = (-7.0 + h * (i as f64 + 0.5), -7.0 + h * (j as f64 + 0.5));
            let covered = (0..2048).any(|k| {
                let t = TAU * k as f64 / 2048.0;
                // Back through the carrier's turn, then the bar's own.
                let (c, s) = (t.cos(), t.sin());
                let (u, v) = (c * x + s * y - 5.0, -s * x + c * y);
                let (c3, s3) = ((3.0 * t).cos(), (3.0 * t).sin());
                let (p, q) = (c3 * u - s3 * v, s3 * u + c3 * v);
                p.abs() <= 1.0 && q.abs() <= 1.0
            });
            if covered {
                area += h * h;
            }
        }
    }
    assert_close("volume", volume, 2.0 * area, 3e-3);
}


/// The bar on the planet carried a quarter turn, given by its places, against the same motion
/// given as turns to the planar cut (`cut_by_motion`, whose velocities are exact): what the cut
/// takes from a disc.
#[test]
fn a_square_on_a_planet_carrier_as_the_planar_cut_takes_it() {
    use crate::sweep::{cut_by_motion, Blank, Motion, MotionStep, Tool};
    let quarter = TAU / 4.0;
    let mut model = Model::new();
    let bar = Cuboid::new(2.0, 2.0, 2.0).with_frame(Frame::from_z(Point::new(4.0, -1.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    let place = move |s: f64| {
        let t = s * quarter;
        Transform::rotation(Axis::new(Point::ORIGIN, Direction::Z), t) * Transform::rotation(Axis::new(Point::new(5.0, 0.0, 0.0), Direction::Z), -3.0 * t)
    };
    let swept = solid(&mut model, bar, &RigidMotion::Carried(Carriage(std::sync::Arc::new(place)))).unwrap();
    check(&model, swept);
    let tool = Tool::Prism { frame: Frame::from_z(Point::new(0.0, 0.0, -1.0), Direction::Z), outline: vec![Point2::new(4.0, -1.0), Point2::new(6.0, -1.0), Point2::new(6.0, 1.0), Point2::new(4.0, 1.0)], from: 0.0, to: 4.0 };
    let motion = Motion {
        steps: vec![
            MotionStep { axis: Axis::new(Point::new(5.0, 0.0, 0.0), Direction::Z), turn: -3.0, advance: 0.0 },
            MotionStep { axis: Axis::new(Point::ORIGIN, Direction::Z), turn: 1.0, advance: 0.0 },
        ],
        from: 0.0,
        to: quarter,
    };
    let blank = Blank::Disc { frame: Frame::from_z(Point::ORIGIN, Direction::Z), radius: 9.0, height: 2.0 };
    let left = cut_by_motion(&mut model, &blank, &tool, &motion).unwrap();
    assert_close("volume", measure(&model, swept).0, PI * 81.0 * 2.0 - measure(&model, left).0, 1e-9);
}

/// A ring turned nearly whole about a line beside it runs into itself (its end comes back
/// over its start); where that is not split apart, the sweep is refused, not returned holding
/// twice what is covered twice; where it is, against the volume summed circle by circle.
#[test]
fn a_ring_turned_nearly_whole() {
    let mut model = Model::new();
    let ring = Torus::new(3.0, 1.0).with_frame(Frame::from_z(Point::new(8.0, 0.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    let angle = TAU - 0.3;
    if let Ok(swept) = solid(&mut model, ring, &RigidMotion::Turn { axis: Axis::new(Point::ORIGIN, Direction::Z), from: 0.0, to: angle }) {
        check(&model, swept);
        let inside = |p: Point| ((p.x - 8.0).hypot(p.y) - 3.0).powi(2) + p.z * p.z <= 1.0;
        assert_close("volume", measure(&model, swept).0, turned_volume(&inside, angle, 12.0, (-1.0, 1.0), 300), 1e-3);
    }
}


// Sweeps known in closed form (see `exact`): each built face by face, checked against its
// closed form.

/// The exact sweep, its refusal shown (not left to the general sweep).
fn exact_sweep(model: &mut Model, tool: Ref, motion: &RigidMotion) -> Option<Ref> {
    let tool = exact::recognised(model, tool).expect("a tool known in closed form");
    exact::sweep(model, tool, motion).map(|swept| swept.unwrap())
}

fn face_count(model: &Model, shape: Ref) -> usize {
    super::super::shapes::distinct(model, &shape, Kind::Face).unwrap().len()
}

/// The face in the plane y = 0 bounded by an arc of radius `r` from the origin, starting along
/// +X and turning up toward +Z by `degrees`, then straight lines through `then` (each `(x,
/// z)`) and back to the origin.
fn arc_section(model: &mut Model, r: f64, degrees: f64, then: &[(f64, f64)]) -> Ref {
    use crate::geometry::curve::{Circle, Curve};
    let frame = Frame::new(Point::new(0.0, 0.0, r), Direction::new(0.0, -1.0, 0.0), Direction::new(0.0, 0.0, -1.0));
    let arc = Curve::Circle(Circle::new(frame, r));
    let mut edges = vec![crate::make::edge_from_curve_range(model, arc, 0.0, degrees.to_radians()).unwrap()];
    let a = degrees.to_radians();
    let mut at = Point::new(r * a.sin(), 0.0, r - r * a.cos());
    for &(x, z) in then.iter().chain([(0.0, 0.0)].iter()) {
        let next = Point::new(x, 0.0, z);
        edges.push(crate::make::edge_between(model, at, next).unwrap());
        at = next;
    }
    let wire = crate::make::wire(model, &edges).unwrap();
    crate::make::planar_face(model, wire).unwrap()
}

/// A ball-end mill as a CAM tool is drawn: its half section (the quarter circle of radius `r`
/// from its tip up to its equator, the side up to `length` above the tip) revolved about its
/// axis (z), its tip at `tip`.
fn ball_end_mill(model: &mut Model, r: f64, length: f64, tip: Point) -> Ref {
    let face = arc_section(model, r, 90.0, &[(r, length), (0.0, length)]);
    let mill = crate::sweep::revolve(model, face, Axis::new(Point::ORIGIN, Direction::Z), TAU).unwrap().shape;
    crate::modify::transform(model, mill, &Transform::translation(tip - Point::ORIGIN), Default::default()).unwrap()
}

/// The volume of a ball-end mill of radius `r` whose cylinder rises `h` above the ball's
/// centre, slid by `length` at the slope `beta` to the plane square to its axis: the mill and,
/// along the slide, its shadow on the plane square to it (Cavalieri): the half disc of the
/// half ball's outline, the rectangle between the cylinder's lines, and the half of the
/// top's ellipse.
fn ball_end_slid_volume(r: f64, h: f64, length: f64, beta: f64) -> f64 {
    let mill = 2.0 / 3.0 * PI * r.powi(3) + PI * r * r * h;
    mill + length * (0.5 * PI * r * r + 2.0 * r * h * beta.cos() + 0.5 * PI * r * r * beta.sin().abs())
}

/// Its area: the mill's (but where the slide sweeps across it: one half ball, the cylinder,
/// the top once) and the outline slid: the half circle, the cylinder's lines (parallelograms),
/// the top's half rim seen along the slide (half the ellipse's perimeter).
fn ball_end_slid_area(r: f64, h: f64, length: f64, beta: f64) -> f64 {
    let n = 20000;
    let half_ellipse: f64 = (0..n)
        .map(|i| {
            let phi = PI * (i as f64 + 0.5) / n as f64;
            (r * r * phi.sin().powi(2) + (r * beta.sin() * phi.cos()).powi(2)).sqrt() * PI / n as f64
        })
        .sum();
    3.0 * PI * r * r + 2.0 * PI * r * h + length * (PI * r + 2.0 * h * beta.cos() + half_ellipse)
}

/// A ball slid is built as a cylinder between two half spheres.
#[test]
fn a_ball_slid_is_built_as_a_capsule() {
    let mut model = Model::new();
    let ball = Sphere::new(1.5).with_frame(Frame::from_z(Point::new(1.0, 2.0, 3.0), Direction::Z)).build(&mut model).unwrap();
    let by = Vector::new(3.0, -2.0, 4.0);
    let swept = exact_sweep(&mut model, ball, &RigidMotion::Slide { by }).unwrap();
    assert_eq!(face_count(&model, swept), 3);
    let (volume, area) = measure(&model, swept);
    let (r, l) = (1.5f64, by.length());
    assert_close("volume", volume, 4.0 / 3.0 * PI * r.powi(3) + PI * r * r * l, 1e-10);
    assert_close("area", area, 4.0 * PI * r * r + 2.0 * PI * r * l, 1e-10);
    check(&model, swept);
}

/// A ball turned partway about a line clear of it: a piece of torus, half balls at its ends
/// (Pappus: the disc's area times its centre's path, and one ball).
#[test]
fn a_ball_turned_partway_is_a_torus_piece() {
    let mut model = Model::new();
    let (r, big) = (1.25, 4.0);
    let axis = Axis::new(Point::new(1.0, -1.0, 2.0), Direction::new(0.3, -0.2, 1.0));
    let off = Vector::from(perpendicular_to(axis.direction)) * big;
    let ball = Sphere::new(r).with_frame(Frame::from_z(axis.origin + off + Vector::from(axis.direction) * 0.7, Direction::X)).build(&mut model).unwrap();
    for (from, to) in [(0.3, 2.5), (1.0, -3.0), (-0.5, 4.9)] {
        let swept = exact_sweep(&mut model, ball, &RigidMotion::Turn { axis, from, to }).unwrap();
        assert_eq!(face_count(&model, swept), 3);
        let angle = f64::abs(to - from);
        let (volume, area) = measure(&model, swept);
        assert_close("volume", volume, PI * r * r * big * angle + 4.0 / 3.0 * PI * r.powi(3), 1e-9);
        assert_close("area", area, 2.0 * PI * r * big * angle + 4.0 * PI * r * r, 1e-9);
        check(&model, swept);
    }
    // (A whole turn or more: the whole torus.)
    let swept = exact_sweep(&mut model, ball, &RigidMotion::Turn { axis, from: 0.0, to: 7.0 }).unwrap();
    let (volume, area) = measure(&model, swept);
    assert_close("volume", volume, 2.0 * PI * PI * big * r * r, 1e-9);
    assert_close("area", area, 4.0 * PI * PI * big * r, 1e-9);
    check(&model, swept);
    // (Turned so far that the end balls meet, or about a line through the ball: left to the
    // general sweep.)
    assert!(exact_sweep(&mut model, ball, &RigidMotion::Turn { axis, from: 0.0, to: TAU - 0.4 }).is_none());
    let near = Sphere::new(r).with_frame(Frame::from_z(axis.origin + off * 0.25, Direction::Z)).build(&mut model).unwrap();
    assert!(exact_sweep(&mut model, near, &RigidMotion::Turn { axis, from: 0.0, to: 1.0 }).is_none());
    // (A ball turned about a line through its centre: itself.)
    let on = Sphere::new(r).with_frame(Frame::from_z(axis.origin, Direction::Z)).build(&mut model).unwrap();
    let swept = exact_sweep(&mut model, on, &RigidMotion::Turn { axis, from: 0.0, to: 1.0 }).unwrap();
    assert_close("volume", measure(&model, swept).0, 4.0 / 3.0 * PI * r.powi(3), 1e-10);
    check(&model, swept);
}

fn perpendicular_to(d: Direction) -> Direction {
    let v = Vector::from(d);
    Direction::from_vector(v.cross(Vector::new(1.0, 0.0, 0.0)))
}

/// A ball screwed six turns round a rod (a thread's groove): the tube about its centre's helix
/// (its volume the disc's area times the helix's length, as for any embedded tube, and one
/// ball) in quarter turns, without resolving.
#[test]
fn a_ball_screwed_six_turns_is_a_helical_tube() {
    let mut model = Model::new();
    let (r, big, lead) = (1.0, 5.0, 4.0);
    let ball = Sphere::new(r).with_frame(Frame::from_z(Point::new(big, 0.0, -2.0), Direction::Z)).build(&mut model).unwrap();
    let screw = RigidMotion::Screw { axis: Axis::new(Point::ORIGIN, Direction::Z), lead, from: 0.0, to: 6.0 * TAU };
    let swept = exact_sweep(&mut model, ball, &screw).unwrap();
    assert_eq!(face_count(&model, swept), 24 + 2);
    let (volume, area) = measure(&model, swept);
    let length = 6.0 * TAU * (big * big + (lead / TAU).powi(2)).sqrt();
    assert_close("volume", volume, PI * r * r * length + 4.0 / 3.0 * PI * r.powi(3), 1e-8);
    assert_close("area", area, 2.0 * PI * r * length + 4.0 * PI * r * r, 1e-8);
    check(&model, swept);
    // (Screwed backwards, down the other way.)
    let back = RigidMotion::Screw { axis: Axis::new(Point::new(0.0, 0.0, 1.0), Direction::new(0.0, 0.0, -1.0)), lead: 2.5, from: 1.0, to: -2.0 };
    let swept = exact_sweep(&mut model, ball, &back).unwrap();
    let length = 3.0 * (big * big + (2.5 / TAU).powi(2)).sqrt();
    assert_close("volume", measure(&model, swept).0, PI * r * r * length + 4.0 / 3.0 * PI * r.powi(3), 1e-8);
    check(&model, swept);
}

/// Helices the tube about which runs into itself are left to the general sweep: turns closer
/// than the ball's width, a curvature tighter than the ball.
#[test]
fn a_ball_screwed_into_itself_is_left_to_the_general_sweep() {
    let mut model = Model::new();
    let ball = Sphere::new(1.0).with_frame(Frame::from_z(Point::new(5.0, 0.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    let axis = Axis::new(Point::ORIGIN, Direction::Z);
    assert!(exact_sweep(&mut model, ball, &RigidMotion::Screw { axis, lead: 1.5, from: 0.0, to: 2.0 * TAU }).is_none());
    // (But for less than a turn the turns do not come round.)
    assert!(exact_sweep(&mut model, ball, &RigidMotion::Screw { axis, lead: 1.5, from: 0.0, to: 0.8 * TAU }).is_some());
    let tight = Sphere::new(2.0).with_frame(Frame::from_z(Point::new(1.5, 0.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    assert!(exact_sweep(&mut model, tight, &RigidMotion::Screw { axis, lead: 3.0, from: 0.0, to: 2.0 * TAU }).is_none());
}

/// A ball-end mill slid level, up and down aslant, and along its axis: built face by face,
/// its volume and area the closed forms (Cavalieri along the slide).
#[test]
fn a_ball_end_mill_slid() {
    let (r, length) = (3.0, 30.0);
    let h = length - r;
    for by in [Vector::new(5.0, 0.0, 0.0), Vector::new(4.0, 3.0, -1.2), Vector::new(-2.0, 1.0, 2.5), Vector::new(0.0, 0.0, -7.0), Vector::new(0.0, 0.0, 4.0), Vector::new(1e-3, 0.0, 5.0)] {
        let mut model = Model::new();
        let mill = ball_end_mill(&mut model, r, length, Point::new(10.0, 4.0, -3.0));
        let swept = exact_sweep(&mut model, mill, &RigidMotion::Slide { by }).unwrap();
        check(&model, swept);
        let (volume, area) = measure(&model, swept);
        let across = (by.x * by.x + by.y * by.y).sqrt();
        let beta = by.z.atan2(across);
        if across == 0.0 {
            let lengthened = 2.0 / 3.0 * PI * r.powi(3) + PI * r * r * (h + by.z.abs());
            assert_close("volume", volume, lengthened, 1e-9);
            continue;
        }
        assert_close("volume", volume, ball_end_slid_volume(r, h, by.length(), beta), 1e-9);
        assert_close("area", area, ball_end_slid_area(r, h, by.length(), beta), 1e-8);
    }
}

/// Tools that are not a ball or a ball-end mill (a drum; a ball on a cylinder of another
/// radius; a ball cut by a plane through it) are not taken for one.
#[test]
fn tools_not_known_in_closed_form() {
    let mut model = Model::new();
    let drum = Cylinder::new(3.0, 6.0).build(&mut model).unwrap();
    assert!(exact::recognised(&model, drum).is_none());
    let face = arc_section(&mut model, 3.0, 90.0, &[(3.5, 3.0), (3.5, 10.0), (0.0, 10.0)]);
    let stepped = crate::sweep::revolve(&mut model, face, Axis::new(Point::ORIGIN, Direction::Z), TAU).unwrap().shape;
    assert!(exact::recognised(&model, stepped).is_none());
    let face = arc_section(&mut model, 3.0, 60.0, &[(0.0, 3.0 - 3.0 * 60f64.to_radians().cos())]);
    let cap = crate::sweep::revolve(&mut model, face, Axis::new(Point::ORIGIN, Direction::Z), TAU).unwrap().shape;
    assert!(exact::recognised(&model, cap).is_none());
}

/// Consecutive moves of a ball-end mill along a sampled surface, each swept exactly, united:
/// one closed shell.
#[test]
fn consecutive_moves_of_a_ball_end_mill_united() {
    let mut model = Model::new();
    let f = |x: f64, y: f64| -5.0 + 4.0 * (PI * x / 50.0).sin() * (PI * y / 40.0).sin();
    let y = 4.0;
    let points: Vec<Point> = (0..5).map(|i| Point::new(5.0 + 5.0 * i as f64, y, f(5.0 + 5.0 * i as f64, y))).collect();
    let mut sweeps = Vec::new();
    for w in points.windows(2) {
        let mill = ball_end_mill(&mut model, 3.0, 30.0, w[0]);
        sweeps.push(exact_sweep(&mut model, mill, &RigidMotion::Slide { by: w[1] - w[0] }).unwrap());
    }
    let union = crate::boolean::union_all(&mut model, &sweeps).unwrap();
    check(&model, union);
}

/// A ball slid along a bent path, a move at a time, the moves' sweeps united: the points
/// within its radius of the path. (The reference: tools/brute.py's `line_volume` of the balls
/// at the path's corners and the tubes between them, exact along each line, 2400 × 2400
/// lines.)
#[test]
fn a_ball_slid_along_a_bent_path_united() {
    let mut model = Model::new();
    let points = [(0.0, 0.0, 0.0), (3.0, 0.5, 0.2), (5.0, 2.5, -0.4), (4.0, 5.0, 0.3), (1.0, 5.5, 1.0), (-1.0, 3.0, 0.6), (0.5, 1.2, 2.0)].map(|(x, y, z)| Point::new(x, y, z));
    let sweeps: Vec<Ref> = points
        .windows(2)
        .map(|w| {
            let ball = Sphere::new(1.0).with_frame(Frame::from_z(w[0], Direction::Z)).build(&mut model).unwrap();
            exact_sweep(&mut model, ball, &RigidMotion::Slide { by: w[1] - w[0] }).unwrap()
        })
        .collect();
    let union = crate::boolean::union_all(&mut model, &sweeps).unwrap();
    check(&model, union);
    assert_close("volume", measure(&model, union).0, BRUTE_BENT_PATH, 1e-5);
}

/// tools/brute.py: `line_volume(any, [Ball(p, 1) for p in points] + [Tube(a, b, 1) for a, b in
/// zip(points, points[1:])], box, n=(2400, 2400))` (59.58970 at 1200 × 1200).
const BRUTE_BENT_PATH: f64 = 59.589719;

/// A ball turned about an upright line while slid along x (its places given): only its
/// centre's path matters, a curve; the tube about it and two half balls, its volume the disc's
/// area times the path's length and one ball. A ball turned about its centre while slid
/// straight: a capsule; turned only: itself.
#[test]
fn a_ball_carried_along_a_curve_is_a_tube() {
    let mut model = Model::new();
    let ball = Sphere::new(1.0).with_frame(Frame::from_z(Point::new(5.0, 0.0, 0.0), Direction::Z)).build(&mut model).unwrap();
    let place = |t: f64| Transform::translation(Vector::new(25.0 * t, 0.0, 0.0)) * Transform::rotation(Axis::new(Point::ORIGIN, Direction::Z), PI * t);
    let swept = exact_sweep(&mut model, ball, &RigidMotion::Carried(Carriage(std::sync::Arc::new(place)))).unwrap();
    check(&model, swept);
    // (The path (5 cos πt + 25t, 5 sin πt, 0): its length by Gauss-Legendre in pieces.)
    let speed = |t: f64| (625.0 - 250.0 * PI * (PI * t).sin() + 25.0 * PI * PI).sqrt();
    let (g, w) = ([-0.906179845938664, -0.538469310105683, 0.0, 0.538469310105683, 0.906179845938664], [0.236926885056189, 0.478628670499366, 0.568888888888889, 0.478628670499366, 0.236926885056189]);
    let pieces = 200;
    let length: f64 = (0..pieces).map(|k| (0..5).map(|i| w[i] * speed((k as f64 + 0.5 + 0.5 * g[i]) / pieces as f64)).sum::<f64>() * 0.5 / pieces as f64).sum();
    let (volume, area) = measure(&model, swept);
    assert_close("volume", volume, PI * length + 4.0 / 3.0 * PI, 1e-7);
    assert_close("area", area, 2.0 * PI * length + 4.0 * PI, 1e-7);
    let spun = move |t: f64| Transform::translation(Vector::new(3.0 * t, -t, 2.0 * t)) * Transform::rotation(Axis::new(Point::new(5.0, 0.0, 0.0), Direction::new(1.0, 1.0, 0.0)), 4.0 * t);
    let swept = exact_sweep(&mut model, ball, &RigidMotion::Carried(Carriage(std::sync::Arc::new(spun)))).unwrap();
    assert_eq!(face_count(&model, swept), 3);
    assert_close("volume", measure(&model, swept).0, PI * 14f64.sqrt() + 4.0 / 3.0 * PI, 1e-9);
    let still = |t: f64| Transform::rotation(Axis::new(Point::new(5.0, 0.0, 0.0), Direction::Y), 3.0 * t);
    let swept = exact_sweep(&mut model, ball, &RigidMotion::Carried(Carriage(std::sync::Arc::new(still)))).unwrap();
    assert_close("volume", measure(&model, swept).0, 4.0 / 3.0 * PI, 1e-10);
}



/// docs/known-gaps.md, "A plane meeting a surface of linear extrusion nearly tangent along an
/// edge": two moves of a ball-end mill from neighbouring raster passes, the first level, the
/// second from where its top lies in the first's top plane down aslant by about 2°, its top's
/// rim slid as a `Surface::Extrusion`. Their union leaves edges open and loses about 550 of
/// its volume; with the rim slid as the B-spline surface `sweep::solid` builds, it is valid.
/// Fails (ignored) until the boolean takes it.
#[test]
#[ignore]
fn a_plane_meeting_an_extrusion_nearly_tangent_united() {
    let f = |x: f64, y: f64| -5.0 + 4.0 * (PI * x / 50.0).sin() * (PI * y / 40.0).sin();
    let up = Vector::new(0.0, 0.0, 1.0);
    let tip = |x: f64, y: f64| Point::new(x, y, f(x, y));
    let mut model = Model::new();
    // (Ball centres 3 above the tips; cylinders up to 27 above them, z = 25 at f = -5.)
    let first = exact::ball_end_slid_extruded(&mut model, tip(-5.0, 0.0) + up * 3.0, up, 3.0, 27.0, tip(0.0, 0.0) - tip(-5.0, 0.0)).unwrap();
    let second = exact::ball_end_slid_extruded(&mut model, tip(0.0, 2.0) + up * 3.0, up, 3.0, 27.0, tip(-5.0, 2.0) - tip(0.0, 2.0)).unwrap();
    let union = crate::boolean::union(&mut model, first, second).unwrap();
    check(&model, union);
    // (The same moves as sweep::solid builds them.)
    assert_close("volume", measure(&model, union).0, 2347.9481197552, 1e-9);
}

/// A torus tumbled through half a turn under two turns at once (turned by 0.375·t about the
/// vertical line through (2, 0, 0), then by −t about a skew line, t from −90° to 90°): the
/// points within its tube's radius of what its core circle sweeps, whose offsets fold into a
/// swallowtail near the end of the motion. (brep-bench's `swept/tumbling-torus-half-turn`. The
/// measures are recorded results that independent kernels agree on to 5e-9, not a derivation:
/// the sweep runs through itself, and has no closed form.)
#[test]
fn a_torus_tumbled_through_half_a_turn() {
    let mut model = Model::new();
    let tool = Torus::new(1.0, 0.16).with_frame(Frame::from_z(Point::new(3.0, 0.0, 2.0), Direction::Z)).build(&mut model).unwrap();
    let (sl, cl) = 30f64.to_radians().sin_cos();
    let (sa, ca) = 20f64.to_radians().sin_cos();
    let first = Axis::new(Point::new(2.0, 0.0, 0.0), Direction::Z);
    let second = Axis::new(Point::new(0.0, 0.7071 * cl, 0.7071 * sl), Direction::new(ca, sa * cl, sa * sl));
    let place = move |s: f64| {
        let t = (-90.0 + 180.0 * s).to_radians();
        Transform::rotation(second, -t) * Transform::rotation(first, 0.375 * t)
    };
    let swept = solid(&mut model, tool, &RigidMotion::Carried(Carriage(std::sync::Arc::new(place)))).unwrap();
    assert!(validity::check(&model, swept).is_valid());
    let (volume, area) = measure(&model, swept);
    assert_close("volume", volume, 12.2377154547, 1e-6);
    assert_close("area", area, 79.6439922584, 1e-6);
}

/// A thin torus (tube radius 0.015) tumbled under two turns at once (turned by t/4 about the
/// vertical line through (2, 0, 0), then by −t about the line through (0, 0.5, 0.5) along x, t
/// from −75° to 75°): the curves its sweep runs through itself along end where their two
/// points meet, near where the sweep meets the torus at its end, the sheets touching there;
/// the steps traced there wander back and forth about that point, which a curve fitted through
/// them overshot. (brep-bench's `swept/tumbling-torus-thin`. The measures are recorded results
/// that independent kernels agree on to 7e-9, not a derivation: the sweep runs through itself,
/// and has no closed form.)
#[test]
fn a_thin_torus_tumbled() {
    let mut model = Model::new();
    let tool = Torus::new(1.0, 0.015).with_frame(Frame::from_z(Point::new(3.0, 0.0, 2.0), Direction::Z)).build(&mut model).unwrap();
    let first = Axis::new(Point::new(2.0, 0.0, 0.0), Direction::Z);
    let second = Axis::new(Point::new(0.0, 0.5, 0.5), Direction::X);
    let place = move |s: f64| {
        let t = (-75.0 + 150.0 * s).to_radians();
        Transform::rotation(second, -t) * Transform::rotation(first, 0.25 * t)
    };
    let swept = solid(&mut model, tool, &RigidMotion::Carried(Carriage(std::sync::Arc::new(place)))).unwrap();
    check(&model, swept);
    let (volume, area) = measure(&model, swept);
    assert_close("volume", volume, 0.6963027966705, 1e-7);
    assert_close("area", area, 46.71415296985, 1e-7);
}

/// (A probe of the tumbling tori and the ring carried along a spline: KENTRON_PROBE names the
/// case.)
#[test]
#[ignore]
fn probe_tumbling_torus() {
    let which = std::env::var("KENTRON_PROBE").unwrap_or_else(|_| "nearorth".into());
    let skew = |a: f64| {
        let (sa, ca) = a.to_radians().sin_cos();
        let (s20, c20) = 20f64.to_radians().sin_cos();
        Axis::new(Point::new(0.0, 0.7071 * ca, 0.7071 * sa), Direction::new(c20, s20 * ca, s20 * sa))
    };
    let first = Axis::new(Point::new(2.0, 0.0, 0.0), Direction::Z);
    let d89 = Direction::new(89f64.to_radians().cos(), 89f64.to_radians().sin() * 1f64.to_radians().cos(), 89f64.to_radians().sin() * 1f64.to_radians().sin());
    let x = Axis::new(Point::new(0.0, 0.5, 0.5), Direction::X);
    let (centre, r, fr, second, sr, from, to) = match which.as_str() {
        "nearorth" => (Point::new(2.02, 0.0, 1.0), 0.08, 1.01, Axis::new(Point::ORIGIN, d89), -1.0, -180.0, 180.0),
        "nearorththick" => (Point::new(2.02, 0.0, 1.0), 0.16, 1.01, Axis::new(Point::ORIGIN, d89), -1.0, -180.0, 180.0),
        "half" => (Point::new(3.0, 0.0, 2.0), 0.16, 0.375, skew(30.0), -1.0, -90.0, 90.0),
        "full" => (Point::new(3.0, 0.0, 2.0), 0.16, 0.375, skew(30.0), -1.0, -180.0, 180.0),
        "tumbling" => (Point::new(3.0, 0.0, 2.0), 0.5, 0.25, x, -1.0, -75.0, 75.0),
        "thin" => (Point::new(3.0, 0.0, 2.0), 0.015, 0.25, x, -1.0, -75.0, 75.0),
        "crossfwd" => (Point::new(3.0, 0.0, 2.0), 0.22, 0.7, skew(45.0), -1.0, -100.0, 100.0),
        "crossrev" => (Point::new(3.0, 0.0, 2.0), 0.22, 0.7, skew(45.0), 1.0, -100.0, 100.0),
        "ring" => (Point::ORIGIN, 0.5, 0.0, x, 0.0, 0.0, 0.0),
        other => panic!("{other}"),
    };
    let scale: f64 = std::env::var("KENTRON_PROBE_SPAN").ok().and_then(|s| s.parse().ok()).unwrap_or(1.0);
    let (from, to) = (from * scale, to * scale);
    let mut model = Model::new();
    let ring = which == "ring";
    let tool = if ring {
        Torus::new(1.5, 0.5).with_frame(Frame::from_z(Point::new(0.0, 0.0, 0.5), Direction::Y)).build(&mut model).unwrap()
    } else {
        Torus::new(1.0, r).with_frame(Frame::from_z(centre, Direction::Z)).build(&mut model).unwrap()
    };
    let place = move |s: f64| {
        if ring {
            // (The frame riding the level cubic Bezier curve through (0, 0), (10, 0), (20, 20), (30, 20).)
            let p = [(0.0, 0.0), (10.0, 0.0), (20.0, 20.0), (30.0, 20.0)];
            let (t, u) = (s, 1.0 - s);
            let at = |k: usize| u * u * u * [p[0].0, p[0].1][k] + 3.0 * u * u * t * [p[1].0, p[1].1][k] + 3.0 * u * t * t * [p[2].0, p[2].1][k] + t * t * t * [p[3].0, p[3].1][k];
            let along = |k: usize| 3.0 * (u * u * ([p[1].0, p[1].1][k] - [p[0].0, p[0].1][k]) + 2.0 * u * t * ([p[2].0, p[2].1][k] - [p[1].0, p[1].1][k]) + t * t * ([p[3].0, p[3].1][k] - [p[2].0, p[2].1][k]));
            let (dx, dy) = (along(0), along(1));
            let l = dx.hypot(dy);
            return Transform::from_rows([[dx / l, -dy / l, 0.0, at(0)], [dy / l, dx / l, 0.0, at(1)], [0.0, 0.0, 1.0, 0.0]]).unwrap();
        }
        let t = (from + (to - from) * s).to_radians();
        Transform::rotation(second, sr * t) * Transform::rotation(first, fr * t)
    };
    let started = std::time::Instant::now();
    let swept = solid(&mut model, tool, &RigidMotion::Carried(Carriage(std::sync::Arc::new(place))));
    eprintln!("{which}: {:.2} s", started.elapsed().as_secs_f64());
    let swept = swept.unwrap();
    let (volume, area) = measure(&model, swept);
    eprintln!("volume {volume:.10} area {area:.10} faces {}", super::super::shapes::distinct(&model, &swept, Kind::Face).unwrap().len());
    let report = validity::check(&model, swept);
    eprintln!("valid {}", report.is_valid());
    for p in report.errors().take(10) {
        eprintln!("  {p:?}");
    }
}

/// A torus tumbled under two turns at once whose core circle's sweep has a cross cap (the
/// core's velocity, seen from the torus, runs along the circle at one point of the motion):
/// found from the motion before any grid is fitted, and refused; the half turn, whose sweep
/// is regular, is not. (brep-bench's `swept/tumbling-torus-crossed-reverse`.)
#[test]
fn a_tumble_whose_core_sweep_has_a_cross_cap_is_found() {
    let first = Axis::new(Point::new(2.0, 0.0, 0.0), Direction::Z);
    let skew = |a: f64| {
        let (sa, ca) = f64::to_radians(a).sin_cos();
        let (s20, c20) = 20f64.to_radians().sin_cos();
        Axis::new(Point::new(0.0, 0.7071 * ca, 0.7071 * sa), Direction::new(c20, s20 * ca, s20 * sa))
    };
    let ring_of = |r: f64| {
        let mut model = Model::new();
        let tool = Torus::new(1.0, r).with_frame(Frame::from_z(Point::new(3.0, 0.0, 2.0), Direction::Z)).build(&mut model).unwrap();
        let solid = super::super::shapes::distinct(&model, &tool, Kind::Solid).unwrap()[0];
        canal::recognised(&model, solid).unwrap()
    };
    let (forward, half_turn) = (skew(45.0), skew(30.0));
    let crossed = move |s: f64| {
        let t = (-100.0 + 200.0 * s).to_radians();
        Transform::rotation(forward, t) * Transform::rotation(first, 0.7 * t)
    };
    assert!(canal::has_cross_cap(&ring_of(0.22), &crossed));
    let half = move |s: f64| {
        let t = (-90.0 + 180.0 * s).to_radians();
        Transform::rotation(half_turn, -t) * Transform::rotation(first, 0.375 * t)
    };
    assert!(!canal::has_cross_cap(&ring_of(0.16), &half));
}

/// A coil spring (a ball screwed one turn) pushed aslant through a plate: cutting the plate by
/// the motion (`cut`, only the sweep's faces reaching the plate split against one another)
/// gives what sweeping the spring whole and then cutting gives.
#[test]
fn a_spring_pushed_through_a_plate_cuts_as_its_sweep_does() {
    let build = |model: &mut Model| {
        let plate = Cuboid::from_corners(Point::new(-6.0, -6.0, 0.0), Point::new(6.0, 6.0, 2.0)).build(model).unwrap();
        let ball = Sphere::new(0.4).with_frame(Frame::from_z(Point::new(2.0, 0.0, -5.0), Direction::Z)).build(model).unwrap();
        let spring = solid(model, ball, &RigidMotion::Screw { axis: crate::math::Axis::Z, lead: 1.5, from: 0.0, to: TAU }).unwrap();
        (plate, spring)
    };
    let slide = RigidMotion::Slide { by: Vector::new(1.0, 0.5, 9.0) };
    let mut model = Model::new();
    let (plate, spring) = build(&mut model);
    let started = std::time::Instant::now();
    let cut_by_motion = cut(&mut model, plate, spring, &slide).unwrap();
    let cut_time = started.elapsed();
    check(&model, cut_by_motion);
    let (volume, area) = measure(&model, cut_by_motion);
    let mut again = Model::new();
    let (plate, spring) = build(&mut again);
    let started = std::time::Instant::now();
    let swept = solid(&mut again, spring, &slide).unwrap();
    let whole = crate::boolean::difference(&mut again, plate, swept).unwrap();
    eprintln!("cut {cut_time:?}, swept and cut {:?}", started.elapsed());
    let (v, a) = measure(&again, whole);
    assert_close("volume", volume, v, 1e-8);
    assert_close("area", area, a, 1e-8);
    assert!(volume < 12.0 * 12.0 * 2.0 - 1.0, "{volume}: the spring cut nothing");
}

/// A ring pushed into a block at so steep a lean that its inner outline folds: the sweep's
/// product leaves out the sheets past the folds, bounding no cell of the swept set as it is,
/// so `cut` resolves the sweep and cuts by it, and gives what that gives (not the block whole).
#[test]
fn a_ring_pushed_in_past_its_fold_cuts_as_its_sweep_does() {
    let build = |model: &mut Model| {
        let block = Cuboid::from_corners(Point::new(-8.0, -8.0, -8.0), Point::new(8.0, 8.0, 0.0)).build(model).unwrap();
        let lean = 65f64.to_radians();
        let ring = Torus::new(3.0, 1.0).with_frame(Frame::from_z(Point::new(0.0, 0.0, 4.0), Direction::new(lean.sin(), 0.0, lean.cos()))).build(model).unwrap();
        (block, ring)
    };
    let slide = RigidMotion::Slide { by: Vector::new(0.0, 0.0, -8.0) };
    let mut model = Model::new();
    let (block, ring) = build(&mut model);
    let by_cut = cut(&mut model, block, ring, &slide).unwrap();
    check(&model, by_cut);
    let (volume, area) = measure(&model, by_cut);
    let mut again = Model::new();
    let (block, ring) = build(&mut again);
    let swept = solid(&mut again, ring, &slide).unwrap();
    let whole = crate::boolean::difference(&mut again, block, swept).unwrap();
    let (v, a) = measure(&again, whole);
    assert_close("volume", volume, v, 1e-9);
    assert_close("area", area, a, 1e-9);
    assert!(volume < 2047.0, "{volume}: the ring cut nothing");
}
