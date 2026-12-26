//! Tests of the three builders. The orientation tests do not trust the builders' own idea
//! of inside: every solid is compared with an independent "is this point inside?"
//! predicate written from the shape's definition.

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, PI, TAU};

use crate::geometry::surface::{Cone, Cylinder, Sphere, Surface, Torus};
use crate::math::{Direction, Frame, Point, Vector};
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::geometry::curve2::Curve2;
use super::faces::NaturalNormal;
use crate::topo::{EdgeId, FaceId, Model, Ref, SolidId, VertexId};

use super::Revolved;
use super::hexa::build as hexahedron;
use crate::math::default_x_axis;
use crate::tolerance::{LINEAR, PARAMETRIC};
use crate::Error;

// ---------------------------------------------------------------------------------------
// Generic verification
// ---------------------------------------------------------------------------------------

#[derive(Debug, PartialEq, Eq)]
struct Counts {
    faces: usize,
    edges: usize,
    vertices: usize,
}

fn counts(m: &Model, r: &Ref) -> Counts {
    Counts {
        faces: m.below::<FaceId>(r.id).unwrap().len(),
        edges: m.below::<EdgeId>(r.id).unwrap().len(),
        vertices: m.below::<VertexId>(r.id).unwrap().len(),
    }
}

/// Checks every requirement that can be checked on any result, and returns the counts.
/// `inside` says whether a point is strictly inside the expected solid; `scale` is its
/// size.
fn verify(m: &Model, r: &Ref, inside: &dyn Fn(Point) -> bool, scale: f64) -> Counts {
    let defects = m.check_below(r.id).unwrap();
    assert!(defects.is_empty(), "defects: {defects:?}");
    assert!(!r.reversed && r.placement.is_none());
    let sid: SolidId = r.id.typed().expect("result is a solid");
    let solid = m.solid(sid).unwrap();
    assert_eq!(solid.shells().len(), 1, "one shell");
    assert!(solid.embedded().is_empty());
    let shell = m.shell(solid.shells()[0].id).unwrap();

    // edge → list of (face, reversed)
    let mut uses_of: BTreeMap<EdgeId, Vec<(FaceId, bool)>> = BTreeMap::new();
    let tol = 1e-9 * scale.max(1.0);
    for child in shell.faces() {
        assert!(!child.reversed && child.placement.is_none());
        let f = m.face(child.id).unwrap();
        assert_eq!(f.tolerance(), LINEAR);
        assert_eq!(f.loops().len(), 1, "one loop per face");
        let surf = f.surface();
        let sign = if f.flipped() { -1.0 } else { 1.0 };
        for &l in f.loops() {
            for &u in m.loop_(l).unwrap().uses() {
                let eu = m.edge_use(u).unwrap();
                let e = m.edge(eu.edge()).unwrap();
                assert_eq!(e.tolerance(), LINEAR);
                let c2 = eu.curve2().expect("every use has a 2D curve");
                let (a, b) = m.edge_use_curve2_range(u).unwrap();
                assert_eq!((a, b), e.range());
                let ps = m.vertex(e.start()).unwrap().point();
                let pe = m.vertex(e.end()).unwrap().point();
                assert_eq!(m.vertex(e.start()).unwrap().tolerance(), LINEAR);
                match e.curve() {
                    Some(c) => {
                        assert!(c.point(a).distance(ps) < tol, "edge start off its vertex");
                        assert!(c.point(b).distance(pe) < tol, "edge end off its vertex");
                    }
                    None => assert_eq!(e.start(), e.end()),
                }
                // 2D curve against 3D curve at several parameters.
                for i in 0..=10 {
                    let t = a + (b - a) * i as f64 / 10.0;
                    let q = c2.point(t);
                    let on_surface = surf.point(q.x, q.y);
                    let want = match e.curve() {
                        Some(c) => c.point(t),
                        None => ps,
                    };
                    assert!(
                        on_surface.distance(want) < tol,
                        "2D curve off the 3D curve: {on_surface:?} vs {want:?} at t = {t}"
                    );
                }
                uses_of.entry(eu.edge()).or_default().push((child.id, eu.reversed()));

                // Outward: from the middle of the use, step into the face (to the left of
                // travel in (u, v) when not flipped), then a little along ± the outward
                // normal: inside below, outside above.
                if e.curve().is_some() {
                    let tm = (a + b) / 2.0;
                    let q = c2.point(tm);
                    let dt = 1e-6 * (b - a);
                    let q2 = c2.point(tm + dt);
                    let (mut tx, mut ty) = (q2.x - q.x, q2.y - q.y);
                    let len = tx.hypot(ty);
                    tx /= len;
                    ty /= len;
                    if eu.reversed() {
                        tx = -tx;
                        ty = -ty;
                    }
                    // The step into the face is large compared with ε, so that thin
                    // slivers next to a tangential corner (example 1 of REQUIREMENTS-2)
                    // are still thicker than ε where they are tested.
                    let d = 0.02;
                    let (qu, qv) = (q.x - sign * ty * d, q.y + sign * tx * d);
                    let p = surf.point(qu, qv);
                    let n = Vector::from(surf.normal(qu, qv).expect("normal")) * sign;
                    let eps = 1e-7 * scale;
                    assert!(inside(p - n * eps), "inner side of face not inside: {p:?}, {surf:?}");
                    assert!(!inside(p + n * eps), "outer side of face inside: {p:?}, {surf:?}");
                }
            }
        }
    }
    // Sharing: an edge with a curve is used twice, once each way (by two faces, or by one
    // face for a seam); a degenerate edge once.
    for (e, us) in &uses_of {
        if m.edge(*e).unwrap().is_degenerate() {
            assert_eq!(us.len(), 1);
        } else {
            assert_eq!(us.len(), 2, "edge used {} times", us.len());
            assert_ne!(us[0].1, us[1].1, "edge used twice the same way");
        }
    }
    // Distinct vertices are at least LINEAR apart.
    let vs: Vec<VertexId> = m.below(r.id).unwrap();
    for i in 0..vs.len() {
        for j in i + 1..vs.len() {
            let (p, q) = (m.vertex(vs[i]).unwrap().point(), m.vertex(vs[j]).unwrap().point());
            assert!(p.distance(q) >= LINEAR);
        }
    }
    counts(m, r)
}

/// A description of the result from which two builds can be compared (ids differ
/// between models, geometry and order must not).
fn signature(m: &Model, r: &Ref) -> String {
    let mut s = String::new();
    for f in m.below::<FaceId>(r.id).unwrap() {
        let face = m.face(f).unwrap();
        s += &format!("F {:?} {}\n", face.surface(), face.flipped());
        for &l in face.loops() {
            for &u in m.loop_(l).unwrap().uses() {
                let eu = m.edge_use(u).unwrap();
                let e = m.edge(eu.edge()).unwrap();
                s += &format!(
                    "  U {} {:?} {:?} {:?} {:?} {:?}\n",
                    eu.reversed(),
                    eu.curve2(),
                    e.curve(),
                    e.range(),
                    m.vertex(e.start()).unwrap().point(),
                    m.vertex(e.end()).unwrap().point()
                );
            }
        }
    }
    s
}

/// Derivative of a 2D curve with respect to its parameter.
fn curve2_derivative(c: &Curve2, t: f64) -> (f64, f64) {
    let (_, d) = c.d1(t);
    (d.x, d.y)
}

/// Composite Simpson rule with `n` (even) intervals; a signed integral if b < a.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// Volume of a solid by the divergence theorem: the sum over its faces of the outward
/// flux of p/3. Each face's flux ∫∫ g du dv, g = p·(∂p/∂u × ∂p/∂v)/3, is turned into a
/// line integral round its loops by Green's theorem: −∮ G du with G(u, v) = ∫₀ᵛ g(u, s) ds,
/// following each use's direction of travel (the pole's degenerate uses included). That
/// gives the outward flux when the loop runs counter-clockwise in (u, v) on a face that
/// is not flipped, and clockwise on a flipped one; the parameter-space area ∮ −v du is used
/// to assert exactly that, so the result depends on the faces' `flipped` flags and loop
/// directions together, and is the volume only if both are right.
fn volume_by_divergence(m: &Model, r: &Ref) -> f64 {
    const N: usize = 160;
    let mut total = 0.0;
    for f in m.below::<FaceId>(r.id).unwrap() {
        let face = m.face(f).unwrap();
        let surf = face.surface();
        let g = |u: f64, v: f64| {
            let h = 1e-5;
            let su = (surf.point(u + h, v) - surf.point(u - h, v)) * (0.5 / h);
            let sv = (surf.point(u, v + h) - surf.point(u, v - h)) * (0.5 / h);
            (surf.point(u, v) - Point::ORIGIN).dot(su.cross(sv)) / 3.0
        };
        let big_g = |u: f64, v: f64| simpson(|s| g(u, s), 0.0, v, N);
        let (mut flux, mut area) = (0.0, 0.0);
        for &l in face.loops() {
            for &u in m.loop_(l).unwrap().uses() {
                let eu = m.edge_use(u).unwrap();
                let c2 = eu.curve2().unwrap();
                let (a, b) = m.edge_use_curve2_range(u).unwrap();
                let dir = if eu.reversed() { -1.0 } else { 1.0 };
                flux += dir
                    * simpson(
                        |t| {
                            let q = c2.point(t);
                            -big_g(q.x, q.y) * curve2_derivative(c2, t).0
                        },
                        a,
                        b,
                        N,
                    );
                area += dir * simpson(|t| -c2.point(t).y * curve2_derivative(c2, t).0, a, b, N);
            }
        }
        let s = if face.flipped() { -1.0 } else { 1.0 };
        assert!(area * s > 0.0, "loop direction disagrees with the flipped flag of {:?}", face.surface());
        total += flux;
    }
    total
}

fn assert_volume(m: &Model, r: &Ref, want: f64) {
    let got = volume_by_divergence(m, r);
    assert!((got - want).abs() <= 1e-6 * want.abs(), "volume {got}, expected {want}");
}

fn tilted_frame() -> Frame {
    Frame::new(Point::new(1.0, -2.0, 3.0), Direction::new(1.0, 2.0, 2.0), Direction::new(2.0, -1.0, 0.5))
}

/// Coordinates of `p` in `f`.
fn local(f: &Frame, p: Point) -> (f64, f64, f64) {
    let d = p - f.origin();
    (d.dot(f.x().into()), d.dot(f.y().into()), d.dot(f.z().into()))
}

// ---------------------------------------------------------------------------------------
// Task 1: default_x_axis
// ---------------------------------------------------------------------------------------

fn sample_directions() -> Vec<Direction> {
    let mut v = vec![
        Direction::X,
        Direction::Y,
        Direction::Z,
        Direction::NEG_X,
        Direction::NEG_Y,
        Direction::NEG_Z,
        Direction::new(1e-300, 1.0, 0.0),
        Direction::new(0.0, -1.0, 1e-310),
        Direction::new(1e-17, 1.0, -1e-17),
        Direction::new(1.0, 1.0, 1.0),
        Direction::new(-3.0, 1e-9, 2.0),
    ];
    for i in 0..=40 {
        for j in 0..80 {
            let th = PI * i as f64 / 40.0;
            let ph = TAU * j as f64 / 80.0 + 0.0123;
            v.push(Direction::new(th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()));
        }
    }
    v
}

#[test]
fn x_axis_is_unit_and_perpendicular() {
    for z in sample_directions() {
        let x = default_x_axis(z);
        let len = Vector::from(x).length();
        assert!((len - 1.0).abs() <= 1e-15, "length {len} for {z:?}");
        assert!(x.dot(z).abs() <= 1e-15, "dot {} for {z:?}", x.dot(z));
        // usable as a frame's X axis
        let _ = Frame::new(Point::ORIGIN, z, x);
    }
}

#[test]
fn x_axis_of_world_z_is_world_x() {
    assert_eq!(default_x_axis(Direction::Z), Direction::X);
}

#[test]
fn x_axis_of_world_axes_is_a_world_axis() {
    let axes =
        [Direction::X, Direction::Y, Direction::Z, Direction::NEG_X, Direction::NEG_Y, Direction::NEG_Z];
    let expected =
        [Direction::Z, Direction::Z, Direction::X, Direction::NEG_Z, Direction::NEG_Z, Direction::NEG_X];
    for (z, want) in axes.iter().zip(expected) {
        assert_eq!(default_x_axis(*z), want, "{z:?}");
    }
}

/// The rule's cases away from the world axes, as pykentron's `_cleanroom.default_x` (written
/// apart from this one, from the same statement) gives them.
#[test]
fn x_axis_follows_cadquerys_rule() {
    let cases: [([f64; 3], [f64; 3]); 6] = [
        ([3.0, 1.0, 2.0], [-0.554700196225, 0.0, 0.832050294338]),
        ([1.0, 3.0, 2.0], [0.0, -0.554700196225, 0.832050294338]),
        ([1.0, 2.0, 3.0], [0.0, 0.832050294338, -0.554700196225]),
        ([-2.0, 0.5, 1.0], [-0.4472135955, 0.0, -0.894427191]),
        ([0.5, -2.0, 1.0], [0.0, -0.4472135955, -0.894427191]),
        ([1.0, 1.0, -2.0], [-0.894427191, 0.0, -0.4472135955]),
    ];
    for (z, want) in cases {
        let x = default_x_axis(Direction::new(z[0], z[1], z[2]));
        let got = [x.x(), x.y(), x.z()];
        for k in 0..3 {
            assert!((got[k] - want[k]).abs() < 1e-11, "{z:?}: {got:?} against {want:?}");
        }
    }
}

#[test]
fn x_axis_is_deterministic() {
    for z in sample_directions() {
        assert_eq!(default_x_axis(z), default_x_axis(z));
    }
}

// ---------------------------------------------------------------------------------------
// Task 2: hexahedron
// ---------------------------------------------------------------------------------------

fn box_corners(f: &Frame, d: (f64, f64, f64)) -> [Point; 8] {
    std::array::from_fn(|n| {
        let b = |k: usize| ((n >> k) & 1) as f64;
        f.at(b(0) * d.0, b(1) * d.1, b(2) * d.2)
    })
}

fn box_inside(f: Frame, d: (f64, f64, f64)) -> impl Fn(Point) -> bool {
    move |p| {
        let (a, b, c) = local(&f, p);
        0.0 < a && a < d.0 && 0.0 < b && b < d.1 && 0.0 < c && c < d.2
    }
}

/// Corners of a wedge: base [0, dx] × [0, dz] at y = 0, top [xmin, xmax] × [zmin, zmax] at
/// y = dy.
fn wedge_corners(f: &Frame, d: (f64, f64, f64), top: (f64, f64, f64, f64)) -> [Point; 8] {
    let (xmin, zmin, xmax, zmax) = top;
    std::array::from_fn(|n| {
        let (i, j, k) = (n & 1, (n >> 1) & 1, (n >> 2) & 1);
        if j == 0 {
            f.at(i as f64 * d.0, 0.0, k as f64 * d.2)
        } else {
            f.at(if i == 1 { xmax } else { xmin }, d.1, if k == 1 { zmax } else { zmin })
        }
    })
}

fn wedge_inside(f: Frame, d: (f64, f64, f64), top: (f64, f64, f64, f64)) -> impl Fn(Point) -> bool {
    let (xmin, zmin, xmax, zmax) = top;
    move |p| {
        let (a, b, c) = local(&f, p);
        if !(0.0 < b && b < d.1) {
            return false;
        }
        let s = b / d.1;
        let (xl, xh) = (xmin * s, d.0 + (xmax - d.0) * s);
        let (zl, zh) = (zmin * s, d.2 + (zmax - d.2) * s);
        xl < a && a < xh && zl < c && c < zh
    }
}

#[test]
fn box_in_world_frame() {
    let mut m = Model::new();
    let f = Frame::WORLD;
    let d = (2.0, 3.0, 4.0);
    let r = hexahedron(&mut m, &f, box_corners(&f, d)).unwrap();
    let c = verify(&m, &r, &box_inside(f, d), 4.0);
    assert_eq!(c, Counts { faces: 6, edges: 12, vertices: 8 });
}

#[test]
fn box_face_order_is_base_top_then_sides_around_z() {
    let mut m = Model::new();
    let f = Frame::WORLD;
    let r = hexahedron(&mut m, &f, box_corners(&f, (1.0, 1.0, 1.0))).unwrap();
    let want = [Direction::NEG_Z, Direction::Z, Direction::X, Direction::Y, Direction::NEG_X, Direction::NEG_Y];
    // Each loop starts at its face's lowest-numbered corner.
    let first_corner = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(0.0, 0.0, 1.0),
        Point::new(1.0, 0.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
        Point::new(0.0, 0.0, 0.0),
        Point::new(0.0, 0.0, 0.0),
    ];
    let faces: Vec<FaceId> = m.below(r.id).unwrap();
    assert_eq!(faces.len(), 6);
    for (k, f) in faces.iter().enumerate() {
        let face = m.face(*f).unwrap();
        assert!(!face.flipped());
        let n = face.surface().normal(0.0, 0.0).unwrap();
        assert!(n.dot(want[k]) > 1.0 - 1e-12, "face {k}: {n:?} vs {:?}", want[k]);
        let first = m.loop_(face.loops()[0]).unwrap().uses()[0];
        let (v, _) = m.edge_use_ends(first).unwrap();
        assert_eq!(m.vertex(v).unwrap().point(), first_corner[k], "face {k}");
    }
}

#[test]
fn box_in_tilted_frame() {
    let mut m = Model::new();
    let f = tilted_frame();
    let d = (1.5, 0.5, 2.5);
    let r = hexahedron(&mut m, &f, box_corners(&f, d)).unwrap();
    let c = verify(&m, &r, &box_inside(f, d), 3.0);
    assert_eq!(c, Counts { faces: 6, edges: 12, vertices: 8 });
}

#[test]
fn mirrored_corners_still_face_outward() {
    // Corners laid out left-handed (X runs the other way): outward must come from the
    // corners, not from the frame.
    let mut m = Model::new();
    let f = tilted_frame();
    let d = (1.0, 2.0, 3.0);
    let corners: [Point; 8] = std::array::from_fn(|n| {
        let b = |k: usize| ((n >> k) & 1) as f64;
        f.at(-b(0) * d.0, b(1) * d.1, b(2) * d.2)
    });
    let inside = move |p: Point| {
        let (a, b, c) = local(&f, p);
        -d.0 < a && a < 0.0 && 0.0 < b && b < d.1 && 0.0 < c && c < d.2
    };
    let r = hexahedron(&mut m, &f, corners).unwrap();
    let c = verify(&m, &r, &inside, 3.0);
    assert_eq!(c, Counts { faces: 6, edges: 12, vertices: 8 });
}

#[test]
fn wedge_with_top_rectangle() {
    let mut m = Model::new();
    let f = tilted_frame();
    let (d, top) = ((4.0, 2.0, 3.0), (1.0, 0.5, 3.0, 2.0));
    let r = hexahedron(&mut m, &f, wedge_corners(&f, d, top)).unwrap();
    let c = verify(&m, &r, &wedge_inside(f, d, top), 4.0);
    assert_eq!(c, Counts { faces: 6, edges: 12, vertices: 8 });
}

#[test]
fn wedge_with_zero_width_in_x() {
    let mut m = Model::new();
    let f = Frame::WORLD;
    let (d, top) = ((4.0, 2.0, 3.0), (1.0, 0.5, 1.0, 2.5));
    let r = hexahedron(&mut m, &f, wedge_corners(&f, d, top)).unwrap();
    let c = verify(&m, &r, &wedge_inside(f, d, top), 4.0);
    assert_eq!(c, Counts { faces: 5, edges: 9, vertices: 6 });
}

#[test]
fn wedge_with_zero_width_in_z() {
    let mut m = Model::new();
    let f = tilted_frame();
    let (d, top) = ((4.0, 2.0, 3.0), (0.0, 3.0, 4.0, 3.0));
    let r = hexahedron(&mut m, &f, wedge_corners(&f, d, top)).unwrap();
    let c = verify(&m, &r, &wedge_inside(f, d, top), 4.0);
    assert_eq!(c, Counts { faces: 5, edges: 9, vertices: 6 });
}

#[test]
fn wedge_collapsed_to_a_point_is_a_pyramid() {
    let mut m = Model::new();
    let f = Frame::WORLD;
    let (d, top) = ((2.0, 3.0, 2.0), (1.0, 1.0, 1.0, 1.0));
    let r = hexahedron(&mut m, &f, wedge_corners(&f, d, top)).unwrap();
    let c = verify(&m, &r, &wedge_inside(f, d, top), 3.0);
    assert_eq!(c, Counts { faces: 5, edges: 8, vertices: 5 });
}

#[test]
fn corners_closer_than_linear_are_one_vertex() {
    let mut m = Model::new();
    let f = Frame::WORLD;
    let (d, top) = ((4.0, 2.0, 3.0), (1.0, 0.5, 1.0, 2.5));
    let mut corners = wedge_corners(&f, d, top);
    // corners 2 and 3 coincide; move 3 by less than LINEAR
    corners[3] = corners[3] + Vector::new(0.3 * LINEAR, -0.2 * LINEAR, 0.4 * LINEAR);
    let r = hexahedron(&mut m, &f, corners).unwrap();
    let c = verify(&m, &r, &wedge_inside(f, d, top), 4.0);
    assert_eq!(c, Counts { faces: 5, edges: 9, vertices: 6 });
    // ... but corners just farther apart than LINEAR stay apart (a very thin box).
    let mut m2 = Model::new();
    let r2 = hexahedron(&mut m2, &f, box_corners(&f, (1.5 * LINEAR, 1.0, 1.0))).unwrap();
    assert!(m2.check_below(r2.id).unwrap().is_empty());
    assert_eq!(counts(&m2, &r2), Counts { faces: 6, edges: 12, vertices: 8 });
}

#[test]
fn flat_corners_are_refused() {
    let mut m = Model::new();
    let f = Frame::WORLD;
    let e = hexahedron(&mut m, &f, box_corners(&f, (1.0, 1.0, 0.0)));
    assert!(matches!(e, Err(Error::InvalidInput(_))), "{e:?}");
    let e = hexahedron(&mut m, &f, box_corners(&f, (0.0, 0.0, 0.0)));
    assert!(matches!(e, Err(Error::InvalidInput(_))), "{e:?}");
    let mut c = box_corners(&f, (1.0, 1.0, 1.0));
    c[5] = Point::new(f64::NAN, 0.0, 0.0);
    assert!(matches!(hexahedron(&mut m, &f, c), Err(Error::InvalidInput(_))));
}

#[test]
fn hexahedron_is_deterministic() {
    let f = tilted_frame();
    let (d, top) = ((4.0, 2.0, 3.0), (1.0, 0.5, 1.0, 2.5));
    let mut m1 = Model::new();
    let mut m2 = Model::new();
    let r1 = hexahedron(&mut m1, &f, wedge_corners(&f, d, top)).unwrap();
    let r2 = hexahedron(&mut m2, &f, wedge_corners(&f, d, top)).unwrap();
    assert_eq!(signature(&m1, &r1), signature(&m2, &r2));
}

// ---------------------------------------------------------------------------------------
// Task 3: revolved solids
// ---------------------------------------------------------------------------------------

/// Distance from the axis, angle in [0, 2π) and height of `p` in `f`.
fn cylindrical(f: &Frame, p: Point) -> (f64, f64, f64) {
    let (x, y, z) = local(f, p);
    let mut phi = y.atan2(x);
    if phi < 0.0 {
        phi += TAU;
    }
    (x.hypot(y), phi, z)
}

fn in_angle(phi: f64, angle: f64) -> bool {
    angle >= TAU - PARAMETRIC || (phi > 0.0 && phi < angle)
}

fn cylinder(f: Frame, r: f64, h: f64, angle: f64) -> (Revolved, impl Fn(Point) -> bool) {
    let rev = Revolved {
        frame: f,
        surface: Surface::Cylinder(Cylinder::new(f, r)),
        v_range: (0.0, h),
        ends: [(r, 0.0), (r, h)],
        angle,
    };
    let inside = move |p: Point| {
        let (rho, phi, z) = cylindrical(&f, p);
        rho < r && 0.0 < z && z < h && in_angle(phi, angle)
    };
    (rev, inside)
}

fn cone(f: Frame, r1: f64, r2: f64, h: f64, angle: f64) -> (Revolved, impl Fn(Point) -> bool) {
    let semi = (r2 - r1).atan2(h);
    let slant = h.hypot(r2 - r1);
    let rev = Revolved {
        frame: f,
        surface: Surface::Cone(Cone::new(f, semi, r1)),
        v_range: (0.0, slant),
        ends: [(r1, 0.0), (r2, h)],
        angle,
    };
    let inside = move |p: Point| {
        let (rho, phi, z) = cylindrical(&f, p);
        0.0 < z && z < h && rho < r1 + (r2 - r1) * z / h && in_angle(phi, angle)
    };
    (rev, inside)
}

fn sphere(f: Frame, r: f64, lat: (f64, f64), angle: f64) -> (Revolved, impl Fn(Point) -> bool) {
    let end = |v: f64| if v.abs() == FRAC_PI_2 { (0.0, r * v.sin()) } else { (r * v.cos(), r * v.sin()) };
    let rev = Revolved {
        frame: f,
        surface: Surface::Sphere(Sphere::new(f, r)),
        v_range: lat,
        ends: [end(lat.0), end(lat.1)],
        angle,
    };
    let (z0, z1) = (r * lat.0.sin(), r * lat.1.sin());
    let inside = move |p: Point| {
        let (rho, phi, z) = cylindrical(&f, p);
        rho.hypot(z) < r && z0 < z && z < z1 && in_angle(phi, angle)
    };
    (rev, inside)
}

/// A torus piece whose profile is the arc v ∈ `range` of the tube; the solid lies between
/// that arc and the axis.
fn torus(f: Frame, big: f64, small: f64, range: (f64, f64), angle: f64) -> Revolved {
    let end = |v: f64| {
        let rho = big + small * v.cos();
        (if rho.abs() < 1e-12 { 0.0 } else { rho }, small * v.sin())
    };
    Revolved {
        frame: f,
        surface: Surface::Torus(Torus::new(f, big, small)),
        v_range: range,
        ends: [end(range.0), end(range.1)],
        angle,
    }
}

#[test]
fn full_cylinder() {
    let f = tilted_frame();
    let (rev, inside) = cylinder(f, 1.5, 2.0, TAU);
    let mut m = Model::new();
    let r = rev.build(&mut m).unwrap();
    assert_eq!(verify(&m, &r, &inside, 2.0), Counts { faces: 3, edges: 3, vertices: 2 });
    // the seam lies at u = 0, i.e. along the surface's X axis
    let seam = m
        .below::<EdgeId>(r.id)
        .unwrap()
        .into_iter()
        .find(|e| matches!(m.edge(*e).unwrap().curve(), Some(crate::geometry::curve::Curve::Line(_))))
        .unwrap();
    let p = m.edge(seam).unwrap().curve().unwrap().point(1.0);
    let (rho, phi, _) = cylindrical(&f, p);
    assert!((rho - 1.5).abs() < 1e-12 && (phi < 1e-12 || phi > TAU - 1e-12));
}

#[test]
fn full_angle_within_parametric_of_tau() {
    let (rev, inside) = cylinder(Frame::WORLD, 1.0, 1.0, TAU + 0.5 * PARAMETRIC);
    let mut m = Model::new();
    let r = rev.build(&mut m).unwrap();
    assert_eq!(verify(&m, &r, &inside, 1.0), Counts { faces: 3, edges: 3, vertices: 2 });
    let (rev, _) = cylinder(Frame::WORLD, 1.0, 1.0, TAU - 0.5 * PARAMETRIC);
    let r = rev.build(&mut m).unwrap();
    assert_eq!(counts(&m, &r), Counts { faces: 3, edges: 3, vertices: 2 });
}

#[test]
fn partial_cylinders() {
    for angle in [0.3, FRAC_PI_2, PI, 1.5 * PI, TAU - 0.01] {
        let (rev, inside) = cylinder(tilted_frame(), 1.0, 3.0, angle);
        let mut m = Model::new();
        let r = rev.build(&mut m).unwrap();
        assert_eq!(verify(&m, &r, &inside, 3.0), Counts { faces: 5, edges: 9, vertices: 6 }, "angle {angle}");
    }
}

#[test]
fn full_cone_frustum_and_cones_with_an_apex() {
    let f = tilted_frame();
    let cases = [
        ((2.0, 1.0), Counts { faces: 3, edges: 3, vertices: 2 }),
        ((1.0, 2.0), Counts { faces: 3, edges: 3, vertices: 2 }),
        ((2.0, 0.0), Counts { faces: 2, edges: 3, vertices: 2 }),
        ((0.0, 2.0), Counts { faces: 2, edges: 3, vertices: 2 }),
    ];
    for ((r1, r2), want) in cases {
        let (rev, inside) = cone(f, r1, r2, 3.0, TAU);
        let mut m = Model::new();
        let r = rev.build(&mut m).unwrap();
        assert_eq!(verify(&m, &r, &inside, 3.0), want, "r1 {r1} r2 {r2}");
    }
}

#[test]
fn partial_cones() {
    let f = tilted_frame();
    let cases = [
        ((2.0, 1.0), Counts { faces: 5, edges: 9, vertices: 6 }),
        ((2.0, 0.0), Counts { faces: 4, edges: 7, vertices: 4 }),
        ((0.0, 2.0), Counts { faces: 4, edges: 7, vertices: 4 }),
    ];
    for angle in [FRAC_PI_3, 4.0] {
        for ((r1, r2), want) in &cases {
            let (rev, inside) = cone(f, *r1, *r2, 3.0, angle);
            let mut m = Model::new();
            let r = rev.build(&mut m).unwrap();
            assert_eq!(&verify(&m, &r, &inside, 3.0), want, "r1 {r1} r2 {r2} angle {angle}");
        }
    }
}

#[test]
fn full_sphere() {
    let (rev, inside) = sphere(tilted_frame(), 2.0, (-FRAC_PI_2, FRAC_PI_2), TAU);
    let mut m = Model::new();
    let r = rev.build(&mut m).unwrap();
    assert_eq!(verify(&m, &r, &inside, 2.0), Counts { faces: 1, edges: 3, vertices: 2 });
    let degenerate = m.below::<EdgeId>(r.id).unwrap().into_iter().filter(|e| m.edge(*e).unwrap().is_degenerate()).count();
    assert_eq!(degenerate, 2);
}

#[test]
fn partial_sphere() {
    let (rev, inside) = sphere(Frame::WORLD, 1.0, (-FRAC_PI_2, FRAC_PI_2), FRAC_PI_2);
    let mut m = Model::new();
    let r = rev.build(&mut m).unwrap();
    assert_eq!(verify(&m, &r, &inside, 1.0), Counts { faces: 3, edges: 5, vertices: 2 });
}

#[test]
fn sphere_zones_and_caps() {
    let f = tilted_frame();
    let cases = [
        ((-FRAC_PI_4, FRAC_PI_3), TAU, Counts { faces: 3, edges: 3, vertices: 2 }),
        ((-FRAC_PI_4, FRAC_PI_2), TAU, Counts { faces: 2, edges: 3, vertices: 2 }),
        ((-FRAC_PI_2, 0.2), TAU, Counts { faces: 2, edges: 3, vertices: 2 }),
        ((-FRAC_PI_4, FRAC_PI_3), 2.0, Counts { faces: 5, edges: 9, vertices: 6 }),
        ((-FRAC_PI_4, FRAC_PI_2), 5.0, Counts { faces: 4, edges: 7, vertices: 4 }),
    ];
    for (lat, angle, want) in cases {
        let (rev, inside) = sphere(f, 1.5, lat, angle);
        let mut m = Model::new();
        let r = rev.build(&mut m).unwrap();
        assert_eq!(verify(&m, &r, &inside, 1.5), want, "lat {lat:?} angle {angle}");
    }
}

#[test]
fn torus_pieces_with_circle_ends() {
    let f = tilted_frame();
    let (big, small, range) = (3.0, 1.0, (-FRAC_PI_3, FRAC_PI_4));
    let (z0, z1) = (small * range.0.sin(), small * range.1.sin());
    let inside = move |p: Point| {
        let (rho, phi, z) = cylindrical(&f, p);
        z0 < z && z < z1 && rho < big + (small * small - z * z).sqrt() && phi.is_finite()
    };
    let rev = torus(f, big, small, range, TAU);
    let mut m = Model::new();
    let r = rev.build(&mut m).unwrap();
    assert_eq!(verify(&m, &r, &inside, 4.0), Counts { faces: 3, edges: 3, vertices: 2 });

    let angle = 2.5;
    let inside_part = move |p: Point| inside(p) && in_angle(cylindrical(&f, p).1, angle);
    let rev = torus(f, big, small, range, angle);
    let r = rev.build(&mut m).unwrap();
    assert_eq!(verify(&m, &r, &inside_part, 4.0), Counts { faces: 5, edges: 9, vertices: 6 });
}

#[test]
fn torus_pieces_with_point_ends() {
    // Tube radius larger than the major radius: the arc v ∈ (−2π/3, 2π/3) meets the axis
    // at both ends (a "lemon" shape bulging beyond the end heights).
    let f = tilted_frame();
    let (big, small) = (1.0, 2.0);
    let range = (-2.0 * FRAC_PI_3, 2.0 * FRAC_PI_3);
    for (angle, want) in [
        (TAU, Counts { faces: 1, edges: 3, vertices: 2 }),
        (1.0, Counts { faces: 3, edges: 5, vertices: 2 }),
    ] {
        let inside = move |p: Point| {
            let (rho, phi, z) = cylindrical(&f, p);
            (rho - big).hypot(z) < small && in_angle(phi, angle)
        };
        let rev = torus(f, big, small, range, angle);
        let mut m = Model::new();
        let r = rev.build(&mut m).unwrap();
        assert_eq!(verify(&m, &r, &inside, 3.0), want, "angle {angle}");
    }
    // One point end and one circle end.
    let range = (-2.0 * FRAC_PI_3, FRAC_PI_4);
    let z1 = small * range.1.sin();
    let inside = move |p: Point| {
        let (rho, phi, z) = cylindrical(&f, p);
        (rho - big).hypot(z) < small && z < z1 && in_angle(phi, 2.0)
    };
    let rev = torus(f, big, small, range, 2.0);
    let mut m = Model::new();
    let r = rev.build(&mut m).unwrap();
    assert_eq!(verify(&m, &r, &inside, 3.0), Counts { faces: 4, edges: 7, vertices: 4 });
}

#[test]
fn caps_face_down_at_the_start_and_up_at_the_end() {
    let f = tilted_frame();
    let (rev, _) = cylinder(f, 1.0, 2.0, TAU);
    let mut m = Model::new();
    let r = rev.build(&mut m).unwrap();
    let faces: Vec<FaceId> = m.below(r.id).unwrap();
    let normal = |k: usize| {
        let face = m.face(faces[k]).unwrap();
        let n = face.surface().normal(0.1, 0.2).unwrap();
        if face.flipped() { -n } else { n }
    };
    assert!(normal(1).dot(f.z()) < -1.0 + 1e-9, "start cap faces down");
    assert!(normal(2).dot(f.z()) > 1.0 - 1e-9, "end cap faces up");
}

#[test]
fn revolution_is_deterministic() {
    let (a, _) = cone(tilted_frame(), 2.0, 0.5, 3.0, 2.0);
    let (b, _) = cone(tilted_frame(), 2.0, 0.5, 3.0, 2.0);
    let (mut m1, mut m2) = (Model::new(), Model::new());
    let r1 = a.build(&mut m1).unwrap();
    let r2 = b.build(&mut m2).unwrap();
    assert_eq!(signature(&m1, &r1), signature(&m2, &r2));
}

#[test]
fn bad_revolutions_are_refused() {
    let mut m = Model::new();
    let bad = |rev: Revolved, m: &mut Model| matches!(rev.build(m), Err(Error::InvalidInput(_)));
    let (mut rev, _) = cylinder(Frame::WORLD, 1.0, 1.0, 0.0);
    assert!(bad(rev, &mut m), "zero angle");
    rev = cylinder(Frame::WORLD, 1.0, 1.0, TAU + 1e-6).0;
    assert!(bad(rev, &mut m), "angle over 2π");
    rev = cylinder(Frame::WORLD, 1.0, 1.0, 1.0).0;
    rev.ends[1].0 = 2.0;
    assert!(bad(rev, &mut m), "ends that do not match the surface");
    rev = cylinder(Frame::WORLD, 1.0, 1.0, 1.0).0;
    rev.v_range = (1.0, 0.0);
    rev.ends = [(1.0, 1.0), (1.0, 0.0)];
    assert!(bad(rev, &mut m), "v_range reversed");
    rev = torus(Frame::WORLD, 3.0, 1.0, (FRAC_PI_4, 3.0 * FRAC_PI_4), 1.0);
    assert!(bad(rev, &mut m), "ends at the same height");
    rev = cylinder(Frame::WORLD, 1.0, 1.0, 1.0).0;
    rev.frame = Frame::new(Point::new(0.5, 0.0, 0.0), Direction::Z, Direction::X);
    assert!(bad(rev, &mut m), "surface off the frame's axis");
    rev = cylinder(Frame::WORLD, 1.0, 1.0, 1.0).0;
    rev.surface = Surface::Plane(crate::geometry::surface::Plane::from_frame(Frame::WORLD));
    assert!(bad(rev, &mut m), "plane");
    assert!(m.check().is_empty());
}

/// The point with coordinates (a, b, c) in a frame.
trait At {
    fn at(&self, a: f64, b: f64, c: f64) -> Point;
}

impl At for Frame {
    fn at(&self, a: f64, b: f64, c: f64) -> Point {
        self.origin() + Vector::from(self.x()) * a + Vector::from(self.y()) * b + Vector::from(self.z()) * c
    }
}

// ---------------------------------------------------------------------------------------
// Round 3 (REQUIREMENTS-2): profiles that fall, natural normals that point inwards
// ---------------------------------------------------------------------------------------

/// The normal of face `k` of the shell, corrected by its `flipped` flag, at (u, v).
fn outward_normal(m: &Model, r: &Ref, k: usize, u: f64, v: f64) -> Direction {
    let faces: Vec<FaceId> = m.below(r.id).unwrap();
    let face = m.face(faces[k]).unwrap();
    let n = face.surface().normal(u, v).unwrap();
    if face.flipped() {
        -n
    } else {
        n
    }
}

fn side_flipped(m: &Model, r: &Ref) -> bool {
    let faces: Vec<FaceId> = m.below(r.id).unwrap();
    m.face(faces[0]).unwrap().flipped()
}

/// Example 1: big radius 20, small radius 10, v ∈ (π/2, π), ends (20, 10) and (10, 0):
/// the rectangle [0, 20] × [0, 10] minus the quarter disc of radius 10 about (20, 0).
/// The profile falls and the natural normal points into the solid.
fn example_1(f: Frame, angle: f64) -> (Revolved, impl Fn(Point) -> bool, f64) {
    let rev = Revolved {
        frame: f,
        surface: Surface::Torus(Torus::new(f, 20.0, 10.0)),
        v_range: (FRAC_PI_2, PI),
        ends: [(20.0, 10.0), (10.0, 0.0)],
        angle,
    };
    let inside = move |p: Point| {
        let (rho, phi, z) = cylindrical(&f, p);
        0.0 < z && z < 10.0 && rho < 20.0 && (rho - 20.0).hypot(z) > 10.0 && in_angle(phi, angle)
    };
    let per_radian = 200.0 * 10.0 - (PI * 100.0 / 4.0) * (20.0 - 40.0 / (3.0 * PI));
    (rev, inside, angle.min(TAU) * per_radian)
}

/// Example 2: big radius 20, small radius 5, v ∈ (0, π/2), ends (25, 0) and (20, 5).
fn example_2(f: Frame, angle: f64) -> (Revolved, impl Fn(Point) -> bool, f64) {
    let rev = Revolved {
        frame: f,
        surface: Surface::Torus(Torus::new(f, 20.0, 5.0)),
        v_range: (0.0, FRAC_PI_2),
        ends: [(25.0, 0.0), (20.0, 5.0)],
        angle,
    };
    let inside = move |p: Point| {
        let (rho, phi, z) = cylindrical(&f, p);
        0.0 < z && z < 5.0 && rho < 20.0 + (25.0 - z * z).sqrt() && in_angle(phi, angle)
    };
    let per_radian = 200.0 * 5.0 + (PI * 25.0 / 4.0) * (20.0 + 20.0 / (3.0 * PI));
    (rev, inside, angle.min(TAU) * per_radian)
}

#[test]
fn example_1_full_and_partial() {
    let f = tilted_frame();
    for (angle, want) in [
        (TAU, Counts { faces: 3, edges: 3, vertices: 2 }),
        (FRAC_PI_2, Counts { faces: 5, edges: 9, vertices: 6 }),
    ] {
        let (rev, inside, volume) = example_1(f, angle);
        let mut m = Model::new();
        let r = rev.build(&mut m).unwrap();
        assert_eq!(verify(&m, &r, &inside, 25.0), want, "angle {angle}");
        assert_volume(&m, &r, volume);
        assert!(side_flipped(&m, &r), "the natural normal points into the solid");
        // Start end (20, 10) is the higher: its cap faces up; the end end's cap down.
        assert!(outward_normal(&m, &r, 1, 0.1, 0.2).dot(f.z()) > 1.0 - 1e-9);
        assert!(outward_normal(&m, &r, 2, 0.1, 0.2).dot(f.z()) < -1.0 + 1e-9);
    }
}

#[test]
fn example_2_full_and_partial() {
    let f = tilted_frame();
    for (angle, want) in [
        (TAU, Counts { faces: 3, edges: 3, vertices: 2 }),
        (FRAC_PI_2, Counts { faces: 5, edges: 9, vertices: 6 }),
    ] {
        let (rev, inside, volume) = example_2(f, angle);
        let mut m = Model::new();
        let r = rev.build(&mut m).unwrap();
        assert_eq!(verify(&m, &r, &inside, 25.0), want, "angle {angle}");
        assert_volume(&m, &r, volume);
        assert!(!side_flipped(&m, &r));
        assert!(outward_normal(&m, &r, 1, 0.1, 0.2).dot(f.z()) < -1.0 + 1e-9);
        assert!(outward_normal(&m, &r, 2, 0.1, 0.2).dot(f.z()) > 1.0 - 1e-9);
    }
}

#[test]
fn examples_in_the_world_frame() {
    for angle in [TAU, FRAC_PI_2] {
        let (rev, inside, volume) = example_1(Frame::WORLD, angle);
        let mut m = Model::new();
        let r = rev.build(&mut m).unwrap();
        verify(&m, &r, &inside, 25.0);
        assert_volume(&m, &r, volume);
        let (rev, inside, volume) = example_2(Frame::WORLD, angle);
        let r = rev.build(&mut m).unwrap();
        verify(&m, &r, &inside, 25.0);
        assert_volume(&m, &r, volume);
    }
}

#[test]
fn falling_profile_ending_on_the_axis() {
    // Big radius 5, small radius 10, v ∈ (π/2, 2π/3): from (5, 10) down to the axis at
    // height 10 sin(2π/3). The solid lies above the arc and below height 10.
    let f = tilted_frame();
    let (big, small) = (5.0, 10.0);
    let per_radian = simpson(|rho| rho * (10.0 - (small * small - (rho - big) * (rho - big)).sqrt()), 0.0, 5.0, 2000);
    for (angle, want) in [
        (TAU, Counts { faces: 2, edges: 3, vertices: 2 }),
        (FRAC_PI_2, Counts { faces: 4, edges: 7, vertices: 4 }),
    ] {
        let rev = torus(f, big, small, (FRAC_PI_2, 2.0 * FRAC_PI_3), angle);
        assert_eq!(rev.ends[1].0, 0.0);
        let inside = move |p: Point| {
            let (rho, phi, z) = cylindrical(&f, p);
            rho < big && 0.0 < z && z < 10.0 && (rho - big).hypot(z) > small && in_angle(phi, angle)
        };
        let mut m = Model::new();
        let r = rev.build(&mut m).unwrap();
        assert_eq!(verify(&m, &r, &inside, 10.0), want, "angle {angle}");
        assert_volume(&m, &r, angle * per_radian);
        assert!(side_flipped(&m, &r));
        assert!(outward_normal(&m, &r, 1, 0.1, 0.2).dot(f.z()) > 1.0 - 1e-9, "higher cap faces up");
    }
}

#[test]
fn volumes_of_earlier_shapes() {
    // The divergence check on shapes whose volumes are textbook formulas.
    let f = tilted_frame();
    let mut m = Model::new();
    let r = hexahedron(&mut m, &f, box_corners(&f, (2.0, 3.0, 4.0))).unwrap();
    assert_volume(&m, &r, 24.0);
    let (rev, _) = cylinder(f, 1.5, 2.0, TAU);
    let r = rev.build(&mut m).unwrap();
    assert_volume(&m, &r, PI * 1.5 * 1.5 * 2.0);
    let (rev, _) = cylinder(f, 1.5, 2.0, 1.0);
    let r = rev.build(&mut m).unwrap();
    assert_volume(&m, &r, 0.5 * 1.5 * 1.5 * 2.0);
    let (rev, _) = cone(f, 2.0, 0.5, 3.0, 4.0);
    let r = rev.build(&mut m).unwrap();
    assert_volume(&m, &r, 4.0 / 6.0 * 3.0 * (4.0 + 1.0 + 0.25));
    let (rev, _) = sphere(f, 1.5, (-FRAC_PI_2, FRAC_PI_2), TAU);
    let r = rev.build(&mut m).unwrap();
    assert_volume(&m, &r, 4.0 / 3.0 * PI * 1.5f64.powi(3));
    let (rev, _) = sphere(f, 1.5, (-FRAC_PI_2, FRAC_PI_2), 2.0);
    let r = rev.build(&mut m).unwrap();
    assert_volume(&m, &r, 2.0 / TAU * 4.0 / 3.0 * PI * 1.5f64.powi(3));
}
