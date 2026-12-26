//! L1: splitting an edge in every loop and wire of the model that uses it.

use crate::geometry::curve::Curve;
#[allow(unused_imports)]
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::geometry::curve2::Curve2;
use crate::math::Direction;
use crate::math::Direction2;
use crate::math::Frame;
use crate::geometry::curve::Line;
use crate::geometry::curve2::Line2;
use crate::geometry::surface::Plane;
use crate::math::Point;
use crate::math::Point2;
use crate::geometry::surface::Surface;
use crate::topo::{AnyId, Directed, EdgeId, EdgeUseId, Error, FaceId, LoopRole, Model, Ref, VertexId, WireId};

use super::support::{make_face, ok, sphere, TOL};
use super::super::split_edge;

fn l2(x: f64, y: f64, d: Direction2) -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(x, y), d))
}

fn line(x: f64, y: f64, d: Direction) -> Option<Curve> {
    Some(Curve::Line(Line::new(Point::new(x, y, 0.0), d)))
}

/// Two unit squares side by side in the XY plane, sharing the edge `mid` at x = 1:
/// A = [0,1]² uses it forward, B = [1,2]×[0,1] reversed.
struct Squares {
    m: Model,
    shell: AnyId,
    a: FaceId,
    b: FaceId,
    b0: EdgeId,
    b1: EdgeId,
    t0: EdgeId,
    t1: EdgeId,
    l: EdgeId,
    mid: EdgeId,
    r: EdgeId,
    v00: VertexId,
    v10: VertexId,
}

fn squares() -> Squares {
    let mut m = Model::new();
    let mut vx = |x: f64, y: f64| m.add_vertex(Point::new(x, y, 0.0), TOL).unwrap();
    let (v00, v10, v20, v01, v11, v21) = (vx(0.0, 0.0), vx(1.0, 0.0), vx(2.0, 0.0), vx(0.0, 1.0), vx(1.0, 1.0), vx(2.0, 1.0));
    let (x, y) = (Direction::X, Direction::Y);
    let b0 = m.add_edge(v00, v10, line(0.0, 0.0, x), (0.0, 1.0), TOL).unwrap();
    let b1 = m.add_edge(v10, v20, line(1.0, 0.0, x), (0.0, 1.0), TOL).unwrap();
    let t0 = m.add_edge(v01, v11, line(0.0, 1.0, x), (0.0, 1.0), TOL).unwrap();
    let t1 = m.add_edge(v11, v21, line(1.0, 1.0, x), (0.0, 1.0), TOL).unwrap();
    let l = m.add_edge(v00, v01, line(0.0, 0.0, y), (0.0, 1.0), TOL).unwrap();
    let mid = m.add_edge(v10, v11, line(1.0, 0.0, y), (0.0, 1.0), TOL).unwrap();
    let r = m.add_edge(v20, v21, line(2.0, 0.0, y), (0.0, 1.0), TOL).unwrap();
    let plane = || Surface::Plane(Plane::from_frame(Frame::WORLD));
    let (dx, dy) = (Direction2::X, Direction2::Y);
    let a = make_face(
        &mut m,
        plane(),
        &[(b0, false, l2(0.0, 0.0, dx)), (mid, false, l2(1.0, 0.0, dy)), (t0, true, l2(0.0, 1.0, dx)), (l, true, l2(0.0, 0.0, dy))],
        &[],
    );
    let b = make_face(
        &mut m,
        plane(),
        &[(b1, false, l2(1.0, 0.0, dx)), (r, false, l2(2.0, 0.0, dy)), (t1, true, l2(1.0, 1.0, dx)), (mid, true, l2(1.0, 0.0, dy))],
        &[],
    );
    let shell = super::support::shell_of(&mut m, &[a, b]);
    Squares { m, shell, a, b, b0, b1, t0, t1, l, mid, r, v00, v10 }
}

/// The face's first loop as (edge, reversed) in order of travel.
fn entries(m: &Model, f: FaceId) -> Vec<(EdgeId, bool)> {
    let lp = m.face(f).unwrap().loops()[0];
    m.loop_edges(lp).unwrap().iter().map(|d| (d.id, d.reversed)).collect()
}

fn uses(m: &Model, f: FaceId) -> Vec<EdgeUseId> {
    m.loop_(m.face(f).unwrap().loops()[0]).unwrap().uses().to_vec()
}

fn use_of(m: &Model, f: FaceId, e: EdgeId) -> EdgeUseId {
    uses(m, f).into_iter().find(|&u| m.edge_use(u).unwrap().edge() == e).unwrap()
}

fn wire_entries(m: &Model, w: WireId) -> Vec<(EdgeId, bool)> {
    m.wire(w).unwrap().edges().iter().map(|d| (d.id, d.reversed)).collect()
}

fn near2(p: Point2, q: Point2) -> bool {
    p.distance(q) <= 1e-12
}

#[test]
fn edge_used_by_one_face() {
    let mut s = squares();
    let v = s.m.add_vertex(Point::new(0.25, 0.0, 0.0), TOL).unwrap();
    let (h1, h2) = ok(split_edge(&mut s.m,s.b0, v, 0.25));
    let m = &s.m;
    assert_eq!(entries(m, s.a), vec![(h1, false), (h2, false), (s.mid, false), (s.t0, true), (s.l, true)]);
    assert_eq!(entries(m, s.b), vec![(s.b1, false), (s.r, false), (s.t1, true), (s.mid, true)]);
    let (e1, e2) = (m.edge(h1).unwrap(), m.edge(h2).unwrap());
    assert_eq!((e1.start(), e1.end(), e1.range()), (s.v00, v, (0.0, 0.25)));
    assert_eq!((e2.start(), e2.end(), e2.range()), (v, s.v10, (0.25, 1.0)));
    let old = m.edge(s.b0).unwrap();
    assert_eq!(e1.curve(), old.curve());
    assert_eq!(e2.curve(), old.curve());
    assert_eq!((e1.tolerance(), e2.tolerance()), (old.tolerance(), old.tolerance()));
    // The old edge stays in the model, no longer used by the loop.
    assert!(m.is_live(s.b0));
    assert!(m.loop_edges(m.face(s.a).unwrap().loops()[0]).unwrap().iter().all(|d| d.id != s.b0));
    // The halves keep the 2D curve; the split point in 2D is the vertex's place.
    let u1 = use_of(m, s.a, h1);
    assert_eq!(m.edge_use(u1).unwrap().curve2_range(), None);
    assert!(near2(m.edge_use(u1).unwrap().curve2().unwrap().point(0.25), Point2::new(0.25, 0.0)));
    assert_eq!(m.check_below(s.shell), Ok(vec![]));
}

#[test]
fn edge_used_by_two_faces_one_reversed() {
    let mut s = squares();
    let v = s.m.add_vertex(Point::new(1.0, 0.4, 0.0), TOL).unwrap();
    let (h1, h2) = ok(split_edge(&mut s.m,s.mid, v, 0.4));
    let m = &s.m;
    assert_eq!(entries(m, s.a), vec![(s.b0, false), (h1, false), (h2, false), (s.t0, true), (s.l, true)]);
    // A reversed use travels the second half first.
    assert_eq!(entries(m, s.b), vec![(s.b1, false), (s.r, false), (s.t1, true), (h2, true), (h1, true)]);
    assert_eq!(m.check_below(s.shell), Ok(vec![]));
    let counts = super::support::edge_use_counts(m, s.shell);
    assert_eq!(counts[&h1], (1, 1));
    assert_eq!(counts[&h2], (1, 1));
    assert!(!counts.contains_key(&s.mid));
}

#[test]
fn wires_follow_in_their_direction() {
    let mut s = squares();
    let w1 = s.m.add_wire(&[Directed::forward(s.b0), Directed::forward(s.b1)]).unwrap();
    let w2 = s.m.add_wire(&[Directed::backward(s.b1), Directed::backward(s.b0)]).unwrap();
    let w3 = s.m.add_wire(&[Directed::forward(s.b0)]).unwrap();
    let c = s.m.add_compound(&[Ref::to(s.shell), Ref::to(w1), Ref::to(w2), Ref::to(w3)]).unwrap();
    let v = s.m.add_vertex(Point::new(0.5, 0.0, 0.0), TOL).unwrap();
    let (h1, h2) = ok(split_edge(&mut s.m,s.b0, v, 0.5));
    let m = &s.m;
    assert_eq!(wire_entries(m, w1), vec![(h1, false), (h2, false), (s.b1, false)]);
    assert_eq!(wire_entries(m, w2), vec![(s.b1, true), (h2, true), (h1, true)]);
    assert_eq!(wire_entries(m, w3), vec![(h1, false), (h2, false)]);
    assert_eq!(entries(m, s.a)[..2], [(h1, false), (h2, false)]);
    assert_eq!(m.check_below(c.into()), Ok(vec![]));
}

#[test]
fn own_2d_ranges_are_split_at_the_matching_fraction() {
    let mut s = squares();
    // A's use of `mid` gets 2D range (5, 6), B's (reversed) use (-3, -2); both curves still
    // run from (1, 0) to (1, 1) in the edge's direction.
    let ua = use_of(&s.m, s.a, s.mid);
    let ub = use_of(&s.m, s.b, s.mid);
    s.m.set_edge_use_curve2(ua, Some(l2(1.0, -5.0, Direction2::Y))).unwrap();
    s.m.set_edge_use_curve2_range(ua, Some((5.0, 6.0))).unwrap();
    s.m.set_edge_use_curve2(ub, Some(l2(1.0, 3.0, Direction2::Y))).unwrap();
    s.m.set_edge_use_curve2_range(ub, Some((-3.0, -2.0))).unwrap();
    // A's use of `b0` has an own range equal to the edge's.
    let u0 = use_of(&s.m, s.a, s.b0);
    s.m.set_edge_use_curve2_range(u0, Some((0.0, 1.0))).unwrap();

    let v = s.m.add_vertex(Point::new(1.0, 0.25, 0.0), TOL).unwrap();
    let (h1, h2) = ok(split_edge(&mut s.m,s.mid, v, 0.25));
    let w = s.m.add_vertex(Point::new(0.5, 0.0, 0.0), TOL).unwrap();
    let (g1, g2) = ok(split_edge(&mut s.m,s.b0, w, 0.5));
    let m = &s.m;
    let range = |f, e| m.edge_use(use_of(m, f, e)).unwrap().curve2_range();
    assert_eq!(range(s.a, h1), Some((5.0, 5.25)));
    assert_eq!(range(s.a, h2), Some((5.25, 6.0)));
    assert_eq!(range(s.b, h1), Some((-3.0, -2.75)));
    assert_eq!(range(s.b, h2), Some((-2.75, -2.0)));
    // Equal 2D and 3D ranges: split at the parameter itself.
    assert_eq!(range(s.a, g1), Some((0.0, 0.5)));
    assert_eq!(range(s.a, g2), Some((0.5, 1.0)));
    // The 2D split point is where the vertex is, in both faces.
    for f in [s.a, s.b] {
        let u = use_of(m, f, h2);
        let start = m.edge_use_curve2_range(u).unwrap().0;
        assert!(near2(m.edge_use(u).unwrap().curve2().unwrap().point(start), Point2::new(1.0, 0.25)));
    }
    assert_eq!(m.check_below(s.shell), Ok(vec![]));
}

#[test]
fn embedded_uses_are_left_unchanged() {
    let mut s = squares();
    let p = s.m.add_vertex(Point::new(0.2, 0.5, 0.0), TOL).unwrap();
    let q = s.m.add_vertex(Point::new(0.8, 0.5, 0.0), TOL).unwrap();
    let inner = s.m.add_edge(p, q, line(0.2, 0.5, Direction::X), (0.0, 0.6), TOL).unwrap();
    let eu = s.m.add_edge_use(inner, false, Some(l2(0.2, 0.5, Direction2::X))).unwrap();
    s.m.insert_child(s.a.into(), 1, Ref::to(eu).as_embedded()).unwrap();
    let w = s.m.add_wire(&[Directed::forward(inner)]).unwrap();
    let c = s.m.add_compound(&[Ref::to(s.shell), Ref::to(w)]).unwrap();
    let v = s.m.add_vertex(Point::new(0.5, 0.5, 0.0), TOL).unwrap();
    let (h1, h2) = ok(split_edge(&mut s.m,inner, v, 0.3));
    let m = &s.m;
    assert_eq!(m.face(s.a).unwrap().embedded_uses(), &[eu]);
    assert_eq!(m.edge_use(eu).unwrap().edge(), inner);
    assert_eq!(wire_entries(m, w), vec![(h1, false), (h2, false)]);
    assert_eq!(m.check_below(c.into()), Ok(vec![]));
}

#[test]
fn bad_requests_are_refused_without_change() {
    let mut s = squares();
    let v = s.m.add_vertex(Point::new(0.5, 0.0, 0.0), TOL).unwrap();
    let epoch = s.m.epoch();
    for p in [0.0, 1.0, -0.5, 1.5, f64::NAN, f64::INFINITY] {
        assert!(matches!(split_edge(&mut s.m, s.b0, v, p), Err(Error::InvalidValue(_))), "{}", p);
    }
    let mut other = Model::new();
    let foreign = other.add_vertex(Point::new(0.5, 0.0, 0.0), TOL).unwrap();
    assert!(matches!(split_edge(&mut s.m, s.b0, foreign, 0.5), Err(Error::ForeignId(_))));
    assert_eq!(s.m.epoch(), epoch);

    // A vertex that no longer exists.
    let gone = s.m.add_vertex(Point::new(0.5, 0.0, 0.0), TOL).unwrap();
    s.m.reclaim(&[s.shell, v.into()]);
    assert!(!s.m.is_live(gone));
    let epoch = s.m.epoch();
    assert!(matches!(split_edge(&mut s.m, s.b0, gone, 0.5), Err(Error::Stale(_))));
    assert_eq!(s.m.epoch(), epoch);
    assert_eq!(s.m.check_below(s.shell), Ok(vec![]));
}

#[test]
fn a_pole_is_split_at_its_own_vertex() {
    let mut b = sphere(Frame::WORLD, 1.0);
    let lp = b.m.face(b.face).unwrap().loops()[0];
    let pole = b.m.loop_edges(lp).unwrap()[0].id;
    let own = b.m.edge(pole).unwrap().start();
    let other = b.m.add_vertex(Point::new(0.0, 0.0, 5.0), TOL).unwrap();
    assert!(matches!(split_edge(&mut b.m,pole, other, 1.0), Err(Error::InvalidValue(_))));
    let (h1, h2) = ok(split_edge(&mut b.m,pole, own, 1.0));
    for h in [h1, h2] {
        let e = b.m.edge(h).unwrap();
        assert!(e.is_degenerate());
        assert_eq!((e.start(), e.end()), (own, own));
    }
    assert_eq!(b.m.loop_edges(lp).unwrap().len(), 5);
    assert_eq!(b.m.check_below(b.root), Ok(vec![]));
}

/// Users are found anywhere in the model: in a shell, in a face held by nothing, in a
/// loop that belongs to no face yet, and in wires held by nothing.
#[test]
fn users_anywhere_in_the_model_follow() {
    let mut s = squares();
    // A second, free-standing face on the same plane using `b0` reversed.
    let below = s.m.add_vertex(Point::new(0.0, -1.0, 0.0), TOL).unwrap();
    let below2 = s.m.add_vertex(Point::new(1.0, -1.0, 0.0), TOL).unwrap();
    let e1 = s.m.add_edge(below, below2, line(0.0, -1.0, Direction::X), (0.0, 1.0), TOL).unwrap();
    let e2 = s.m.add_edge(below2, s.v10, line(1.0, -1.0, Direction::Y), (0.0, 1.0), TOL).unwrap();
    let e3 = s.m.add_edge(below, s.v00, line(0.0, -1.0, Direction::Y), (0.0, 1.0), TOL).unwrap();
    let plane = Surface::Plane(Plane::from_frame(Frame::WORLD));
    let (dx, dy) = (Direction2::X, Direction2::Y);
    let free_face = make_face(
        &mut s.m,
        plane,
        &[(e1, false, l2(0.0, -1.0, dx)), (e2, false, l2(1.0, -1.0, dy)), (s.b0, true, l2(0.0, 0.0, dx)), (e3, true, l2(0.0, -1.0, dy))],
        &[],
    );
    // A loop owned by no face.
    let lone = super::support::make_loop(&mut s.m, &[(s.b0, false, l2(0.0, 0.0, dx))], LoopRole::Outer);
    let w = s.m.add_wire(&[Directed::backward(s.b0)]).unwrap();

    let v = s.m.add_vertex(Point::new(0.75, 0.0, 0.0), TOL).unwrap();
    let (h1, h2) = ok(split_edge(&mut s.m, s.b0, v, 0.75));
    let m = &s.m;
    assert_eq!(entries(m, s.a)[..2], [(h1, false), (h2, false)]);
    assert_eq!(entries(m, free_face)[2..4], [(h2, true), (h1, true)]);
    let lone_entries: Vec<(EdgeId, bool)> = m.loop_edges(lone).unwrap().iter().map(|d| (d.id, d.reversed)).collect();
    assert_eq!(lone_entries, vec![(h1, false), (h2, false)]);
    assert_eq!(wire_entries(m, w), vec![(h2, true), (h1, true)]);
    assert_eq!(m.check_below(s.shell), Ok(vec![]));
    assert_eq!(m.check_below(free_face.into()), Ok(vec![]));
    assert_eq!(m.check_below(w.into()), Ok(vec![]));
}
