//! Builders and measurements shared by the tests.

use std::collections::BTreeMap;
#[allow(unused_imports)]
use crate::geometry::{ParametricCurve, ParametricSurface};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::geometry::curve2::Circle2;
use crate::geometry::surface::Cone;
use crate::geometry::curve2::Curve2;
use crate::geometry::surface::Cylinder;
use crate::math::Direction;
use crate::math::Direction2;
use crate::math::Frame;
use crate::math::Frame2;
use crate::geometry::curve2::Line2;
use crate::geometry::surface::Plane;
use crate::math::Point;
use crate::math::Point2;
use crate::geometry::surface::Sphere;
use crate::geometry::surface::Surface;
use crate::geometry::surface::Torus;
use crate::math::Vector2;
use crate::topo::{AnyId, Child, EdgeId, FaceId, LoopId, LoopRole, Model, Result};

use super::super::seam_split::seam_cuts;

pub(crate) const TOL: f64 = 1e-7;

/// A use to build: edge, reversed, 2D curve.
pub(crate) type UseSpec = (EdgeId, bool, Curve2);

/// The 2D line v = `v`, parametrised by u.
pub(crate) fn hline(v: f64) -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(0.0, v), Direction2::X))
}

/// The 2D line u = `u`, parametrised by v.
pub(crate) fn vline(u: f64) -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(u, 0.0), Direction2::Y))
}

/// The 2D circle of radius `r` about the origin, counter-clockwise or not.
pub(crate) fn circle2(r: f64, ccw: bool) -> Curve2 {
    Curve2::Circle(Circle2::new(Frame2::new(Point2::ORIGIN, Direction2::X, ccw), r))
}

pub(crate) fn make_loop(m: &mut Model, uses: &[UseSpec], role: LoopRole) -> LoopId {
    let ids: Vec<_> = uses.iter().map(|(e, r, c)| m.add_edge_use(*e, *r, Some(c.clone())).unwrap()).collect();
    m.add_loop(&ids, role).unwrap()
}

pub(crate) fn make_face(m: &mut Model, surface: Surface, outer: &[UseSpec], inner: &[&[UseSpec]]) -> FaceId {
    let mut loops = vec![make_loop(m, outer, LoopRole::Outer)];
    for l in inner {
        loops.push(make_loop(m, l, LoopRole::Inner));
    }
    m.add_face(surface, TOL, false, &loops).unwrap()
}

pub(crate) fn solid_of(m: &mut Model, faces: &[FaceId]) -> AnyId {
    let kids: Vec<Child<FaceId>> = faces.iter().map(|&f| Child::forward(f)).collect();
    let shell = m.add_shell(&kids).unwrap();
    m.add_solid(&[Child::forward(shell)]).unwrap().into()
}

pub(crate) fn shell_of(m: &mut Model, faces: &[FaceId]) -> AnyId {
    let kids: Vec<Child<FaceId>> = faces.iter().map(|&f| Child::forward(f)).collect();
    m.add_shell(&kids).unwrap().into()
}

/// A frame tilted away from the world axes and moved off the origin.
pub(crate) fn tilted() -> Frame {
    Frame::new(Point::new(1.0, -2.0, 0.5), Direction::new(1.0, 2.0, 2.0), Direction::new(0.0, 1.0, -1.0))
}

pub(crate) fn frames() -> [Frame; 2] {
    [Frame::WORLD, tilted()]
}

/// A model with a shape and its face closed by a seam (if any).
pub(crate) struct Built {
    pub(crate) m: Model,
    pub(crate) root: AnyId,
    pub(crate) face: FaceId,
    /// The area the seam face should have, worked out by hand.
    pub(crate) expected_area: f64,
}

/// A full cylinder: lateral face with its seam at u = 0 / 2π, and (with `caps`) the two
/// end discs, as a closed solid; without caps, a shell of the lateral face alone.
pub(crate) fn cylinder(frame: Frame, r: f64, h: f64, caps: bool) -> Built {
    let mut m = Model::new();
    let s = Surface::Cylinder(Cylinder::new(frame, r));
    let vb = m.add_vertex(s.point(0.0, 0.0), TOL).unwrap();
    let vt = m.add_vertex(s.point(0.0, h), TOL).unwrap();
    let eb = m.add_edge(vb, vb, Some(s.v_iso(0.0)), (0.0, TAU), TOL).unwrap();
    let et = m.add_edge(vt, vt, Some(s.v_iso(h)), (0.0, TAU), TOL).unwrap();
    let es = m.add_edge(vb, vt, Some(s.u_iso(0.0)), (0.0, h), TOL).unwrap();
    let lateral = make_face(
        &mut m,
        s,
        &[(eb, false, hline(0.0)), (es, false, vline(TAU)), (et, true, hline(h)), (es, true, vline(0.0))],
        &[],
    );
    let root = if caps {
        let bottom_plane = Surface::Plane(Plane::from_frame(Frame::new(frame.origin(), -frame.z(), frame.x())));
        let bottom = make_face(&mut m, bottom_plane, &[(eb, true, circle2(r, false))], &[]);
        let top_plane = Surface::Plane(Plane::from_frame(Frame::new(frame.at(0.0, 0.0, h), frame.z(), frame.x())));
        let top = make_face(&mut m, top_plane, &[(et, false, circle2(r, true))], &[]);
        solid_of(&mut m, &[lateral, bottom, top])
    } else {
        shell_of(&mut m, &[lateral])
    };
    Built { m, root, face: lateral, expected_area: TAU * r * h }
}

/// A cylinder's lateral face with a rectangular hole [u1, u2] × [v1, v2] in its parameter
/// plane, alone in a shell.
pub(crate) fn cylinder_with_hole(frame: Frame, r: f64, h: f64, (u1, u2): (f64, f64), (v1, v2): (f64, f64)) -> Built {
    let mut m = Model::new();
    let s = Surface::Cylinder(Cylinder::new(frame, r));
    let vb = m.add_vertex(s.point(0.0, 0.0), TOL).unwrap();
    let vt = m.add_vertex(s.point(0.0, h), TOL).unwrap();
    let eb = m.add_edge(vb, vb, Some(s.v_iso(0.0)), (0.0, TAU), TOL).unwrap();
    let et = m.add_edge(vt, vt, Some(s.v_iso(h)), (0.0, TAU), TOL).unwrap();
    let es = m.add_edge(vb, vt, Some(s.u_iso(0.0)), (0.0, h), TOL).unwrap();
    let h00 = m.add_vertex(s.point(u1, v1), TOL).unwrap();
    let h10 = m.add_vertex(s.point(u2, v1), TOL).unwrap();
    let h11 = m.add_vertex(s.point(u2, v2), TOL).unwrap();
    let h01 = m.add_vertex(s.point(u1, v2), TOL).unwrap();
    let hb = m.add_edge(h00, h10, Some(s.v_iso(v1)), (u1, u2), TOL).unwrap();
    let hr = m.add_edge(h10, h11, Some(s.u_iso(u2)), (v1, v2), TOL).unwrap();
    let ht = m.add_edge(h01, h11, Some(s.v_iso(v2)), (u1, u2), TOL).unwrap();
    let hl = m.add_edge(h00, h01, Some(s.u_iso(u1)), (v1, v2), TOL).unwrap();
    let hole: &[UseSpec] =
        &[(hl, false, vline(u1)), (ht, false, hline(v2)), (hr, true, vline(u2)), (hb, true, hline(v1))];
    let face = make_face(
        &mut m,
        s,
        &[(eb, false, hline(0.0)), (es, false, vline(TAU)), (et, true, hline(h)), (es, true, vline(0.0))],
        &[hole],
    );
    let root = shell_of(&mut m, &[face]);
    Built { m, root, face, expected_area: TAU * r * h - r * (u2 - u1) * (v2 - v1) }
}

/// Half a cylinder's lateral face, u in [0, π]: no seam.
pub(crate) fn partial_cylinder(frame: Frame, r: f64, h: f64) -> Built {
    let mut m = Model::new();
    let s = Surface::Cylinder(Cylinder::new(frame, r));
    let v00 = m.add_vertex(s.point(0.0, 0.0), TOL).unwrap();
    let v10 = m.add_vertex(s.point(PI, 0.0), TOL).unwrap();
    let v11 = m.add_vertex(s.point(PI, h), TOL).unwrap();
    let v01 = m.add_vertex(s.point(0.0, h), TOL).unwrap();
    let bottom = m.add_edge(v00, v10, Some(s.v_iso(0.0)), (0.0, PI), TOL).unwrap();
    let right = m.add_edge(v10, v11, Some(s.u_iso(PI)), (0.0, h), TOL).unwrap();
    let top = m.add_edge(v01, v11, Some(s.v_iso(h)), (0.0, PI), TOL).unwrap();
    let left = m.add_edge(v00, v01, Some(s.u_iso(0.0)), (0.0, h), TOL).unwrap();
    let face = make_face(
        &mut m,
        s,
        &[(bottom, false, hline(0.0)), (right, false, vline(PI)), (top, true, hline(h)), (left, true, vline(0.0))],
        &[],
    );
    let root = shell_of(&mut m, &[face]);
    Built { m, root, face, expected_area: PI * r * h }
}

/// A cone from its apex (a pole: degenerate edge) up to the circle of radius `r` at
/// v = 0, closed by a base disc: a closed solid.
pub(crate) fn cone(frame: Frame, semi_angle: f64, r: f64) -> Built {
    let mut m = Model::new();
    let s = Surface::Cone(Cone::new(frame, semi_angle, r));
    let va = -r / semi_angle.sin();
    let apex = m.add_vertex(s.point(0.0, va), TOL).unwrap();
    let vb = m.add_vertex(s.point(0.0, 0.0), TOL).unwrap();
    let pole = m.add_edge(apex, apex, None, (0.0, TAU), TOL).unwrap();
    let seam = m.add_edge(apex, vb, Some(s.u_iso(0.0)), (va, 0.0), TOL).unwrap();
    let base = m.add_edge(vb, vb, Some(s.v_iso(0.0)), (0.0, TAU), TOL).unwrap();
    let lateral = make_face(
        &mut m,
        s,
        &[(pole, false, hline(va)), (seam, false, vline(TAU)), (base, true, hline(0.0)), (seam, true, vline(0.0))],
        &[],
    );
    let cap_plane = Surface::Plane(Plane::from_frame(Frame::new(frame.origin(), frame.z(), frame.x())));
    let cap = make_face(&mut m, cap_plane, &[(base, false, circle2(r, true))], &[]);
    let root = solid_of(&mut m, &[lateral, cap]);
    Built { m, root, face: lateral, expected_area: PI * r * (r / semi_angle.sin()) }
}

/// A whole sphere: one face bounded by its two poles (degenerate edges) and its seam.
pub(crate) fn sphere(frame: Frame, r: f64) -> Built {
    let mut m = Model::new();
    let s = Surface::Sphere(Sphere::new(frame, r));
    let south = m.add_vertex(s.point(0.0, -FRAC_PI_2), TOL).unwrap();
    let north = m.add_vertex(s.point(0.0, FRAC_PI_2), TOL).unwrap();
    let sp = m.add_edge(south, south, None, (0.0, TAU), TOL).unwrap();
    let np = m.add_edge(north, north, None, (0.0, TAU), TOL).unwrap();
    let seam = m.add_edge(south, north, Some(s.u_iso(0.0)), (-FRAC_PI_2, FRAC_PI_2), TOL).unwrap();
    let face = make_face(
        &mut m,
        s,
        &[(sp, false, hline(-FRAC_PI_2)), (seam, false, vline(TAU)), (np, true, hline(FRAC_PI_2)), (seam, true, vline(0.0))],
        &[],
    );
    let root = solid_of(&mut m, &[face]);
    Built { m, root, face, expected_area: 2.0 * TAU * r * r }
}

/// A whole torus: one face with a seam in u and a seam in v, meeting at one vertex.
pub(crate) fn torus(frame: Frame, big: f64, small: f64) -> Built {
    let mut m = Model::new();
    let s = Surface::Torus(Torus::new(frame, big, small));
    let v0 = m.add_vertex(s.point(0.0, 0.0), TOL).unwrap();
    let eu = m.add_edge(v0, v0, Some(s.u_iso(0.0)), (0.0, TAU), TOL).unwrap();
    let ev = m.add_edge(v0, v0, Some(s.v_iso(0.0)), (0.0, TAU), TOL).unwrap();
    let face = make_face(
        &mut m,
        s,
        &[(ev, false, hline(0.0)), (eu, false, vline(TAU)), (ev, true, hline(TAU)), (eu, true, vline(0.0))],
        &[],
    );
    let root = solid_of(&mut m, &[face]);
    Built { m, root, face, expected_area: TAU * TAU * big * small }
}

/// A `Bezier2` through the given poles (parameters 0 to 1).
pub(crate) fn bezier(poles: &[(f64, f64)]) -> Curve2 {
    Curve2::Bezier(crate::geometry::curve2::BezierCurve2::new(poles.iter().map(|&(x, y)| Point2::new(x, y)).collect()))
}

/// Gives every `Bezier2` use of the face's loops the 2D range (0, 1), its own domain.
fn bezier_ranges(m: &mut Model, face: FaceId) {
    let loops = m.face(face).unwrap().loops().to_vec();
    for lp in loops {
        let uses = m.loop_(lp).unwrap().uses().to_vec();
        for u in uses {
            if matches!(m.edge_use(u).unwrap().curve2(), Some(Curve2::Bezier(_))) {
                m.set_edge_use_curve2_range(u, Some((0.0, 1.0))).unwrap();
            }
        }
    }
}

/// A full cylinder's lateral face whose bottom boundary is a wave: the cubic `Bezier2`
/// with poles (0, 1), (2π/3, 0.5), (4π/3, 1.5), (2π, 1), i.e. u = 2πs and v a cubic in s
/// with mean 1. It crosses the cut u = π once. Alone in a shell (no planar cap fits a
/// wavy rim).
///
/// The wave's edge carries the circle v = 1 as its 3D curve over (0, 2π), standing in for
/// the true 3D curve (the stand-in geometry has no spline curve). The topology only uses
/// it to place the vertex of a split. Its 2D range (0, 1) maps to the edge's as u = 2πs.
/// Area: r (2π h − 2π · 1).
pub(crate) fn wavy_cylinder(frame: Frame, r: f64, h: f64) -> Built {
    let mut m = Model::new();
    let s = Surface::Cylinder(Cylinder::new(frame, r));
    let vb = m.add_vertex(s.point(0.0, 1.0), TOL).unwrap();
    let vt = m.add_vertex(s.point(0.0, h), TOL).unwrap();
    let eb = m.add_edge(vb, vb, Some(s.v_iso(1.0)), (0.0, TAU), TOL).unwrap();
    let et = m.add_edge(vt, vt, Some(s.v_iso(h)), (0.0, TAU), TOL).unwrap();
    let es = m.add_edge(vb, vt, Some(s.u_iso(0.0)), (1.0, h), TOL).unwrap();
    let wave = bezier(&[(0.0, 1.0), (TAU / 3.0, 0.5), (2.0 * TAU / 3.0, 1.5), (TAU, 1.0)]);
    let face = make_face(
        &mut m,
        s,
        &[(eb, false, wave), (es, false, vline(TAU)), (et, true, hline(h)), (es, true, vline(0.0))],
        &[],
    );
    bezier_ranges(&mut m, face);
    let root = shell_of(&mut m, &[face]);
    Built { m, root, face, expected_area: r * (TAU * h - TAU) }
}

/// A full cylinder's lateral face (no caps) with a hole whose left side is a cubic
/// `Bezier2` bulging towards smaller u: the hole is { wave(v) < u < 4.5, 1 < v < 3 } with
/// wave(s) = (π + 0.3 − 3k s(1 − s), 1 + 2s). For k > 0.4 the wave crosses the cut u = π
/// twice (closer together as k nears 0.4); for k = 0.4 it touches it. Area:
/// r (2π h − 2 (4.5 − π − 0.3) − k).
pub(crate) fn cylinder_with_wavy_hole(frame: Frame, r: f64, h: f64, k: f64) -> Built {
    let x0 = PI + 0.3;
    cylinder_with_bezier_hole(frame, r, h, &[x0, x0 - k, x0 - k, x0])
}

/// The Bernstein coefficients (degree = number of roots) of `scale · Π (s − root)`:
/// b_k = Σ_{i≤k} C(k,i)/C(n,i) a_i from the power coefficients a_i.
pub(crate) fn bernstein_from_roots(roots: &[f64], scale: f64) -> Vec<f64> {
    let mut a = vec![1.0];
    for &r in roots {
        let mut next = vec![0.0; a.len() + 1];
        for (i, &c) in a.iter().enumerate() {
            next[i + 1] += c;
            next[i] -= r * c;
        }
        a = next;
    }
    let n = roots.len();
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |acc, j| acc * (n - j) as f64 / (j + 1) as f64);
    (0..=n).map(|k| (0..=k).map(|i| choose(k, i) / choose(n, i) * a[i]).sum::<f64>() * scale).collect()
}

/// As [`cylinder_with_wavy_hole`], with the hole's left side the `Bezier2` whose u poles
/// are `xs` (first and last equal, both > π) and whose v poles run evenly from 1 to 3
/// (so v = 1 + 2s). Area: r (2π h − (2 · 4.5 − 2 · mean(xs))), as the integral of a Bézier
/// coordinate is the mean of its poles.
pub(crate) fn cylinder_with_bezier_hole(frame: Frame, r: f64, h: f64, xs: &[f64]) -> Built {
    let mut m = Model::new();
    let s = Surface::Cylinder(Cylinder::new(frame, r));
    let vb = m.add_vertex(s.point(0.0, 0.0), TOL).unwrap();
    let vt = m.add_vertex(s.point(0.0, h), TOL).unwrap();
    let eb = m.add_edge(vb, vb, Some(s.v_iso(0.0)), (0.0, TAU), TOL).unwrap();
    let et = m.add_edge(vt, vt, Some(s.v_iso(h)), (0.0, TAU), TOL).unwrap();
    let es = m.add_edge(vb, vt, Some(s.u_iso(0.0)), (0.0, h), TOL).unwrap();
    let x0 = xs[0];
    let n = (xs.len() - 1) as f64;
    let mean = xs.iter().sum::<f64>() / xs.len() as f64;
    let (pa, pb, pc, pd) = ((x0, 1.0), (4.5, 1.0), (4.5, 3.0), (x0, 3.0));
    let vx = |m: &mut Model, (u, v): (f64, f64)| m.add_vertex(s.point(u, v), TOL).unwrap();
    let (a, b, c, d) = (vx(&mut m, pa), vx(&mut m, pb), vx(&mut m, pc), vx(&mut m, pd));
    // Edges: the wave A→D (3D stand-in: the line u = x0 over v in (1, 3)), the bottom
    // A→B, the right side B→C, the top D→C.
    let wave_edge = m.add_edge(a, d, Some(s.u_iso(x0)), (1.0, 3.0), TOL).unwrap();
    let bottom = m.add_edge(a, b, Some(s.v_iso(1.0)), (x0, 4.5), TOL).unwrap();
    let right = m.add_edge(b, c, Some(s.u_iso(4.5)), (1.0, 3.0), TOL).unwrap();
    let top = m.add_edge(d, c, Some(s.v_iso(3.0)), (x0, 4.5), TOL).unwrap();
    let poles: Vec<(f64, f64)> = xs.iter().enumerate().map(|(i, &x)| (x, 1.0 + 2.0 * i as f64 / n)).collect();
    let wave = bezier(&poles);
    // Clockwise: up the wave, right along the top, down the right side, back along the
    // bottom.
    let hole: &[UseSpec] = &[(wave_edge, false, wave), (top, false, hline(3.0)), (right, true, vline(4.5)), (bottom, true, hline(1.0))];
    let face = make_face(
        &mut m,
        s,
        &[(eb, false, hline(0.0)), (es, false, vline(TAU)), (et, true, hline(h)), (es, true, vline(0.0))],
        &[hole],
    );
    bezier_ranges(&mut m, face);
    let root = shell_of(&mut m, &[face]);
    Built { m, root, face, expected_area: r * (TAU * h - (9.0 - 2.0 * mean)) }
}

// ---------------------------------------------------------------------------------------
// Measurements
// ---------------------------------------------------------------------------------------

/// Composite Simpson rule over [a, b] with `n` (even) panels.
pub(crate) fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let n = n + n % 2;
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// Derivative of a 2D curve with respect to its parameter.
fn d2(c: &Curve2, t: f64) -> Vector2 {
    c.d1(t).1
}

/// Area of a face, by Green's theorem in its parameter plane: with J = |∂u × ∂v| and
/// F(u, v) = ∫₀ᵘ J(s, v) ds, the area is |∮ F dv| over its loops (holes, travelled the
/// other way, subtract). Both integrals by Simpson's rule.
pub(crate) fn area(m: &Model, f: FaceId) -> f64 {
    let face = m.face(f).unwrap();
    let s = face.surface();
    let jac = |u: f64, v: f64| {
        let h = 1e-5;
        let du = (s.point(u + h, v) - s.point(u - h, v)) * (0.5 / h);
        let dv = (s.point(u, v + h) - s.point(u, v - h)) * (0.5 / h);
        du.cross(dv).length()
    };
    let prim = |u: f64, v: f64| simpson(|x| jac(x, v), 0.0, u, 16);
    let mut total = 0.0;
    for &lp in face.loops() {
        for &u in m.loop_(lp).unwrap().uses() {
            let eu = m.edge_use(u).unwrap();
            let c = eu.curve2().unwrap();
            let (r0, r1) = m.edge_use_curve2_range(u).unwrap();
            let piece = simpson(
                |t| {
                    let p = c.point(t);
                    prim(p.x, p.y) * d2(c, t).y
                },
                r0,
                r1,
                128,
            );
            total += if eu.reversed() { -piece } else { piece };
        }
    }
    total.abs()
}

pub(crate) fn total_area(m: &Model, root: AnyId) -> f64 {
    m.below::<FaceId>(root).unwrap().iter().map(|&f| area(m, f)).sum()
}

/// How many times each edge is used forward and reversed by the loops of the faces at or
/// below `root`.
pub(crate) fn edge_use_counts(m: &Model, root: AnyId) -> BTreeMap<EdgeId, (u32, u32)> {
    let mut out = BTreeMap::new();
    for f in m.below::<FaceId>(root).unwrap() {
        for &lp in m.face(f).unwrap().loops() {
            for &u in m.loop_(lp).unwrap().uses() {
                let eu = m.edge_use(u).unwrap();
                let c = out.entry(eu.edge()).or_insert((0, 0));
                if eu.reversed() {
                    c.1 += 1;
                } else {
                    c.0 += 1;
                }
            }
        }
    }
    out
}

/// In a closed shape every edge with a curve is used once each way.
pub(crate) fn assert_closed(m: &Model, root: AnyId) {
    for (e, c) in edge_use_counts(m, root) {
        if m.edge(e).unwrap().is_degenerate() {
            assert_eq!(c.0 + c.1, 1, "pole {:?} used {:?}", e, c);
        } else {
            assert_eq!(c, (1, 1), "edge {:?} used {:?}", e, c);
        }
    }
}

/// No edge is used twice in the same direction.
pub(crate) fn assert_no_overuse(m: &Model, root: AnyId) {
    for (e, c) in edge_use_counts(m, root) {
        assert!(c.0 <= 1 && c.1 <= 1, "edge {:?} used {:?}", e, c);
    }
}

pub(crate) fn assert_no_seams(m: &Model, root: AnyId) {
    for f in m.below::<FaceId>(root).unwrap() {
        assert_eq!(seam_cuts(m, f).unwrap(), vec![], "face {:?} is still closed by a seam", f);
    }
}

pub(crate) fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * a.abs().max(b.abs()).max(1.0)
}

pub(crate) fn ok<T>(r: Result<T>) -> T {
    match r {
        Ok(x) => x,
        Err(e) => panic!("unexpected error: {}", e),
    }
}

/// A point given in a frame's own coordinates.
trait At {
    fn at(&self, a: f64, b: f64, c: f64) -> crate::math::Point;
}

impl At for crate::math::Frame {
    fn at(&self, a: f64, b: f64, c: f64) -> crate::math::Point {
        self.origin() + crate::math::Vector::from(self.x()) * a + crate::math::Vector::from(self.y()) * b + crate::math::Vector::from(self.z()) * c
    }
}
