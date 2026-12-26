use super::*;
use crate::geometry::curve::Ellipse;
use crate::geometry::surface::{ExtrusionSurface, OffsetSurface};
use crate::math::{Direction, Transform, Transformable};
use crate::primitives::faces::NaturalNormal;
use std::f64::consts::PI;

// ---------------------------------------------------------------------------------------
// Helpers for K1
// ---------------------------------------------------------------------------------------

const TAU: f64 = 2.0 * PI;

fn tilted() -> Frame {
    Frame::new(Point::new(1.0, -2.0, 0.5), Direction::new(1.0, 2.0, 2.0), Direction::new(0.0, 1.0, -1.0))
}

/// The rigid motion taking the world frame onto `tilted()`.
fn tilt() -> Transform {
    let f = tilted();
    let (x, y, z, o) = (f.x(), f.y(), f.z(), f.origin());
    Transform::from_rows([[x.x(), y.x(), z.x(), o.x], [x.y(), y.y(), z.y(), o.y], [x.z(), y.z(), z.z(), o.z]]).unwrap()
}

fn grid(u: (f64, f64), v: (f64, f64), n: usize) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            out.push((u.0 + (u.1 - u.0) * i as f64 / n as f64, v.0 + (v.1 - v.0) * j as f64 / n as f64));
        }
    }
    out
}

/// `result` must give the points of `OffsetSurface(basis, d)` and the natural normal of
/// that offset map on the grid over `u` × `v`; there the normal must also be `turn` (±1)
/// times the basis's.
fn agrees_turned(result: &Surface, basis: &Surface, d: f64, u: (f64, f64), v: (f64, f64), turn: f64) {
    assert!(!matches!(result, Surface::Offset(_)), "an offset surface came back: {result:?}");
    assert_within_limits(result);
    // (The offset map itself, as the stand-in defined it: the kernel's own offset surface
    // evaluates through the function under test.)
    let reference = OffsetMap { basis, d };
    for (s, t) in grid(u, v, 14) {
        let p = result.point(s, t);
        let q = reference.point(s, t);
        let scale = 1.0 + (q - Point::ORIGIN).length();
        assert!(p.distance(q) <= 1e-7 * scale, "point at ({s}, {t}): {p:?} vs {q:?}, result {result:?}");
        let nr = result.normal(s, t).expect("result normal");
        let nb = basis.normal(s, t).expect("basis normal");
        let no = reference.normal(s, t).expect("offset normal");
        assert!(nr.dot(no) > 0.9999, "normal vs offset map at ({s}, {t}): {nr:?} vs {no:?}");
        assert!(turn * nr.dot(nb) > 1.0 - 1e-6, "normal vs {turn} × basis at ({s}, {t}): {nr:?} vs {nb:?}");
    }
}

/// The kernel's constructor limits (REQUIREMENTS-4.md) for every surface inside `s`.
fn assert_within_limits(s: &Surface) {
    match s {
        Surface::Plane(_) => {}
        Surface::Cylinder(k) => assert!(k.radius() > 0.0, "cylinder radius {}", k.radius()),
        Surface::Cone(k) => {
            assert!(k.radius() >= 0.0, "cone radius {}", k.radius());
            assert!(k.semi_angle() != 0.0 && k.semi_angle().abs() < PI / 2.0, "cone half-angle {}", k.semi_angle());
        }
        Surface::Sphere(k) => assert!(k.radius() >= 0.0, "sphere radius {}", k.radius()),
        Surface::Torus(k) => {
            assert!(k.minor_radius() > 0.0, "torus minor radius {}", k.minor_radius());
            assert!(k.major_radius() >= 0.0, "torus major radius {}", k.major_radius());
        }
        Surface::Revolution(_) | Surface::Extrusion(_) => {}
        Surface::Bezier(_) | Surface::BSpline(_) => {}
        Surface::Offset(o) => assert_within_limits(&o.basis()),
        Surface::Trimmed(t) => assert_within_limits(&t.basis()),
    }
}

/// As `agrees_turned`, where the offset stays on the basis's side.
fn agrees(result: &Surface, basis: &Surface, d: f64, u: (f64, f64), v: (f64, f64)) {
    agrees_turned(result, basis, d, u, v, 1.0);
}

/// The turn the implementation reports (normal of result relative to basis).
fn turn_of(basis: &Surface, d: f64, bounds: Option<(f64, f64, f64, f64)>) -> f64 {
    equivalent(basis, d, bounds).expect("a result").1
}

fn whole(v: (f64, f64)) -> Option<(f64, f64, f64, f64)> {
    Some((0.0, TAU, v.0, v.1))
}

fn revolution(meridian: Curve) -> Surface {
    Surface::Revolution(RevolutionSurface::new(meridian, Axis::new(Point::ORIGIN, Direction::Z)))
}

/// An ellipse in the XZ plane centred at (cx, 0, 0), semi-axis a along X and b along Z.
fn ellipse_xz(cx: f64, a: f64, b: f64) -> Curve {
    Curve::Ellipse(Ellipse::new(Frame::new(Point::new(cx, 0.0, 0.0), Direction::Y, Direction::X), a, b))
}

fn circle_xz(cx: f64, r: f64, z: Direction) -> Curve {
    Curve::Circle(Circle::new(Frame::new(Point::new(cx, 0.0, 0.0), z, Direction::X), r))
}

// ---------------------------------------------------------------------------------------
// K1: zero offset, unsupported
// ---------------------------------------------------------------------------------------

#[test]
fn zero_offset_gives_the_basis_itself() {
    let skew = revolution(Curve::Line(Line::new(Point::new(1.0, 0.0, 0.0), Direction::new(0.0, 1.0, 1.0))));
    let plane = Surface::Plane(Plane::from_frame(tilted()));
    let nested = Surface::Offset(OffsetSurface::new(plane.clone(), 0.3));
    for s in [&skew, &plane, &nested] {
        assert_eq!(equivalent_surface(s, 0.0, None).as_ref(), Some(s));
        assert_eq!(equivalent_surface(s, 0.0, whole((-1.0, 1.0))).as_ref(), Some(s));
    }
}

#[test]
fn skew_line_revolution_is_not_supported() {
    let skew = revolution(Curve::Line(Line::new(Point::new(1.0, 0.0, 0.0), Direction::new(0.0, 1.0, 1.0))));
    assert_eq!(equivalent_surface(&skew, 0.2, None), None);
    assert_eq!(equivalent_surface(&skew, 0.2, whole((-1.0, 1.0))), None);
}

#[test]
fn non_finite_input_gives_none() {
    let plane = Surface::Plane(Plane::from_frame(tilted()));
    assert_eq!(equivalent_surface(&plane, f64::NAN, None), None);
    assert_eq!(equivalent_surface(&plane, 1.0, Some((0.0, 1.0, f64::INFINITY, 2.0))), None);
}

// ---------------------------------------------------------------------------------------
// K1: plane
// ---------------------------------------------------------------------------------------

#[test]
fn plane_parallel_both_ways() {
    for frame in [Frame::WORLD, tilted()] {
        let plane = Surface::Plane(Plane::from_frame(frame));
        for d in [0.7, -1.3] {
            let r = equivalent_surface(&plane, d, None).expect("plane");
            assert!(matches!(r, Surface::Plane(_)));
            agrees(&r, &plane, d, (-2.0, 2.0), (-2.0, 3.0));
        }
    }
}

// ---------------------------------------------------------------------------------------
// K1: cylinder
// ---------------------------------------------------------------------------------------

#[test]
fn cylinder_radius_changes() {
    for frame in [Frame::WORLD, tilted()] {
        let cyl = Surface::Cylinder(Cylinder::new(frame, 2.0));
        for (d, r2) in [(0.5, 2.5), (-1.5, 0.5)] {
            let r = equivalent_surface(&cyl, d, None).expect("cylinder");
            match &r {
                Surface::Cylinder(k) => assert!((k.radius() - r2).abs() < 1e-12),
                other => panic!("not a cylinder: {other:?}"),
            }
            agrees(&r, &cyl, d, (0.0, TAU), (-1.0, 1.0));
        }
    }
}

#[test]
fn cylinder_through_axis_is_half_turned() {
    for frame in [Frame::WORLD, tilted()] {
        let cyl = Surface::Cylinder(Cylinder::new(frame, 1.0));
        for bounds in [None, whole((-1.0, 1.0))] {
            let r = equivalent_surface(&cyl, -3.0, bounds).expect("half-turned cylinder");
            match &r {
                Surface::Cylinder(k) => assert!((k.radius() - 2.0).abs() < 1e-12),
                other => panic!("not a cylinder: {other:?}"),
            }
            // Across the axis the offset map's normal is the reverse of the basis's.
            agrees_turned(&r, &cyl, -3.0, (0.0, TAU), (-1.0, 1.0), -1.0);
            assert_eq!(turn_of(&cyl, -3.0, bounds), -1.0);
        }
        // Onto the axis: radius zero.
        assert_eq!(equivalent_surface(&cyl, -1.0, None), None);
    }
}

// ---------------------------------------------------------------------------------------
// K1: sphere
// ---------------------------------------------------------------------------------------

#[test]
fn sphere_radius_changes() {
    for frame in [Frame::WORLD, tilted()] {
        let sph = Surface::Sphere(Sphere::new(frame, 1.5));
        for d in [0.5, -1.0] {
            let r = equivalent_surface(&sph, d, None).expect("sphere");
            assert!(matches!(r, Surface::Sphere(_)));
            agrees(&r, &sph, d, (0.0, TAU), (-1.4, 1.4));
        }
    }
}

#[test]
fn sphere_through_centre_is_a_turned_meridian_revolution() {
    for frame in [Frame::WORLD, tilted()] {
        let sph = Surface::Sphere(Sphere::new(frame, 1.5));
        let r = equivalent_surface(&sph, -2.5, None).expect("antipodal sphere");
        assert!(matches!(r, Surface::Revolution(_)));
        agrees(&r, &sph, -2.5, (0.0, TAU), (-1.4, 1.4));
        assert_eq!(turn_of(&sph, -2.5, None), 1.0);
        assert_eq!(equivalent_surface(&sph, -1.5, None), None);
    }
}

#[test]
fn sphere_beyond_the_pole_with_bounds() {
    // For v in (π/2, 3π/2) the natural normal points to the centre.
    let sph = Surface::Sphere(Sphere::new(tilted(), 1.5));
    for d in [0.4, -0.4, 2.0] {
        let r = equivalent_surface(&sph, d, whole((2.0, 4.0))).expect("sphere far side");
        agrees(&r, &sph, d, (0.0, TAU), (2.0, 4.0));
    }
    // Bounds across a pole: the normal turns over inside them.
    assert_eq!(equivalent_surface(&sph, 0.4, whole((1.0, 2.0))), None);
}

// ---------------------------------------------------------------------------------------
// K1: cone
// ---------------------------------------------------------------------------------------

#[test]
fn cone_frame_moves_along_axis() {
    for frame in [Frame::WORLD, tilted()] {
        let cone = Surface::Cone(Cone::new(frame, 0.5, 1.0));
        for d in [0.3, -0.4] {
            let r = equivalent_surface(&cone, d, None).expect("cone");
            match &r {
                Surface::Cone(k) => assert_eq!(k.semi_angle(), 0.5),
                other => panic!("not a cone: {other:?}"),
            }
            agrees(&r, &cone, d, (0.0, TAU), (-1.0, 2.0));
            let r = equivalent_surface(&cone, d, whole((-1.0, 2.0))).expect("cone bounded");
            agrees(&r, &cone, d, (0.0, TAU), (-1.0, 2.0));
        }
    }
}

#[test]
fn cone_other_nappe_with_bounds() {
    // Apex at v = −1/sin 0.5 ≈ −2.09; [−6, −3] lies on the far nappe.
    let cone = Surface::Cone(Cone::new(tilted(), 0.5, 1.0));
    for d in [0.3, -0.2] {
        let r = equivalent_surface(&cone, d, whole((-6.0, -3.0))).expect("far nappe");
        agrees(&r, &cone, d, (0.0, TAU), (-6.0, -3.0));
    }
}

#[test]
fn cone_bounds_over_apex_is_none() {
    let cone = Surface::Cone(Cone::new(tilted(), 0.5, 1.0));
    assert_eq!(equivalent_surface(&cone, 0.3, whole((-3.0, 0.0))), None);
}

#[test]
fn cone_offset_partly_through_axis() {
    // ρ(−1.5) ≈ 0.28 but the offset moves points 0.5·cos 0.5 ≈ 0.44 inwards: the offset
    // map crosses the axis at v ≈ −1.17, where its normal turns over.
    let cone = Surface::Cone(Cone::new(tilted(), 0.5, 1.0));
    let bounds = whole((-1.5, 0.0));
    let r = equivalent_surface(&cone, -0.5, bounds).expect("cone");
    assert!(matches!(r, Surface::Cone(_)));
    agrees_turned(&r, &cone, -0.5, (0.0, TAU), (-1.5, -1.25), -1.0);
    agrees_turned(&r, &cone, -0.5, (0.0, TAU), (-1.05, 0.0), 1.0);
    assert_eq!(turn_of(&cone, -0.5, bounds), 0.0);
    // Wholly across the axis within the bounds.
    let bounds = whole((-1.5, -1.3));
    let r = equivalent_surface(&cone, -0.5, bounds).expect("cone across");
    agrees_turned(&r, &cone, -0.5, (0.0, TAU), (-1.5, -1.3), -1.0);
    assert_eq!(turn_of(&cone, -0.5, bounds), -1.0);
}


#[test]
fn cone_with_negative_half_angle() {
    // Narrowing as v grows: ρ = 2 − v·sin 0.5 > 0 for v < 4.17.
    for frame in [Frame::WORLD, tilted()] {
        let cone = Surface::Cone(Cone::new(frame, -0.5, 2.0));
        for d in [0.3, -0.3] {
            let r = equivalent_surface(&cone, d, None).expect("cone");
            agrees(&r, &cone, d, (0.0, TAU), (-1.0, 3.0));
            let r = equivalent_surface(&cone, d, whole((-1.0, 3.0))).expect("cone bounded");
            agrees(&r, &cone, d, (0.0, TAU), (-1.0, 3.0));
        }
    }
}

#[test]
fn cone_whose_reference_circle_crosses_the_axis() {
    // R = 0.2, a = 0.5: an inward offset of 0.5 makes R' = 0.2 − 0.5·cos 0.5 ≈ −0.239, but
    // on v in [1, 3] the offset points stay on the basis's side (ρ' ≥ 0.24). The kernel
    // needs R ≥ 0: the frame is half-turned and the half-angle negated.
    for frame in [Frame::WORLD, tilted()] {
        let cone = Surface::Cone(Cone::new(frame, 0.5, 0.2));
        let bounds = whole((1.0, 3.0));
        let r = equivalent_surface(&cone, -0.5, bounds).expect("cone");
        match &r {
            Surface::Cone(k) => {
                assert_eq!(k.semi_angle(), -0.5);
                assert!((k.radius() - (0.5 * 0.5f64.cos() - 0.2)).abs() < 1e-12);
            }
            other => panic!("not a cone: {other:?}"),
        }
        agrees(&r, &cone, -0.5, (0.0, TAU), (1.0, 3.0));
        assert_eq!(turn_of(&cone, -0.5, bounds), 1.0);
        // Wholly across the axis: v in [1, 1.5] has ρ ∈ [0.68, 0.92]; inwards by 2.5 gives
        // ρ' ∈ [−1.52, −1.28] and R' ≈ −1.99, so again half-turned, normal reversed.
        let bounds = whole((1.0, 1.5));
        let r = equivalent_surface(&cone, -2.5, bounds).expect("across the axis");
        assert!(matches!(&r, Surface::Cone(k) if k.semi_angle() == -0.5));
        agrees_turned(&r, &cone, -2.5, (0.0, TAU), (1.0, 1.5), -1.0);
        assert_eq!(turn_of(&cone, -2.5, bounds), -1.0);
        // The far nappe, wholly across: v in [−6, −4] has ρ ∈ [−2.68, −1.72]; there the
        // natural normal points away from the axis, so −3.5 moves towards and across it.
        let bounds = whole((-6.0, -4.0));
        let r = equivalent_surface(&cone, -3.5, bounds).expect("far nappe across");
        agrees_turned(&r, &cone, -3.5, (0.0, TAU), (-6.0, -4.0), -1.0);
    }
}

#[test]
fn every_result_keeps_the_kernel_limits() {
    let frames = [Frame::WORLD, tilted()];
    let mut bases = Vec::new();
    for f in frames {
        bases.push(Surface::Plane(Plane::from_frame(f)));
        bases.push(Surface::Cylinder(Cylinder::new(f, 1.0)));
        bases.push(Surface::Sphere(Sphere::new(f, 1.0)));
        bases.push(Surface::Torus(Torus::new(f, 3.0, 1.0)));
        bases.push(Surface::Torus(Torus::new(f, 0.5, 0.2)));
        for a in [0.5, -0.5, 1.2, -1.2] {
            bases.push(Surface::Cone(Cone::new(f, a, 1.0)));
            bases.push(Surface::Cone(Cone::new(f, a, 0.0)));
        }
    }
    bases.push(revolution(circle_xz(3.0, 1.0, Direction::Y)));
    bases.push(revolution(ellipse_xz(0.5, 1.0, 0.6)));
    bases.push(Surface::Torus(Torus::new(Frame::WORLD, 4.0, 4.0)));
    bases.push(Surface::Torus(Torus::new(Frame::WORLD, 4.0, 2.0)));
    bases.push(extrusion(ellipse_xy(), Direction::Z));
    bases.push(extrusion(circle_xy(1.0, Direction::NEG_Z), Direction::Z));
    let more: Vec<Surface> = bases
        .iter()
        .flat_map(|b| {
            [
                Surface::Offset(OffsetSurface::new(b.clone(), -2.5)),
                trimmed(b.clone(), (0.0, 3.0), (-1.0, 1.0)),
            ]
        })
        .collect();
    bases.extend(more);
    let boundses = [None, whole((-1.0, 1.0)), whole((1.0, 3.0)), whole((-6.0, -4.0)), whole((2.0, 4.0))];
    let mut count = 0;
    for b in &bases {
        for d in [-5.0, -3.0, -1.5, -1.0, -0.7, -0.3, 0.0, 0.3, 0.7, 1.5, 3.0, 5.0] {
            for bounds in boundses {
                if let Some(r) = equivalent_surface(b, d, bounds) {
                    assert_within_limits(&r);
                    count += 1;
                }
            }
        }
    }
    assert!(count > 100, "only {count} results");
}

// ---------------------------------------------------------------------------------------
// K1: torus
// ---------------------------------------------------------------------------------------

#[test]
fn torus_tube_changes() {
    for frame in [Frame::WORLD, tilted()] {
        let tor = Surface::Torus(Torus::new(frame, 3.0, 1.0));
        for (d, r2) in [(0.5, 1.5), (-0.5, 0.5)] {
            let r = equivalent_surface(&tor, d, None).expect("torus");
            match &r {
                Surface::Torus(k) => assert!((k.minor_radius() - r2).abs() < 1e-12 && k.major_radius() == 3.0),
                other => panic!("not a torus: {other:?}"),
            }
            agrees(&r, &tor, d, (0.0, TAU), (0.0, TAU));
        }
    }
}

#[test]
fn torus_through_zero_is_a_half_turned_tube_revolution() {
    for frame in [Frame::WORLD, tilted()] {
        let tor = Surface::Torus(Torus::new(frame, 3.0, 1.0));
        for d in [-1.5, -2.5] {
            let r = equivalent_surface(&tor, d, None).expect("through zero");
            assert!(matches!(r, Surface::Revolution(_)));
            agrees_turned(&r, &tor, d, (0.0, TAU), (0.0, TAU), -1.0);
            assert_eq!(turn_of(&tor, d, None), -1.0);
        }
    }
}

#[test]
fn torus_degenerate_cases_are_none() {
    let tor = Surface::Torus(Torus::new(tilted(), 3.0, 1.0));
    assert_eq!(equivalent_surface(&tor, -1.0, None), None); // tube of radius zero
    assert_eq!(equivalent_surface(&tor, -4.5, None), None); // through zero, then crosses the axis
    assert_eq!(equivalent_surface(&tor, 2.5, None), None); // tube crosses the axis
    assert_eq!(equivalent_surface(&tor, 2.0 + 1e-6, None), None); // crosses by more than LINEAR
}

#[test]
fn torus_tube_just_reaching_the_axis_is_a_horn_torus() {
    // REQUIREMENTS-5: major 4, minor 2, offset +2 gives the torus 4, 4.
    for frame in [Frame::WORLD, tilted()] {
        let tor = Surface::Torus(Torus::new(frame, 4.0, 2.0));
        for d in [2.0, 2.0 + 0.5e-7, 2.0 - 0.5e-7] {
            let r = equivalent_surface(&tor, d, None).expect("horn torus");
            match &r {
                Surface::Torus(k) => {
                    assert_eq!(k.major_radius(), 4.0);
                    assert!((k.minor_radius() - 4.0).abs() <= 1e-7, "minor {}", k.minor_radius());
                    assert!(k.minor_radius() <= k.major_radius());
                }
                other => panic!("not a torus: {other:?}"),
            }
            // Away from v = π, where the tube touches the axis and the normal vanishes.
            agrees(&r, &tor, d, (0.0, TAU), (-2.5, 2.5));
        }
        // The horn torus as a basis: inwards it becomes a ring torus again.
        let horn = Surface::Torus(Torus::new(frame, 4.0, 4.0));
        let r = equivalent_surface(&horn, -1.0, None).expect("from a horn torus");
        assert!(matches!(&r, Surface::Torus(k) if (k.minor_radius() - 3.0).abs() < 1e-12));
        agrees(&r, &horn, -1.0, (0.0, TAU), (-2.5, 2.5));
        assert_eq!(equivalent_surface(&horn, 0.5, None), None);
        // Through zero to a tube that just reaches the axis: the tube circle's revolution,
        // touching the axis at v = 0.
        let r = equivalent_surface(&tor, -6.0, None).expect("through zero to the horn");
        assert!(matches!(r, Surface::Revolution(_)));
        agrees_turned(&r, &tor, -6.0, (0.0, TAU), (0.5, TAU - 0.5), -1.0);
    }
}

// ---------------------------------------------------------------------------------------
// K1: extrusion
// ---------------------------------------------------------------------------------------

fn extrusion(c: Curve, d: Direction) -> Surface {
    Surface::Extrusion(ExtrusionSurface::new(c, d))
}

/// The ellipse centred at (1, 2, 0) in the world XY plane, a = 1 along X, b = 0.5.
fn ellipse_xy() -> Curve {
    Curve::Ellipse(Ellipse::new(Frame::new(Point::new(1.0, 2.0, 0.0), Direction::Z, Direction::X), 1.0, 0.5))
}

fn circle_xy(r: f64, z: Direction) -> Curve {
    Curve::Circle(Circle::new(Frame::new(Point::new(1.0, 2.0, 0.0), z, Direction::X), r))
}

#[test]
fn extruded_line_is_a_parallel_extrusion() {
    let line = Curve::Line(Line::new(Point::new(1.0, 0.0, 0.0), Direction::new(1.0, 1.0, 0.0)));
    for ex in [extrusion(line.clone(), Direction::Z), extrusion(line, Direction::Z).transformed(&tilt())] {
        for d in [0.7, -1.3] {
            let r = equivalent_surface(&ex, d, None).expect("extruded line");
            assert!(matches!(r, Surface::Extrusion(_)));
            agrees(&r, &ex, d, (-2.0, 2.0), (-1.0, 2.0));
            assert_eq!(turn_of(&ex, d, None), 1.0);
        }
    }
}

#[test]
fn extruded_circle_both_orientations_and_through_centre() {
    for z in [Direction::Z, Direction::NEG_Z] {
        for ex in [extrusion(circle_xy(1.0, z), Direction::Z), extrusion(circle_xy(1.0, z), Direction::Z).transformed(&tilt())]
        {
            for d in [0.5, -0.5] {
                let r = equivalent_surface(&ex, d, None).expect("extruded circle");
                agrees(&r, &ex, d, (0.0, TAU), (-1.0, 2.0));
            }
            // The natural normal is outward when the circle's Z is the direction, inward
            // otherwise; 1.5 against it passes the centre: radius 0.5, normal reversed.
            let outward = if z == Direction::Z { 1.0 } else { -1.0 };
            let d = -1.5 * outward;
            let r = equivalent_surface(&ex, d, None).expect("past the centre");
            match &r {
                Surface::Extrusion(e) => match e.basis() {
                    Curve::Circle(k) => assert!((k.radius() - 0.5).abs() < 1e-12),
                    other => panic!("not a circle: {other:?}"),
                },
                other => panic!("not an extrusion: {other:?}"),
            }
            agrees_turned(&r, &ex, d, (0.0, TAU), (-1.0, 2.0), -1.0);
            assert_eq!(turn_of(&ex, d, None), -1.0);
            // Shrunk to a point: the extrusion of a point is a line.
            assert_eq!(equivalent_surface(&ex, -outward, None), None);
        }
    }
}

#[test]
fn extruded_ellipse() {
    for ex in [extrusion(ellipse_xy(), Direction::Z), extrusion(ellipse_xy(), Direction::Z).transformed(&tilt())] {
        // Smallest radius of curvature b²/a = 0.25: both offsets stay unfolded.
        for d in [0.2, -0.2] {
            let r = equivalent_surface(&ex, d, None).expect("extruded ellipse");
            agrees(&r, &ex, d, (0.0, TAU), (-1.0, 2.0));
            let r = equivalent_surface(&ex, d, Some((0.5, 2.0, -1.0, 1.0))).expect("bounded");
            agrees(&r, &ex, d, (0.5, 2.0), (-1.0, 1.0));
        }
        // Inwards by 0.4 the offset folds near the ends of the major axis (u near 0, π):
        // the points are still right; the normal is kept near u = π/2 and reversed at u = 0.
        let r = equivalent_surface(&ex, -0.4, None).expect("folded");
        assert_eq!(turn_of(&ex, -0.4, None), 0.0);
        agrees_turned(&r, &ex, -0.4, (1.2, 1.9), (-1.0, 1.0), 1.0);
        agrees_turned(&r, &ex, -0.4, (-0.1, 0.1), (-1.0, 1.0), -1.0);
        // Bounds that keep clear of the folds.
        assert_eq!(turn_of(&ex, -0.4, Some((1.2, 1.9, -1.0, 1.0))), 1.0);
    }
}

#[test]
fn extruded_offset_curve_merges_offsets() {
    for dir in [Direction::Z, Direction::NEG_Z] {
        let c = Curve::Offset(OffsetCurve::new(ellipse_xy(), 0.1, dir));
        let ex = extrusion(c, Direction::Z);
        // With direction −Z the curve is 0.1 inside the ellipse; −0.1 more stays clear of
        // the curvature radius 0.25, and +0.1 brings it back onto the ellipse itself.
        for d in [0.1, -0.1] {
            let r = equivalent_surface(&ex, d, None).expect("offset curve extrusion");
            match &r {
                Surface::Extrusion(e) => match e.basis() {
                    Curve::Offset(o) => assert!(matches!(o.basis(), Curve::Ellipse(_)), "not merged"),
                    Curve::Ellipse(_) => {}
                    other => panic!("unexpected curve {other:?}"),
                },
                other => panic!("not an extrusion: {other:?}"),
            }
            agrees(&r, &ex, d, (0.0, TAU), (-1.0, 1.0));
        }
    }
}

#[test]
fn other_extrusions_are_none() {
    // A line along the direction (degenerate), a slanted line, a circle out of the plane
    // across the direction, an offset curve whose direction is not the extrusion's.
    let along = Curve::Line(Line::new(Point::ORIGIN, Direction::Z));
    let slanted = Curve::Line(Line::new(Point::ORIGIN, Direction::new(1.0, 0.0, 1.0)));
    let tilted_circle = Curve::Circle(Circle::new(Frame::new(Point::ORIGIN, Direction::new(0.0, 1.0, 1.0), Direction::X), 1.0));
    let off = Curve::Offset(OffsetCurve::new(ellipse_xy(), 0.1, Direction::X));
    for c in [along, slanted, tilted_circle, off] {
        let ex = extrusion(c, Direction::Z);
        assert_eq!(equivalent_surface(&ex, 0.3, None), None);
        assert_eq!(equivalent_surface(&ex, 0.0, None), Some(ex.clone()));
    }
}

#[test]
fn nested_and_trimmed_extrusions() {
    let ex = extrusion(ellipse_xy(), Direction::Z);
    let nested = Surface::Offset(OffsetSurface::new(ex.clone(), 0.1));
    let r = equivalent_surface(&nested, 0.05, None).expect("nested extrusion");
    agrees(&r, &ex, 0.15, (0.0, TAU), (-1.0, 1.0));
    loosely_agrees(&r, &Surface::Offset(OffsetSurface::new(nested.clone(), 0.05)), (0.0, TAU), (-1.0, 1.0));
    let trim = trimmed(ex.clone(), (0.5, 2.0), (-1.0, 1.0));
    let r = equivalent_surface(&trim, -0.4, None).expect("trimmed clear of the folds");
    assert!(matches!(r, Surface::Trimmed(_)));
    agrees(&r, &trim, -0.4, (1.2, 1.9), (-1.0, 1.0));
    assert_eq!(turn_of(&trim, -0.4, None), 1.0);
}

// ---------------------------------------------------------------------------------------
// K1: revolution
// ---------------------------------------------------------------------------------------

#[test]
fn revolved_line_parallel_to_tilted_axis() {
    let axis = Axis::new(Point::new(1.0, 2.0, 3.0), Direction::new(1.0, 1.0, 0.0));
    let line = Curve::Line(Line::new(Point::new(1.0, 2.0, 5.0), Direction::new(1.0, 1.0, 0.0)));
    let rev = Surface::Revolution(RevolutionSurface::new(line, axis));
    for d in [0.5, -1.0] {
        let r = equivalent_surface(&rev, d, None).expect("cylinder-like");
        agrees(&r, &rev, d, (0.0, TAU), (-2.0, 2.0));
    }
    // Across the axis: the line on the other side, normal reversed.
    let r = equivalent_surface(&rev, -2.5, None).expect("across the axis");
    agrees_turned(&r, &rev, -2.5, (0.0, TAU), (-2.0, 2.0), -1.0);
    assert_eq!(turn_of(&rev, -2.5, None), -1.0);
    // Onto the axis: degenerate.
    assert_eq!(equivalent_surface(&rev, -2.0, None), None);
}

#[test]
fn revolved_slanted_line_needs_bounds() {
    let line = Curve::Line(Line::new(Point::new(1.0, 0.0, 0.0), Direction::new(1.0, 0.0, 1.0)));
    let rev = revolution(line);
    assert_eq!(equivalent_surface(&rev, 0.3, None), None); // crosses the axis at t ≈ −1.41
    for d in [0.3, -0.2] {
        let r = equivalent_surface(&rev, d, whole((-1.0, 2.0))).expect("one side");
        agrees(&r, &rev, d, (0.0, TAU), (-1.0, 2.0));
    }
}

#[test]
fn revolved_circle_both_plane_orientations() {
    for z in [Direction::Y, Direction::NEG_Y] {
        let rev = revolution(circle_xz(3.0, 1.0, z));
        for d in [0.4, -0.4] {
            let r = equivalent_surface(&rev, d, None).expect("torus-like");
            agrees(&r, &rev, d, (0.0, TAU), (0.0, TAU));
        }
        let outward = if rev.normal(0.0, 0.0).unwrap().x() > 0.0 { 1.0 } else { -1.0 };
        // Outwards by 2.5 the circle of radius 3.5 about (3, 0) straddles the axis.
        assert_eq!(equivalent_surface(&rev, 2.5 * outward, None), None);
        // Inwards by 2.5 it passes its centre: radius 1.5, normal reversed.
        let d = -2.5 * outward;
        let r = equivalent_surface(&rev, d, None).expect("past the centre");
        agrees_turned(&r, &rev, d, (0.0, TAU), (0.0, TAU), -1.0);
        assert_eq!(turn_of(&rev, d, None), -1.0);
    }
}

#[test]
fn revolved_ellipse_crossing_the_axis() {
    // ρ = 0.5 + cos t: crosses the axis for t in (2π/3, 4π/3).
    let rev = revolution(ellipse_xz(0.5, 1.0, 0.6));
    assert_eq!(equivalent_surface(&rev, 0.3, None), None);
    assert_eq!(equivalent_surface(&rev, -0.25, None), None);
    for d in [0.3, -0.25] {
        let r = equivalent_surface(&rev, d, whole((-1.5, 1.5))).expect("one side");
        agrees(&r, &rev, d, (0.0, TAU), (-1.5, 1.5));
    }
    // Bounds that include the crossing.
    assert_eq!(equivalent_surface(&rev, 0.3, whole((1.0, 3.0))), None);
}

#[test]
fn revolved_ellipse_on_either_side_and_tilted() {
    for cx in [3.0, -3.0] {
        let rev = revolution(ellipse_xz(cx, 1.0, 0.5));
        for d in [0.2, -0.2] {
            let r = equivalent_surface(&rev, d, None).expect("ellipse revolution");
            agrees(&r, &rev, d, (0.0, TAU), (0.0, TAU));
            let tilted_rev = rev.transformed(&tilt());
            let r = equivalent_surface(&tilted_rev, d, None).expect("tilted");
            agrees(&r, &tilted_rev, d, (0.0, TAU), (0.0, TAU));
        }
    }
    // An inward offset past the smallest radius of curvature b²/a = 0.25 folds the meridian
    // near the ends of the major axis; the offset curve still gives the offset points.
    let rev = revolution(ellipse_xz(3.0, 1.0, 0.5));
    let toward_centre = {
        // Which sign points into the ellipse depends on the normal; find it.
        let n = rev.normal(0.0, 0.0).unwrap();
        if n.x() > 0.0 { -0.4 } else { 0.4 }
    };
    let r = equivalent_surface(&rev, toward_centre, None).expect("folded");
    assert_eq!(turn_of(&rev, toward_centre, None), 0.0);
    // Away from the folds (curvature radius ≥ 1.7 there) the normal is kept; past the
    // folds, around t = 0, the offset runs backwards and the normal is reversed.
    agrees_turned(&r, &rev, toward_centre, (0.0, TAU), (1.2, 1.9), 1.0);
    agrees_turned(&r, &rev, toward_centre, (0.0, TAU), (-0.1, 0.1), -1.0);
}

#[test]
fn revolved_offset_curve_merges_offsets() {
    let meridian = Curve::Offset(OffsetCurve::new(ellipse_xz(3.0, 1.0, 0.5), 0.1, Direction::Y));
    let rev = revolution(meridian);
    for d in [0.2, -0.15] {
        let r = equivalent_surface(&rev, d, None).expect("offset meridian");
        if let Surface::Revolution(rs) = &r {
            if let Curve::Offset(o) = rs.basis() {
                assert!(matches!(o.basis(), Curve::Ellipse(_)), "offsets not merged");
            }
        } else {
            panic!("not a revolution");
        }
        agrees(&r, &rev, d, (0.0, TAU), (0.0, TAU));
    }
}

// ---------------------------------------------------------------------------------------
// K1: trimmed and nested
// ---------------------------------------------------------------------------------------

fn trimmed(basis: Surface, u: (f64, f64), v: (f64, f64)) -> Surface {
    Surface::Trimmed(TrimmedSurface::new(basis, u.0, u.1, v.0, v.1))
}

#[test]
fn trimmed_crossing_ellipse_revolution() {
    let rev = revolution(ellipse_xz(0.5, 1.0, 0.6));
    let trim = trimmed(rev, (0.0, TAU), (-1.2, 1.2));
    for d in [0.3, -0.25] {
        let r = equivalent_surface(&trim, d, None).expect("trimmed");
        match &r {
            Surface::Trimmed(t) => assert_eq!((t.bounds().0, t.bounds().1, t.bounds().2, t.bounds().3), (0.0, TAU, -1.2, 1.2)),
            other => panic!("not trimmed: {other:?}"),
        }
        agrees(&r, &trim, d, (0.0, TAU), (-1.2, 1.2));
    }
}

#[test]
fn trimmed_cylinder() {
    let trim = trimmed(Surface::Cylinder(Cylinder::new(tilted(), 2.0)), (0.0, 3.0), (-1.0, 1.0));
    let r = equivalent_surface(&trim, 0.5, None).expect("trimmed cylinder");
    agrees(&r, &trim, 0.5, (0.0, 3.0), (-1.0, 1.0));
}

/// Literal nested offset surfaces carry finite-difference noise of about 1e-4, so they are
/// compared loosely; the exact comparison is with the core surface and the summed offset.
fn loosely_agrees(result: &Surface, nested: &Surface, u: (f64, f64), v: (f64, f64)) {
    for (s, t) in grid(u, v, 8) {
        let (p, q) = (result.point(s, t), nested.point(s, t));
        assert!(p.distance(q) < 1e-3, "({s}, {t}): {p:?} vs {q:?}");
    }
}

#[test]
fn nested_offsets_add_up() {
    let cyl = Surface::Cylinder(Cylinder::new(tilted(), 2.0));
    let nested = Surface::Offset(OffsetSurface::new(cyl.clone(), 0.5));
    let r = equivalent_surface(&nested, 0.25, None).expect("nested cylinder");
    match &r {
        Surface::Cylinder(k) => assert!((k.radius() - 2.75).abs() < 1e-12),
        other => panic!("not a cylinder: {other:?}"),
    }
    agrees(&r, &cyl, 0.75, (0.0, TAU), (-1.0, 1.0));
    let twice = Surface::Offset(OffsetSurface::new(nested.clone(), 0.25));
    loosely_agrees(&r, &twice, (0.0, TAU), (-1.0, 1.0));

    // Back to the core.
    assert_eq!(equivalent_surface(&nested, -0.5, None), Some(cyl.clone()));

    // An ellipse revolution offset twice.
    let rev = revolution(ellipse_xz(3.0, 1.0, 0.5));
    let nested = Surface::Offset(OffsetSurface::new(rev.clone(), 0.1));
    let r = equivalent_surface(&nested, 0.1, None).expect("nested revolution");
    agrees(&r, &rev, 0.2, (0.0, TAU), (0.0, TAU));
    loosely_agrees(&r, &Surface::Offset(OffsetSurface::new(nested.clone(), 0.1)), (0.0, TAU), (0.0, TAU));
}

#[test]
fn nested_offsets_through_centre() {
    // Inner offset through the axis of a cylinder reverses the normal, so the outer offset
    // goes the other way: points at −2·e(u), then 1 further along −e(u), i.e. −3·e(u).
    let cyl = Surface::Cylinder(Cylinder::new(tilted(), 1.0));
    let nested = Surface::Offset(OffsetSurface::new(cyl.clone(), -3.0));
    let r = equivalent_surface(&nested, 1.0, None).expect("nested through axis");
    match &r {
        Surface::Cylinder(k) => assert!((k.radius() - 3.0).abs() < 1e-12),
        other => panic!("not a cylinder: {other:?}"),
    }
    agrees_turned(&r, &cyl, -4.0, (0.0, TAU), (-1.0, 1.0), -1.0);
    // (No comparison with the kernel's own nested offset surface here: its constructor folds
    // an offset of an offset into one offset of the basis, the distances added, as STEP
    // defines offset surfaces, so through the axis it is another surface.)
    // Relative to the nested basis (whose normal is already reversed) the normal is kept.
    assert_eq!(turn_of(&nested, 1.0, None), 1.0);
    // −2·e(u) moved by −1.5 along −e(u) is −0.5·e(u): still across the axis.
    let r = equivalent_surface(&nested, -1.5, None).expect("nested back towards the axis");
    agrees_turned(&r, &cyl, -1.5, (0.0, TAU), (-1.0, 1.0), -1.0);
    // −2·e(u) moved by −2.5 along −e(u) is +0.5·e(u): back on the core's side.
    let r = equivalent_surface(&nested, -2.5, None).expect("nested back over the axis");
    agrees(&r, &cyl, -0.5, (0.0, TAU), (-1.0, 1.0));

    // Through the centre of a sphere the normal is kept, so the offsets add.
    let sph = Surface::Sphere(Sphere::new(tilted(), 1.0));
    let nested = Surface::Offset(OffsetSurface::new(sph.clone(), -3.0));
    let r = equivalent_surface(&nested, 1.0, None).expect("nested sphere");
    agrees(&r, &sph, -2.0, (0.0, TAU), (-1.4, 1.4));
}

#[test]
fn trimmed_offset_and_offset_of_trimmed() {
    let cyl = Surface::Cylinder(Cylinder::new(tilted(), 2.0));
    let inner = trimmed(Surface::Offset(OffsetSurface::new(cyl.clone(), 0.5)), (0.0, 3.0), (-1.0, 1.0));
    let r = equivalent_surface(&inner, 0.25, None).expect("trimmed offset");
    agrees(&r, &cyl, 0.75, (0.0, 3.0), (-1.0, 1.0));
    let outer = Surface::Offset(OffsetSurface::new(trimmed(cyl.clone(), (0.0, 3.0), (-1.0, 1.0)), 0.5));
    let r = equivalent_surface(&outer, 0.25, None).expect("offset of trimmed");
    assert!(matches!(r, Surface::Trimmed(_)));
    agrees(&r, &cyl, 0.75, (0.0, 3.0), (-1.0, 1.0));
}

/// The offset map (u, v) -> basis(u, v) + d · normal(u, v), evaluated directly.
struct OffsetMap<'a> {
    basis: &'a Surface,
    d: f64,
}

impl OffsetMap<'_> {
    fn point(&self, u: f64, v: f64) -> Point {
        let n = self.basis.normal(u, v).map(Vector::from).unwrap_or(Vector::new(0.0, 0.0, 0.0));
        self.basis.point(u, v) + n * self.d
    }

    /// The map's natural normal, by central differences.
    fn normal(&self, u: f64, v: f64) -> Option<Direction> {
        let h = 1e-6 * (1.0 + u.abs().max(v.abs()));
        let du = self.point(u + h, v) - self.point(u - h, v);
        let dv = self.point(u, v + h) - self.point(u, v - h);
        let n = du.cross(dv);
        (n.length() > 1e-14).then(|| Direction::from_vector(n))
    }
}
