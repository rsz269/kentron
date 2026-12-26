//! Projecting curves onto planes and surfaces.

use crate::math::{AffineTransform, AffineTransformable, Direction, Direction2, Frame, Frame2, Matrix3, Point, Point2, Vector, Vector2};
use crate::tolerance::ANGULAR;

use super::curve::{Circle, Curve, Ellipse, Hyperbola, Line, OffsetCurve, Parabola, TrimmedCurve};
use super::{ParametricCurve, ParametricSurface};
use super::curve2::{BSplineCurve2, Circle2, Curve2, Ellipse2, Line2};
use super::surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

/// Projects `curve` onto `plane` along `direction`. Conics stay conics of the same kind
/// where possible (a projected trimmed curve stays trimmed); other curves become
/// B-splines. With `keep_parametrization`, the result has the same parametrization as
/// `curve`. `None` if `direction` is parallel to the plane.
pub fn curve_on_plane(
    curve: &Curve,
    plane: &Plane,
    direction: Direction,
    keep_parametrization: bool,
) -> Option<Curve> {
    let n = Vector::from(plane.normal());
    let d = Vector::from(direction);
    let dn = d.dot(n);
    if dn.abs() <= ANGULAR {
        return None;
    }
    // P -> P - ((P - O)·n / (d·n)) d.
    let column = |e: Vector| e - d * (e.dot(n) / dn);
    let (cx, cy, cz) = (column(Vector::new(1.0, 0.0, 0.0)), column(Vector::new(0.0, 1.0, 0.0)), column(Vector::new(0.0, 0.0, 1.0)));
    let matrix = Matrix3::from_rows([[cx.x, cy.x, cz.x], [cx.y, cy.y, cz.y], [cx.z, cy.z, cz.z]]);
    let translation = d * ((plane.origin() - Point::ORIGIN).dot(n) / dn);
    let map = AffineTransform::new(matrix, translation);
    let (projected, reparametrization) = project_affine(curve, &map)?;
    if keep_parametrization && reparametrization.0 == 1.0 && reparametrization.1 != 0.0 {
        // A circle takes the shift of the parameter by turning its frame.
        if let Some(turned) = turned_circle(&projected, reparametrization.1) {
            return Some(turned);
        }
    }
    if keep_parametrization && reparametrization != (1.0, 0.0) {
        // The same parameters: a B-spline of the curve, projected pole by pole.
        let (a, b) = (curve.first_parameter(), curve.last_parameter());
        if !(a.is_finite() && b.is_finite() && a.abs() < 1e50 && b.abs() < 1e50) {
            return None;
        }
        let options = super::convert::CurveApproximationOptions { tolerance: crate::tolerance::LINEAR, ..Default::default() };
        let bspline = super::convert::approximate_curve(curve, &options)?.curve;
        return Some(Curve::BSpline(bspline.affine_transformed(&map)));
    }
    Some(projected)
}

/// A circle (or a trimmed one) `c` as the circle whose point at `t` is `c`'s at `t + shift`
/// (its frame turned by `shift`); `None` for another curve.
fn turned_circle(c: &Curve, shift: f64) -> Option<Curve> {
    match c {
        Curve::Circle(circle) => {
            let f = circle.frame();
            let (sin, cos) = shift.sin_cos();
            let x = Vector::from(f.x()) * cos + Vector::from(f.y()) * sin;
            Some(Curve::Circle(Circle::new(Frame::new(f.origin(), f.z(), Direction::try_from_vector(x)?), circle.radius())))
        }
        Curve::Trimmed(t) => {
            let (a, b) = t.range();
            Some(Curve::Trimmed(TrimmedCurve::new(turned_circle(t.basis(), shift)?, a - shift, b - shift)))
        }
        _ => None,
    }
}

/// The image of `curve` under the affine map `map`, as a curve of the same kind where
/// possible, with the parameter change `(scale, shift)`: the image of the point at `t` is
/// at `scale·t + shift`.
fn project_affine(curve: &Curve, map: &AffineTransform) -> Option<(Curve, (f64, f64))> {
    let point = |p: Point| map.transform_point(p);
    let vector = |v: Vector| map.transform_vector(v);
    let frame_of = |o: Point, x: Vector, y: Vector| {
        let z = Direction::try_from_vector(x.cross(y))?;
        Some(Frame::new(o, z, Direction::try_from_vector(x)?))
    };
    match curve {
        Curve::Line(l) => {
            let v = vector(Vector::from(l.direction));
            let scale = v.length();
            let dir = Direction::try_from_vector(v)?;
            Some((Curve::Line(Line::new(point(l.origin), dir)), (scale, 0.0)))
        }
        Curve::Circle(c) => {
            let f = c.frame();
            ellipse_from(point(f.origin()), vector(Vector::from(f.x()) * c.radius()), vector(Vector::from(f.y()) * c.radius()))
        }
        Curve::Ellipse(c) => {
            let f = c.frame();
            ellipse_from(point(f.origin()), vector(Vector::from(f.x()) * c.major_radius()), vector(Vector::from(f.y()) * c.minor_radius()))
        }
        Curve::Hyperbola(h) => {
            // O + a cosh t + b sinh t, with conjugate semi-diameters a and b made
            // perpendicular by a shift of the parameter.
            let f = h.frame();
            let a = vector(Vector::from(f.x()) * h.major_radius());
            let b = vector(Vector::from(f.y()) * h.minor_radius());
            let delta = 0.5 * (-2.0 * a.dot(b) / (a.dot(a) + b.dot(b))).atanh();
            let (sh, ch) = (delta.sinh(), delta.cosh());
            let (a2, b2) = (a * ch + b * sh, a * sh + b * ch);
            let frame = frame_of(point(f.origin()), a2, b2)?;
            Some((Curve::Hyperbola(Hyperbola::new(frame, a2.length(), b2.length())), (1.0, -delta)))
        }
        Curve::Parabola(pa) => {
            // O + t²/(4F) X + t Y, mapped: O' + t² x / (4F) + t y. With y = alpha x^ + beta m
            // (m perpendicular to x), s = |beta| t, completing the square.
            let f = pa.frame();
            let x = vector(Vector::from(f.x()));
            let y = vector(Vector::from(f.y()));
            let xl = x.length();
            let axis = Direction::try_from_vector(x)?;
            let alpha = y.dot(Vector::from(axis));
            let side = y - Vector::from(axis) * alpha;
            let beta = side.length();
            if beta <= 1e-15 * y.length().max(1.0) {
                return None;
            }
            let m = side * (1.0 / beta);
            // Along the axis: c s² + (alpha / beta) s, with c = |x| / (4 F beta²).
            let c = xl / (4.0 * pa.focal() * beta * beta);
            let k = alpha / beta;
            let shift = k / (2.0 * c);
            let vertex = point(f.origin()) + Vector::from(axis) * (-k * k / (4.0 * c)) + m * (-shift);
            let frame = frame_of(vertex, Vector::from(axis), m)?;
            Some((Curve::Parabola(Parabola::new(frame, 1.0 / (4.0 * c))), (beta, shift)))
        }
        Curve::Trimmed(t) => {
            let (projected, (scale, shift)) = project_affine(t.basis(), map)?;
            let (a, b) = t.range();
            let (a, b) = (scale * a + shift, scale * b + shift);
            Some((Curve::Trimmed(TrimmedCurve::new(projected, a.min(b), a.max(b))), (scale, shift)))
        }
        Curve::BSpline(b) => Some((Curve::BSpline(b.affine_transformed(map)), (1.0, 0.0))),
        Curve::Bezier(b) => Some((Curve::Bezier(b.affine_transformed(map)), (1.0, 0.0))),
        // Projected along its offset direction onto a plane across it, an offset curve is
        // the offset of its projected basis: the offset vector, across the direction, is
        // kept, and so is the cross product of the tangent with the direction.
        Curve::Offset(o) if is_orthogonal_projection_along(map, o.direction()) => {
            let (basis, reparametrization) = project_affine(o.basis(), map)?;
            Some((Curve::Offset(OffsetCurve::new(basis, o.offset(), o.direction())), reparametrization))
        }
        other => {
            let (a, b) = (other.first_parameter(), other.last_parameter());
            if !(a.is_finite() && b.is_finite() && a.abs() < 1e50 && b.abs() < 1e50) {
                return None;
            }
            let bspline = super::convert::curve_to_bspline(other).or_else(|| {
                let options = super::convert::CurveApproximationOptions { tolerance: crate::tolerance::LINEAR, ..Default::default() };
                super::convert::approximate_curve(other, &options).map(|x| x.curve)
            })?;
            Some((Curve::BSpline(bspline.affine_transformed(map)), (1.0, 0.0)))
        }
    }
}

/// Whether `map` (on vectors) is the orthogonal projection along `d`: `d` is sent to zero
/// and vectors across it are kept.
fn is_orthogonal_projection_along(map: &AffineTransform, d: Direction) -> bool {
    let frame = Frame::from_z(Point::ORIGIN, d);
    let kept = |e: Direction| (map.transform_vector(Vector::from(e)) - Vector::from(e)).length() <= ANGULAR;
    map.transform_vector(Vector::from(d)).length() <= ANGULAR && kept(frame.x()) && kept(frame.y())
}

/// The ellipse (or circle) `o + a cos t + b sin t`, and the parameter change to its
/// principal frame.
fn ellipse_from(o: Point, a: Vector, b: Vector) -> Option<(Curve, (f64, f64))> {
    // Principal axes at t = delta: tan 2·delta = 2 a·b / (|a|² - |b|²).
    let mut delta = 0.5 * (2.0 * a.dot(b)).atan2(a.dot(a) - b.dot(b));
    let (sin, cos) = delta.sin_cos();
    let (mut a2, mut b2) = (a * cos + b * sin, b * cos - a * sin);
    if a2.length() < b2.length() {
        // The major axis a quarter turn on.
        (a2, b2) = (b2, -a2);
        delta += std::f64::consts::FRAC_PI_2;
    }
    let z = Direction::try_from_vector(a.cross(b))?;
    let frame = Frame::new(o, z, Direction::try_from_vector(a2)?);
    // The frame's y must be along b2 (a2 × b2 has the orientation of a × b).
    let (major, minor) = (a2.length(), b2.length());
    let curve = if (major - minor).abs() <= 1e-12 * major {
        Curve::Circle(Circle::new(frame, major))
    } else {
        Curve::Ellipse(Ellipse::new(frame, major, minor))
    };
    Some((curve, (1.0, -delta)))
}

/// The exact curve in `surface`'s parameter space of a curve lying on an elementary
/// surface, when it is analytic: e.g. a circle around a cone's or cylinder's axis maps to
/// a line `v = const` (with direction `-u` if the circle runs the other way round). `None`
/// if there is no such representation.
pub fn analytic_pcurve(curve: &Curve, surface: &Surface) -> Option<Curve2> {
    match surface {
        Surface::Plane(plane) => curve_on_plane_parameters(curve, plane),
        Surface::Cylinder(cylinder) => curve_on_cylinder_parameters(curve, cylinder),
        Surface::Sphere(sphere) => curve_on_sphere_parameters(curve, sphere),
        Surface::Cone(cone) => curve_on_cone_parameters(curve, cone),
        Surface::Torus(torus) => curve_on_torus_parameters(curve, torus),
        // Others (surfaces of revolution, ...) have no closed form here yet.
        _ => None,
    }
}

/// The direction about which a circle turns as its parameter grows: its frame's Z, or the
/// opposite for a left-handed (reflected) frame.
fn circle_axis(c: &crate::geometry::curve::Circle) -> Vector {
    Vector::from(c.frame().x()).cross(Vector::from(c.frame().y()))
}

/// `v = const` lines of circles about the axis, `u = const` lines of generators.
fn curve_on_cylinder_parameters(curve: &Curve, cylinder: &Cylinder) -> Option<Curve2> {
    let f = cylinder.frame();
    let z = Vector::from(f.z());
    let tol = crate::tolerance::LINEAR;
    let line = |o: (f64, f64), d: (f64, f64)| Some(Curve2::Line(Line2::new(Point2::new(o.0, o.1), Direction2::new(d.0, d.1))));
    match curve {
        Curve::Line(l) => {
            let along = Vector::from(l.direction).dot(z);
            if (along.abs() - 1.0).abs() > ANGULAR.sqrt() || (cylinder_distance(cylinder, l.origin)).abs() > tol {
                return None;
            }
            let (u, v) = cylinder.parameters(l.origin);
            line((u, v), (0.0, along.signum()))
        }
        Curve::Circle(c) => {
            let normal = circle_axis(c).dot(z);
            let v = (c.center() - f.origin()).dot(z);
            let on_axis = (c.center() - f.origin()) - z * v;
            if (normal.abs() - 1.0).abs() > ANGULAR.sqrt() || on_axis.length() > tol || (c.radius() - cylinder.radius()).abs() > tol {
                return None;
            }
            let (u0, _) = cylinder.parameters(c.center() + Vector::from(c.frame().x()) * c.radius());
            line((u0, v), (normal.signum(), 0.0))
        }
        _ => None,
    }
}

/// `v = const` lines of parallels, `u = const` lines of meridians whose frame starts on
/// the equator and turns towards a pole (valid over latitudes in `[-π/2, π/2]`).
/// [`analytic_pcurve`] for the curve over `first..last`: on a sphere, a meridian's line
/// shifted by whole turns to lie within the sphere's latitudes there; `None` where it
/// cannot (the curve passing over a pole).
pub fn analytic_pcurve_on_range(curve: &Curve, surface: &Surface, first: f64, last: f64) -> Option<Curve2> {
    let pcurve = analytic_pcurve(curve, surface)?;
    let Surface::Sphere(_) = surface else { return Some(pcurve) };
    let half = std::f64::consts::FRAC_PI_2 + 1e-9;
    let (a, b) = (pcurve.point(first).y, pcurve.point(last).y);
    let turn = std::f64::consts::TAU;
    let shift = -((0.5 * (a + b)) / turn).round() * turn;
    if (a + shift).abs() <= half && (b + shift).abs() <= half {
        return Some(if shift == 0.0 { pcurve } else { crate::math::Transformable2::transformed(&pcurve, &crate::math::Transform2::translation(crate::math::Vector2::new(0.0, shift))) });
    }
    // (A meridian's arc on its far half: the same points at the opposite longitude, the
    // latitude mirrored, (u + π, π - v).)
    let Curve2::Line(line) = &pcurve else { return None };
    let (o, d) = (line.origin, line.direction);
    if d.x().abs() > 1e-12 {
        return None;
    }
    let mirrored = |v: f64| std::f64::consts::PI - v;
    let (ma, mb) = (mirrored(a), mirrored(b));
    let shift = -((0.5 * (ma + mb)) / turn).round() * turn;
    if (ma + shift).abs() > half || (mb + shift).abs() > half {
        return None;
    }
    let u = o.x + std::f64::consts::PI;
    Some(Curve2::Line(Line2::new(Point2::new(u, mirrored(o.y) + shift), Direction2::new(0.0, -d.y()))))
}

fn curve_on_sphere_parameters(curve: &Curve, sphere: &Sphere) -> Option<Curve2> {
    let f = sphere.frame();
    let z = Vector::from(f.z());
    let tol = crate::tolerance::LINEAR;
    let Curve::Circle(c) = curve else { return None };
    let line = |o: (f64, f64), d: (f64, f64)| Some(Curve2::Line(Line2::new(Point2::new(o.0, o.1), Direction2::new(d.0, d.1))));
    let (cx, cy) = (Vector::from(c.frame().x()), Vector::from(c.frame().y()));
    let cz = circle_axis(c);
    let offset = c.center() - f.origin();
    let normal = cz.dot(z);
    if (normal.abs() - 1.0).abs() <= ANGULAR.sqrt() {
        // A parallel: centered on the axis, at the latitude of its points.
        let height = offset.dot(z);
        if (offset - z * height).length() > tol || (height.hypot(c.radius()) - sphere.radius()).abs() > tol {
            return None;
        }
        let (u0, v) = sphere.parameters(c.center() + cx * c.radius());
        return line((u0, v), (normal.signum(), 0.0));
    }
    // A meridian: a great circle through the poles, starting on the equator.
    let starts_on_equator = cx.dot(z).abs() <= ANGULAR.sqrt() && (cy.dot(z).abs() - 1.0).abs() <= ANGULAR.sqrt();
    if offset.length() > tol || (c.radius() - sphere.radius()).abs() > tol || !starts_on_equator {
        return None;
    }
    let (u0, _) = sphere.parameters(c.center() + cx * c.radius());
    line((u0, 0.0), (0.0, cy.dot(z).signum()))
}

/// `v = const` lines of parallels (circles about the axis), `u = const` lines of meridians
/// (the tube's own circles, in planes through the axis). Not on a spindle torus (its
/// parameters ambiguous about the axis).
fn curve_on_torus_parameters(curve: &Curve, torus: &Torus) -> Option<Curve2> {
    let f = torus.frame();
    let z = Vector::from(f.z());
    let tol = crate::tolerance::LINEAR;
    let (big, small) = (torus.major_radius(), torus.minor_radius());
    if !(big > small + tol) {
        return None;
    }
    let Curve::Circle(c) = curve else { return None };
    let line = |o: (f64, f64), d: (f64, f64)| Some(Curve2::Line(Line2::new(Point2::new(o.0, o.1), Direction2::new(d.0, d.1))));
    let (cx, cy) = (Vector::from(c.frame().x()), Vector::from(c.frame().y()));
    let cz = circle_axis(c);
    let offset = c.center() - f.origin();
    let height = offset.dot(z);
    let start = c.center() + cx * c.radius();
    let normal = cz.dot(z);
    if (normal.abs() - 1.0).abs() <= ANGULAR.sqrt() {
        // A parallel: centered on the axis, its radius and height those of one latitude of
        // the tube.
        if (offset - z * height).length() > tol || (c.radius() - big).hypot(height) - small > tol || (c.radius() - big).hypot(height) - small < -tol {
            return None;
        }
        let (u0, v) = torus.parameters(start);
        return line((u0, v), (normal.signum(), 0.0));
    }
    // A meridian: in the plane through the axis, about the tube's centre there.
    let radial = offset - z * height;
    let rho = radial.length();
    if height.abs() > tol || (rho - big).abs() > tol || (c.radius() - small).abs() > tol || cz.dot(radial).abs() > ANGULAR.sqrt() * rho || normal.abs() > ANGULAR.sqrt() {
        return None;
    }
    let (u, v0) = torus.parameters(start);
    // (Round the tube the way v grows, or against it.)
    let out = radial * (1.0 / rho);
    let tangent = out * -v0.sin() + z * v0.cos();
    let along = cy.dot(tangent);
    if (along.abs() - 1.0).abs() > ANGULAR.sqrt() {
        return None;
    }
    line((u, v0), (0.0, along.signum()))
}

/// `v = const` lines of circles about the axis, `u = const` lines of generators.
fn curve_on_cone_parameters(curve: &Curve, cone: &Cone) -> Option<Curve2> {
    let f = cone.frame();
    let z = Vector::from(f.z());
    let tol = crate::tolerance::LINEAR;
    let (sin, cos) = cone.semi_angle_sin_cos();
    let line = |o: (f64, f64), d: (f64, f64)| Some(Curve2::Line(Line2::new(Point2::new(o.0, o.1), Direction2::new(d.0, d.1))));
    let on_cone = |p: Point| {
        let (u, v) = cone.parameters(p);
        let _ = u;
        let d = p - f.origin();
        let h = d.dot(z);
        let radial = (d - z * h).length();
        ((radial - cone.radius()) * cos - h * sin).abs() <= tol && v.is_finite()
    };
    match curve {
        Curve::Line(l) => {
            // A generator: away from the apex, its direction is ±D(u).
            let (u, v) = cone.parameters(l.origin);
            let d = Vector::from(l.direction);
            let generator = (Vector::from(f.x()) * u.cos() + Vector::from(f.y()) * u.sin()) * sin + z * cos;
            let along = d.dot(generator);
            if (along.abs() - 1.0).abs() > ANGULAR.sqrt() || !on_cone(l.origin) || cone.apex().distance(l.origin) <= tol {
                return None;
            }
            line((u, v), (0.0, along.signum()))
        }
        Curve::Circle(c) => {
            let normal = circle_axis(c).dot(z);
            let offset = c.center() - f.origin();
            let h = offset.dot(z);
            let start = c.center() + Vector::from(c.frame().x()) * c.radius();
            if (normal.abs() - 1.0).abs() > ANGULAR.sqrt() || (offset - z * h).length() > tol || !on_cone(start) {
                return None;
            }
            let (u0, v) = cone.parameters(start);
            line((u0, v), (normal.signum(), 0.0))
        }
        _ => None,
    }
}

/// Signed distance from `p` to the cylinder (positive outside).
fn cylinder_distance(cylinder: &Cylinder, p: Point) -> f64 {
    let f = cylinder.frame();
    let d = p - f.origin();
    let z = Vector::from(f.z());
    (d - z * d.dot(z)).length() - cylinder.radius()
}

/// The parameters of `p` (or of the nearest point) on `surface`: in closed form on elementary
/// surfaces, otherwise by inversion, from `near` (the previous point's, with how far that
/// point was off the surface) if given.
fn parameters_near(surface: &Surface, p: Point, near: Option<((f64, f64), f64)>) -> Option<(f64, f64)> {
    parameters_near_with(surface, &Collapse::of(surface), Circular::of(surface).as_ref(), p, near)
}

/// [`parameters_near`], with the surface's [`Collapse`] and [`Circular`] found already.
fn parameters_near_with(surface: &Surface, collapse: &Collapse, circular: Option<&Circular>, p: Point, near: Option<((f64, f64), f64)>) -> Option<(f64, f64)> {
    if let Some(uv) = surface.parameters(p).or_else(|| circular.and_then(|c| c.parameters(p))) {
        return Some(uv);
    }
    // Along a curve the next point's foot is near the last one's: Newton steps from there
    // (the point may lie off the surface, as in files accurate to 1e-3). From a foot on the
    // edge of a closed surface, also from the same place on its other edge (a curve
    // leaving the seam runs on from either side).
    let Some((start, gap)) = near else {
        let (u, v, _) = super::extrema::nearest_on_surface(p, surface, None);
        return Some((u, v));
    };
    let mut starts = vec![start];
    let (u0, u1, v0, v1) = surface.bounds();
    let other = |x: f64, lo: f64, hi: f64| {
        let at = 1e-9 * (hi - lo).abs().max(1.0);
        if (x - lo).abs() <= at { Some(hi) } else if (x - hi).abs() <= at { Some(lo) } else { None }
    };
    if surface.u_period().is_none() && surface.is_u_closed() && u0.is_finite() && u1.is_finite() {
        if let Some(u) = other(start.0, u0, u1) {
            starts.push((u, start.1));
        }
    }
    if surface.v_period().is_none() && surface.is_v_closed() && v0.is_finite() && v1.is_finite() {
        if let Some(v) = other(start.1, v0, v1) {
            starts.push((start.0, v));
        }
    }
    let mut found: Vec<(f64, f64, f64)> = starts.into_iter().map(|start| super::extrema::newton_on_surface(p, surface, start)).collect();
    // (From a collapsed edge, where one parameter is arbitrary, or where the steps led off
    // the surface, as from too far away, the whole surface searched: off it by more than the
    // point before was, a curve lying off its surface (as in files accurate to 1e-3) followed
    // on from the foot before.)
    let (u_free, v_free) = collapse.at(surface, start.0, start.1);
    let scale = 1e-6 * (1.0 + (p - Point::ORIGIN).length());
    let best = found.iter().map(|f| f.2).fold(f64::INFINITY, f64::min);
    let off = !(best <= scale || best <= 2.0 * gap + scale);
    if u_free || v_free || off {
        found.push(super::extrema::nearest_on_surface(p, surface, None));
    }
    let best = found.into_iter().min_by(|a, b| a.2.total_cmp(&b.2)).expect("a start");
    Some((best.0, best.1))
}

/// How many times [`followed_along`] halves the way between two samples at most (to 32 steps).
const FOLLOWING_HALVINGS: usize = 5;

/// [`parameters_near_with`] for `curve`'s point `p` at `t`, followed on from its foot `uv` at
/// `t0` (off the surface by `gap`): where the foot found lies off the surface by more than the
/// curve was there, the samples too far apart for the steps from the last foot to reach the
/// next (as along a strip winding round many times, sampled an eighth of a turn apart, where
/// the whole surface searched instead settles on another part of it as near as a turn), from
/// the foot at the curve's point halfway, followed on to it the same way, halving the way at
/// most `halvings` times. The nearer foot of the two.
fn followed_along(surface: &Surface, collapse: &Collapse, circular: Option<&Circular>, curve: &Curve, (t0, uv, gap): (f64, (f64, f64), f64), (t, p): (f64, Point), halvings: usize) -> Option<(f64, f64)> {
    let found = parameters_near_with(surface, collapse, circular, p, Some((uv, gap)))?;
    let off = surface.point(found.0, found.1).distance(p);
    // (Off as far as the curve was before, or as rounding leaves a point on it: followed.)
    let scale = 1e-6 * (1.0 + (p - Point::ORIGIN).length());
    if halvings == 0 || off <= scale || off <= 2.0 * gap + scale {
        return Some(found);
    }
    let middle = 0.5 * (t0 + t);
    let q = curve.point(middle);
    let Some(halfway) = followed_along(surface, collapse, circular, curve, (t0, uv, gap), (middle, q), halvings - 1) else { return Some(found) };
    let halfway_gap = surface.point(halfway.0, halfway.1).distance(q);
    match followed_along(surface, collapse, circular, curve, (middle, halfway, halfway_gap), (t, p), halvings - 1) {
        Some(on) if surface.point(on.0, on.1).distance(p) < off => Some(on),
        _ => Some(found),
    }
}

/// The parameters on `surface` of `curve`'s point at `first`, the start of a curve followed
/// along it. Where the whole surface searched gives a foot well off it (a nearest point only
/// locally, as on a surface winding round many times), from a later sample's foot that is
/// nearer, followed back along the curve.
fn first_foot(curve: &Curve, surface: &Surface, first: f64, last: f64) -> Option<(f64, f64)> {
    first_foot_from(curve, surface, first, last, None)
}

/// [`first_foot`], from the parameters of the curve's point at `first` where they were found
/// already (as [`parameters_near`] finds them without a start).
fn first_foot_from(curve: &Curve, surface: &Surface, first: f64, last: f64, found: Option<(f64, f64)>) -> Option<(f64, f64)> {
    let p = curve.point(first);
    let start = match found {
        Some(uv) => uv,
        None => parameters_near(surface, p, None)?,
    };
    let gap = |(u, v): (f64, f64), q: Point| surface.point(u, v).distance(q);
    let off = gap(start, p);
    let size = p.distance(curve.point(0.5 * (first + last))) + curve.point(0.5 * (first + last)).distance(curve.point(last));
    if !(off > 1e-3 * size) {
        return Some(start);
    }
    const SAMPLES: usize = 16;
    const BACK: usize = 8;
    for k in 1..=SAMPLES {
        let t = first + (last - first) * k as f64 / SAMPLES as f64;
        let q = curve.point(t);
        let Some(found) = parameters_near(surface, q, None) else { continue };
        if !(gap(found, q) < 0.1 * off) {
            continue;
        }
        let (mut uv, mut was) = (found, q);
        for j in (0..BACK * k).rev() {
            let r = curve.point(first + (t - first) * j as f64 / (BACK * k) as f64);
            uv = parameters_near(surface, r, Some((uv, gap(uv, was))))?;
            was = r;
        }
        return Some(if gap(uv, p) < off { uv } else { start });
    }
    Some(start)
}

/// Samples of a curve in a surface's parameters where they lie on the edge of a closed (not
/// periodic) surface: put on the side of it their neighbours are on.
fn sides_of_seams(surface: &Surface, points: &mut [Point2]) {
    use super::ParametricSurface;
    let (u0, u1, v0, v1) = surface.bounds();
    let fix = |points: &mut [Point2], get: fn(&Point2) -> f64, set: fn(&mut Point2, f64), lo: f64, hi: f64| {
        let at = 1e-9 * (hi - lo).abs().max(1.0);
        let on_edge = |x: f64| (x - lo).abs() <= at || (x - hi).abs() <= at;
        for i in 0..points.len() {
            if !on_edge(get(&points[i])) {
                continue;
            }
            // The nearest sample off the edge, before or after.
            let neighbour = (1..points.len()).find_map(|k| {
                [i.checked_sub(k), Some(i + k)].into_iter().flatten().filter(|&j| j < points.len()).map(|j| get(&points[j])).find(|&x| !on_edge(x))
            });
            // (All on the edge, as a curve along the seam: on the first one's side.)
            let x = neighbour.unwrap_or(if i > 0 { get(&points[i - 1]) } else { get(&points[0]) });
            set(&mut points[i], if (x - lo).abs() < (x - hi).abs() { lo } else { hi });
        }
    };
    if surface.u_period().is_none() && surface.is_u_closed() && u0.is_finite() && u1.is_finite() {
        fix(points, |p| p.x, |p, x| p.x = x, u0, u1);
    }
    if surface.v_period().is_none() && surface.is_v_closed() && v0.is_finite() && v1.is_finite() {
        fix(points, |p| p.y, |p, y| p.y = y, v0, v1);
    }
}

/// The first and last samples of a curve in the parameters of a closed (not periodic)
/// surface, where one lies a hair across the closing from the rest (a closed curve starting
/// next to the surface's own start, not at it): put on the closing, on the side the curve
/// goes on along, where that is within `tolerance` of the curve. No curve in the parameters
/// runs over a closing, and a fit through such a sample would run back round the whole
/// surface. Returns how far off the curve they come to lie, at most.
fn ends_onto_closing(surface: &Surface, curve: &Curve, params: &[f64], points: &mut [Point2], gaps: &mut [f64], tolerance: f64) -> f64 {
    use super::{ParametricCurve, ParametricSurface};
    let n = points.len();
    let mut off: f64 = 0.0;
    if n < 3 {
        return off;
    }
    let (u0, u1, v0, v1) = surface.bounds();
    let ways = [
        (surface.u_period().is_none() && surface.is_u_closed(), u0, u1),
        (surface.v_period().is_none() && surface.is_v_closed(), v0, v1),
    ];
    for (k, (closed, lo, hi)) in ways.into_iter().enumerate() {
        if !closed || !lo.is_finite() || !hi.is_finite() {
            continue;
        }
        let of = |p: Point2| if k == 0 { p.x } else { p.y };
        for (end, next) in [(0, 1), (n - 1, n - 2)] {
            let (x, y) = (of(points[end]), of(points[next]));
            if (x - y).abs() <= 0.5 * (hi - lo) {
                continue;
            }
            let side = if x > y { lo } else { hi };
            let moved = if k == 0 { Point2::new(side, points[end].y) } else { Point2::new(points[end].x, side) };
            let gap = surface.point(moved.x, moved.y).distance(curve.point(params[end]));
            if gap <= tolerance {
                points[end] = moved;
                gaps[end] = gap;
                off = off.max(gap);
            }
        }
    }
    off
}

/// A rational B-spline surface that is exactly a cylinder or a cone, as files write them
/// (linear one way, circle arcs as rational quadratics the other): two coaxial circles, the
/// second the first moved along the axis and scaled about it, the surface the lines between
/// points at the same angle on them. Found from the poles, its points' parameters have a
/// closed form, as a cylinder's do.
pub(crate) struct Circular {
    /// Whether u is the straight parameter (else v).
    straight_u: bool,
    /// The straight parameter's range.
    line: (f64, f64),
    /// The first circle's centre and frame (`x` towards its first pole, `z` the way its arcs
    /// turn), its radius, and the second circle's height along `z` and radius.
    center: Point,
    x: Vector,
    y: Vector,
    z: Vector,
    radius: f64,
    second: (f64, f64),
    /// Each arc: its start angle and sweep, and the arc parameter's range over it.
    arcs: Vec<(f64, f64, f64, f64)>,
}

impl Circular {
    /// The surface as a [`Circular`], if it is one (to a trillionth of its size).
    pub(crate) fn of(surface: &Surface) -> Option<Circular> {
        let Surface::BSpline(b) = surface else { return None };
        [true, false].into_iter().find_map(|straight_u| Circular::with(b, straight_u))
    }

    fn with(b: &super::bspline::BSplineSurface, straight_u: bool) -> Option<Circular> {
        let (lk, ak) = if straight_u { (b.u_knot_vector(), b.v_knot_vector()) } else { (b.v_knot_vector(), b.u_knot_vector()) };
        if lk.degree != 1 || ak.degree != 2 || lk.periodic || ak.periodic || lk.knots.len() != 2 || lk.multiplicities != [2, 2] {
            return None;
        }
        let spans = ak.knots.len().checked_sub(1).filter(|&m| m >= 1)?;
        let inner_twice = ak.multiplicities[1..spans].iter().all(|&m| m == 2);
        if ak.multiplicities[0] != 3 || ak.multiplicities[spans] != 3 || !inner_twice {
            return None;
        }
        let pole = |i: usize, j: usize| if straight_u { b.pole(i, j) } else { b.pole(j, i) };
        let weight = |i: usize, j: usize| if straight_u { b.weight(i, j) } else { b.weight(j, i) };
        let n = 2 * spans + 1;
        if (if straight_u { b.u_pole_count() } else { b.v_pole_count() }) != 2 || (if straight_u { b.v_pole_count() } else { b.u_pole_count() }) != n {
            return None;
        }
        // (The ends of the arcs of weight 1, their middles' the cosines of half their sweeps,
        // the same on both circles.)
        for j in 0..n {
            let w = weight(0, j);
            if weight(1, j) != w || (j % 2 == 0 && (w - 1.0).abs() > 1e-14) || (j % 2 == 1 && !(w > 0.0 && w < 1.0)) {
                return None;
            }
        }
        let size = (0..n).map(|j| pole(0, j).distance(pole(1, j)) + pole(0, j).distance(pole(0, 0))).fold(0.0, f64::max);
        let tol = 1e-12 * (1.0 + size);
        // A circle's centre: of its first arc, from its ends and its middle.
        let center_of = |i: usize| -> Option<Point> {
            let w = weight(i, 1);
            let (a, m, c) = (pole(i, 0), pole(i, 1), pole(i, 2));
            let mid = Point::ORIGIN + ((a - Point::ORIGIN) + (m - Point::ORIGIN) * (2.0 * w) + (c - Point::ORIGIN)) * (1.0 / (2.0 + 2.0 * w));
            circumcenter(a, mid, c)
        };
        let center = center_of(0)?;
        let radius = pole(0, 0).distance(center);
        if !(radius > tol) {
            return None;
        }
        let x = (pole(0, 0) - center) * (1.0 / radius);
        let turn = (pole(0, 1) - center).cross(pole(0, 2) - center);
        if !(turn.length() > 0.0) {
            return None;
        }
        let z = turn.normalized();
        let y = z.cross(x);
        let angle = |p: Point| {
            let d = p - center;
            d.dot(y).atan2(d.dot(x)).rem_euclid(std::f64::consts::TAU)
        };
        // Each arc on the circle, in its plane, its sweep its middle weight's, one after the
        // other round it.
        let mut arcs = Vec::with_capacity(spans);
        let mut start = 0.0;
        for k in 0..spans {
            let (a, m, c) = (pole(0, 2 * k), pole(0, 2 * k + 1), pole(0, 2 * k + 2));
            let w = weight(0, 2 * k + 1);
            let sweep = 2.0 * w.acos();
            let on = |p: Point, r: f64| ((p - center).length() - r).abs() <= tol && (p - center).dot(z).abs() <= tol;
            let end = if k + 1 == spans && start + sweep > std::f64::consts::TAU - 1e-9 { start + sweep - std::f64::consts::TAU } else { start + sweep };
            let turned = (angle(c) - end.rem_euclid(std::f64::consts::TAU)).abs();
            if !on(a, radius) || !on(c, radius) || !on(m, radius / w) || turned.min(std::f64::consts::TAU - turned) > 1e-10 {
                return None;
            }
            arcs.push((start, sweep, ak.knots[k], ak.knots[k + 1]));
            start += sweep;
        }
        if start > std::f64::consts::TAU + 1e-9 {
            return None;
        }
        // The second circle: the first moved along the axis and scaled about it.
        let other = center_of(1)?;
        let shift = other - center;
        let height = shift.dot(z);
        if (shift - z * height).length() > tol {
            return None;
        }
        let second_radius = pole(1, 0).distance(other);
        let factor = second_radius / radius;
        if !(0..n).all(|j| (pole(1, j) - (other + (pole(0, j) - center) * factor)).length() <= tol) {
            return None;
        }
        Some(Circular { straight_u, line: (lk.knots[0], lk.knots[1]), center, x, y, z, radius, second: (height, second_radius), arcs })
    }

    /// The parameters of the point of the surface nearest `p`, where that lies within the
    /// surface's bounds (else `None`).
    pub(crate) fn parameters(&self, p: Point) -> Option<(f64, f64)> {
        let d = p - self.center;
        let phi = d.dot(self.y).atan2(d.dot(self.x)).rem_euclid(std::f64::consts::TAU);
        // Along the line at that angle from the first circle to the second.
        let e = self.x * phi.cos() + self.y * phi.sin();
        let from = self.center + e * self.radius;
        let along = (self.center + self.z * self.second.0 + e * self.second.1) - from;
        let t = (p - from).dot(along) / along.dot(along);
        if !(t >= -1e-12 && t <= 1.0 + 1e-12) {
            return None;
        }
        let t = t.clamp(0.0, 1.0);
        // On its arc: the parameter whose point is at that angle (a rational quadratic arc of
        // sweep a turns by 2 atan((2s - 1) tan(a/4)) + a/2 at s).
        // (A turn short by a hair: at the first arc's start.)
        let near = 1e-12;
        let phi = if phi > std::f64::consts::TAU - 1e-9 && phi > self.arcs.last().map_or(0.0, |a| a.0 + a.1) + near { phi - std::f64::consts::TAU } else { phi };
        let &(start, sweep, k0, k1) = self.arcs.iter().find(|a| phi >= a.0 - near && phi <= a.0 + a.1 + near)?;
        let psi = (phi - start).clamp(0.0, sweep);
        let s = (0.5 + 0.5 * (0.5 * psi - 0.25 * sweep).tan() / (0.25 * sweep).tan()).clamp(0.0, 1.0);
        let (line, arc) = (self.line.0 + t * (self.line.1 - self.line.0), k0 + s * (k1 - k0));
        Some(if self.straight_u { (line, arc) } else { (arc, line) })
    }
}

/// The centre of the circle through three points (`None` where they are in a line).
fn circumcenter(a: Point, b: Point, c: Point) -> Option<Point> {
    let (ab, ac) = (b - a, c - a);
    let n = ab.cross(ac);
    let n2 = n.dot(n);
    if !(n2 > 0.0) {
        return None;
    }
    let offset = (n.cross(ab) * ac.dot(ac) + ac.cross(n) * ab.dot(ab)) * (1.0 / (2.0 * n2));
    Some(a + offset)
}

/// What [`Collapse::at`] needs of a surface, found once for many points: its bounds and the
/// distance below which points are one (none where the surface is not free-form).
#[derive(Clone, Copy)]
struct Collapse(Option<((f64, f64, f64, f64), f64)>);

impl Collapse {
    fn of(surface: &Surface) -> Collapse {
        use super::ParametricSurface;
        if !matches!(surface, Surface::BSpline(_) | Surface::Bezier(_)) {
            return Collapse(None);
        }
        let (u0, u1, v0, v1) = surface.bounds();
        let size = surface.point(u0, v0).distance(surface.point(u1, v1)) + surface.point(u0, v1).distance(surface.point(u1, v0));
        Collapse(Some(((u0, u1, v0, v1), 1e-9 * (1.0 + size))))
    }

    /// Where `(u, v)` lies on a collapsed edge of a free-form surface (all of an iso-line one
    /// point, as a sphere's pole made a B-spline): whether `u` is arbitrary there (the line
    /// of constant `v` collapses), and whether `v` is. (The far end only where the middle
    /// meets the near one: across a surface closed that way the middle is apart.)
    fn at(&self, surface: &Surface, u: f64, v: f64) -> (bool, bool) {
        use super::ParametricSurface;
        let Some(((u0, u1, v0, v1), tiny)) = self.0 else { return (false, false) };
        let same = |a: Point, middle: &dyn Fn() -> Point, end: &dyn Fn() -> Point| a.distance(middle()) <= tiny && a.distance(end()) <= tiny;
        let u_free = same(surface.point(u0, v), &|| surface.point(0.5 * (u0 + u1), v), &|| surface.point(u1, v));
        let v_free = same(surface.point(u, v0), &|| surface.point(u, 0.5 * (v0 + v1)), &|| surface.point(u, v1));
        (u_free, v_free)
    }
}

/// Samples on a collapsed edge of a free-form surface (`free`, as [`Collapse::at`] tells)
/// given the arbitrary parameter of their neighbour along the curve.
fn off_collapsed_edges(points: &mut [Point2], free: &[(bool, bool)]) {
    let n = points.len();
    for i in 0..n {
        let (u_free, v_free) = free[i];
        if !(u_free || v_free) {
            continue;
        }
        let neighbour = (1..n).find_map(|k| [i.checked_sub(k), Some(i + k)].into_iter().flatten().find(|&j| j < n && free[j] == (false, false)));
        if let Some(j) = neighbour {
            if u_free {
                points[i].x = points[j].x;
            }
            if v_free {
                points[i].y = points[j].y;
            }
        }
    }
}

/// Whether the line of constant `v` on `surface` collapses to a point, where `u` is then
/// undefined: a sphere's pole, a cone's apex, where a surface of revolution's meridian meets
/// its axis.
fn u_collapses(surface: &Surface, v: f64) -> bool {
    match surface {
        Surface::Sphere(_) => (v.abs() - std::f64::consts::FRAC_PI_2).abs() <= 1e-9,
        Surface::Cone(c) => (v + c.radius() / c.semi_angle_sin_cos().0).abs() <= 1e-9,
        Surface::Revolution(r) => {
            let axis = r.axis();
            let d = r.basis().point(v) - axis.origin;
            let z = Vector::from(axis.direction);
            (d - z * d.dot(z)).length() <= 1e-9 * (1.0 + d.length())
        }
        _ => false,
    }
}

/// The curve in `surface`'s parameter space of `curve` over `[first, last]` (lying on the
/// surface), as a B-spline with the same parametrization, accurate to `tolerance` in 3D.
/// The periodic `u` parameter is unwrapped so that the result is continuous, starting in
/// `[0, 2π)`. `None` if the surface has no closed-form parameters or the accuracy cannot
/// be reached.
pub fn pcurve_on_range(curve: &Curve, surface: &Surface, first: f64, last: f64, tolerance: f64) -> Option<BSplineCurve2> {
    pcurve_on_range_within(curve, surface, first, last, &[tolerance])
}

/// Like [`pcurve_on_range`] to the first of `tolerances` (tightest first) that can be
/// reached: what trying them in turn gives, with the curve sampled and its points inverted
/// once for all of them.
pub fn pcurve_on_range_within(curve: &Curve, surface: &Surface, first: f64, last: f64, tolerances: &[f64]) -> Option<BSplineCurve2> {
    pcurve_on_range_from(curve, surface, first, last, tolerances, None)
}

/// [`pcurve_on_range_within`], from the parameters of the curve's point at `first` where they
/// were found already (by [`super::extrema::nearest_on_surface`] without a start).
pub(crate) fn pcurve_on_range_from(curve: &Curve, surface: &Surface, first: f64, last: f64, tolerances: &[f64], start: Option<(f64, f64)>) -> Option<BSplineCurve2> {
    use super::{ParametricCurve, ParametricSurface};
    let u_period = surface.u_period();
    let v_period = surface.v_period();
    // Where u is undefined (at a sphere's poles) it is taken from the neighbouring sample.
    let singular = |v: f64| u_collapses(surface, v);
    let loosest = tolerances.iter().copied().fold(0.0, f64::max);
    // The first fit reaching each tolerance.
    let mut reached: Vec<Option<BSplineCurve2>> = vec![None; tolerances.len()];
    let first_reached = |reached: Vec<Option<BSplineCurve2>>| reached.into_iter().flatten().next();
    // Each doubling keeps the samples so far (their parameters come out the same) and adds
    // the middles, where the last fit was checked.
    let mut raw: Vec<Point2> = Vec::new();
    // (And how far each is off the surface, and whether it is on a collapsed edge.)
    let mut gaps: Vec<f64> = Vec::new();
    let collapse = Collapse::of(surface);
    let circular = Circular::of(surface);
    let mut free: Vec<(bool, bool)> = Vec::new();
    let mut middles: Vec<Point> = Vec::new();
    // How far the curve is off the surface at the samples.
    let mut offset: f64 = 0.0;
    let mut intervals = 8;
    // (Past the uniform doublings, where the tightest tolerance in reach is still not met
    // (the curve turning sharply in one place, as a section of equal cylinders just missing
    // each other where its branches all but meet, the fit's error only halving with each
    // doubling): middles added only where the fit strays further than that tolerance, while
    // the samples stay fewer than eight times the uniform ones' and the error keeps falling.
    // `refined` the stretches given a middle, `kept` each sample's place in the last ones.)
    let mut last_params: Vec<f64> = Vec::new();
    let mut strays: Vec<f64> = Vec::new();
    let mut refined: Option<Vec<bool>> = None;
    let mut last_error = f64::INFINITY;
    let mut stalled = false;
    loop {
        let (params, kept): (Vec<f64>, Vec<Option<usize>>) = match &refined {
            None => {
                let params: Vec<f64> = (0..=intervals).map(|i| first + (last - first) * i as f64 / intervals as f64).collect();
                let kept = (0..=intervals).map(|i| (!raw.is_empty() && i % 2 == 0).then_some(i / 2)).collect();
                (params, kept)
            }
            Some(split) => {
                let (mut params, mut kept) = (Vec::new(), Vec::new());
                for (k, w) in last_params.windows(2).enumerate() {
                    params.push(w[0]);
                    kept.push(Some(k));
                    if split[k] {
                        params.push(0.5 * (w[0] + w[1]));
                        kept.push(None);
                    }
                }
                params.push(last_params[last_params.len() - 1]);
                kept.push(Some(last_params.len() - 1));
                (params, kept)
            }
        };
        // (A middle's point: the curve's at it, found when the last fit was checked there.)
        let middle_of = |i: usize| -> usize {
            match &refined {
                None => i / 2,
                Some(_) => kept[..i].iter().rev().find_map(|k| *k).unwrap_or(0),
            }
        };
        let mut next: Vec<Point2> = Vec::with_capacity(params.len());
        let mut next_gaps: Vec<f64> = Vec::with_capacity(params.len());
        let mut next_free: Vec<(bool, bool)> = Vec::with_capacity(params.len());
        for (i, &t) in params.iter().enumerate() {
            let (uv, off) = match kept[i] {
                Some(k) => {
                    next_free.push(free[k]);
                    (raw[k], gaps[k])
                }
                None => {
                    let p = if raw.is_empty() { curve.point(t) } else { middles[middle_of(i)] };
                    let found = match (next.last(), next_gaps.last()) {
                        (Some(q), Some(&gap)) => followed_along(surface, &collapse, circular.as_ref(), curve, (params[i - 1], (q.x, q.y), gap), (t, p), FOLLOWING_HALVINGS),
                        _ => first_foot_from(curve, surface, first, last, start),
                    };
                    let Some((u, v)) = found else {
                        return first_reached(reached);
                    };
                    let off = surface.point(u, v).distance(p);
                    offset = if off.is_nan() { f64::INFINITY } else { offset.max(off) };
                    next_free.push(collapse.at(surface, u, v));
                    (Point2::new(u, v), off)
                }
            };
            next.push(uv);
            next_gaps.push(off);
        }
        raw = next;
        gaps = next_gaps;
        free = next_free;
        // (Before the reach is told: an end put on the closing is off by that much.)
        offset = offset.max(ends_onto_closing(surface, curve, &params, &mut raw, &mut gaps, loosest));
        // A fit is off by as much as the curve is off the surface at its samples, and finer
        // fits check near them: tolerances well below that are out of reach.
        let in_reach = |tolerance: f64| 2.0 * tolerance >= offset;
        let Some(open) = tolerances.iter().zip(&reached).position(|(&tolerance, r)| r.is_none() && in_reach(tolerance)) else {
            return first_reached(reached);
        };
        if reached[..open].iter().any(Option::is_some) {
            return first_reached(reached);
        }
        let mut points = raw.clone();
        let n = points.len();
        for i in 0..n {
            if singular(points[i].y) {
                let neighbour = if i + 1 < n && !singular(points[i + 1].y) { i + 1 } else { i.saturating_sub(1) };
                points[i].x = points[neighbour].x;
            }
        }
        off_collapsed_edges(&mut points, &free);
        sides_of_seams(surface, &mut points);
        if let Some(period) = u_period {
            for i in 1..n {
                points[i].x += ((points[i - 1].x - points[i].x) / period).round() * period;
            }
        }
        if let Some(period) = v_period {
            for i in 1..n {
                points[i].y += ((points[i - 1].y - points[i].y) / period).round() * period;
            }
        }
        let Ok(pcurve) = super::fit::interpolate_with_parameters(&points, &params) else {
            return first_reached(reached);
        };
        middles.clear();
        strays.clear();
        let mut error: f64 = 0.0;
        for w in params.windows(2) {
            let t = 0.5 * (w[0] + w[1]);
            let p = pcurve.point(t);
            let q = curve.point(t);
            middles.push(q);
            let d = surface.point(p.x, p.y).distance(q);
            let d = if d.is_nan() { f64::INFINITY } else { d };
            strays.push(d);
            error = error.max(d);
        }
        if error <= loosest {
            for (k, &tolerance) in tolerances.iter().enumerate() {
                if reached[k].is_none() && error <= tolerance {
                    reached[k] = Some(pcurve.clone());
                }
            }
        }
        // Done once the tightest tolerance still in reach is met.
        let Some((&tightest, met)) = tolerances.iter().zip(&reached).find(|(&tolerance, _)| in_reach(tolerance)) else { break };
        if met.is_some() {
            break;
        }
        if refined.is_none() && intervals < 1024 {
            intervals *= 2;
            continue;
        }
        // (Only stretches straying further than the curve is off the surface, twice over: no
        // fit gets nearer than that. And only while the error falls, by at least a quarter a
        // round; or, no fit made yet at any tolerance, where it does not for one round alone:
        // the first middles in a sharp turn may show the fit straying as far as before, only
        // nearer the turn.)
        if refined.is_some() && !(error <= 0.75 * last_error) {
            if stalled || reached.iter().any(Option::is_some) {
                break;
            }
            stalled = true;
        } else {
            stalled = false;
        }
        last_error = error;
        let split: Vec<bool> = strays.iter().map(|&d| d > tightest.max(2.0 * offset)).collect();
        let added = split.iter().filter(|&&s| s).count();
        if added == 0 || params.len() + added > 8 * 1024 + 1 {
            break;
        }
        last_params = params;
        refined = Some(split);
    }
    first_reached(reached)
}

/// Like [`pcurve_on_range`], but a degree-1 B-spline through samples placed adaptively
/// (where the curve's parameters change fast, e.g. passing close to a pole), each chord
/// within `tolerance` in 3D: a last resort where smooth fits fail.
pub fn polyline_pcurve_on_range(curve: &Curve, surface: &Surface, first: f64, last: f64, tolerance: f64) -> Option<BSplineCurve2> {
    polyline_pcurve_on_range_from(curve, surface, first, last, tolerance, None)
}

/// [`polyline_pcurve_on_range`] from the foot `start` of the curve's first point, where one is
/// known (found otherwise, where the foot found here would be on another part of the surface
/// passing nearly as near, as the next turn of one winding round).
pub(crate) fn polyline_pcurve_on_range_from(curve: &Curve, surface: &Surface, first: f64, last: f64, tolerance: f64, start: Option<(f64, f64)>) -> Option<BSplineCurve2> {
    use super::{ParametricCurve, ParametricSurface};
    let singular = |v: f64| u_collapses(surface, v);
    let u_period = surface.u_period();
    let start_given = start;
    let start = match start {
        Some(start) => start,
        None => first_foot(curve, surface, first, last)?,
    };
    let previous = std::cell::Cell::new(Some((start, surface.point(start.0, start.1).distance(curve.point(first)))));
    // (None where the curve itself lies off the surface by more than the tolerance: no
    // chords through its feet come within it.)
    let uv = |t: f64| -> Option<Point2> {
        let p = curve.point(t);
        let (u, v) = parameters_near(surface, p, previous.get())?;
        let gap = surface.point(u, v).distance(p);
        if !singular(v) && !(gap <= tolerance) {
            return None;
        }
        previous.set(Some(((u, v), gap)));
        Some(Point2::new(u, v))
    };
    let v_period = surface.v_period();
    let unwrap = |p: Point2, near: Point2| {
        let x = u_period.map_or(p.x, |period| p.x + ((near.x - p.x) / period).round() * period);
        let y = v_period.map_or(p.y, |period| p.y + ((near.y - p.y) / period).round() * period);
        Point2::new(x, y)
    };
    // Bisect each stretch until the chord matches the curve at its middle and quarters (a
    // chord the wrong way round a symmetric curve, as one across a seam, can match at its
    // middle alone).
    let mut params = vec![first];
    // (From the start given, on the side of a seam it was found on.)
    let first_point = match start_given {
        Some(s) if surface.point(s.0, s.1).distance(curve.point(first)) <= tolerance || singular(s.1) => Point2::new(s.0, s.1),
        _ => uv(first)?,
    };
    let mut points = vec![first_point];
    let mut stack = vec![(last, 0usize)];
    while let Some((t1, depth)) = stack.pop() {
        let (t0, p0) = (*params.last().expect("start"), *points.last().expect("start"));
        let p1 = unwrap(uv(t1)?, p0);
        let tm = 0.5 * (t0 + t1);
        let on = |s: f64| {
            let q = Point2::new(p0.x + (p1.x - p0.x) * s, p0.y + (p1.y - p0.y) * s);
            surface.point(q.x, q.y).distance(curve.point(t0 + (t1 - t0) * s)) <= tolerance
        };
        let good = singular(p0.y) || singular(p1.y) || (on(0.5) && on(0.25) && on(0.75));
        if good || depth >= 18 {
            params.push(t1);
            points.push(p1);
            if points.len() > 20_000 {
                return None;
            }
        } else {
            stack.push((t1, depth + 1));
            stack.push((tm, depth + 1));
        }
    }
    // At a pole u is that of the neighbouring sample.
    let n = points.len();
    for i in 0..n {
        if singular(points[i].y) {
            let neighbour = if i + 1 < n && !singular(points[i + 1].y) { i + 1 } else { i.saturating_sub(1) };
            points[i].x = points[neighbour].x;
        }
    }
    let knots: Vec<f64> = params.clone();
    let mut multiplicities = vec![1; n];
    multiplicities[0] = 2;
    multiplicities[n - 1] = 2;
    BSplineCurve2::try_new(points, knots, multiplicities, 1).ok()
}

/// The curve in the plane's (u, v) space, with the same parametrization, of a line or
/// circle lying in (a plane parallel to) `plane`; `None` if it does not.
fn curve_on_plane_parameters(curve: &Curve, plane: &Plane) -> Option<Curve2> {
    let (x, y) = (Vector::from(plane.frame().x()), Vector::from(plane.frame().y()));
    // A unit vector parallel to the plane maps to a unit 2D direction.
    let in_plane = |d: Direction| {
        let d = Vector::from(d);
        let projected = Vector2::new(d.dot(x), d.dot(y));
        ((projected.length() - 1.0).abs() <= ANGULAR.sqrt()).then(|| Direction2::from_vector(projected))
    };
    let uv = |p: Point| {
        let (u, v) = plane.parameters(p);
        Point2::new(u, v)
    };
    match curve {
        Curve::Line(line) => Some(Curve2::Line(Line2::new(uv(line.origin), in_plane(line.direction)?))),
        Curve::Circle(circle) => {
            let f = circle.frame();
            let frame = Frame2::from_axes(uv(f.origin()), in_plane(f.x())?, in_plane(f.y())?)?;
            Some(Curve2::Circle(Circle2::new(frame, circle.radius())))
        }
        Curve::Ellipse(ellipse) => {
            let f = ellipse.frame();
            let frame = Frame2::from_axes(uv(f.origin()), in_plane(f.x())?, in_plane(f.y())?)?;
            Some(Curve2::Ellipse(Ellipse2::new(frame, ellipse.major_radius(), ellipse.minor_radius())))
        }
        Curve::BSpline(b) => {
            // An affine image of a B-spline is the B-spline of the images of its poles.
            if b.poles().iter().any(|&p| plane.distance(p) > crate::tolerance::LINEAR) {
                return None;
            }
            let poles: Vec<Point2> = b.poles().iter().map(|&p| uv(p)).collect();
            let (knots, multiplicities) = (b.knots().to_vec(), b.multiplicities().to_vec());
            let curve = if crate::geometry::ParametricCurve::is_periodic(b) {
                BSplineCurve2::try_new_periodic(poles, knots, multiplicities, b.degree()).ok()?
            } else {
                BSplineCurve2::try_new(poles, knots, multiplicities, b.degree()).ok()?
            };
            Some(Curve2::BSpline(match b.weights() {
                Some(w) => curve.with_weights(w.to_vec()),
                None => curve,
            }))
        }
        Curve::Bezier(b) => {
            if b.poles().iter().any(|&p| plane.distance(p) > crate::tolerance::LINEAR) {
                return None;
            }
            let poles: Vec<Point2> = b.poles().iter().map(|&p| uv(p)).collect();
            Some(Curve2::Bezier(match b.weights() {
                Some(w) => crate::geometry::curve2::BezierCurve2::rational(poles, w.to_vec()),
                None => crate::geometry::curve2::BezierCurve2::new(poles),
            }))
        }
        Curve::Parabola(c) => {
            let f = c.frame();
            let frame = Frame2::from_axes(uv(f.origin()), in_plane(f.x())?, in_plane(f.y())?)?;
            Some(Curve2::Parabola(crate::geometry::curve2::Parabola2::new(frame, c.focal())))
        }
        // (A trimmed curve runs over its basis's parameters: the basis's pcurve.)
        Curve::Trimmed(t) => curve_on_plane_parameters(t.basis(), plane),
        // Offset along the plane's normal: to the right of travel (as a 2D offset) where the
        // offset direction is the normal x × y of the plane's parameters, else to the left.
        Curve::Offset(o) => {
            let n = x.cross(y);
            let d = Vector::from(o.direction());
            if d.cross(n).length() > ANGULAR {
                return None;
            }
            let basis = curve_on_plane_parameters(o.basis(), plane)?;
            let sign = if d.dot(n) > 0.0 { 1.0 } else { -1.0 };
            Some(Curve2::Offset(super::curve2::OffsetCurve2::new(basis, sign * o.offset())))
        }
        Curve::Hyperbola(c) => {
            let f = c.frame();
            let frame = Frame2::from_axes(uv(f.origin()), in_plane(f.x())?, in_plane(f.y())?)?;
            Some(Curve2::Hyperbola(crate::geometry::curve2::Hyperbola2::new(frame, c.major_radius(), c.minor_radius())))
        }
    }
}

/// Approximates the curve in `surface`'s parameter space of a curve lying on it (or close
/// to it), within `tolerance`, unwrapping periodic parameters so that the result is
/// continuous. The result has the same parametrization as `curve`.
pub fn pcurve(curve: &Curve, surface: &Surface, tolerance: f64) -> Option<BSplineCurve2> {
    fitted_pcurve(curve, surface, tolerance, false)
}

/// The orthogonal projection of `curve` onto `surface` (each point to its nearest on the
/// surface) in the surface's parameter space, within `tolerance` of the projected points:
/// as [`pcurve`], but for a curve off the surface too. The result has the same
/// parametrization as `curve`.
pub fn projected_pcurve(curve: &Curve, surface: &Surface, tolerance: f64) -> Option<BSplineCurve2> {
    fitted_pcurve(curve, surface, tolerance, true)
}

/// [`pcurve`], or with `projecting`, [`projected_pcurve`].
fn fitted_pcurve(curve: &Curve, surface: &Surface, tolerance: f64, projecting: bool) -> Option<BSplineCurve2> {
    let (a, b) = (curve.first_parameter(), curve.last_parameter());
    if !(a.is_finite() && b.is_finite() && a.abs() < 1e50 && b.abs() < 1e50 && a < b) {
        return None;
    }
    // An exact pcurve where there is one (of a curve on the surface).
    if let Some(exact) = analytic_pcurve(curve, surface).filter(|_| !projecting) {
        let trimmed = Curve2::Trimmed(super::curve2::TrimmedCurve2::new(exact, a, b));
        if let Some(bspline) = super::convert::curve2_to_bspline(&trimmed) {
            return Some(bspline);
        }
    }
    // Otherwise samples projected onto the surface (each from the last), unwrapped across
    // periodic seams, and fitted on more and more spans.
    let mut cuts: Vec<f64> = vec![a, b];
    cuts.extend(curve.breaks().into_iter().filter(|&k| a < k && k < b));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let unwrap = |x: f64, previous: f64, period: Option<f64>| match period {
        Some(p) => x + ((previous - x) / p).round() * p,
        None => x,
    };
    let (u_period, v_period) = (surface.u_period().filter(|_| surface.is_u_periodic()), surface.v_period().filter(|_| surface.is_v_periodic()));
    // The parameters of the curve's points at `ts` (increasing): each projected from the
    // last, unwrapped across periodic seams. On a closed surface that is not periodic, the
    // first point may be on the seam, on either side: the second is projected afresh, and an
    // end across the seam from its neighbour moved to the other side.
    let closed_open = [surface.is_u_closed() && u_period.is_none(), surface.is_v_closed() && v_period.is_none()];
    let project_along = |ts: &[f64]| -> Vec<[f64; 3]> {
        let mut uv: Vec<[f64; 3]> = Vec::with_capacity(ts.len());
        let mut hint: Option<(f64, f64)> = None;
        let mut last: Option<(Point, f64)> = None;
        for (k, &t) in ts.iter().enumerate() {
            let seed = if k == 1 && closed_open.iter().any(|&c| c) { None } else { hint };
            let p = curve.point(t);
            let (mut u, mut v, mut d) = super::extrema::nearest_on_surface(p, surface, seed);
            // (The distance changes by no more than the point moves: further, the search from
            // the last foot was caught (at a pole, say) and the whole surface is searched.)
            if let Some((q, before)) = last {
                if seed.is_some() && d > before + q.distance(p) + 1e-9 * (1.0 + before) {
                    let (gu, gv, gd) = super::extrema::nearest_on_surface(p, surface, None);
                    if gd < d {
                        (u, v, d) = (gu, gv, gd);
                    }
                }
            }
            last = Some((p, d));
            if let Some((pu, pv)) = hint {
                u = unwrap(u, pu, u_period);
                v = unwrap(v, pv, v_period);
            }
            hint = Some((u, v));
            uv.push([u, v, 0.0]);
        }
        // Where the surface collapses (a surface of revolution's axis, a pole), u (or v) is
        // arbitrary there: the neighbouring sample's.
        let collapsed: Vec<[bool; 2]> = uv
            .iter()
            .map(|q| {
                // (Next to nothing beside the other derivative.)
                let (_, du, dv) = surface.d1(q[0], q[1]);
                let (lu, lv) = (du.length(), dv.length());
                [lu <= 1e-6 * lv, lv <= 1e-6 * lu]
            })
            .collect();
        for k in 0..2 {
            for i in 0..uv.len() {
                if !collapsed[i][k] {
                    continue;
                }
                let neighbour = (1..uv.len()).find_map(|d| [i.checked_sub(d), Some(i + d)].into_iter().flatten().find(|&j| j < uv.len() && !collapsed[j][k]));
                if let Some(j) = neighbour {
                    uv[i][k] = uv[j][k];
                }
            }
        }
        let (su0, su1, sv0, sv1) = surface.bounds();
        for (is_closed, lo, hi, k) in [(closed_open[0], su0, su1, 0usize), (closed_open[1], sv0, sv1, 1)] {
            if !is_closed || uv.len() < 3 {
                continue;
            }
            let last = uv.len() - 1;
            for (end, next) in [(0, 1), (last, last - 1)] {
                if (uv[end][k] - uv[next][k]).abs() > 0.5 * (hi - lo) {
                    uv[end][k] = lo + hi - uv[end][k];
                }
            }
        }
        uv
    };
    // Where the curve crosses a knot line of a B-spline surface its parameters there need not
    // be smooth (a rational circle's parametrization is not): the fit is cut there too.
    let knot_lines = match surface {
        Surface::BSpline(s) => Some((s.u_knots().to_vec(), s.v_knots().to_vec())),
        Surface::Trimmed(t) => match t.basis() {
            Surface::BSpline(s) => Some((s.u_knots().to_vec(), s.v_knots().to_vec())),
            _ => None,
        },
        _ => None,
    };
    if let Some((uk, vk)) = knot_lines {
        let span = |knots: &[f64], x: f64| knots.partition_point(|&k| k <= x + 1e-12 * (1.0 + x.abs()));
        const N: usize = 256;
        let ts: Vec<f64> = (0..=N).map(|i| a + (b - a) * i as f64 / N as f64).collect();
        let uvs = project_along(&ts);
        let marks: Vec<(usize, usize)> = uvs.iter().map(|p| (span(&uk, p[0]), span(&vk, p[1]))).collect();
        // (The end samples, on a closed surface's seam, are left out.)
        for i in 1..N - 1 {
            if marks[i] == marks[i + 1] {
                continue;
            }
            let (mut lo, mut hi) = (ts[i], ts[i + 1]);
            let mut seed = (uvs[i][0], uvs[i][1]);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                let (u, v, _) = super::extrema::nearest_on_surface(curve.point(mid), surface, Some(seed));
                if (span(&uk, u), span(&vk, v)) == marks[i] {
                    lo = mid;
                    seed = (u, v);
                } else {
                    hi = mid;
                }
            }
            cuts.push(0.5 * (lo + hi));
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup_by(|x, y| (*x - *y).abs() <= 1e-9 * (b - a));
    }
    let degree = 3;
    let mut spans_per_piece = 2;
    while spans_per_piece * (cuts.len() - 1) <= 512 {
        let mut flat = vec![a; degree + 1];
        for (w, piece) in cuts.windows(2).zip(0..) {
            if piece > 0 {
                flat.extend(std::iter::repeat(w[0]).take(degree));
            }
            for i in 1..spans_per_piece {
                flat.push(w[0] + (w[1] - w[0]) * i as f64 / spans_per_piece as f64);
            }
        }
        flat.extend(std::iter::repeat(b).take(degree + 1));
        let mut spans = flat.clone();
        spans.dedup();
        let mut params = Vec::new();
        for w in spans.windows(2) {
            for i in 0..12 {
                params.push(w[0] + (w[1] - w[0]) * i as f64 / 12.0);
            }
        }
        params.push(b);
        let uv = project_along(&params);
        let fitted = crate::geometry::fit::least_squares_with_knots::<Point2>(&uv, &params, degree, flat)?;
        let mut worst = 0.0f64;
        for w in spans.windows(2) {
            for i in 0..=24 {
                let t = w[0] + (w[1] - w[0]) * i as f64 / 24.0;
                let q = fitted.point(t);
                // (Against the curve's point, or projecting, its foot on the surface.)
                let target = if projecting {
                    let (u, v, _) = super::extrema::nearest_on_surface(curve.point(t), surface, Some((q.x, q.y)));
                    surface.point(u, v)
                } else {
                    curve.point(t)
                };
                worst = worst.max(surface.point(q.x, q.y).distance(target));
            }
        }
        if worst <= tolerance.max(1e-9) {
            return Some(fitted);
        }
        spans_per_piece *= 2;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A torus's parallels (on the outside, the inside equator, top and bottom, either way
    /// round, from any start) and meridians (from any start round the tube, either way) have
    /// line pcurves holding all along; circles off it, tilted, or not about its axis none.
    #[test]
    fn circles_on_a_torus_have_line_pcurves() {
        use crate::geometry::curve::Circle;
        let frame = Frame::new(Point::new(1.0, -0.5, 2.0), Direction::new(0.2, -0.1, 1.0), Direction::new(1.0, 0.3, 0.0));
        let torus = Torus::new(frame, 5.0, 1.5);
        let surface = Surface::Torus(torus);
        let (x, y, z) = (Vector::from(frame.x()), Vector::from(frame.y()), Vector::from(frame.z()));
        let o = frame.origin();
        let check = |circle: Circle| {
            let curve = Curve::Circle(circle);
            let pcurve = analytic_pcurve(&curve, &surface).unwrap_or_else(|| panic!("no pcurve for {circle:?}"));
            for i in 0..=48 {
                let t = -1.0 + 9.0 * i as f64 / 48.0;
                let uv = pcurve.point(t);
                let gap = surface.point(uv.x, uv.y).distance(curve.point(t));
                assert!(gap <= 1e-12, "{circle:?} at {t}: {gap}");
            }
        };
        for v in [0.0, std::f64::consts::PI, 0.7, -2.0, std::f64::consts::FRAC_PI_2, -std::f64::consts::FRAC_PI_2] {
            let (h, rho) = (1.5 * v.sin(), 5.0 + 1.5 * v.cos());
            for start in [0.0f64, 2.5, -1.0] {
                let hint = x * start.cos() + y * start.sin();
                for sign in [1.0, -1.0] {
                    check(Circle::new(Frame::new(o + z * h, Direction::from_vector(z * sign), Direction::from_vector(hint)), rho));
                }
            }
        }
        for u in [0.0f64, 1.0, 3.5, -0.4] {
            let out = x * u.cos() + y * u.sin();
            let side = z.cross(out);
            for start in [0.0f64, 1.2, std::f64::consts::PI, -2.0] {
                let hint = out * start.cos() + z * start.sin();
                for sign in [1.0, -1.0] {
                    check(Circle::new(Frame::new(o + out * 5.0, Direction::from_vector(side * sign), Direction::from_vector(hint)), 1.5));
                }
            }
        }
        // Off the torus, tilted, off-centre.
        let none = |circle: Circle| assert!(analytic_pcurve(&Curve::Circle(circle), &surface).is_none(), "{circle:?}");
        none(Circle::new(Frame::new(o, Direction::from_vector(z), Direction::from_vector(x)), 6.0));
        none(Circle::new(Frame::new(o, Direction::from_vector(z + x * 0.01), Direction::from_vector(x)), 6.5));
        none(Circle::new(Frame::new(o + x * 0.01, Direction::from_vector(z), Direction::from_vector(x)), 6.5));
        none(Circle::new(Frame::new(o + x * 5.0, Direction::from_vector(y), Direction::from_vector(x)), 1.4));
        none(Circle::new(Frame::new(o + x * 5.0, Direction::from_vector(y + x * 0.1), Direction::from_vector(x)), 1.5));
    }
    use crate::geometry::ParametricSurface;
    use crate::math::{Direction, Frame};

    /// `b` with u and v swapped.
    fn transposed(b: &super::super::bspline::BSplineSurface) -> super::super::bspline::BSplineSurface {
        let (nu, nv) = (b.u_pole_count(), b.v_pole_count());
        let poles: Vec<Vec<Point>> = (0..nv).map(|j| (0..nu).map(|i| b.pole(i, j)).collect()).collect();
        let weights: Vec<Vec<f64>> = (0..nv).map(|j| (0..nu).map(|i| b.weight(i, j)).collect()).collect();
        super::super::bspline::BSplineSurface::try_new(poles, b.v_knot_vector().clone(), b.u_knot_vector().clone()).unwrap().with_weights(weights)
    }

    /// A meridian of a surface of revolution running to the axis, where u is undefined:
    /// its pcurve keeps the meridian's u up to the end there.
    #[test]
    fn a_meridian_to_a_revolution_axis_keeps_its_u_at_the_pole() {
        use super::super::surface::RevolutionSurface;
        use crate::math::{Axis, Transform, Transformable};
        use std::f64::consts::PI;
        // An arc from (1, 0, 0) up to the axis at (0, 0, √3), about Z.
        let arc = Curve::Circle(Circle::new(Frame::new(Point::new(-1.0, 0.0, 0.0), -Direction::Y, Direction::X), 2.0));
        let surface = Surface::Revolution(RevolutionSurface::new(arc.clone(), Axis::new(Point::ORIGIN, Direction::Z)));
        let meridian = arc.transformed(&Transform::rotation(Axis::new(Point::ORIGIN, Direction::Z), 0.3));
        let pcurve = pcurve_on_range(&meridian, &surface, 0.0, PI / 3.0, 1e-7).unwrap();
        for i in 0..=10 {
            let q = pcurve.point(PI / 3.0 * i as f64 / 10.0);
            assert!((q.x - 0.3).abs() < 1e-6, "{i}: {q:?}");
        }
    }

    #[test]
    fn cylinders_and_cones_as_rational_bsplines_inverted_in_closed_form() {
        let frame = Frame::new(Point::new(1.0, -2.0, 0.5), Direction::new(0.3, 0.4, 0.86), Direction::new(0.8, -0.6, 0.0));
        let analytic = [
            Surface::Cylinder(super::super::surface::Cylinder::new(frame, 2.5)),
            Surface::Cone(super::super::surface::Cone::new(frame, 0.3, 2.0)),
        ];
        for surface in &analytic {
            let trimmed = Surface::Trimmed(super::super::surface::TrimmedSurface::new(surface.clone(), 0.3, 5.9, -1.0, 2.0));
            let b = super::super::convert::surface_to_bspline(&trimmed).unwrap();
            for b in [b.clone(), transposed(&b)] {
                let s = Surface::BSpline(b);
                let circular = Circular::of(&s).expect("recognized");
                let (u0, u1, v0, v1) = s.bounds();
                for i in 0..=10 {
                    for j in 0..=10 {
                        let (u, v) = (u0 + (u1 - u0) * i as f64 / 10.0, v0 + (v1 - v0) * j as f64 / 10.0);
                        let (p, du, dv) = s.d1(u, v);
                        let n = du.cross(dv).normalized();
                        for q in [p, p + n * 0.01] {
                            let (a, c) = circular.parameters(q).expect("within the bounds");
                            assert!((a - u).abs() <= 1e-9 * (1.0 + u.abs()) && (c - v).abs() <= 1e-9 * (1.0 + v.abs()), "({u}, {v}) came back as ({a}, {c})");
                        }
                    }
                }
            }
        }
        // (A sphere's B-spline is not one.)
        let sphere = Surface::Sphere(super::super::surface::Sphere::new(frame, 2.0));
        let b = super::super::convert::surface_to_bspline(&Surface::Trimmed(super::super::surface::TrimmedSurface::new(sphere, 0.3, 5.9, -1.0, 1.0))).unwrap();
        assert!(Circular::of(&Surface::BSpline(b)).is_none());
    }
}
