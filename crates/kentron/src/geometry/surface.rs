//! Surfaces.

use crate::math::{Axis, Direction, Frame, Point, Transform, Transformable, Vector};

use super::curve::Curve;

pub use super::bezier::BezierSurface;
pub use super::bspline::{BSplineSurface, KnotVector};

/// Any surface.
#[doc(alias = "Geom_Surface")]
#[derive(Debug, Clone, PartialEq)]
pub enum Surface {
    Plane(Plane),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
    Bezier(BezierSurface),
    BSpline(BSplineSurface),
    Extrusion(ExtrusionSurface),
    Revolution(RevolutionSurface),
    Offset(OffsetSurface),
    Trimmed(TrimmedSurface),
}

// The `ParametricSurface` impl of `Surface` is in eval.rs.

impl Surface {
    /// What identifies a B-spline or Bézier surface and its unchanged clones (for caches
    /// keyed by surface); `None` for others.
    pub(crate) fn shared_id(&self) -> Option<super::SurfaceId> {
        match self {
            Surface::BSpline(b) => Some(b.id()),
            Surface::Bezier(b) => Some(b.id()),
            _ => None,
        }
    }

    /// The point and first derivatives at `(u, v)` for each `u` of `us` (best ascending), as
    /// `d1` gives them one by one; at once (for less work) on a B-spline surface.
    pub fn d1_along_u(&self, us: &[f64], v: f64) -> Vec<(Point, Vector, Vector)> {
        use super::ParametricSurface;
        match self {
            Surface::BSpline(b) => b.d1_along_u(us, v),
            _ => us.iter().map(|&u| self.d1(u, v)).collect(),
        }
    }

    /// The points at `(u, v)` for each `u` of `us` (best ascending), as `point` gives them
    /// one by one.
    pub fn points_along_u(&self, us: &[f64], v: f64) -> Vec<Point> {
        use super::{ParametricCurve, ParametricSurface};
        match self {
            Surface::BSpline(b) => b.points_along_u(us, v),
            // (The basis point at v once, turned for each u.)
            Surface::Revolution(r) => {
                let at = r.basis().point(v);
                us.iter().map(|&u| at.transformed(&Transform::rotation(r.axis(), u))).collect()
            }
            _ => us.iter().map(|&u| self.point(u, v)).collect(),
        }
    }

    /// The points at `(u, v)` for each `v` of `vs` (a row each) and each `u` of `us`, as
    /// [`Self::points_along_u`] gives them row by row; an extrusion's basis points, or a
    /// revolution's rotations, found once for all rows.
    pub fn points_on_grid(&self, us: &[f64], vs: &[f64]) -> Vec<Vec<Point>> {
        use super::ParametricCurve;
        match self {
            Surface::Extrusion(e) => {
                let at: Vec<Point> = us.iter().map(|&u| e.basis().point(u)).collect();
                let direction = Vector::from(e.direction());
                vs.iter().map(|&v| at.iter().map(|&p| p + direction * v).collect()).collect()
            }
            // (The rotation to each u built once for all rows.)
            Surface::Revolution(r) => {
                let turns: Vec<Transform> = us.iter().map(|&u| Transform::rotation(r.axis(), u)).collect();
                vs.iter()
                    .map(|&v| {
                        let at = r.basis().point(v);
                        turns.iter().map(|t| at.transformed(t)).collect()
                    })
                    .collect()
            }
            _ => vs.iter().map(|&v| self.points_along_u(us, v)).collect(),
        }
    }

    /// The parameters `(u, v)` of a point on (or near) an elementary surface; `None` for
    /// other surfaces. Angular parameters are in `[0, 2π)`.
    pub fn parameters(&self, p: Point) -> Option<(f64, f64)> {
        Some(match self {
            Surface::Plane(s) => s.parameters(p),
            Surface::Cylinder(s) => s.parameters(p),
            Surface::Cone(s) => s.parameters(p),
            Surface::Sphere(s) => s.parameters(p),
            Surface::Torus(s) => s.parameters(p),
            Surface::Revolution(s) => s.parameters(p),
            Surface::Extrusion(s) => s.parameters(p),
            Surface::Offset(s) => return s.turned_tube_parameters(p),
            _ => return None,
        })
    }
}

impl Transformable for Surface {
    fn transformed(&self, t: &Transform) -> Self {
        match self {
            Surface::Plane(s) => Surface::Plane(s.transformed(t)),
            Surface::Cylinder(s) => Surface::Cylinder(s.transformed(t)),
            Surface::Cone(s) => Surface::Cone(s.transformed(t)),
            Surface::Sphere(s) => Surface::Sphere(s.transformed(t)),
            Surface::Torus(s) => Surface::Torus(s.transformed(t)),
            Surface::Revolution(s) => Surface::Revolution(s.transformed(t)),
            Surface::BSpline(s) => Surface::BSpline(s.transformed(t)),
            Surface::Extrusion(s) => Surface::Extrusion(s.transformed(t)),
            Surface::Bezier(s) => Surface::Bezier(s.transformed(t)),
            Surface::Offset(s) => Surface::Offset(s.transformed(t)),
            Surface::Trimmed(s) => Surface::Trimmed(s.transformed(t)),
        }
    }
}

/// The coordinates of `p` in `frame`.
fn local_coordinates(frame: &Frame, p: Point) -> (f64, f64, f64) {
    let d = p - frame.origin();
    (d.dot(Vector::from(frame.x())), d.dot(Vector::from(frame.y())), d.dot(Vector::from(frame.z())))
}

/// An angle from `atan2` (in `[-π, π]`) moved into `[0, 2π)`.
fn angle_in_period(angle: f64) -> f64 {
    // As OCCT's ElSLib: an angle a rounding error below 0 is 0, not 2π.
    if angle < -f64::EPSILON {
        angle + std::f64::consts::TAU
    } else {
        angle.max(0.0)
    }
}

/// An infinite plane: the XY plane of `frame`, parametrized by the frame's X and Y axes.
#[doc(alias = "gp_Pln")]
#[doc(alias = "Geom_Plane")]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plane {
    frame: Frame,
}

impl Plane {
    /// The XY plane of the world frame.
    #[doc(alias = "gp::XOY")]
    pub const XY: Plane = Plane::from_frame(Frame::WORLD);

    /// The plane through `origin` with normal `normal`.
    pub fn new(origin: Point, normal: Direction) -> Self {
        Self::from_frame(Frame::from_z(origin, normal))
    }

    pub const fn from_frame(frame: Frame) -> Self {
        Self { frame }
    }

    /// The plane `a·x + b·y + c·z + d = 0`; `None` if `(a, b, c)` is (near) zero.
    ///
    /// The normal is `(a, b, c)` normalized and the X axis the default one
    /// [`Frame::from_z`] gives for that normal. The origin is where the plane crosses the
    /// world axis of the largest coefficient (`d` need not be scaled to a unit normal).
    pub fn from_equation(a: f64, b: f64, c: f64, d: f64) -> Option<Self> {
        let normal = Direction::try_new(a, b, c)?;
        let (aa, ab, ac) = (a.abs(), b.abs(), c.abs());
        let on_x = || Point::new(-d / a, 0.0, 0.0);
        let on_y = || Point::new(0.0, -d / b, 0.0);
        let on_z = || Point::new(0.0, 0.0, -d / c);
        // The same case split as the default frame X axis, on the raw coefficients.
        let (origin, hint) = if ab <= aa && ab <= ac {
            if aa > ac { (on_x(), (-c, 0.0, a)) } else { (on_z(), (c, 0.0, -a)) }
        } else if aa <= ab && aa <= ac {
            if ab > ac { (on_y(), (0.0, -c, b)) } else { (on_z(), (0.0, c, -b)) }
        } else if aa > ab {
            (on_x(), (-b, a, 0.0))
        } else {
            (on_y(), (b, -a, 0.0))
        };
        Some(Self::from_frame(Frame::new(origin, normal, Direction::new(hint.0, hint.1, hint.2))))
    }

    /// Coefficients `(a, b, c, d)` of the plane's equation, with `(a, b, c)` the unit normal.
    pub fn equation(&self) -> (f64, f64, f64, f64) {
        let n = self.frame().z();
        let o = self.frame().origin();
        (n.x(), n.y(), n.z(), -(n.x() * o.x + n.y() * o.y + n.z() * o.z))
    }

    pub fn frame(&self) -> &Frame {
        &self.frame
    }

    pub fn origin(&self) -> Point {
        self.frame.origin()
    }

    pub fn normal(&self) -> Direction {
        self.frame.z()
    }

    /// Unsigned distance from `p` to the plane.
    pub fn distance(&self, p: Point) -> f64 {
        (p - self.origin()).dot(Vector::from(self.normal())).abs()
    }

    pub fn contains(&self, p: Point, tolerance: f64) -> bool {
        self.distance(p) <= tolerance
    }

    /// The parameters `(u, v)` of `p` projected onto the plane: its coordinates along the
    /// frame's X and Y axes.
    pub fn parameters(&self, p: Point) -> (f64, f64) {
        let (x, y, _) = local_coordinates(&self.frame, p);
        (x, y)
    }
}

impl Transformable for Plane {
    fn transformed(&self, t: &Transform) -> Self {
        Plane::from_frame(self.frame.transformed(t))
    }
}

// The `ParametricSurface` impl of `Plane` is in eval.rs.

/// An infinite cylinder of the given radius around the Z axis of `frame`, parametrized by
/// `u` (angle from the frame's X axis) and `v` (height along Z).
#[doc(alias = "gp_Cylinder")]
#[doc(alias = "Geom_CylindricalSurface")]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cylinder {
    frame: Frame,
    radius: f64,
}

impl Cylinder {
    /// Panics if `radius` is negative.
    pub fn new(frame: Frame, radius: f64) -> Self {
        assert!(radius >= 0.0, "negative cylinder radius {radius}");
        Self { frame, radius }
    }

    pub fn frame(&self) -> &Frame {
        &self.frame
    }

    pub fn radius(&self) -> f64 {
        self.radius
    }

    /// The parameters `(u, v)` of `p` on (or near) the cylinder: its angle around the axis
    /// from the frame's X axis, in `[0, 2π)`, and its height along the axis.
    pub fn parameters(&self, p: Point) -> (f64, f64) {
        let (x, y, z) = local_coordinates(&self.frame, p);
        (angle_in_period(y.atan2(x)), z)
    }
}

impl Transformable for Cylinder {
    fn transformed(&self, t: &Transform) -> Self {
        Cylinder::new(self.frame.transformed(t), self.radius * t.scale_factor().abs())
    }
}

// The `ParametricSurface` impl of `Cylinder` is in eval.rs.

/// An infinite cone around the Z axis of `frame`, with radius `radius` in the frame's XY
/// plane and half-angle `semi_angle` (radians, in (-PI/2, PI/2), non-zero). Parametrized
/// by `u` (angle) and `v` (distance along a generating line).
#[doc(alias = "gp_Cone")]
#[doc(alias = "Geom_ConicalSurface")]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cone {
    frame: Frame,
    semi_angle: f64,
    radius: f64,
    /// The semi-angle's sine and cosine (every evaluation needs them).
    semi_angle_sin_cos: (f64, f64),
}

impl Cone {
    /// Panics on an invalid angle or a negative radius.
    pub fn new(frame: Frame, semi_angle: f64, radius: f64) -> Self {
        assert!(
            semi_angle != 0.0 && semi_angle.abs() < std::f64::consts::FRAC_PI_2,
            "invalid cone semi-angle {semi_angle}"
        );
        assert!(radius >= 0.0, "negative cone radius {radius}");
        Self { frame, semi_angle, radius, semi_angle_sin_cos: semi_angle.sin_cos() }
    }

    pub fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The semi-angle's sine and cosine.
    pub fn semi_angle_sin_cos(&self) -> (f64, f64) {
        self.semi_angle_sin_cos
    }

    pub fn semi_angle(&self) -> f64 {
        self.semi_angle
    }

    pub fn radius(&self) -> f64 {
        self.radius
    }

    /// The parameters `(u, v)` of `p` on (or near) the cone: its angle around the axis
    /// and its distance along the generating line from the reference circle.
    ///
    /// A point nearer the generating line opposite its own angle (beyond the apex) gets
    /// the angle of that line, which is the point's angle plus π and may then reach up to
    /// 3π; otherwise the angle is in `[0, 2π)`. A point on the axis gets angle 0.
    pub fn parameters(&self, p: Point) -> (f64, f64) {
        let (x, y, z) = local_coordinates(&self.frame, p);
        let rho = x.hypot(y);
        let (sin, cos) = self.semi_angle_sin_cos;
        let r = self.radius;
        let u0 = if rho > 0.0 { angle_in_period(y.atan2(x)) } else { 0.0 };
        // Distance of the point at signed radial coordinate s from the generating line.
        let off_line = |s: f64| ((s - r) * cos - z * sin).abs();
        if rho > 0.0 && off_line(-rho) < off_line(rho) {
            (angle_in_period(u0 + std::f64::consts::PI), (-rho - r) * sin + z * cos)
        } else {
            (u0, (rho - r) * sin + z * cos)
        }
    }

    /// The apex: where the generating lines meet, at `v = -radius / sin(semi_angle)`.
    pub fn apex(&self) -> Point {
        let v = -self.radius / self.semi_angle.sin();
        self.frame.origin() + Vector::from(self.frame.z()) * (v * self.semi_angle.cos())
    }
}

impl Transformable for Cone {
    fn transformed(&self, t: &Transform) -> Self {
        Cone::new(self.frame.transformed(t), self.semi_angle, self.radius * t.scale_factor().abs())
    }
}

// The `ParametricSurface` impl of `Cone` is in eval.rs.

/// A sphere centered at the origin of `frame`, parametrized by `u` (longitude from the X
/// axis) and `v` (latitude from the XY plane, in [-PI/2, PI/2]).
#[doc(alias = "gp_Sphere")]
#[doc(alias = "Geom_SphericalSurface")]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sphere {
    frame: Frame,
    radius: f64,
}

impl Sphere {
    /// Panics if `radius` is negative.
    pub fn new(frame: Frame, radius: f64) -> Self {
        assert!(radius >= 0.0, "negative sphere radius {radius}");
        Self { frame, radius }
    }

    pub fn frame(&self) -> &Frame {
        &self.frame
    }

    pub fn radius(&self) -> f64 {
        self.radius
    }

    /// The parameters `(u, v)` of `p` on (or near) the sphere: its longitude from the
    /// frame's X axis, in `[0, 2π)` (0 on the poles' axis), and its latitude from the XY
    /// plane, in `[-π/2, π/2]`.
    pub fn parameters(&self, p: Point) -> (f64, f64) {
        let (x, y, z) = local_coordinates(&self.frame, p);
        let rho = x.hypot(y);
        let u = if rho > 0.0 { angle_in_period(y.atan2(x)) } else { 0.0 };
        (u, z.atan2(rho))
    }
}

impl Transformable for Sphere {
    fn transformed(&self, t: &Transform) -> Self {
        Sphere::new(self.frame.transformed(t), self.radius * t.scale_factor().abs())
    }
}

// The `ParametricSurface` impl of `Sphere` is in eval.rs.

/// The part of a surface over the parameter rectangle `[u1, u2] x [v1, v2]`.
#[doc(alias = "Geom_RectangularTrimmedSurface")]
#[derive(Debug, Clone, PartialEq)]
pub struct TrimmedSurface {
    basis: Box<Surface>,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
}

impl TrimmedSurface {
    /// The part of `basis` over `[u1, u2] x [v1, v2]`.
    ///
    /// In a periodic direction the second bound is moved by whole periods to lie just
    /// above the first, at most one period (plus `tolerance::PARAMETRIC`) away; a full turn
    /// such as `[0, 2π]` is kept as given. In a non-periodic direction a decreasing range
    /// reverses the basis in that direction, so the trimmed surface covers the same points
    /// with an increasing range (and the opposite normal). Panics on an empty range or,
    /// in a non-periodic direction, a bound outside the basis' domain.
    pub fn new(basis: Surface, u1: f64, u2: f64, v1: f64, v2: f64) -> Self {
        use super::ParametricSurface;
        let mut basis = basis;
        let (first_u, last_u, first_v, last_v) = basis.bounds();
        let (u1, u2) = if basis.is_u_periodic() {
            periodic_trim(u1, u2, basis.u_period().expect("periodic surface without a u period"))
        } else {
            if bounded_trim(u1, u2, first_u, last_u) {
                // Reversed in place: the same points, now with an increasing range.
                let range = (basis.u_reversed_parameter(u1), basis.u_reversed_parameter(u2));
                basis.u_reverse();
                range
            } else {
                (u1, u2)
            }
        };
        let (v1, v2) = if basis.is_v_periodic() {
            periodic_trim(v1, v2, basis.v_period().expect("periodic surface without a v period"))
        } else {
            if bounded_trim(v1, v2, first_v, last_v) {
                // Reversed in place: the same points, now with an increasing range.
                let range = (basis.v_reversed_parameter(v1), basis.v_reversed_parameter(v2));
                basis.v_reverse();
                range
            } else {
                (v1, v2)
            }
        };
        Self { basis: Box::new(basis), u1, u2, v1, v2 }
    }

    /// The part of `basis` over the rectangle between `(u1, v1)` and `(u2, v2)`, with the
    /// trimmed surface's u direction running along the basis' if `u_sense` and against it
    /// otherwise (likewise v), as a STEP rectangular trimmed surface gives it.
    ///
    /// In a periodic direction `u1` is brought into the basis' first period and `u2` within
    /// one period above it; in a non-periodic one the bounds are sorted, a swap counting as
    /// one more reversal. `None` for equal bounds, or bounds outside a non-periodic
    /// direction's domain by more than `tolerance::PARAMETRIC`.
    pub fn with_senses(basis: Surface, u1: f64, u2: f64, v1: f64, v2: f64, u_sense: bool, v_sense: bool) -> Option<Self> {
        use super::ParametricSurface;
        let (first_u, last_u, first_v, last_v) = basis.bounds();
        let (u1, u2, u_same) = sensed_trim(u1, u2, u_sense, first_u, last_u, basis.is_u_periodic())?;
        let (v1, v2, v_same) = sensed_trim(v1, v2, v_sense, first_v, last_v, basis.is_v_periodic())?;
        let mut trimmed = Self { basis: Box::new(basis), u1, u2, v1, v2 };
        if !u_same {
            trimmed.u_reverse();
        }
        if !v_same {
            trimmed.v_reverse();
        }
        Some(trimmed)
    }


    pub fn basis(&self) -> &Surface {
        &self.basis
    }

    /// The trimming rectangle `(u1, u2, v1, v2)`.
    pub fn trim(&self) -> (f64, f64, f64, f64) {
        (self.u1, self.u2, self.v1, self.v2)
    }
}

impl super::ParametricSurface for TrimmedSurface {
    fn bounds(&self) -> (f64, f64, f64, f64) {
        (self.u1, self.u2, self.v1, self.v2)
    }
    // A trimmed direction is never closed, even a full turn of a periodic one; its
    // periodicity, continuity and evaluation are the basis'.
    fn is_u_closed(&self) -> bool {
        false
    }
    fn is_v_closed(&self) -> bool {
        false
    }
    fn is_u_periodic(&self) -> bool {
        self.basis.is_u_periodic()
    }
    fn is_v_periodic(&self) -> bool {
        self.basis.is_v_periodic()
    }
    fn u_period(&self) -> Option<f64> {
        self.basis.u_period()
    }
    fn v_period(&self) -> Option<f64> {
        self.basis.v_period()
    }
    fn continuity(&self) -> super::Continuity {
        self.basis.continuity()
    }
    fn is_cn_u(&self, n: u32) -> bool {
        self.basis.is_cn_u(n)
    }
    fn is_cn_v(&self, n: u32) -> bool {
        self.basis.is_cn_v(n)
    }
    fn point(&self, u: f64, v: f64) -> Point {
        self.basis.point(u, v)
    }
    fn d1(&self, u: f64, v: f64) -> (Point, Vector, Vector) {
        self.basis.d1(u, v)
    }
    fn d2(&self, u: f64, v: f64) -> super::SurfaceD2 {
        self.basis.d2(u, v)
    }
    fn d3(&self, u: f64, v: f64) -> super::SurfaceD3 {
        self.basis.d3(u, v)
    }
    fn dn(&self, u: f64, v: f64, nu: u32, nv: u32) -> Vector {
        self.basis.dn(u, v, nu, nv)
    }
    /// The basis' u-iso, limited to the trimmed v range.
    fn u_iso(&self, u: f64) -> Curve {
        Curve::Trimmed(super::curve::TrimmedCurve::new(self.basis.u_iso(u), self.v1, self.v2))
    }
    /// The basis' v-iso, limited to the trimmed u range.
    fn v_iso(&self, v: f64) -> Curve {
        Curve::Trimmed(super::curve::TrimmedCurve::new(self.basis.v_iso(v), self.u1, self.u2))
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        self.basis.u_reversed_parameter(u)
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        self.basis.v_reversed_parameter(v)
    }
    /// Reverses the basis in u; the trimmed range follows so the same points are covered.
    fn u_reverse(&mut self) {
        let (u1, u2) = (self.basis.u_reversed_parameter(self.u2), self.basis.u_reversed_parameter(self.u1));
        self.basis.u_reverse();
        (self.u1, self.u2) = (u1, u2);
    }
    /// Reverses the basis in v; the trimmed range follows so the same points are covered.
    fn v_reverse(&mut self) {
        let (v1, v2) = (self.basis.v_reversed_parameter(self.v2), self.basis.v_reversed_parameter(self.v1));
        self.basis.v_reverse();
        (self.v1, self.v2) = (v1, v2);
    }
    fn resolution(&self, tolerance: f64) -> (f64, f64) {
        self.basis.resolution(tolerance)
    }
}

/// A trimming range `(t1, t2)` in a periodic direction: `t1` as given and `t2` moved by
/// whole periods into `(t1, t1 + period + tolerance::PARAMETRIC]`. Panics on an empty range.
fn periodic_trim(t1: f64, t2: f64, period: f64) -> (f64, f64) {
    let eps = crate::tolerance::PARAMETRIC;
    assert!((t1 - t2).abs() > eps, "empty trimming range [{t1}, {t2}]");
    let mut t2 = t2;
    if t2 <= t1 {
        t2 += period * ((t1 - t2) / period).floor().max(0.0);
        while t2 <= t1 {
            t2 += period;
        }
    } else if t2 > t1 + period + eps {
        t2 -= period * ((t2 - t1 - period - eps) / period).floor().max(0.0);
        while t2 > t1 + period + eps {
            t2 -= period;
        }
    }
    (t1, t2)
}

/// Checks a trimming range in a non-periodic direction with domain `[first, last]` and
/// tells whether it is decreasing. Panics on an empty range or a bound outside the domain.
fn bounded_trim(t1: f64, t2: f64, first: f64, last: f64) -> bool {
    let eps = crate::tolerance::PARAMETRIC;
    assert!((t1 - t2).abs() > eps, "empty trimming range [{t1}, {t2}]");
    for t in [t1, t2] {
        assert!(first - eps <= t && t <= last + eps, "trimming bound {t} outside [{first}, {last}]");
    }
    t1 > t2
}

/// One direction of [`TrimmedSurface::with_senses`]: the stored range and whether the
/// trimmed surface runs along the basis in that direction; `None` for an invalid range.
fn sensed_trim(t1: f64, t2: f64, sense: bool, first: f64, last: f64, periodic: bool) -> Option<(f64, f64, bool)> {
    let eps = crate::tolerance::PARAMETRIC;
    if t1 == t2 {
        return None;
    }
    if periodic {
        let precision = ((t2 - t1).abs() / 2.0).min(eps);
        let (a, b) = super::adaptor::adjust_periodic(first, last, precision, t1, t2);
        return Some((a, b, sense));
    }
    let (lo, hi, same) = if t1 < t2 { (t1, t2, sense) } else { (t2, t1, !sense) };
    if first - lo > eps || hi - last > eps {
        return None;
    }
    Some((lo, hi, same))
}

/// A polynomial of degree at most four in `x, y, z`: `self.0[i][j][k]` is the coefficient
/// of `xⁱ yʲ zᵏ`.
#[derive(Default, Clone)]
struct Quartic([[[f64; 5]; 5]; 5]);

impl Quartic {
    fn terms() -> impl Iterator<Item = (usize, usize, usize)> {
        (0..5).flat_map(|i| (0..5 - i).flat_map(move |j| (0..5 - i - j).map(move |k| (i, j, k))))
    }

    fn plus(&self, other: &Quartic) -> Quartic {
        let mut r = self.clone();
        for (i, j, k) in Self::terms() {
            r.0[i][j][k] += other.0[i][j][k];
        }
        r
    }

    fn scaled(&self, factor: f64) -> Quartic {
        let mut r = self.clone();
        for (i, j, k) in Self::terms() {
            r.0[i][j][k] *= factor;
        }
        r
    }

    /// The product; terms beyond degree four (which the callers never produce) are dropped.
    fn times(&self, other: &Quartic) -> Quartic {
        let mut r = Quartic::default();
        for (i, j, k) in Self::terms() {
            let a = self.0[i][j][k];
            if a == 0.0 {
                continue;
            }
            for (l, m, n) in Self::terms() {
                if i + j + k + l + m + n <= 4 {
                    r.0[i + l][j + m][k + n] += a * other.0[l][m][n];
                }
            }
        }
        r
    }
}

impl Transformable for TrimmedSurface {
    fn transformed(&self, t: &Transform) -> Self {
        TrimmedSurface { basis: Box::new(self.basis.transformed(t)), ..*self }
    }
}

/// A torus around the Z axis of `frame`: the circle of radius `minor_radius` whose center
/// runs along the circle of radius `major_radius` in the frame's XY plane. Parametrized by
/// `u` (angle around the main axis) and `v` (angle around the tube).
#[doc(alias = "gp_Torus")]
#[doc(alias = "Geom_ToroidalSurface")]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Torus {
    frame: Frame,
    major_radius: f64,
    minor_radius: f64,
}

impl Torus {
    /// Panics if a radius is negative. A minor radius larger than the major one makes a
    /// self-intersecting (spindle) torus.
    pub fn new(frame: Frame, major_radius: f64, minor_radius: f64) -> Self {
        assert!(
            0.0 <= minor_radius && 0.0 <= major_radius,
            "invalid torus radii {major_radius}, {minor_radius}"
        );
        Self { frame, major_radius, minor_radius }
    }

    pub fn frame(&self) -> &Frame {
        &self.frame
    }

    pub fn major_radius(&self) -> f64 {
        self.major_radius
    }

    pub fn minor_radius(&self) -> f64 {
        self.minor_radius
    }

    /// The parameters `(u, v)` of `p` on (or near) the torus, both angles in `[0, 2π)`: `u`
    /// around the main axis from the frame's X axis, `v` around the tube from the outside
    /// of the XY plane.
    ///
    /// On a spindle torus (minor radius larger than the major one) a point can lie on the
    /// tube around either side of the axis; it gets the angle of the side whose tube it is
    /// nearer. A point on the tube's centre circle gets `v = 0`.
    pub fn parameters(&self, p: Point) -> (f64, f64) {
        let (x, y, z) = local_coordinates(&self.frame, p);
        let (big, small) = (self.major_radius, self.minor_radius);
        let mut theta = y.atan2(x);
        if big < small {
            let (s, c) = theta.sin_cos();
            let off_tube = |sign: f64| {
                let (dx, dy) = (x - sign * big * c, y - sign * big * s);
                (dx * dx + dy * dy + z * z - small * small).abs()
            };
            if off_tube(-1.0) < off_tube(1.0) {
                theta += std::f64::consts::PI;
            }
        }
        let u = angle_in_period(theta);
        let (s, c) = u.sin_cos();
        let a = x * c + y * s - big;
        let v = if a.hypot(z) <= f64::MIN_POSITIVE { 0.0 } else { angle_in_period(z.atan2(a)) };
        (u, v)
    }

    /// The 35 coefficients of the torus' implicit quartic `F(x, y, z) = 0` in world
    /// coordinates, in the monomial order
    /// `x⁴, y⁴, z⁴, x³y, x³z, y³x, y³z, z³x, z³y, x²y², x²z², y²z², x²yz, xy²z, xyz²,
    /// x³, y³, z³, x²y, x²z, y²x, y²z, z²x, z²y, xyz, x², y², z², xy, xz, yz, x, y, z, 1`.
    ///
    /// With `(ξ, η, ζ)` the point's coordinates in the torus' frame, major radius `R` and
    /// minor radius `r`,
    /// `F = (ξ² + η² + ζ²)² − 2(R² + r²)(ξ² + η²) + 2(R² − r²)ζ² + (R² − r²)²`,
    /// which is zero on the torus, negative inside the tube and positive outside it.
    pub fn implicit_coefficients(&self) -> [f64; 35] {
        let f = &self.frame;
        let o = f.origin() - Point::ORIGIN;
        // A local coordinate as an affine polynomial of the world coordinates.
        let affine = |axis: Direction| {
            let a = Vector::from(axis);
            let mut q = Quartic::default();
            q.0[1][0][0] = a.x;
            q.0[0][1][0] = a.y;
            q.0[0][0][1] = a.z;
            q.0[0][0][0] = -a.dot(o);
            q
        };
        let (xi, eta, zeta) = (affine(f.x()), affine(f.y()), affine(f.z()));
        let (xi2, eta2, zeta2) = (xi.times(&xi), eta.times(&eta), zeta.times(&zeta));
        let planar = xi2.plus(&eta2);
        let squared_distance = planar.plus(&zeta2);
        let (big2, small2) = (self.major_radius * self.major_radius, self.minor_radius * self.minor_radius);
        let mut fq = squared_distance.times(&squared_distance);
        fq = fq.plus(&planar.scaled(-2.0 * (big2 + small2)));
        fq = fq.plus(&zeta2.scaled(2.0 * (big2 - small2)));
        fq.0[0][0][0] += (big2 - small2) * (big2 - small2);
        const ORDER: [(usize, usize, usize); 35] = [
            (4, 0, 0), (0, 4, 0), (0, 0, 4),
            (3, 1, 0), (3, 0, 1), (1, 3, 0), (0, 3, 1), (1, 0, 3), (0, 1, 3),
            (2, 2, 0), (2, 0, 2), (0, 2, 2),
            (2, 1, 1), (1, 2, 1), (1, 1, 2),
            (3, 0, 0), (0, 3, 0), (0, 0, 3),
            (2, 1, 0), (2, 0, 1), (1, 2, 0), (0, 2, 1), (1, 0, 2), (0, 1, 2),
            (1, 1, 1),
            (2, 0, 0), (0, 2, 0), (0, 0, 2),
            (1, 1, 0), (1, 0, 1), (0, 1, 1),
            (1, 0, 0), (0, 1, 0), (0, 0, 1),
            (0, 0, 0),
        ];
        ORDER.map(|(i, j, k)| fq.0[i][j][k])
    }
}

impl Transformable for Torus {
    fn transformed(&self, t: &Transform) -> Self {
        let scale = t.scale_factor().abs();
        Torus::new(self.frame.transformed(t), self.major_radius * scale, self.minor_radius * scale)
    }
}

// The `ParametricSurface` impl of `Torus` is in eval.rs.

/// The surface swept by a curve translated along a direction:
/// `(u, v) -> basis(u) + v·direction`.
#[doc(alias = "Geom_SurfaceOfLinearExtrusion")]
#[derive(Debug, Clone, PartialEq)]
pub struct ExtrusionSurface {
    basis: Box<Curve>,
    direction: Direction,
    /// The points of a bounded basis that [`Self::parameters`] scans (made on first use).
    scan: super::patches::Shared<ExtrusionScan>,
}

/// The points of an extrusion's basis that [`ExtrusionSurface::parameters`] scans, and their
/// coordinates across the direction (in the frame `across` of the plane square to it).
#[derive(Debug)]
pub(crate) struct ExtrusionScan {
    across: (Vector, Vector),
    xy: Vec<(f64, f64)>,
}

impl ExtrusionSurface {
    pub fn new(basis: Curve, direction: Direction) -> Self {
        Self { basis: Box::new(basis), direction, scan: Default::default() }
    }

    pub fn basis(&self) -> &Curve {
        &self.basis
    }

    pub fn direction(&self) -> Direction {
        self.direction
    }
}

// The `ParametricSurface` impl of `ExtrusionSurface` is in eval.rs.

impl ExtrusionSurface {
    /// The parameters `(u, v)` of `p` (on or near the surface): `u` that of the basis
    /// curve's point closest to `p` seen along the direction, `v` the distance from that
    /// point to `p` along the direction.
    #[doc(alias = "ElSLib::Parameters")]
    pub fn parameters(&self, p: Point) -> (f64, f64) {
        use super::ParametricCurve;
        let d = Vector::from(self.direction);
        let flat = |v: Vector| v - d * v.dot(d);
        let gap = |u: f64| flat(self.basis.point(u) - p).length_squared();
        let (mut a, mut b) = (self.basis.first_parameter(), self.basis.last_parameter());
        let bounded = !(a <= -crate::tolerance::INFINITE || b >= crate::tolerance::INFINITE);
        if !bounded {
            // An unbounded basis: around the parameter of its point nearest to p's shadow.
            let t0 = match &*self.basis {
                super::curve::Curve::Line(l) => (p - l.origin).dot(Vector::from(l.direction)),
                _ => 0.0,
            };
            let reach = (p - self.basis.point(t0)).length() * 4.0 + 1.0;
            (a, b) = (t0 - reach, t0 + reach);
        }
        // A coarse scan, then Newton steps on the derivative of the squared gap.
        let n = 64;
        let step = (b - a) / n as f64;
        // (A bounded basis's points scanned are the same each time: kept, as coordinates across
        // the direction, the nearest found by those.)
        let scan = bounded
            .then(|| {
                self.scan.get(|| {
                    let x = if d.x.abs() < 0.9 { Vector::new(1.0, 0.0, 0.0) } else { Vector::new(0.0, 1.0, 0.0) };
                    let e1 = flat(x).normalized();
                    let e2 = d.cross(e1);
                    let xy = (0..=n).map(|i| self.basis.point(a + step * i as f64) - Point::ORIGIN).map(|q| (q.dot(e1), q.dot(e2))).collect();
                    Some(ExtrusionScan { across: (e1, e2), xy })
                })
            })
            .flatten();
        let (i, scanned) = match scan {
            Some(scan) => {
                let (e1, e2) = scan.across;
                let (px, py) = ((p - Point::ORIGIN).dot(e1), (p - Point::ORIGIN).dot(e2));
                let (i, _) = scan.xy.iter().enumerate().map(|(i, &(x, y))| (i, (x - px) * (x - px) + (y - py) * (y - py))).min_by(|x, y| x.1.total_cmp(&y.1)).expect("samples");
                // (Its gap as the steps measure it: at their first point.)
                (i, None)
            }
            None => (0..=n).map(|i| (i, gap(a + step * i as f64))).min_by(|x, y| x.1.total_cmp(&y.1)).map(|(i, g)| (i, Some(g))).expect("samples"),
        };
        let start = a + step * i as f64;
        let mut u = start;
        let (lo, hi) = (u - step, u + step);
        // (The gap at the last point the steps measured, and where.)
        let mut measured = (f64::NAN, f64::INFINITY);
        let mut scanned = scanned;
        for _ in 0..30 {
            let (c, d1, d2) = self.basis.d2(u);
            let (w, w1, w2) = (flat(c - p), flat(d1), flat(d2));
            measured = (u, w.length_squared());
            scanned.get_or_insert(measured.1);
            let (g1, g2) = (w.dot(w1), w1.dot(w1) + w.dot(w2));
            if g2 <= 0.0 {
                break;
            }
            let next = (u - g1 / g2).clamp(lo, hi);
            if (next - u).abs() <= 1e-15 * (1.0 + u.abs()) {
                u = next;
                break;
            }
            u = next;
        }
        let scanned = scanned.unwrap_or_else(|| gap(start));
        let at_u = if (measured.0 - u).abs() <= 1e-15 * (1.0 + u.abs()) { measured.1 } else { gap(u) };
        if at_u > scanned {
            u = start;
        }
        if let Some(period) = self.basis.period() {
            u = a + (u - a).rem_euclid(period);
        }
        (u, (p - self.basis.point(u)).dot(d))
    }
}

impl Transformable for ExtrusionSurface {
    fn transformed(&self, t: &Transform) -> Self {
        ExtrusionSurface::new(self.basis.transformed(t), self.direction.transformed(t))
    }
}

/// The surface swept by a curve rotated about an axis: `(u, v) -> basis(v)` rotated by
/// angle `u` (u in [0, 2π), v along the basis).
#[doc(alias = "Geom_SurfaceOfRevolution")]
#[derive(Debug, Clone, PartialEq)]
pub struct RevolutionSurface {
    basis: Box<Curve>,
    axis: Axis,
    /// The meridian points (radius, height) that [`Self::parameters`] scans over the
    /// basis's whole range (made on first use).
    scan: super::patches::Shared<Vec<(f64, f64)>>,
}

impl RevolutionSurface {
    pub fn new(basis: Curve, axis: Axis) -> Self {
        Self { basis: Box::new(basis), axis, scan: Default::default() }
    }

    pub fn basis(&self) -> &Curve {
        &self.basis
    }

    pub fn axis(&self) -> Axis {
        self.axis
    }

    /// The parameters `(u, v)` of `p` (on or near the surface): `v` that of the basis
    /// curve's point closest to `p` in the meridian half-plane (radius from the axis against
    /// height along it), `u` in `[0, 2π)` the angle from that point to `p` about the axis.
    #[doc(alias = "ElSLib::Parameters")]
    pub fn parameters(&self, p: Point) -> (f64, f64) {
        use super::ParametricCurve;
        let o = self.axis.origin;
        let z = Vector::from(self.axis.direction);
        let meridian = |q: Point| {
            let d = q - o;
            let h = d.dot(z);
            ((d - z * h).length(), h)
        };
        let (rp, hp) = meridian(p);
        // A circle in a plane through the axis (a torus's meridian): in closed form, the
        // point's angle on the circle seen in its meridian half-plane.
        if let super::curve::Curve::Circle(circle) = &*self.basis {
            let f = circle.frame();
            let (x, y) = (Vector::from(f.x()), Vector::from(f.y()));
            let normal = x.cross(y);
            let center = circle.center() - o;
            let in_meridian = normal.dot(z).abs() <= 1e-12 && normal.dot(center).abs() <= 1e-12 * (1.0 + center.length());
            let radial_c = center - z * center.dot(z);
            if in_meridian && radial_c.length() > 1e-12 {
                // p turned back into the plane of the circle, on the side of the axis its
                // centre is on or on the other (where an arc crossing over from its centre,
                // as a concave fillet's about a thin shaft, lies): there, the one nearer the
                // circle, preferring a point within the basis's range.
                let e = radial_c.normalized();
                let (first, last) = (self.basis.first_parameter(), self.basis.last_parameter());
                let angle_of = |q: Point| {
                    let d = q - circle.center();
                    let v = d.dot(y).atan2(d.dot(x));
                    let v = if v < first - 1e-12 && last - first >= std::f64::consts::TAU - 1e-12 { v + std::f64::consts::TAU } else { v };
                    if v < first - 1e-12 { v + std::f64::consts::TAU } else { v }
                };
                let candidates = [o + e * rp + z * hp, o - e * rp + z * hp].map(|q| {
                    let v = angle_of(q);
                    let within = v <= last + 1e-9;
                    ((q.distance(circle.center()) - circle.radius()).abs(), !within, v)
                });
                let [a, b] = candidates;
                // (Nearer the circle, by more than rounding; else within the range.)
                let near = 1e-9 * (1.0 + circle.radius());
                let (_, _, v) = if (a.0 - b.0).abs() > near { if a.0 <= b.0 { a } else { b } } else if a.1 && !b.1 { b } else { a };
                let c = self.basis.point(v) - o;
                let (rc, rq) = (c - z * c.dot(z), (p - o) - z * (p - o).dot(z));
                let u = z.dot(rc.cross(rq)).atan2(rc.dot(rq));
                return (angle_in_period(u), v);
            }
        }
        self.parameters_between(p, self.basis.first_parameter(), self.basis.last_parameter())
    }

    /// [`parameters`](Self::parameters) with `v` sought within `[first, last]` of the basis
    /// only (a face's range: where the basis crosses the axis, the point's nearest point may
    /// lie on its half across the axis, with the normal the other way).
    pub fn parameters_between(&self, p: Point, first: f64, last: f64) -> (f64, f64) {
        use super::ParametricCurve;
        let o = self.axis.origin;
        let z = Vector::from(self.axis.direction);
        let meridian = |q: Point| {
            let d = q - o;
            let h = d.dot(z);
            ((d - z * h).length(), h)
        };
        let (rp, hp) = meridian(p);
        let gap = |v: f64| {
            let (r, h) = meridian(self.basis.point(v));
            (r - rp).powi(2) + (h - hp).powi(2)
        };
        let (mut a, mut b) = (first, last);
        if a <= -crate::tolerance::INFINITE || b >= crate::tolerance::INFINITE {
            // An unbounded basis (a line): around the parameter closest to p.
            let t0 = match &*self.basis {
                super::curve::Curve::Line(l) => (p - l.origin).dot(Vector::from(l.direction)),
                _ => 0.0,
            };
            let reach = (p - o).length() * 4.0 + 1.0;
            (a, b) = (t0 - reach, t0 + reach);
        }
        // A coarse scan, then Newton steps on the derivative of the squared gap.
        let n = 48;
        let step = (b - a) / n as f64;
        // (Over the basis's whole range, the points scanned are the same each time: kept.)
        let whole = a == self.basis.first_parameter() && b == self.basis.last_parameter();
        let scan = whole.then(|| self.scan.get(|| Some((0..=n).map(|i| meridian(self.basis.point(a + step * i as f64))).collect()))).flatten();
        let (i, scanned) = match scan {
            Some(points) => points.iter().enumerate().map(|(i, &(r, h))| (i, (r - rp).powi(2) + (h - hp).powi(2))).min_by(|x, y| x.1.total_cmp(&y.1)),
            None => (0..=n).map(|i| (i, gap(a + step * i as f64))).min_by(|x, y| x.1.total_cmp(&y.1)),
        }
        .expect("samples");
        let mut v = a + step * i as f64;
        let (lo, hi) = (v - step, v + step);
        let mut converged = false;
        // (The gap at the last point Newton measured, and where: that of its end, once it
        // stops moving.)
        let mut measured = (f64::NAN, f64::INFINITY);
        for _ in 0..30 {
            let (c, d1, d2) = self.basis.d2(v);
            let d = c - o;
            let h = d.dot(z);
            let radial = d - z * h;
            let r = radial.length().max(1e-300);
            measured = (v, (radial.length() - rp).powi(2) + (h - hp).powi(2));
            let (h1, h2) = (d1.dot(z), d2.dot(z));
            let (rad1, rad2) = (d1 - z * h1, d2 - z * h2);
            let r1 = radial.dot(rad1) / r;
            let r2 = (rad1.dot(rad1) + radial.dot(rad2) - r1 * r1) / r;
            // With g = (r - rp)² + (h - hp)²: g' / 2 and g'' / 2.
            let g1 = (r - rp) * r1 + (h - hp) * h1;
            let g2 = r1 * r1 + (r - rp) * r2 + h1 * h1 + (h - hp) * h2;
            if g2 <= 0.0 {
                break;
            }
            let next = (v - g1 / g2).clamp(lo, hi);
            if (next - v).abs() <= 1e-15 * (1.0 + v.abs()) {
                v = next;
                converged = true;
                break;
            }
            v = next;
        }
        // Newton may stall (at the axis, where the meridian's radius has a kink): keep the
        // best of it, the scan and a golden-section search around the scan's best.
        let scan_best = a + step * i as f64;
        let mut at_v = if (measured.0 - v).abs() <= 1e-15 * (1.0 + v.abs()) { measured.1 } else { gap(v) };
        if at_v > scanned {
            (v, at_v) = (scan_best, scanned);
        }
        let (mut x, mut y) = ((scan_best - step).max(a.min(b)), (scan_best + step).min(a.max(b)));
        let ratio = 0.618_033_988_749_895;
        for _ in 0..if converged { 0 } else { 80 } {
            let (p1, p2) = (y - ratio * (y - x), x + ratio * (y - x));
            if gap(p1) < gap(p2) {
                y = p2;
            } else {
                x = p1;
            }
        }
        // (Converged, the bracket is the scan's best, unless cut by an end of the range.)
        let golden = 0.5 * (x + y);
        let at_golden = if converged && golden == scan_best { scanned } else { gap(golden) };
        if at_golden < at_v {
            v = golden;
        }
        let c = self.basis.point(v) - o;
        let (rc, rq) = (c - z * c.dot(z), (p - o) - z * (p - o).dot(z));
        let u = z.dot(rc.cross(rq)).atan2(rc.dot(rq));
        (angle_in_period(u), v)
    }
}

// The `ParametricSurface` impl of `RevolutionSurface` is in eval.rs.

impl Transformable for RevolutionSurface {
    fn transformed(&self, t: &Transform) -> Self {
        // A reflection turns the sense of turning round the axis over: reversing the axis
        // keeps each parameter pair on the image of its point.
        let axis = self.axis.transformed(t);
        let axis = if t.is_negative() { Axis::new(axis.origin, -axis.direction) } else { axis };
        RevolutionSurface::new(self.basis.transformed(t), axis)
    }
}

/// The surface at signed distance `offset` from a basis surface, along its normal.
#[doc(alias = "Geom_OffsetSurface")]
#[derive(Debug, Clone, PartialEq)]
pub struct OffsetSurface {
    basis: Box<Surface>,
    offset: f64,
    /// The equivalent non-offset surface, if there is one (made on first use), which
    /// evaluation then goes through.
    equivalent: super::patches::Shared<Surface>,
}

impl OffsetSurface {
    /// An offset of an offset surface is made on its basis, the offsets added (as OCCT's
    /// Geom_OffsetSurface does).
    pub fn new(basis: Surface, offset: f64) -> Self {
        match basis {
            Surface::Offset(inner) => Self { basis: inner.basis, offset: inner.offset + offset, equivalent: Default::default() },
            basis => Self { basis: Box::new(basis), offset, equivalent: Default::default() },
        }
    }

    /// The equivalent surface, kept: where it is parametrized like the offset (not a torus
    /// moved through its tube's middle circle).
    fn equivalent(&self) -> Option<&Surface> {
        self.equivalent.get(|| if self.turned_tube().is_some() { None } else { self.equivalent_surface() })
    }

    pub fn basis(&self) -> &Surface {
        &self.basis
    }

    pub fn offset(&self) -> f64 {
        self.offset
    }

    /// The parameters of `p` on (or near) a torus moved through its tube's middle circle,
    /// short of its axis (the offset no torus is parametrized like, see
    /// [`Self::equivalent_surface`]): the torus of the tube's size, its tube's angle half a turn
    /// on. `None` for other offsets.
    pub fn turned_tube_parameters(&self, p: Point) -> Option<(f64, f64)> {
        let (u, v) = self.turned_tube()?.parameters(p);
        Some((u, (v + std::f64::consts::PI) % std::f64::consts::TAU))
    }

    /// For a torus moved through its tube's middle circle, short of its axis: the torus its
    /// points lie on (each at the parameters of the point it comes from, the tube's angle
    /// turned half a turn). `None` for other offsets.
    fn turned_tube(&self) -> Option<Torus> {
        use super::ParametricSurface;
        let Surface::Torus(t) = &*self.basis else { return None };
        let f = t.frame();
        let (q, du, dv) = self.basis.d1(0.0, 0.0);
        let middle = f.origin() + Vector::from(f.x()) * t.major_radius();
        let minor = t.minor_radius() + if du.cross(dv).dot(q - middle) > 0.0 { self.offset } else { -self.offset };
        (minor < -crate::tolerance::LINEAR && -minor < t.major_radius()).then(|| Torus::new(*f, t.major_radius(), -minor))
    }

    pub fn set_offset(&mut self, offset: f64) {
        self.offset = offset;
        self.equivalent = Default::default();
    }

    /// The same surface as a non-offset one where that exists: a parallel plane, a
    /// cylinder, cone, sphere or torus with adjusted radius (flipped if the offset goes
    /// through the axis), the basis for a zero offset, and the same for a trimmed basis.
    /// `None` otherwise, or when the result would degenerate (e.g. zero radius).
    #[doc(alias = "Geom_OffsetSurface::Surface")]
    pub fn equivalent_surface(&self) -> Option<Surface> {
        self.equivalent_surface_over(None)
    }

    /// [`Self::equivalent_surface`] over the part of the basis within `bounds` (its `(u1, u2,
    /// v1, v2)`; the whole basis for `None`): a surface that is the offset there, though not
    /// necessarily beyond. (A surface of revolution whose meridian crosses its axis outside a
    /// face, as a whole ellipse turned about its minor axis does, is the revolution of the
    /// offset meridian only on the face's side of the axis: across it, the normal turns.)
    pub fn equivalent_surface_over(&self, bounds: Option<(f64, f64, f64, f64)>) -> Option<Surface> {
        use super::ParametricSurface;
        let d = self.offset;
        let basis = &*self.basis;
        if d == 0.0 {
            return Some(basis.clone());
        }
        // Whether the normal ∂u × ∂v points away from the axis at a sample point (frames
        // may be left-handed).
        let normal_at = |u: f64, v: f64| {
            let (p, du, dv) = basis.d1(u, v);
            (p, du.cross(dv))
        };
        let away = |frame: &Frame, p: Point, n: Vector| {
            let z = Vector::from(frame.z());
            let axis_point = frame.origin() + z * (p - frame.origin()).dot(z);
            n.dot(p - axis_point) > 0.0
        };
        // A radius that would vanish gives no surface.
        let usable = |r: f64| (r.abs() > crate::tolerance::LINEAR).then_some(r);
        Some(match basis {
            Surface::Plane(plane) => {
                // Along ∂u × ∂v = x × y (opposite to the frame's z for a left-handed frame,
                // as after reversing one parameter).
                let f = plane.frame();
                let shift = Vector::from(f.x()).cross(Vector::from(f.y())) * d;
                Surface::Plane(Plane::from_frame(plane.frame().transformed(&Transform::translation(shift))))
            }
            Surface::Cylinder(c) => {
                let (p, n) = normal_at(0.0, 0.0);
                let r = usable(c.radius() + if away(c.frame(), p, n) { d } else { -d })?;
                // Through the axis: the cylinder on the other side, its frame turned round so
                // that the parameters still match.
                let mut frame = *c.frame();
                if r < 0.0 {
                    frame.flip_x();
                    frame.flip_y();
                }
                Surface::Cylinder(Cylinder::new(frame, r.abs()))
            }
            Surface::Sphere(s) => {
                let (p, n) = normal_at(0.0, 0.0);
                let r = usable(s.radius() + if n.dot(p - s.frame().origin()) > 0.0 { d } else { -d })?;
                let mut frame = *s.frame();
                if r < 0.0 {
                    frame.flip_x();
                    frame.flip_y();
                    frame.flip_z();
                }
                Surface::Sphere(Sphere::new(frame, r.abs()))
            }
            Surface::Torus(t) => {
                // At the outer equator (elsewhere the tube may reach the axis).
                let (p, n) = normal_at(0.0, 0.0);
                let f = t.frame();
                let centre = f.origin() + Vector::from(f.x()) * t.major_radius();
                let minor = usable(t.minor_radius() + if n.dot(p - centre) > 0.0 { d } else { -d })?;
                // Past the axis, none (as OCCT's `Geom_OffsetSurface::Surface`): the tube
                // crosses itself there. (Through the tube's middle circle, the torus of the
                // tube's size: the same points, but each half a turn round the tube from where
                // the same parameters put it, see `turned_tube`.)
                if minor.abs() > t.major_radius() {
                    return None;
                }
                Surface::Torus(Torus::new(*f, t.major_radius(), minor.abs()))
            }
            Surface::Cone(c) => {
                // Points move cos α radially and -sin α along the axis (for an outward
                // normal): the cone with its reference radius grown by d·cos α, moved back by
                // d·sin α.
                let (p, n) = normal_at(0.0, 0.0);
                let d = if away(c.frame(), p, n) { d } else { -d };
                let (sin, cos) = c.semi_angle_sin_cos();
                let frame = c.frame().transformed(&Transform::translation(Vector::from(c.frame().z()) * (-d * sin)));
                Surface::Cone(Cone::new(frame, c.semi_angle(), c.radius() + d * cos))
            }
            Surface::Trimmed(t) => {
                let (u1, u2, v1, v2) = t.bounds();
                let offset = OffsetSurface::new(t.basis().clone(), d).equivalent_surface_over(Some(bounds.unwrap_or((u1, u2, v1, v2))))?;
                Surface::Trimmed(TrimmedSurface::new(offset, u1, u2, v1, v2))
            }
            // The normal of an extrusion is the basis's tangent across the direction: the
            // extrusion of the basis offset across it.
            Surface::Extrusion(e) => {
                let direction = e.direction();
                let candidate = Surface::Extrusion(ExtrusionSurface::new(offset_across(e.basis(), d, direction)?, direction));
                return self.reproduced_by(candidate, bounds);
            }
            // The normal of a surface of revolution lies in the meridian plane: the revolution
            // of the meridian offset within its plane.
            Surface::Revolution(r) => {
                use super::ParametricCurve;
                let axis = r.axis();
                let (a, o) = (Vector::from(axis.direction), axis.origin);
                let meridian = r.basis();
                // (A window of unbounded parameters where points stay finite: hyperbolas grow
                // exponentially.)
                let (lo, hi) = match bounds {
                    Some((_, _, v1, v2)) => (v1, v2),
                    None => (meridian.first_parameter(), meridian.last_parameter()),
                };
                let (lo, hi) = (lo.max(-10.0), hi.min(10.0));
                let samples: Vec<Point> = (0..=16).map(|i| meridian.point(lo + (hi - lo) * i as f64 / 16.0)).collect();
                let plane_normal = samples.iter().filter(|p| (**p - Point::ORIGIN).length().is_finite()).find_map(|&p| {
                    let radial = (p - o) - a * (p - o).dot(a);
                    (radial.length() > crate::tolerance::LINEAR).then(|| Direction::try_from_vector(a.cross(radial))).flatten()
                })?;
                // ∂u × ∂v = (a × r) × C' = -(C' × m) |a × r|.
                let offset_meridian = offset_across(meridian, -d, plane_normal)?;
                // (Over a face's range alone, the meridian trimmed to it: its offset beyond,
                // across the axis, would turn round the same surface again, a second time
                // over the face's points.)
                let offset_meridian = match bounds {
                    Some((_, _, v1, v2)) if v1.is_finite() && v2.is_finite() && v2 > v1 => Curve::Trimmed(super::curve::TrimmedCurve::new(offset_meridian, v1, v2)),
                    _ => offset_meridian,
                };
                return self.reproduced_by(Surface::Revolution(RevolutionSurface::new(offset_meridian, axis)), bounds);
            }
            _ => return None,
        })
    }

    /// `candidate` if it matches this offset surface at sample points (a check for
    /// equivalents derived under assumptions, such as a planar meridian).
    fn reproduced_by(&self, candidate: Surface, bounds: Option<(f64, f64, f64, f64)>) -> Option<Surface> {
        use super::ParametricSurface;
        let (u1, u2, v1, v2) = bounds.unwrap_or_else(|| self.basis.bounds());
        let clip = |x: f64| x.clamp(-10.0, 10.0);
        let (u1, u2, v1, v2) = (clip(u1), clip(u2), clip(v1), clip(v2));
        let scale = self.offset.abs().max(1.0);
        for i in 0..=4 {
            for j in 0..=4 {
                let (u, v) = (u1 + (u2 - u1) * (0.1 + 0.2 * i as f64), v1 + (v2 - v1) * (0.1 + 0.2 * j as f64));
                let b = self.basis.d1(u, v);
                let n = b.1.cross(b.2);
                if n.length() <= 1e-300 {
                    continue;
                }
                let expected = b.0 + n * (self.offset / n.length());
                if !(candidate.point(u, v).distance(expected) <= 1e-9 * scale * (expected - Point::ORIGIN).length().max(1.0)) {
                    return None;
                }
            }
        }
        Some(candidate)
    }

    /// An iso-curve without closed form: a cubic B-spline through points of it, at their
    /// own parameters (finite parts of infinite ranges), with the points doubled until it
    /// stays within 1e-10 (relative) of the iso-curve between them.
    fn iso(&self, at: &dyn Fn(f64) -> Point, lo: f64, hi: f64) -> Curve {
        let (lo, hi) = (lo.max(-1e3), hi.min(1e3));
        match super::fit::interpolate_function(at, lo, hi, 1e-10) {
            Ok(curve) => Curve::BSpline(curve),
            Err(_) => Curve::Line(super::curve::Line::new(at(lo), Direction::X)),
        }
    }

    /// The unit normal `∂u × ∂v` of the basis and its derivatives at `(u, v)` (zero where the
    /// basis is singular).
    fn normal_d1(&self, u: f64, v: f64) -> (super::SurfaceD2, Vector, Vector, Vector) {
        use super::ParametricSurface;
        let b = self.basis.d2(u, v);
        let n = b.du.cross(b.dv);
        let length = n.length();
        if length <= 1e-300 {
            return (b, Vector::ZERO, Vector::ZERO, Vector::ZERO);
        }
        let unit = n * (1.0 / length);
        // d(n/|n|) = (dn - unit (unit · dn)) / |n|
        let dn_u = b.duu.cross(b.dv) + b.du.cross(b.duv);
        let dn_v = b.duv.cross(b.dv) + b.du.cross(b.dvv);
        let unit_u = (dn_u - unit * unit.dot(dn_u)) * (1.0 / length);
        let unit_v = (dn_v - unit * unit.dot(dn_v)) * (1.0 / length);
        (b, unit, unit_u, unit_v)
    }
}

/// `curve` moved by `distance` along `curve' × direction` (normalized): a line or a circle
/// about `direction` stays one, others become offset curves.
fn offset_across(curve: &Curve, distance: f64, direction: Direction) -> Option<Curve> {
    use super::curve::{Circle, Line, OffsetCurve};
    let z = Vector::from(direction);
    Some(match curve {
        Curve::Line(l) => {
            let n = Direction::try_from_vector(Vector::from(l.direction).cross(z))?;
            Curve::Line(Line::new(l.origin + Vector::from(n) * distance, l.direction))
        }
        Curve::Circle(c) if Vector::from(c.frame().z()).cross(z).length() <= crate::tolerance::ANGULAR => {
            // At t = 0 the tangent is the frame's y: outwards if y × direction is x.
            let f = c.frame();
            let outwards = Vector::from(f.y()).cross(z).dot(Vector::from(f.x())) > 0.0;
            let r = c.radius() + if outwards { distance } else { -distance };
            if r.abs() <= crate::tolerance::LINEAR {
                return None;
            }
            let mut frame = *f;
            if r < 0.0 {
                // Through the centre: the opposite point at each angle.
                frame.flip_x();
                frame.flip_y();
            }
            Curve::Circle(Circle::new(frame, r.abs()))
        }
        Curve::Trimmed(t) => {
            let (a, b) = t.range();
            Curve::Trimmed(super::curve::TrimmedCurve::new(offset_across(t.basis(), distance, direction)?, a, b))
        }
        other => Curve::Offset(OffsetCurve::new(other.clone(), distance, direction)),
    })
}

impl super::ParametricSurface for OffsetSurface {
    fn bounds(&self) -> (f64, f64, f64, f64) {
        self.basis.bounds()
    }
    fn is_u_closed(&self) -> bool {
        self.basis.is_u_closed()
    }
    fn is_v_closed(&self) -> bool {
        self.basis.is_v_closed()
    }
    fn is_u_periodic(&self) -> bool {
        self.basis.is_u_periodic()
    }
    fn is_v_periodic(&self) -> bool {
        self.basis.is_v_periodic()
    }
    fn u_period(&self) -> Option<f64> {
        self.basis.u_period()
    }
    fn v_period(&self) -> Option<f64> {
        self.basis.v_period()
    }
    fn continuity(&self) -> super::Continuity {
        // One order less than the basis's (the normal takes a derivative).
        match self.basis.continuity() {
            super::Continuity::C0 | super::Continuity::C1 => super::Continuity::C0,
            super::Continuity::G1 | super::Continuity::G2 => super::Continuity::C0,
            super::Continuity::C2 => super::Continuity::C1,
            super::Continuity::C3 => super::Continuity::C2,
            super::Continuity::CN => super::Continuity::CN,
        }
    }
    fn is_cn_u(&self, n: u32) -> bool {
        self.basis.is_cn_u(n + 1)
    }
    fn is_cn_v(&self, n: u32) -> bool {
        self.basis.is_cn_v(n + 1)
    }
    fn point(&self, u: f64, v: f64) -> Point {
        if let Some(e) = self.equivalent() {
            return e.point(u, v);
        }
        let (b, unit, _, _) = self.normal_d1(u, v);
        b.point + unit * self.offset
    }
    fn d1(&self, u: f64, v: f64) -> (Point, Vector, Vector) {
        if let Some(e) = self.equivalent() {
            return e.d1(u, v);
        }
        let (b, unit, unit_u, unit_v) = self.normal_d1(u, v);
        (b.point + unit * self.offset, b.du + unit_u * self.offset, b.dv + unit_v * self.offset)
    }
    fn d2(&self, u: f64, v: f64) -> super::SurfaceD2 {
        if let Some(e) = self.equivalent() {
            return e.d2(u, v);
        }
        // N = n / |n| with n = Bu × Bv: N_x = f_x / L with f_x = n_x - N (N·n_x), L = |n|,
        // and N_xy = (∂y f_x L - f_x L_y) / L².
        let b = self.basis.d3(u, v);
        let n = b.du.cross(b.dv);
        let l = n.length();
        if l <= 1e-300 {
            let (p, du, dv) = self.d1(u, v);
            return super::SurfaceD2 { point: p, du, dv, duu: Vector::ZERO, dvv: Vector::ZERO, duv: Vector::ZERO };
        }
        let unit = n * (1.0 / l);
        let n_u = b.duu.cross(b.dv) + b.du.cross(b.duv);
        let n_v = b.duv.cross(b.dv) + b.du.cross(b.dvv);
        let n_uu = b.duuu.cross(b.dv) + b.duu.cross(b.duv) * 2.0 + b.du.cross(b.duuv);
        let n_uv = b.duuv.cross(b.dv) + b.duu.cross(b.dvv) + b.du.cross(b.duvv);
        let n_vv = b.duvv.cross(b.dv) + b.duv.cross(b.dvv) * 2.0 + b.du.cross(b.dvvv);
        let (l_u, l_v) = (unit.dot(n_u), unit.dot(n_v));
        let (f_u, f_v) = (n_u - unit * l_u, n_v - unit * l_v);
        let (unit_u, unit_v) = (f_u * (1.0 / l), f_v * (1.0 / l));
        let second = |f: Vector, n_x: Vector, l_x: f64, unit_y: Vector, n_xy: Vector, l_y: f64| {
            // ∂y f_x = n_xy - N_y (N·n_x) - N (N_y·n_x + N·n_xy)
            let df = n_xy - unit_y * l_x - unit * (unit_y.dot(n_x) + unit.dot(n_xy));
            (df * l - f * l_y) * (1.0 / (l * l))
        };
        let d = self.offset;
        super::SurfaceD2 {
            point: b.point + unit * d,
            du: b.du + unit_u * d,
            dv: b.dv + unit_v * d,
            duu: b.duu + second(f_u, n_u, l_u, unit_u, n_uu, l_u) * d,
            dvv: b.dvv + second(f_v, n_v, l_v, unit_v, n_vv, l_v) * d,
            duv: b.duv + second(f_u, n_u, l_u, unit_v, n_uv, l_v) * d,
        }
    }
    fn d3(&self, u: f64, v: f64) -> super::SurfaceD3 {
        if let Some(e) = self.equivalent() {
            return e.d3(u, v);
        }
        // Third derivatives from the second by central differences, Richardson-extrapolated.
        let h = 1e-3 * (1.0 + u.abs().max(v.abs()));
        let diff = |f: &dyn Fn(f64) -> super::SurfaceD2, h: f64| {
            let (a, b) = (f(h), f(-h));
            [(a.duu - b.duu) * (0.5 / h), (a.dvv - b.dvv) * (0.5 / h), (a.duv - b.duv) * (0.5 / h)]
        };
        let along_u = |t: f64| self.d2(u + t, v);
        let along_v = |t: f64| self.d2(u, v + t);
        let rich = |f: &dyn Fn(f64) -> super::SurfaceD2| {
            let (coarse, fine) = (diff(f, h), diff(f, 0.5 * h));
            [0, 1, 2].map(|k| (fine[k] * 4.0 - coarse[k]) * (1.0 / 3.0))
        };
        let (du, dv) = (rich(&along_u), rich(&along_v));
        let s = self.d2(u, v);
        super::SurfaceD3 {
            point: s.point,
            du: s.du,
            dv: s.dv,
            duu: s.duu,
            dvv: s.dvv,
            duv: s.duv,
            duuu: du[0],
            dvvv: dv[1],
            duuv: du[2],
            duvv: dv[2],
        }
    }
    fn dn(&self, u: f64, v: f64, nu: u32, nv: u32) -> Vector {
        if let Some(e) = self.equivalent() {
            return e.dn(u, v, nu, nv);
        }
        match (nu, nv) {
            (0, 0) => self.point(u, v) - Point::ORIGIN,
            (1, 0) => self.d1(u, v).1,
            (0, 1) => self.d1(u, v).2,
            (2, 0) => self.d2(u, v).duu,
            (0, 2) => self.d2(u, v).dvv,
            (1, 1) => self.d2(u, v).duv,
            (3, 0) => self.d3(u, v).duuu,
            (0, 3) => self.d3(u, v).dvvv,
            (2, 1) => self.d3(u, v).duuv,
            (1, 2) => self.d3(u, v).duvv,
            // Higher orders by central differences of the order below.
            (nu, nv) => {
                let h = 1e-3 * (1.0 + u.abs().max(v.abs()));
                if nu > 0 {
                    (self.dn(u + h, v, nu - 1, nv) - self.dn(u - h, v, nu - 1, nv)) * (0.5 / h)
                } else {
                    (self.dn(u, v + h, nu, nv - 1) - self.dn(u, v - h, nu, nv - 1)) * (0.5 / h)
                }
            }
        }
    }
    fn u_iso(&self, u: f64) -> Curve {
        if let Some(e) = self.equivalent() {
            return e.u_iso(u);
        }
        let (_, _, v0, v1) = self.bounds();
        self.iso(&|t| self.point(u, t), v0, v1)
    }
    fn v_iso(&self, v: f64) -> Curve {
        if let Some(e) = self.equivalent() {
            return e.v_iso(v);
        }
        let (u0, u1, _, _) = self.bounds();
        self.iso(&|t| self.point(t, v), u0, u1)
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        self.basis.u_reversed_parameter(u)
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        self.basis.v_reversed_parameter(v)
    }
    fn u_reverse(&mut self) {
        // The normal turns round with the parameter: the offset changes side to stay put.
        self.basis.u_reverse();
        self.offset = -self.offset;
        self.equivalent = Default::default();
    }
    fn v_reverse(&mut self) {
        self.basis.v_reverse();
        self.offset = -self.offset;
        self.equivalent = Default::default();
    }
    fn resolution(&self, tolerance: f64) -> (f64, f64) {
        self.basis.resolution(tolerance)
    }
}

impl Transformable for OffsetSurface {
    fn transformed(&self, t: &Transform) -> Self {
        // As OCCT: a negative scale (a reflection) moves the offset to the other side.
        OffsetSurface::new(self.basis.transformed(t), self.offset * t.scale_factor())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::ParametricSurface;

    #[test]
    fn a_mirrored_revolution_keeps_its_parameters_on_the_mirrored_points() {
        use crate::geometry::curve::{Curve, Line};
        let basis = Curve::Line(Line::new(Point::new(2.0, 0.0, 0.0), Direction::new(-2.0, 0.0, -1.0)));
        let revolution = RevolutionSurface::new(basis, crate::math::Axis::new(Point::ORIGIN, Direction::Z));
        for t in [Transform::mirror_plane(Point::new(0.0, 0.0, 1.0), Direction::Z), Transform::mirror_plane(Point::ORIGIN, Direction::Y)] {
            let mirrored = revolution.transformed(&t);
            for (u, v) in [(0.3, 0.5), (2.0, 1.0), (4.5, 0.2)] {
                assert!(mirrored.point(u, v).distance(revolution.point(u, v).transformed(&t)) < 1e-12);
            }
        }
    }

    #[test]
    fn revolution_parameters_round_trip_where_the_arc_lies_across_the_axis_from_its_centre() {
        // A concave fillet's section about a thin shaft: an arc of radius 18 about a centre
        // 8 from the axis (x), the arc itself on the other side of the axis.
        use crate::geometry::curve::{Circle, Curve};
        let x = Direction::new(-0.5734623443633282, 0.8192319205190406, 0.0);
        let frame = Frame::new(Point::new(-19.326, -8.0, 0.0), -Direction::Z, x);
        let basis = Curve::Circle(Circle::new(frame, 18.0));
        let revolution = RevolutionSurface::new(basis, crate::math::Axis::new(Point::ORIGIN, Direction::X));
        let surface = Surface::Revolution(revolution.clone());
        for (u, v) in [(0.0, 0.1), (1.0, 0.4), (3.1, 0.6), (5.0, 0.3)] {
            let p = surface.point(u, v);
            let (pu, pv) = revolution.parameters(p);
            assert!(surface.point(pu, pv).distance(p) < 1e-9, "({u}, {v}) came back as ({pu}, {pv})");
        }
    }

    #[test]
    fn cone_parameters_round_trip_on_both_sides_of_the_apex() {
        let cone = Cone::new(Frame::from_z(Point::new(1.0, 2.0, 3.0), Direction::new(0.2, -0.1, 1.0)), 0.4, 1.5);
        let surface = Surface::Cone(cone);
        for (u, v) in [(0.3, 2.0), (2.5, -1.0), (0.7, -9.0), (4.0, -12.5), (5.9, 0.0)] {
            let p = surface.point(u, v);
            let (pu, pv) = cone.parameters(p);
            assert!(surface.point(pu, pv).distance(p) < 1e-9, "({u}, {v}) came back as ({pu}, {pv})");
            assert!((pv - v).abs() < 1e-9);
        }
    }
}

#[cfg(test)]
mod convention_tests {
    use super::*;
    use crate::geometry::ParametricSurface;
    use std::f64::consts::{PI, TAU};

    #[test]
    fn plane_from_equation_follows_the_default_frame() {
        let cases = [
            (1.0, 0.0, 0.0, -2.0),
            (0.0, 1.0, 0.0, 3.0),
            (0.0, 0.0, 1.0, -5.0),
            (0.0, 0.0, -2.0, -5.0),
            (1.0, 1.0, 0.0, -1.0),
            (1.0, 0.0, 1.0, -1.0),
            (0.0, 1.0, 1.0, -1.0),
            (1.0, 1.0, 1.0, -1.0),
            (3.0, 1.0, 2.0, 4.0),
            (-1.0, 3.0, 2.0, 4.0),
            (1.0, -2.0, -3.0, 4.0),
            (-3.0, 2.0, 1.0, 4.0),
            (2.0, -3.0, 1.0, 4.0),
        ];
        for (a, b, c, d) in cases {
            let plane = Plane::from_equation(a, b, c, d).unwrap();
            let n = Direction::new(a, b, c);
            let o = plane.origin();
            assert!((a * o.x + b * o.y + c * o.z + d).abs() < 1e-14, "{:?}", (a, b, c, d));
            // On the axis of the largest coefficient.
            assert_eq!([o.x, o.y, o.z].iter().filter(|&&t| t == 0.0).count(), 2);
            assert_eq!(plane.normal(), n);
            assert_eq!(plane.frame().x(), Frame::from_z(Point::ORIGIN, n).x());
        }
        assert_eq!(Plane::from_equation(0.0, 0.0, 1.0, -5.0).unwrap().origin(), Point::new(0.0, 0.0, 5.0));
        assert_eq!(Plane::from_equation(2.0, 0.0, 0.0, -4.0).unwrap().origin(), Point::new(2.0, 0.0, 0.0));
        assert!(Plane::from_equation(0.0, 0.0, 0.0, 1.0).is_none());
    }

    fn torus_f(coefficients: &[f64; 35], p: Point) -> f64 {
        let (x, y, z) = (p.x, p.y, p.z);
        let monomials = [
            x * x * x * x, y * y * y * y, z * z * z * z,
            x * x * x * y, x * x * x * z, y * y * y * x, y * y * y * z, z * z * z * x, z * z * z * y,
            x * x * y * y, x * x * z * z, y * y * z * z,
            x * x * y * z, x * y * y * z, x * y * z * z,
            x * x * x, y * y * y, z * z * z,
            x * x * y, x * x * z, y * y * x, y * y * z, z * z * x, z * z * y,
            x * y * z,
            x * x, y * y, z * z,
            x * y, x * z, y * z,
            x, y, z,
            1.0,
        ];
        coefficients.iter().zip(monomials).map(|(c, m)| c * m).sum()
    }

    #[test]
    fn torus_coefficients_vanish_on_the_torus() {
        let tilted = Frame::new(Point::new(1.0, -2.0, 0.5), Direction::new(1.0, 2.0, 2.0), Direction::new(2.0, -1.0, 0.0));
        for frame in [Frame::WORLD, tilted] {
            for (big, small) in [(5.0, 1.5), (1.0, 2.0)] {
                let torus = Torus::new(frame, big, small);
                let k = torus.implicit_coefficients();
                let scale: f64 = big * big * big * big;
                for i in 0..12 {
                    for j in 0..12 {
                        let (u, v) = (i as f64 * TAU / 12.0, j as f64 * TAU / 12.0);
                        let f = torus_f(&k, torus.point(u, v));
                        assert!(f.abs() < 1e-12 * scale.max(small.powi(4)), "F = {f} at ({u}, {v})");
                    }
                }
                let at = |x: f64, y: f64, z: f64| {
                    frame.origin() + Vector::from(frame.x()) * x + Vector::from(frame.y()) * y + Vector::from(frame.z()) * z
                };
                assert!(torus_f(&k, at(100.0, 3.0, -50.0)) > 0.0);
                // On the tube's centre circle (of a ring torus).
                if big > small {
                    assert!(torus_f(&k, at(0.0, big, 0.0)) < 0.0);
                }
            }
        }
        // World-aligned at the origin: only the even monomials remain.
        let k = Torus::new(Frame::WORLD, 3.0, 1.0).implicit_coefficients();
        let expected = {
            let mut e = [0.0; 35];
            (e[0], e[1], e[2]) = (1.0, 1.0, 1.0);
            (e[9], e[10], e[11]) = (2.0, 2.0, 2.0);
            (e[25], e[26], e[27]) = (-20.0, -20.0, 16.0);
            e[34] = 64.0;
            e
        };
        assert_eq!(k, expected);
    }

    fn round_trip(surface: &Surface, u: f64, v: f64) {
        let p = surface.point(u, v);
        let (pu, pv) = surface.parameters(p).unwrap();
        assert!(surface.point(pu, pv).distance(p) < 1e-9, "{surface:?} at ({u}, {v}) -> ({pu}, {pv})");
        // (2π itself where the angle is a rounding error below it.)
        assert!((0.0..=TAU).contains(&pu) || matches!(surface, Surface::Plane(_) | Surface::Cone(_)), "u = {pu}");
    }

    #[test]
    fn elementary_parameters_round_trip() {
        let frame = Frame::new(Point::new(1.0, 2.0, 3.0), Direction::new(0.0, 1.0, 1.0), Direction::new(1.0, 0.0, 0.0));
        let surfaces = [
            Surface::Plane(Plane::from_frame(frame)),
            Surface::Cylinder(Cylinder::new(frame, 2.0)),
            Surface::Cone(Cone::new(frame, 0.4, 2.0)),
            Surface::Cone(Cone::new(frame, -0.4, 2.0)),
            Surface::Sphere(Sphere::new(frame, 2.0)),
            Surface::Torus(Torus::new(frame, 3.0, 1.0)),
            Surface::Torus(Torus::new(frame, 1.0, 2.0)),
        ];
        let us = [0.0, 1e-13, 0.7, PI, 4.0, TAU - 1e-13];
        for s in &surfaces {
            let vs: &[f64] = match s {
                Surface::Sphere(_) => &[-PI / 2.0, -1.0, 0.0, 0.5, PI / 2.0],
                Surface::Torus(_) => &[0.0, 0.5, PI, 4.0],
                Surface::Cone(c) => &[-2.0 / c.semi_angle().sin().abs() - 1.0, -1.0, 0.0, 2.5],
                _ => &[-1.0, 0.0, 2.5],
            };
            for &u in &us {
                for &v in vs {
                    round_trip(s, u, v);
                }
            }
        }
        // The cone's apex, the sphere's poles.
        let cone = Cone::new(frame, 0.4, 2.0);
        assert_eq!(cone.parameters(cone.apex()).0, 0.0);
        let sphere = Sphere::new(Frame::WORLD, 2.0);
        assert_eq!(sphere.parameters(Point::new(0.0, 0.0, 2.0)), (0.0, PI / 2.0));
        assert_eq!(sphere.parameters(Point::new(0.0, 0.0, -2.0)), (0.0, -PI / 2.0));
    }

    #[test]
    fn angles_a_rounding_error_below_zero_are_zero() {
        let cylinder = Cylinder::new(Frame::WORLD, 1.0);
        assert_eq!(cylinder.parameters(Point::new(1.0, -1e-17, 0.0)).0, 0.0);
        assert!((cylinder.parameters(Point::new(1.0, -1e-9, 0.0)).0 - (TAU - 1e-9)).abs() < 1e-15);
        assert_eq!(angle_in_period(-1e-17), 0.0);
        // The inner equator of a torus.
        let torus = Torus::new(Frame::WORLD, 3.0, 1.0);
        let (u, v) = torus.parameters(Point::new(2.0, 0.0, 0.0));
        assert_eq!((u, v), (0.0, PI));
    }

    #[test]
    fn periodic_trims_move_by_whole_periods() {
        let sphere = Surface::Sphere(Sphere::new(Frame::WORLD, 1.0));
        let t = TrimmedSurface::new(sphere.clone(), 0.0, TAU, -1.0, 1.0);
        assert_eq!(t.trim(), (0.0, TAU, -1.0, 1.0));
        assert!(!t.is_u_closed() && t.is_u_periodic());
        let t = TrimmedSurface::new(sphere.clone(), 1.0, 0.5, -1.0, 1.0);
        assert!((t.trim().1 - (0.5 + TAU)).abs() < 1e-15);
        let t = TrimmedSurface::new(sphere.clone(), 1.0, 1.5 + 3.0 * TAU, -1.0, 1.0);
        assert!((t.trim().1 - 1.5).abs() < 1e-14);
        let t = TrimmedSurface::new(sphere.clone(), 1.0, 1.0 + TAU, -1.0, 1.0);
        assert_eq!(t.trim().1, 1.0 + TAU);
    }

    #[test]
    #[should_panic]
    fn an_empty_trim_panics() {
        TrimmedSurface::new(Surface::Plane(Plane::XY), 1.0, 1.0, 0.0, 1.0);
    }

    fn normal(s: &dyn ParametricSurface, u: f64, v: f64) -> Vector {
        let (_, du, dv) = s.d1(u, v);
        du.cross(dv)
    }

    #[test]
    fn a_decreasing_bounded_trim_reverses_the_basis() {
        let cylinder = Surface::Cylinder(Cylinder::new(Frame::WORLD, 1.0));
        let t = TrimmedSurface::new(cylinder.clone(), 0.0, 1.0, 3.0, 1.0);
        let (u1, u2, v1, v2) = t.trim();
        assert!(v1 < v2);
        assert_eq!((u1, u2), (0.0, 1.0));
        // The same points.
        for (u, v) in [(u1, v1), (u2, v2), (0.5, 0.5 * (v1 + v2))] {
            let p = t.point(u, v);
            assert!((1.0 - 1e-12..=3.0 + 1e-12).contains(&p.z), "{p:?}");
        }
        assert!(normal(&t, 0.5, v1 + 0.1).dot(normal(&cylinder, 0.5, 2.0)) < 0.0);
    }

    #[test]
    fn senses_reverse_the_trimmed_surface() {
        let cylinder = Surface::Cylinder(Cylinder::new(Frame::WORLD, 1.0));
        let same = TrimmedSurface::with_senses(cylinder.clone(), 0.0, 1.0, 0.0, 2.0, true, true).unwrap();
        assert_eq!(same.trim(), (0.0, 1.0, 0.0, 2.0));
        let flipped = TrimmedSurface::with_senses(cylinder.clone(), 0.0, 1.0, 0.0, 2.0, false, true).unwrap();
        let (u1, u2, v1, v2) = flipped.trim();
        assert!(u1 < u2 && (u2 - u1 - 1.0).abs() < 1e-14 && (v1, v2) == (0.0, 2.0));
        // Same corners, opposite normal.
        let a: Vec<Point> = [(0.0, 0.0), (1.0, 2.0)].iter().map(|&(u, v)| same.point(u, v)).collect();
        let b: Vec<Point> = [(u2, 0.0), (u1, 2.0)].iter().map(|&(u, v)| flipped.point(u, v)).collect();
        for (p, q) in a.iter().zip(&b) {
            assert!(p.distance(*q) < 1e-12);
        }
        assert!(normal(&same, 0.5, 1.0).dot(normal(&flipped, flipped.u_reversed_parameter(0.5), 1.0)) < 0.0);
        // A swapped non-periodic range with a false sense is the same as the straight one.
        let swapped = TrimmedSurface::with_senses(cylinder.clone(), 0.0, 1.0, 2.0, 0.0, true, false).unwrap();
        assert_eq!(swapped, same);
        assert!(TrimmedSurface::with_senses(cylinder.clone(), 0.0, 1.0, 1.0, 1.0, true, true).is_none());
        let plane = Surface::Plane(Plane::XY);
        assert!(TrimmedSurface::with_senses(plane.clone(), 0.0, 1.0, 0.0, 1.0, true, true).is_some());
        let sphere = Surface::Sphere(Sphere::new(Frame::WORLD, 1.0));
        assert!(TrimmedSurface::with_senses(sphere, 0.0, 1.0, 0.0, 2.0, true, true).is_none());
    }
}
