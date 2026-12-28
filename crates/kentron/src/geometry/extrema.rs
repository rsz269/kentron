//! Distance extrema: the points where the distance between two objects is locally
//! minimal or maximal (where the connecting segment is perpendicular to both).

use crate::math::{Point, Point2};

use super::curve::Curve;
use super::control::ControlPoint;
use super::curve2::Curve2;
use super::parametric::ParametricCurve;
use super::surface::Surface;
use crate::pieces::set14;

/// A curve as the extrema search sees it.
struct View<'a, C> {
    curve: &'a C,
}

impl<C> set14::CurveView for View<'_, C>
where
    C: ParametricCurve + 'static,
    C::Point: ControlPoint<Vector = C::Vector>,
{
    fn form(&self) -> set14::Form {
        closed_form(self.curve as &dyn std::any::Any)
    }

    fn d2(&self, t: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
        let (p, d1, d2) = self.curve.d2(t);
        (p.coords(), C::Point::vector_coords(d1), C::Point::vector_coords(d2))
    }

    fn domain(&self) -> (f64, f64) {
        (self.curve.first_parameter(), self.curve.last_parameter())
    }

    fn period(&self) -> Option<f64> {
        if self.curve.is_periodic() { self.curve.period() } else { None }
    }

    fn breaks(&self) -> Vec<f64> {
        self.curve.breaks()
    }
}

/// The closed form of a line or conic of the kernel (`Other` for any other curve), placed
/// as the curve is.
fn closed_form(curve: &dyn std::any::Any) -> set14::Form {
    use super::curve::{Circle, Ellipse, Hyperbola, Line, Parabola, TrimmedCurve};
    use super::curve2::{Circle2, Ellipse2, Hyperbola2, Line2, Parabola2};
    use set14::Form;
    let p3 = |p: Point| [p.x, p.y, p.z];
    let p2 = |p: Point2| [p.x, p.y, 0.0];
    let d3 = |d: crate::math::Direction| [d.x(), d.y(), d.z()];
    let d2 = |d: crate::math::Direction2| [d.x(), d.y(), 0.0];
    if let Some(c) = curve.downcast_ref::<Curve>() {
        return match c {
            Curve::Line(c) => closed_form(c),
            Curve::Circle(c) => closed_form(c),
            Curve::Ellipse(c) => closed_form(c),
            Curve::Hyperbola(c) => closed_form(c),
            Curve::Parabola(c) => closed_form(c),
            Curve::Trimmed(c) => closed_form(c),
            _ => Form::Other,
        };
    }
    if let Some(c) = curve.downcast_ref::<Curve2>() {
        return match c {
            Curve2::Line(c) => closed_form(c),
            Curve2::Circle(c) => closed_form(c),
            Curve2::Ellipse(c) => closed_form(c),
            Curve2::Hyperbola(c) => closed_form(c),
            Curve2::Parabola(c) => closed_form(c),
            Curve2::Trimmed(c) => closed_form(c),
            _ => Form::Other,
        };
    }
    if let Some(c) = curve.downcast_ref::<TrimmedCurve<Curve>>() {
        return closed_form(c.basis());
    }
    if let Some(c) = curve.downcast_ref::<TrimmedCurve<Curve2>>() {
        return closed_form(c.basis());
    }
    if let Some(c) = curve.downcast_ref::<Line>() {
        return Form::Line { origin: p3(c.origin), direction: d3(c.direction) };
    }
    if let Some(c) = curve.downcast_ref::<Line2>() {
        return Form::Line { origin: p2(c.origin), direction: d2(c.direction) };
    }
    if let Some(c) = curve.downcast_ref::<Circle>() {
        let f = c.frame();
        return Form::Circle { centre: p3(f.origin()), x: d3(f.x()), y: d3(f.y()), radius: c.radius() };
    }
    if let Some(c) = curve.downcast_ref::<Circle2>() {
        let f = c.frame();
        return Form::Circle { centre: p2(f.origin()), x: d2(f.x()), y: d2(f.y()), radius: c.radius() };
    }
    if let Some(c) = curve.downcast_ref::<Ellipse>() {
        let f = c.frame();
        return Form::Ellipse { centre: p3(f.origin()), x: d3(f.x()), y: d3(f.y()), major: c.major_radius(), minor: c.minor_radius() };
    }
    if let Some(c) = curve.downcast_ref::<Ellipse2>() {
        let f = c.frame();
        return Form::Ellipse { centre: p2(f.origin()), x: d2(f.x()), y: d2(f.y()), major: c.major_radius(), minor: c.minor_radius() };
    }
    if let Some(c) = curve.downcast_ref::<Hyperbola>() {
        let f = c.frame();
        return Form::Hyperbola { centre: p3(f.origin()), x: d3(f.x()), y: d3(f.y()), major: c.major_radius(), minor: c.minor_radius() };
    }
    if let Some(c) = curve.downcast_ref::<Hyperbola2>() {
        let f = c.frame();
        return Form::Hyperbola { centre: p2(f.origin()), x: d2(f.x()), y: d2(f.y()), major: c.major_radius(), minor: c.minor_radius() };
    }
    if let Some(c) = curve.downcast_ref::<Parabola>() {
        let f = c.frame();
        return Form::Parabola { vertex: p3(f.origin()), x: d3(f.x()), y: d3(f.y()), focal: c.focal() };
    }
    if let Some(c) = curve.downcast_ref::<Parabola2>() {
        let f = c.frame();
        return Form::Parabola { vertex: p2(f.origin()), x: d2(f.x()), y: d2(f.y()), focal: c.focal() };
    }
    Form::Other
}

/// One extremum between two curves.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveExtremum<P = Point> {
    pub distance: f64,
    /// Parameter and point on the first curve.
    pub t1: f64,
    pub p1: P,
    /// Parameter and point on the second curve.
    pub t2: f64,
    pub p2: P,
}

/// The extrema between two curves.
#[derive(Debug, Clone, PartialEq)]
pub enum CurveCurveExtrema<P = Point> {
    /// Isolated extrema (where the connecting segment is perpendicular to both curves, and
    /// for parallel pieces that only touch, the touching pair), sorted by increasing
    /// distance.
    Isolated(Vec<CurveExtremum<P>>),
    /// The curves are parallel (or concentric) over an interval: infinitely many extrema,
    /// all at `distance`.
    Parallel { distance: f64 },
}

impl<P: Copy> CurveCurveExtrema<P> {

    /// The isolated extrema (empty for parallel curves).
    pub fn isolated(&self) -> &[CurveExtremum<P>] {
        match self {
            CurveCurveExtrema::Isolated(e) => e,
            CurveCurveExtrema::Parallel { .. } => &[],
        }
    }

    pub fn is_parallel(&self) -> bool {
        matches!(self, CurveCurveExtrema::Parallel { .. })
    }
}

/// Extrema between two 3D curves over their whole domains (use trimmed curves to restrict
/// them).
pub fn curve_curve(a: &Curve, b: &Curve) -> CurveCurveExtrema {
    curves_extrema(a, b, &kind_of(a), &kind_of(b))
}

/// The closest pair of points of two curves, including their end points (unlike the
/// extrema, which only include perpendicular pairs).
pub fn closest_points(a: &Curve, b: &Curve) -> Option<CurveExtremum> {
    let interior = curve_curve(a, b).isolated().first().copied();
    // Or a pair with one end of one curve, nearest on the other.
    match (interior, closest_end_pair(a, b)) {
        (Some(i), Some(e)) => Some(if e.distance < i.distance { e } else { i }),
        (i, e) => i.or(e),
    }
}

/// What [`curves_extrema`] needs to know of a curve's basis: a line, a circle (with its
/// frame), or anything else.
enum Kind {
    Line { origin: [f64; 3], direction: [f64; 3] },
    Circle { center: [f64; 3], x: [f64; 3], y: [f64; 3], normal: [f64; 3], radius: f64 },
    Other,
}

fn kind_of(c: &Curve) -> Kind {
    let v = |d: crate::math::Direction| [d.x(), d.y(), d.z()];
    match c {
        Curve::Trimmed(t) => kind_of(t.basis()),
        Curve::Line(l) => Kind::Line { origin: l.origin.coords(), direction: v(l.direction) },
        Curve::Circle(c) => {
            let f = c.frame();
            Kind::Circle { center: f.origin().coords(), x: v(f.x()), y: v(f.y()), normal: v(f.z()), radius: c.radius() }
        }
        _ => Kind::Other,
    }
}

fn kind_of2(c: &Curve2) -> Kind {
    let v = |d: crate::math::Direction2| [d.x(), d.y(), 0.0];
    match c {
        Curve2::Trimmed(t) => kind_of2(t.basis()),
        Curve2::Line(l) => Kind::Line { origin: l.origin.coords(), direction: v(l.direction) },
        Curve2::Circle(c) => {
            let f = c.frame();
            Kind::Circle { center: f.origin().coords(), x: v(f.x()), y: v(f.y()), normal: [0.0, 0.0, 1.0], radius: c.radius() }
        }
        _ => Kind::Other,
    }
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// The extrema of two curves (2D or 3D): parallel lines, a line along a circle's axis and
/// coaxial circles in closed form, other pairs by Newton steps from a grid of parameters.
fn curves_extrema<C>(a: &C, b: &C, ka: &Kind, kb: &Kind) -> CurveCurveExtrema<C::Point>
where
    C: ParametricCurve + 'static,
    C::Point: ControlPoint<Vector = C::Vector>,
{
    use crate::pieces::set20;
    struct Whole<'a, C>(&'a C);
    impl<C> set20::CurveView for Whole<'_, C>
    where
        C: ParametricCurve,
        C::Point: ControlPoint<Vector = C::Vector>,
    {
        fn range(&self) -> (f64, f64) {
            (self.0.first_parameter(), self.0.last_parameter())
        }
        fn d2(&self, t: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
            let (p, d1, d2) = self.0.d2(t);
            (p.coords(), C::Point::vector_coords(d1), C::Point::vector_coords(d2))
        }
    }
    let form = |k: &Kind| match *k {
        Kind::Line { origin, direction } => set20::Form::Line { origin, direction },
        Kind::Circle { center, x, y, normal, radius } => set20::Form::Circle { center, x, y, normal, radius },
        Kind::Other => set20::Form::Other,
    };
    match set20::curve_extrema(&Whole(a), &form(ka), &Whole(b), &form(kb)) {
        set20::Extrema::Parallel { distance } => CurveCurveExtrema::Parallel { distance },
        set20::Extrema::Isolated(list) => CurveCurveExtrema::Isolated(
            list.into_iter()
                .map(|e| CurveExtremum { distance: e.distance, t1: e.t1, p1: C::Point::from_coords(e.p1), t2: e.t2, p2: C::Point::from_coords(e.p2) })
                .collect(),
        ),
    }
}

/// The closest pair of points of two curves with at least one at an end of its curve.
fn closest_end_pair<C>(a: &C, b: &C) -> Option<CurveExtremum<C::Point>>
where
    C: ParametricCurve + 'static,
    C::Point: ControlPoint<Vector = C::Vector>,
{
    let mut best: Option<CurveExtremum<C::Point>> = None;
    for (x, y, swapped) in [(a, b, false), (b, a, true)] {
        for t in [x.first_parameter(), x.last_parameter()] {
            if t.abs() >= crate::tolerance::UNBOUNDED {
                continue;
            }
            let q = x.point(t);
            let Some(found) = nearby(y, y.first_parameter(), y.last_parameter(), q, crate::tolerance::LINEAR, true) else { continue };
            if let Some(m) = found.iter().min_by(|a, b| a.distance.total_cmp(&b.distance)) {
                let (t1, p1, t2, p2) = if swapped { (m.parameter, m.point, t, q) } else { (t, q, m.parameter, m.point) };
                let e = CurveExtremum { distance: m.distance, t1, p1, t2, p2 };
                if best.is_none_or(|b| e.distance < b.distance) {
                    best = Some(e);
                }
            }
        }
    }
    best
}

/// True if the line through `origin` along `direction` is the axis of the circle about
/// `center` with `normal` (parallel to it and through the centre, within `LINEAR`).
fn along_axis(origin: [f64; 3], direction: [f64; 3], center: [f64; 3], normal: [f64; 3]) -> bool {
    norm(cross(direction, normal)) <= crate::tolerance::ANGULAR && norm(cross(minus(center, origin), direction)) <= crate::tolerance::LINEAR
}

/// The foot of a perpendicular from a point to a curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Projection<P = Point> {
    pub parameter: f64,
    pub point: P,
    pub distance: f64,
}

/// The orthogonal projections of `p` onto `curve`, sorted by increasing distance.
pub fn point_curve(p: Point, curve: &Curve) -> Vec<Projection> {
    feet(curve, p)
}

/// The feet of every perpendicular from `p` to the whole curve (where the distance is least
/// and where it is greatest), nearest first.
fn feet<C>(curve: &C, p: C::Point) -> Vec<Projection<C::Point>>
where
    C: ParametricCurve + 'static,
    C::Point: ControlPoint<Vector = C::Vector>,
{
    let mut out = stationary(curve, curve.first_parameter(), curve.last_parameter(), p, crate::tolerance::LINEAR, false, false).unwrap_or_default();
    out.sort_by(|a, b| a.distance.total_cmp(&b.distance));
    out
}

/// The orthogonal projections of `p` onto a 2D curve, sorted by increasing distance.
pub fn point_curve2(p: Point2, curve: &Curve2) -> Vec<Projection<Point2>> {
    feet(curve, p)
}

/// The local minima of the distance from `p` to `curve` over `[first, last]` (which may span
/// several periods of a periodic curve, and is cut to the domain of another), by increasing
/// parameter; those closer than `tolerance` to each other as one. With `ends`, the range's
/// ends too where the distance grows from them. Empty where the distance does not vary (a
/// circle about `p`); `None` where the search fails.
pub(crate) fn nearby<C>(curve: &C, first: f64, last: f64, p: C::Point, tolerance: f64, ends: bool) -> Option<Vec<Projection<C::Point>>>
where
    C: ParametricCurve + 'static,
    C::Point: ControlPoint<Vector = C::Vector>,
{
    stationary(curve, first, last, p, tolerance, true, ends)
}

/// [`nearby`], the maxima too unless `minima_only`.
fn stationary<C>(curve: &C, first: f64, last: f64, p: C::Point, tolerance: f64, minima_only: bool, ends: bool) -> Option<Vec<Projection<C::Point>>>
where
    C: ParametricCurve + 'static,
    C::Point: ControlPoint<Vector = C::Vector>,
{
    let (first, last) = set14::search_domain(first, last, curve.first_parameter(), curve.last_parameter(), curve.is_periodic());
    let found = set14::extrema(&View { curve }, first, last, p.coords(), tolerance, minima_only, ends)?;
    Some(found.iter().map(|e| Projection { parameter: e.parameter, point: curve.point(e.parameter), distance: e.square_distance.sqrt() }).collect())
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn minus(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// One extremum between a curve and a surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveSurfaceExtremum {
    pub distance: f64,
    pub t: f64,
    pub curve_point: Point,
    pub u: f64,
    pub v: f64,
    pub surface_point: Point,
}

/// The extrema between a curve and a surface.
#[derive(Debug, Clone, PartialEq)]
pub enum CurveSurfaceExtrema {
    /// Isolated extrema, sorted by increasing distance.
    Isolated(Vec<CurveSurfaceExtremum>),
    /// The curve runs at constant distance from the surface (e.g. a line parallel to a
    /// plane): infinitely many extrema at `distance`.
    Parallel { distance: f64 },
}

/// The local minima of the distance from a curve to a surface (each curve point's
/// distance to its nearest surface point), or [`Parallel`](CurveSurfaceExtrema::Parallel)
/// where that distance is the same all along. An unbounded curve is searched over
/// `[-1000, 1000]` of its parameter.
pub fn curve_surface(curve: &Curve, surface: &Surface) -> CurveSurfaceExtrema {
    let (lo, hi) = (curve.first_parameter().max(-1e3), curve.last_parameter().min(1e3));
    let n = 96;
    let mut samples: Vec<(f64, f64, f64, f64)> = Vec::with_capacity(n + 1);
    let mut start = None;
    for i in 0..=n {
        let t = if i == n { hi } else { lo + (hi - lo) * i as f64 / n as f64 };
        let (u, v, d) = nearest_on_surface(curve.point(t), surface, start);
        start = Some((u, v));
        samples.push((t, u, v, d));
    }
    let (dmin, dmax) = samples.iter().fold((f64::INFINITY, 0.0f64), |(a, b), s| (a.min(s.3), b.max(s.3)));
    if dmax - dmin <= crate::tolerance::LINEAR {
        return CurveSurfaceExtrema::Parallel { distance: dmin };
    }
    let at = |t: f64, start: (f64, f64)| nearest_on_surface(curve.point(t), surface, Some(start));
    let mut found: Vec<CurveSurfaceExtremum> = Vec::new();
    for i in 0..samples.len() {
        let d = samples[i].3;
        let left = if i > 0 { samples[i - 1].3 } else { f64::INFINITY };
        let right = if i + 1 < samples.len() { samples[i + 1].3 } else { f64::INFINITY };
        if !(d <= left && d <= right) {
            continue;
        }
        // Golden-section search for the smallest distance around the sample.
        let (mut a, mut b) = (samples[i.saturating_sub(1)].0, samples[(i + 1).min(samples.len() - 1)].0);
        let mut guess = (samples[i].1, samples[i].2);
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..90 {
            let (x1, x2) = (b - g * (b - a), a + g * (b - a));
            let (f1, f2) = (at(x1, guess), at(x2, guess));
            if f1.2 < f2.2 {
                b = x2;
                guess = (f1.0, f1.1);
            } else {
                a = x1;
                guess = (f2.0, f2.1);
            }
        }
        let t = 0.5 * (a + b);
        let (u, v, distance) = at(t, guess);
        if found.iter().any(|e| (e.t - t).abs() <= 1e-9 * (1.0 + t.abs())) {
            continue;
        }
        use super::parametric::ParametricSurface;
        found.push(CurveSurfaceExtremum { distance, t, curve_point: curve.point(t), u, v, surface_point: surface.point(u, v) });
    }
    found.sort_by(|x, y| x.distance.total_cmp(&y.distance));
    CurveSurfaceExtrema::Isolated(found)
}

/// Newton steps from `start` towards the point of `surface` nearest to `p` (a local
/// minimum of the distance, within the surface's bounds): its parameters and the distance.
pub(crate) fn newton_on_surface(p: Point, surface: &Surface, start: (f64, f64)) -> (f64, f64, f64) {
    let foot = newton_foot(p, surface, start);
    (foot.u, foot.v, foot.point.distance(p))
}

/// Where Newton steps from `start` end on the surface: the parameters, the point and its
/// first derivatives there.
pub(crate) struct SurfaceFoot {
    pub u: f64,
    pub v: f64,
    pub point: Point,
    pub du: crate::math::Vector,
    pub dv: crate::math::Vector,
}

/// A Newton step `e` at most a millionth of the range (`small` a trillionth) and a hundredth
/// of the step `last` before it.
fn close_to(e: f64, small: f64, last: f64) -> bool {
    e <= 1e6 * small && e <= 1e-2 * last
}

/// [`newton_on_surface`] with the point's derivatives (to spare evaluating them again).
pub(crate) fn newton_foot(p: Point, surface: &Surface, start: (f64, f64)) -> SurfaceFoot {
    newton_foot_to(p, surface, start, true, false)
}

/// [`newton_foot`] with every step taken to the rounding noise (none spared as converged):
/// for distances whose signs decide where surfaces cross, as booleans' do. From a sample of a
/// grid over the surface or a nearby point's foot: where the steps circle the foot without
/// closing in, they stop at the nearest point met (else they run to the step limit, and stop
/// anywhere on the circle).
pub(crate) fn newton_foot_to_the_last(p: Point, surface: &Surface, start: (f64, f64)) -> SurfaceFoot {
    newton_foot_to(p, surface, start, false, true)
}

fn newton_foot_to(p: Point, surface: &Surface, start: (f64, f64), spare_last: bool, stall: bool) -> SurfaceFoot {
    use super::parametric::ParametricSurface;
    // An offset surface's normal lines are its basis's: a point's foot on it is where its
    // foot on the basis is, found with the basis's second derivatives (the offset's need the
    // basis's third).
    if let Surface::Offset(o) = surface {
        let foot = newton_foot_to(p, o.basis(), start, spare_last, stall);
        let (point, du, dv) = surface.d1(foot.u, foot.v);
        return SurfaceFoot { u: foot.u, v: foot.v, point, du, dv };
    }
    let (u0, u1, v0, v1) = surface.bounds();
    let (u_periodic, v_periodic) = (surface.is_u_periodic(), surface.is_v_periodic());
    let clamp = |u: f64, v: f64| (if u_periodic { u } else { u.clamp(u0, u1) }, if v_periodic { v } else { v.clamp(v0, v1) });
    let (mut u, mut v) = clamp(start.0, start.1);
    // Converged once a step moves by a trillionth of the range (the next would be at the
    // rounding noise, where steps no longer shrink).
    let span = |a: f64, b: f64, t: f64| if (b - a).is_finite() { b - a } else { 1.0 + t.abs() };
    let (u_small, v_small) = (1e-12 * span(u0, u1, u), 1e-12 * span(v0, v1, v));
    let mut before = (f64::INFINITY, f64::INFINITY);
    // (With `stall`: where the distance is not convex (a point far beyond the surface's
    // centres of curvature), steepest-descent steps can circle the foot without closing in,
    // to the step limit; the nearest point met is kept, and once STALLED such steps in a row
    // bring the point no nearer, the steps stop there.)
    const STALLED: usize = 4;
    let (mut nearest, mut stalled) = ((f64::INFINITY, u, v), 0);
    for step in 0..50 {
        let d = surface.d2(u, v);
        let r = d.point - p;
        let f = r.dot(r);
        if f < nearest.0 {
            nearest = (f, u, v);
            stalled = 0;
        }
        let (gu, gv) = (r.dot(d.du), r.dot(d.dv));
        let (huu, huv, hvv) = (d.du.dot(d.du) + r.dot(d.duu), d.du.dot(d.dv) + r.dot(d.duv), d.dv.dot(d.dv) + r.dot(d.dvv));
        let det = huu * hvv - huv * huv;
        let convex = det.abs() > 1e-300 && huu > 0.0 && det > 0.0;
        if stall && !convex && f > nearest.0 {
            stalled += 1;
            if stalled >= STALLED {
                (u, v) = (nearest.1, nearest.2);
                break;
            }
        }
        let (du, dv) = if convex {
            ((-gu * hvv + gv * huv) / det, (-gv * huu + gu * huv) / det)
        } else {
            // Not convex here: a gradient step instead.
            let len2 = d.du.dot(d.du).max(d.dv.dot(d.dv)).max(1e-300);
            (-gu / len2, -gv / len2)
        };
        // Steps not settling (as on a bound, the step in both cut short there): a parameter on
        // its bound that the step would take past it stays there, and the other alone moves,
        // to the nearest point along that edge.
        const SETTLING: usize = 12;
        let held = |x: f64, dx: f64, lo: f64, hi: f64, periodic: bool| step >= SETTLING && !periodic && ((x <= lo && dx < 0.0) || (x >= hi && dx > 0.0));
        let (du, dv) = match (held(u, du, u0, u1, u_periodic), held(v, dv, v0, v1, v_periodic)) {
            (true, true) => (0.0, 0.0),
            (true, false) => (0.0, if hvv > 0.0 { -gv / hvv } else { -gv / d.dv.dot(d.dv).max(1e-300) }),
            (false, true) => (if huu > 0.0 { -gu / huu } else { -gu / d.du.dot(d.du).max(1e-300) }, 0.0),
            (false, false) => (du, dv),
        };
        let (nu, nv) = clamp(u + du, v + dv);
        let done = (nu - u).abs() <= u_small && (nv - v).abs() <= v_small;
        (u, v) = (nu, nv);
        // Close (where sparing it), the steps shrinking as Newton's do near a foot (each within about the square
        // of the one before: this one a millionth of the range, a hundredth of the last at
        // most): the next would be at the rounding noise, and is not taken. (The point and
        // its derivatives are evaluated where it ends, not carried on from those before: a
        // point far off the surface magnifies their errors in its distance along the normal.)
        let (eu, ev) = (du.abs(), dv.abs());
        if done || spare_last && convex && close_to(eu, u_small, before.0) && close_to(ev, v_small, before.1) {
            break;
        }
        before = (eu.max(u_small), ev.max(v_small));
    }
    let (point, du, dv) = surface.d1(u, v);
    SurfaceFoot { u, v, point, du, dv }
}

/// What stands for a surface in caches of what is found on it: a B-spline or Bézier
/// surface's identity, else three of its points.
#[derive(PartialEq, Eq, Hash)]
pub(crate) enum SurfaceKey {
    Shared(crate::geometry::SurfaceId),
    Points([u64; 9]),
}

impl SurfaceKey {
    pub(crate) fn of(surface: &Surface) -> SurfaceKey {
        match surface.shared_id() {
            Some(id) => SurfaceKey::Shared(id),
            None => SurfaceKey::Points(fingerprint(surface)),
        }
    }
}

/// Three points of a surface, standing for it in the cache.
fn fingerprint(surface: &Surface) -> [u64; 9] {
    use super::parametric::ParametricSurface;
    let (u0, u1, v0, v1) = surface.bounds();
    let mut out = [0; 9];
    for (k, (u, v)) in [(0.31, 0.27), (0.5, 0.5), (0.77, 0.69)].into_iter().enumerate() {
        let q = surface.point(u0 + (u1 - u0) * u, v0 + (v1 - v0) * v);
        out[3 * k..3 * k + 3].copy_from_slice(&[q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]);
    }
    out
}

/// For a B-spline surface winding round six times or more along u or v (a helical sweep, its
/// turns close together, more than its usual samples tell apart), sixteen samples a turn
/// that way, so that a point's nearest sample is on the turn it is on; else 0. The turning is measured along the middle iso-lines.
/// Kept for the surface.
pub(crate) fn windings(surface: &Surface) -> (usize, usize) {
    windings_from(surface, 6.0)
}

/// [`windings`] for a surface winding round `turns` times or more; under six, only where its
/// turns come close together (not one only bending to and fro, as a fillet along a wavy
/// edge).
pub(crate) fn windings_from(surface: &Surface, turns: f64) -> (usize, usize) {
    let ((u_turn, u_close), (v_turn, v_close)) = turning(surface);
    let winding = |turn: f64, close: bool| if turn >= turns * std::f64::consts::TAU && (close || turn >= 6.0 * std::f64::consts::TAU) { ((16.0 * turn / std::f64::consts::TAU).ceil() as usize).min(1024) } else { 0 };
    (winding(u_turn, u_close), winding(v_turn, v_close))
}

/// For a B-spline surface coming back near itself along its middle iso-line in u or in v
/// (three quarters of it near another part, as a thread's flank near its next turn: a sixth
/// of the way along or more, within a twelfth of its length), samples enough that way for two in each gap between its turns (at most 512);
/// else 0. Kept for the surface.
pub(crate) fn close_samples(surface: &Surface) -> (usize, usize) {
    use super::parametric::ParametricSurface;
    let Surface::BSpline(b) = surface else { return (0, 0) };
    *b.shared().close_samples.get_or_init(|| {
        let (u0, u1, v0, v1) = surface.bounds();
        let samples = |points: Vec<Point>| -> usize {
            let n = points.len() - 1;
            let length: f64 = points.windows(2).map(|w| w[0].distance(w[1])).sum();
            // (Only those within a twelfth of the length matter: the others' distances are
            // taken as no nearer, the gap so found as far below a twelfth as it is.)
            let near = candidates(&points, length / 12.0);
            // Each point's nearest of those apart from it along the line by a sixth or more,
            // either way round (a closed line's ends are one point); the largest of those of three
            // quarters of the points: most of the line near another part of it, as a thread's
            // turns are, not only some of it (a line pinched to a pole, or passing near itself
            // once, as a fillet along curves crossing nearly).
            // (Given up once more than a quarter of the points have none within a twelfth of
            // the length: the gap is no nearer then.)
            if !(length > 0.0) {
                return 0;
            }
            let (mut nearest, mut far) = (Vec::with_capacity(n + 1), 0);
            for i in 0..=n {
                let d = near
                    .of(i)
                    .filter(|&j| {
                        let apart = i.abs_diff(j);
                        apart >= n / 6 && n - apart >= n / 6
                    })
                    .map(|j| points[i].distance(points[j]))
                    .fold(f64::INFINITY, f64::min);
                if !(d < length / 12.0) {
                    far += 1;
                    if far > n - 3 * n / 4 {
                        return 0;
                    }
                }
                nearest.push(d);
            }
            nearest.sort_by(f64::total_cmp);
            let gap = nearest[3 * n / 4];
            if !(gap < length / 12.0) {
                return 0;
            }
            ((2.0 * length / gap.max(1e-300)).ceil() as usize).min(512)
        };
        let n = 128;
        (
            samples((0..=n).map(|i| surface.point(u0 + (u1 - u0) * i as f64 / n as f64, 0.5 * (v0 + v1))).collect()),
            samples((0..=n).map(|j| surface.point(0.5 * (u0 + u1), v0 + (v1 - v0) * j as f64 / n as f64)).collect()),
        )
    })
}

/// How far a B-spline surface turns (in radians) along its middle iso-lines in u and in v,
/// and whether each comes back near itself all along (most of its points within a few of
/// its chords of a point a sixth of it along or more away: the next turn, not only its ends
/// overlapping, as a fillet's carried past the ends of a closed edge); none for others.
/// Kept for the surface.
fn turning(surface: &Surface) -> ((f64, bool), (f64, bool)) {
    use super::parametric::ParametricSurface;
    use crate::math::Vector;
    let Surface::BSpline(b) = surface else { return ((0.0, false), (0.0, false)) };
    *b.shared().turning.get_or_init(|| {
        let (u0, u1, v0, v1) = surface.bounds();
        let angle = |x: Vector, y: Vector| {
            let (lx, ly) = (x.length(), y.length());
            if lx > 0.0 && ly > 0.0 { (x.dot(y) / (lx * ly)).clamp(-1.0, 1.0).acos() } else { 0.0 }
        };
        let turned = |points: Vec<Point>| {
            let turn = points.windows(3).map(|w| angle(w[1] - w[0], w[2] - w[1])).sum::<f64>();
            let n = points.len();
            let chord = points.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>() / (n - 1) as f64;
            let near = candidates(&points, 4.0 * chord);
            // (Counted only until the half is reached, or can no longer be.)
            let mut returns = 0;
            for i in 0..n {
                if 2 * returns >= n || 2 * (returns + n - i) < n {
                    break;
                }
                if near.of(i).any(|j| i.abs_diff(j) >= n / 6 && points[i].distance(points[j]) <= 4.0 * chord) {
                    returns += 1;
                }
            }
            let close = 2 * returns >= n;
            (turn, close)
        };
        // (Over chords long enough that a fitted surface's ripples between its knots do not
        // add up: up to some forty turns told.)
        let (nu, nv) = (128, 128);
        let u_turn = turned((0..=nu).map(|i| surface.point(u0 + (u1 - u0) * i as f64 / nu as f64, 0.5 * (v0 + v1))).collect());
        let v_turn = turned((0..=nv).map(|j| surface.point(0.5 * (u0 + u1), v0 + (v1 - v0) * j as f64 / nv as f64)).collect());
        (u_turn, v_turn)
    })
}

/// Points sorted along the axis they spread farthest along, for each point's neighbours
/// within `reach`: those within it of its own along that axis (and some farther). All of
/// them where `reach` is no positive finite length, or a point's coordinate not finite.
struct Candidates {
    /// The points' indices along the axis, and their coordinates in that order; none for all.
    by_x: Option<(Vec<usize>, Vec<f64>)>,
    xs: Vec<f64>,
    reach: f64,
}

fn candidates(points: &[Point], reach: f64) -> Candidates {
    let spread = |c: fn(&Point) -> f64| {
        let (lo, hi) = points.iter().map(c).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)));
        hi - lo
    };
    let axes: [fn(&Point) -> f64; 3] = [|p| p.x, |p| p.y, |p| p.z];
    let axis = axes.into_iter().max_by(|&a, &b| spread(a).total_cmp(&spread(b))).unwrap();
    let xs: Vec<f64> = points.iter().map(axis).collect();
    if !(reach > 0.0 && reach.is_finite()) || !xs.iter().all(|x| x.is_finite()) {
        return Candidates { by_x: None, xs, reach };
    }
    let mut order: Vec<usize> = (0..xs.len()).collect();
    order.sort_by(|&i, &j| xs[i].total_cmp(&xs[j]));
    let sorted = order.iter().map(|&i| xs[i]).collect();
    Candidates { by_x: Some((order, sorted)), xs, reach }
}

impl Candidates {
    /// Point `i`'s candidates (each once).
    fn of(&self, i: usize) -> impl Iterator<Item = usize> + '_ {
        let (from, to) = match &self.by_x {
            Some((_, sorted)) => {
                let x = self.xs[i];
                (sorted.partition_point(|&y| y < x - self.reach), sorted.partition_point(|&y| y <= x + self.reach))
            }
            None => (0, self.xs.len()),
        };
        (from..to).map(move |k| self.by_x.as_ref().map_or(k, |(order, _)| order[k]))
    }
}

/// The parameters `(u, v)` of the point of `surface` closest to `p` within its bounds, and the
/// distance: in closed form on elementary surfaces, otherwise by Newton steps from `start`
/// (a nearby solution, as when following a curve) or from the best of a grid of samples.
pub fn nearest_on_surface(p: Point, surface: &Surface, start: Option<(f64, f64)>) -> (f64, f64, f64) {
    use super::parametric::ParametricSurface;
    if let Some((u, v)) = surface.parameters(p) {
        return (u, v, surface.point(u, v).distance(p));
    }
    let (u0, u1, v0, v1) = surface.bounds();
    // Infinite directions (an extrusion's) are searched near the origin.
    let finite = |a: f64, b: f64| if a.abs() < 1e9 && b.abs() < 1e9 { (a, b) } else { (-1e3, 1e3) };
    let ((u0, u1), (v0, v1)) = (finite(u0, u1), finite(v0, v1));
    let newton = |start: (f64, f64)| newton_on_surface(p, surface, start);
    if let Some(start) = start {
        let found = newton(start);
        // Accepted where the point lies on the surface (following a curve on it).
        if found.2 <= 1e-6 * (1.0 + (p - Point::ORIGIN).length()) {
            return found;
        }
    }
    // A grid (finer on B-splines of many spans), then Newton steps from its few nearest
    // points (the nearest alone may be a pole, where the steps stall, or a local minimum).
    // (And on one winding round many times, enough to tell its turns apart.)
    let (nu, nv) = match surface {
        Surface::BSpline(b) => {
            let (wu, wv) = windings(surface);
            ((2 * b.u_knots().len()).clamp(16, 64).max(wu), (2 * b.v_knots().len()).clamp(16, 64).max(wv))
        }
        _ => (16, 16),
    };
    let grid = grid_points(surface, (u0, u1, v0, v1), nu, nv);
    let top = top_k_nearest::<32>(&grid.xs, &grid.ys, &grid.zs, p);
    let cols = nv + 1;
    let uv_of_idx = |idx: usize| {
        let (i, j) = (idx / cols, idx % cols);
        (u0 + (u1 - u0) * i as f64 / nu as f64, v0 + (v1 - v0) * j as f64 / nv as f64)
    };
    let best_idx = top[0].1;
    let (bu, bv) = uv_of_idx(best_idx);
    let mut best = (bu, bv, top[0].0.sqrt());
    // Starts at distinct points (a collapsed edge, as a pole, is one point for many
    // parameters), each moved a little into the surface where it collapses (the steps stall
    // on it).
    let pts = &grid.points;
    let size = pts[0].distance(pts[nu * cols + nv]) + pts[nv].distance(pts[nu * cols]);
    let same = 1e-9 * (1.0 + size);
    let mut starts: Vec<Point> = Vec::with_capacity(6);
    let from = |(u, v): (f64, f64), q: Point, starts: &mut Vec<Point>, best: &mut (f64, f64, f64)| {
        if starts.iter().any(|s| s.distance(q) <= same) {
            return;
        }
        starts.push(q);
        let (du, dv) = (1e-3 * (u1 - u0), 1e-3 * (v1 - v0));
        let inward = |x: f64, lo: f64, hi: f64, d: f64| if x - lo < hi - x { x + d } else { x - d };
        let collapsed_u = q.distance(surface.point(inward(u, u0, u1, du), v)) <= same;
        let collapsed_v = q.distance(surface.point(u, inward(v, v0, v1, dv))) <= same;
        let start = (if collapsed_v { inward(u, u0, u1, du) } else { u }, if collapsed_u { inward(v, v0, v1, dv) } else { v });
        let found = newton(start);
        if found.2 < best.2 {
            *best = found;
        }
    };
    for &(_, idx) in &top {
        if idx == usize::MAX || starts.len() >= 6 {
            break;
        }
        from(uv_of_idx(idx), pts[idx], &mut starts, &mut best);
    }
    if starts.len() < 6 && pts.len() > top.len() {
        // Rare: the nearest 32 samples collapsed to fewer than 6 distinct points (e.g. a pole).
        let mut all: Vec<(f64, usize)> = pts.iter().enumerate().map(|(idx, &q)| ((q - p).length_squared(), idx)).collect();
        all.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for &(_, idx) in all.iter().skip(top.len()) {
            if starts.len() >= 6 {
                break;
            }
            from(uv_of_idx(idx), pts[idx], &mut starts, &mut best);
        }
    }
    // (Not past a foot found on the surface, as for a start given: none is nearer.) The foot
    // from the dips is taken only where it is another point, nearer by more than rounding:
    // not the same foot again (a period away across a seam, or a rounding nearer), which
    // would move the parameters from where the nearest samples led.
    if best.2 > 1e-6 * (1.0 + (p - Point::ORIGIN).length()) {
        std::thread_local! {
            static DIP_D2: std::cell::RefCell<Vec<f64>> = const { std::cell::RefCell::new(Vec::new()) };
        }
        DIP_D2.with(|cell| {
            let mut d2 = cell.borrow_mut();
            squared_distances_into_vec(&grid.xs, &grid.ys, &grid.zs, p, &mut d2);
            let mut dipped = best;
            // Interior cells: fast 4-cardinal reject before checking diagonals (zero bounds clamping).
            for i in 1..nu {
                let row = i * cols;
                for j in 1..nv {
                    let idx = row + j;
                    let d = d2[idx];
                    if d <= d2[idx - 1]
                        && d <= d2[idx + 1]
                        && d <= d2[idx - cols]
                        && d <= d2[idx + cols]
                        && d <= d2[idx - cols - 1]
                        && d <= d2[idx - cols + 1]
                        && d <= d2[idx + cols - 1]
                        && d <= d2[idx + cols + 1]
                    {
                        from(uv_of_idx(idx), pts[idx], &mut starts, &mut dipped);
                    }
                }
            }
            // Border cells (top/bottom rows and left/right columns).
            let check_border = |i: usize, j: usize, starts: &mut Vec<Point>, dipped: &mut (f64, f64, f64)| {
                let idx = i * cols + j;
                let d = d2[idx];
                let is_dip = (i.saturating_sub(1)..=(i + 1).min(nu))
                    .all(|a| (j.saturating_sub(1)..=(j + 1).min(nv)).all(|b| d <= d2[a * cols + b]));
                if is_dip {
                    from(uv_of_idx(idx), pts[idx], starts, dipped);
                }
            };
            for j in 0..=nv {
                check_border(0, j, &mut starts, &mut dipped);
                if nu > 0 {
                    check_border(nu, j, &mut starts, &mut dipped);
                }
            }
            for i in 1..nu {
                check_border(i, 0, &mut starts, &mut dipped);
                if nv > 0 {
                    check_border(i, nv, &mut starts, &mut dipped);
                }
            }
            if dipped.2 < best.2 - same && surface.point(dipped.0, dipped.1).distance(surface.point(best.0, best.1)) > same {
                best = dipped;
            }
        });
    }
    best
}

/// Computes `(xs[i] - p.x)^2 + (ys[i] - p.y)^2 + (zs[i] - p.z)^2` for all `i` (non-FMA,
/// bit-identical to scalar `(q - p).length_squared()`) into a reusable `Vec` without pre-zeroing.
fn squared_distances_into_vec(xs: &[f64], ys: &[f64], zs: &[f64], p: Point, out: &mut Vec<f64>) {
    let n = xs.len();
    debug_assert_eq!(n, ys.len());
    debug_assert_eq!(n, zs.len());
    out.clear();
    out.reserve(n);
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: runtime-checked for AVX2 above; writes all `n` elements before `set_len(n)`.
            unsafe {
                squared_distances_fill_avx2(xs, ys, zs, p, out.as_mut_ptr());
                out.set_len(n);
            }
            return;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is mandatory on all aarch64 targets; writes all `n` elements before `set_len(n)`.
        unsafe {
            squared_distances_fill_neon(xs, ys, zs, p, out.as_mut_ptr());
            out.set_len(n);
        }
        return;
    }
    #[cfg(not(target_arch = "aarch64"))]
    out.extend((0..n).map(|i| {
        let (dx, dy, dz) = (xs[i] - p.x, ys[i] - p.y, zs[i] - p.z);
        dx * dx + dy * dy + dz * dz
    }));
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn squared_distances_fill_avx2(xs: &[f64], ys: &[f64], zs: &[f64], p: Point, out: *mut f64) {
    use std::arch::x86_64::*;
    let (px, py, pz) = (_mm256_set1_pd(p.x), _mm256_set1_pd(p.y), _mm256_set1_pd(p.z));
    let mut i = 0;
    while i + 4 <= xs.len() {
        let dx = _mm256_sub_pd(_mm256_loadu_pd(xs.as_ptr().add(i)), px);
        let dy = _mm256_sub_pd(_mm256_loadu_pd(ys.as_ptr().add(i)), py);
        let dz = _mm256_sub_pd(_mm256_loadu_pd(zs.as_ptr().add(i)), pz);
        let s = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(dx, dx), _mm256_mul_pd(dy, dy)), _mm256_mul_pd(dz, dz));
        _mm256_storeu_pd(out.add(i), s);
        i += 4;
    }
    for j in i..xs.len() {
        let (dx, dy, dz) = (xs[j] - p.x, ys[j] - p.y, zs[j] - p.z);
        *out.add(j) = dx * dx + dy * dy + dz * dz;
    }
}

#[cfg(target_arch = "aarch64")]
unsafe fn squared_distances_fill_neon(xs: &[f64], ys: &[f64], zs: &[f64], p: Point, out: *mut f64) {
    use std::arch::aarch64::*;
    let (px, py, pz) = (vdupq_n_f64(p.x), vdupq_n_f64(p.y), vdupq_n_f64(p.z));
    let mut i = 0;
    while i + 4 <= xs.len() {
        let dx0 = vsubq_f64(vld1q_f64(xs.as_ptr().add(i)), px);
        let dy0 = vsubq_f64(vld1q_f64(ys.as_ptr().add(i)), py);
        let dz0 = vsubq_f64(vld1q_f64(zs.as_ptr().add(i)), pz);
        let s0 = vaddq_f64(vaddq_f64(vmulq_f64(dx0, dx0), vmulq_f64(dy0, dy0)), vmulq_f64(dz0, dz0));

        let dx1 = vsubq_f64(vld1q_f64(xs.as_ptr().add(i + 2)), px);
        let dy1 = vsubq_f64(vld1q_f64(ys.as_ptr().add(i + 2)), py);
        let dz1 = vsubq_f64(vld1q_f64(zs.as_ptr().add(i + 2)), pz);
        let s1 = vaddq_f64(vaddq_f64(vmulq_f64(dx1, dx1), vmulq_f64(dy1, dy1)), vmulq_f64(dz1, dz1));

        vst1q_f64(out.add(i), s0);
        vst1q_f64(out.add(i + 2), s1);
        i += 4;
    }
    for j in i..xs.len() {
        let (dx, dy, dz) = (xs[j] - p.x, ys[j] - p.y, zs[j] - p.z);
        *out.add(j) = dx * dx + dy * dy + dz * dz;
    }
}

/// The `K` nearest samples by squared distance (ties broken by index), sorted.
fn top_k_nearest<const K: usize>(xs: &[f64], ys: &[f64], zs: &[f64], p: Point) -> [(f64, usize); K] {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("bmi1") {
            // SAFETY: runtime-checked for AVX2 and BMI1 above.
            return unsafe { top_k_nearest_avx2::<K>(xs, ys, zs, p) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is mandatory on all aarch64 targets.
        return unsafe { top_k_nearest_neon::<K>(xs, ys, zs, p) };
    }
    #[cfg(not(target_arch = "aarch64"))]
    top_k_nearest_scalar::<K>(xs, ys, zs, p)
}

#[inline]
fn insert_top_k<const K: usize>(best: &mut [(f64, usize); K], s: f64, idx: usize) {
    let mut at = K - 1;
    while at > 0 && (best[at - 1].0 > s || (best[at - 1].0 == s && best[at - 1].1 > idx)) {
        best[at] = best[at - 1];
        at -= 1;
    }
    best[at] = (s, idx);
}

fn top_k_nearest_scalar<const K: usize>(xs: &[f64], ys: &[f64], zs: &[f64], p: Point) -> [(f64, usize); K] {
    let mut best = [(f64::INFINITY, usize::MAX); K];
    for i in 0..xs.len() {
        let (dx, dy, dz) = (xs[i] - p.x, ys[i] - p.y, zs[i] - p.z);
        let s = dx * dx + dy * dy + dz * dz;
        if s < best[K - 1].0 {
            insert_top_k(&mut best, s, i);
        }
    }
    best
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,bmi1")]
unsafe fn top_k_nearest_avx2<const K: usize>(xs: &[f64], ys: &[f64], zs: &[f64], p: Point) -> [(f64, usize); K] {
    use std::arch::x86_64::*;
    let mut best = [(f64::INFINITY, usize::MAX); K];
    let (px, py, pz) = (_mm256_set1_pd(p.x), _mm256_set1_pd(p.y), _mm256_set1_pd(p.z));
    let mut lanes = [0.0f64; 4];
    let mut i = 0;
    let mut worst = _mm256_set1_pd(f64::INFINITY);
    while i + 4 <= xs.len() {
        let dx = _mm256_sub_pd(_mm256_loadu_pd(xs.as_ptr().add(i)), px);
        let dy = _mm256_sub_pd(_mm256_loadu_pd(ys.as_ptr().add(i)), py);
        let dz = _mm256_sub_pd(_mm256_loadu_pd(zs.as_ptr().add(i)), pz);
        let s = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(dx, dx), _mm256_mul_pd(dy, dy)), _mm256_mul_pd(dz, dz));
        let mut mask = _mm256_movemask_pd(_mm256_cmp_pd(s, worst, _CMP_LT_OQ)) as u32;
        if mask != 0 {
            _mm256_storeu_pd(lanes.as_mut_ptr(), s);
            while mask != 0 {
                let l = mask.trailing_zeros() as usize;
                if lanes[l] < best[K - 1].0 {
                    insert_top_k(&mut best, lanes[l], i + l);
                }
                mask &= mask - 1;
            }
            worst = _mm256_set1_pd(best[K - 1].0);
        }
        i += 4;
    }
    for j in i..xs.len() {
        let (dx, dy, dz) = (xs[j] - p.x, ys[j] - p.y, zs[j] - p.z);
        let s = dx * dx + dy * dy + dz * dz;
        if s < best[K - 1].0 {
            insert_top_k(&mut best, s, j);
        }
    }
    best
}

#[cfg(target_arch = "aarch64")]
unsafe fn top_k_nearest_neon<const K: usize>(xs: &[f64], ys: &[f64], zs: &[f64], p: Point) -> [(f64, usize); K] {
    use std::arch::aarch64::*;
    let mut best = [(f64::INFINITY, usize::MAX); K];
    let (px, py, pz) = (vdupq_n_f64(p.x), vdupq_n_f64(p.y), vdupq_n_f64(p.z));
    let mut lanes = [0.0f64; 4];
    let mut i = 0;
    let mut worst = vdupq_n_f64(f64::INFINITY);
    while i + 4 <= xs.len() {
        let dx0 = vsubq_f64(vld1q_f64(xs.as_ptr().add(i)), px);
        let dy0 = vsubq_f64(vld1q_f64(ys.as_ptr().add(i)), py);
        let dz0 = vsubq_f64(vld1q_f64(zs.as_ptr().add(i)), pz);
        let s0 = vaddq_f64(vaddq_f64(vmulq_f64(dx0, dx0), vmulq_f64(dy0, dy0)), vmulq_f64(dz0, dz0));

        let dx1 = vsubq_f64(vld1q_f64(xs.as_ptr().add(i + 2)), px);
        let dy1 = vsubq_f64(vld1q_f64(ys.as_ptr().add(i + 2)), py);
        let dz1 = vsubq_f64(vld1q_f64(zs.as_ptr().add(i + 2)), pz);
        let s1 = vaddq_f64(vaddq_f64(vmulq_f64(dx1, dx1), vmulq_f64(dy1, dy1)), vmulq_f64(dz1, dz1));

        let any = vorrq_u64(vcltq_f64(s0, worst), vcltq_f64(s1, worst));
        if vmaxvq_u32(vreinterpretq_u32_u64(any)) != 0 {
            vst1q_f64(lanes.as_mut_ptr(), s0);
            vst1q_f64(lanes.as_mut_ptr().add(2), s1);
            for l in 0..4 {
                if lanes[l] < best[K - 1].0 {
                    insert_top_k(&mut best, lanes[l], i + l);
                }
            }
            worst = vdupq_n_f64(best[K - 1].0);
        }
        i += 4;
    }
    for j in i..xs.len() {
        let (dx, dy, dz) = (xs[j] - p.x, ys[j] - p.y, zs[j] - p.z);
        let s = dx * dx + dy * dy + dz * dz;
        if s < best[K - 1].0 {
            insert_top_k(&mut best, s, j);
        }
    }
    best
}

/// What stands for a surface in the cache of grids: a B-spline or Bézier surface's
/// identity, else three of its points (by their bits); with the grid's steps.
#[derive(PartialEq, Eq, Hash)]
enum GridKey {
    Shared(super::SurfaceId, usize, usize),
    Points([u64; 9], usize, usize),
}

struct SurfaceGrid {
    points: Vec<Point>,
    xs: Vec<f64>,
    ys: Vec<f64>,
    zs: Vec<f64>,
}

/// Grids of points of the surfaces searched lately (shared by the threads of an
/// operation): a search from scratch evaluates many.
fn grids() -> &'static std::sync::RwLock<crate::hashing::FastMap<GridKey, std::sync::Arc<SurfaceGrid>>> {
    static GRIDS: std::sync::OnceLock<std::sync::RwLock<crate::hashing::FastMap<GridKey, std::sync::Arc<SurfaceGrid>>>> = std::sync::OnceLock::new();
    GRIDS.get_or_init(Default::default)
}

/// The points of `surface` at the `(nu + 1) × (nv + 1)` grid over the bounds given, row by
/// row along u (cached).
fn grid_points(surface: &Surface, (u0, u1, v0, v1): (f64, f64, f64, f64), nu: usize, nv: usize) -> std::sync::Arc<SurfaceGrid> {
    use super::parametric::ParametricSurface;
    let key = match surface.shared_id() {
        Some(id) => GridKey::Shared(id, nu, nv),
        None => {
            let mut bits = [0; 9];
            for (k, (a, b)) in [(0.31, 0.27), (0.5, 0.5), (0.77, 0.69)].into_iter().enumerate() {
                let q = surface.point(u0 + (u1 - u0) * a, v0 + (v1 - v0) * b);
                bits[3 * k..3 * k + 3].copy_from_slice(&[q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]);
            }
            GridKey::Points(bits, nu, nv)
        }
    };
    if let Some(grid) = grids().read().unwrap_or_else(|p| p.into_inner()).get(&key) {
        return grid.clone();
    }
    // (Made outside the lock; another thread may make it too.)
    let cols = nv + 1;
    let total = (nu + 1) * cols;
    let mut points = vec![Point::ORIGIN; total];
    let mut xs = vec![0.0; total];
    let mut ys = vec![0.0; total];
    let mut zs = vec![0.0; total];
    let us: Vec<f64> = (0..=nu).map(|i| u0 + (u1 - u0) * i as f64 / nu as f64).collect();
    for j in 0..=nv {
        let v = v0 + (v1 - v0) * j as f64 / nv as f64;
        let col = surface.points_along_u(&us, v);
        for (i, pt) in col.into_iter().enumerate() {
            let idx = i * cols + j;
            points[idx] = pt;
            xs[idx] = pt.x;
            ys[idx] = pt.y;
            zs[idx] = pt.z;
        }
    }
    let grid = std::sync::Arc::new(SurfaceGrid { points, xs, ys, zs });
    let mut cache = grids().write().unwrap_or_else(|p| p.into_inner());
    if cache.len() >= 128 {
        cache.clear();
    }
    cache.entry(key).or_insert_with(|| grid.clone());
    grid
}

/// The point of `curve` over `[first, last]` closest to `p` (its ends included).
pub fn nearest_on_curve(p: Point, curve: &Curve, first: f64, last: f64) -> Projection {
    NearestOnCurve::new(curve, first, last).nearest(p)
}

/// [`nearest_on_curve`] for many points onto one curve over one range: its coarse samples
/// taken once.
pub struct NearestOnCurve<'a> {
    curve: &'a Curve,
    lo: f64,
    hi: f64,
    period: Option<f64>,
    samples: Vec<(f64, Point)>,
    /// The samples' extent (the diagonal of their box), the scale of rounding in the curve's
    /// points.
    extent: f64,
}

impl<'a> NearestOnCurve<'a> {
    pub fn new(curve: &'a Curve, first: f64, last: f64) -> NearestOnCurve<'a> {
        use crate::geometry::ParametricCurve;
        let (lo, hi) = (first.min(last), first.max(last));
        // Over a whole period of a periodic curve the parameter wraps round (so that a point
        // just before the curve's origin is not stuck at the range's start).
        let period = curve.period().filter(|p| hi - lo >= p - 1e-12);
        // Coarse samples, then (for each point) Newton steps on (C(t) - p)·C'(t) = 0 from the
        // best.
        let n = if matches!(curve, Curve::Line(_)) { 1 } else { 64 };
        let samples = (0..=n)
            .map(|i| {
                let t = lo + (hi - lo) * i as f64 / n as f64;
                (t, curve.point(t))
            })
            .collect::<Vec<_>>();
        let (mut low, mut high) = (samples[0].1, samples[0].1);
        for &(_, q) in &samples {
            (low, high) = (Point::new(low.x.min(q.x), low.y.min(q.y), low.z.min(q.z)), Point::new(high.x.max(q.x), high.y.max(q.y), high.z.max(q.z)));
        }
        let extent = high.distance(low);
        NearestOnCurve { curve, lo, hi, period, samples, extent }
    }

    /// The point of the curve closest to `p`.
    pub fn nearest(&self, p: Point) -> Projection {
        use crate::geometry::ParametricCurve;
        let (curve, lo, hi, period) = (self.curve, self.lo, self.hi, self.period);
        let clamp = |t: f64| match period {
            Some(p) => lo + (t - lo).rem_euclid(p),
            None => t.clamp(lo, hi),
        };
        let mut stack_d2 = [0.0f64; 65];
        let mut heap_d2: Vec<f64> = Vec::new();
        let d2: &mut [f64] = if self.samples.len() <= stack_d2.len() {
            &mut stack_d2[..self.samples.len()]
        } else {
            heap_d2.resize(self.samples.len(), 0.0);
            &mut heap_d2
        };
        let mut best = (lo, f64::INFINITY);
        for (i, &(t, q)) in self.samples.iter().enumerate() {
            let s = (q - p).length_squared();
            d2[i] = s;
            if s < best.1 {
                best = (t, s);
            }
        }
        best.1 = best.1.sqrt();
        let newton = |mut t: f64| {
            for _ in 0..30 {
                let (c, d1, d2) = curve.d2(t);
                let f = (c - p).dot(d1);
                let df = d1.dot(d1) + (c - p).dot(d2);
                if df.abs() <= 1e-300 {
                    break;
                }
                let step = t - f / df;
                let next = if period.is_some() { step } else { clamp(step) };
                let done = (next - t).abs() <= 1e-15 * (1.0 + t.abs());
                t = next;
                if done {
                    break;
                }
            }
            let t = clamp(t);
            (t, curve.point(t).distance(p))
        };
        let mut found = best;
        let (t, d) = newton(best.0);
        if d < found.1 {
            found = (t, d);
        }
        // (A curve passing the point again and again, as a helix of many turns passes a point
        // on it a turn up and a turn down, its turns nearer one another than its samples
        // along it: the nearest sample may lie on another pass, the steps from it settling
        // there. From each sample nearer than its neighbours too (a curve passing the point
        // once has few), not past a point found on the curve. The foot from them is taken only
        // where it is another point, nearer by more than rounding: not the same foot again, a
        // rounding nearer or a period away, which would move the parameter from where the
        // nearest sample led.)
        let n = if found.1 <= 1e-12 * (1.0 + (p - Point::ORIGIN).length()) { 0 } else { d2.len() };
        let mut dipped = found;
        for i in 0..n {
            let d = d2[i];
            let dip = (i == 0 || d <= d2[i - 1]) && (i + 1 == n || d < d2[i + 1]);
            if !dip || self.samples[i].0 == best.0 {
                continue;
            }
            let (t, d) = newton(self.samples[i].0);
            if d < dipped.1 {
                dipped = (t, d);
            }
        }
        let same = 1e-9 * (1.0 + self.extent);
        if dipped.1 < found.1 - same && curve.point(dipped.0).distance(curve.point(found.0)) > same {
            found = dipped;
        }
        let point = curve.point(found.0);
        Projection { parameter: found.0, point, distance: point.distance(p) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::bspline::{BSplineSurface, KnotVector};
    use crate::geometry::parametric::ParametricSurface;

    /// A point near a bicubic saddle is found where it is nearest, from a grid or from a
    /// close start.
    #[test]
    fn nearest_point_on_a_bspline_surface() {
        let poles: Vec<Vec<Point>> = (0..4)
            .map(|i| (0..4).map(|j| Point::new(i as f64, j as f64, ((i as f64 - 1.5) * (j as f64 - 1.5)) * 0.3)).collect())
            .collect();
        let knots = || KnotVector::new(vec![0.0, 1.0], vec![4, 4], 3);
        let surface = Surface::BSpline(BSplineSurface::new(poles, knots(), knots()));
        let (u, v) = (0.3, 0.8);
        let d = surface.d1(u, v);
        let normal = d.1.cross(d.2).normalized();
        let p = d.0 + normal * 0.05;
        for start in [None, Some((0.35, 0.75))] {
            let (fu, fv, dist) = nearest_on_surface(p, &surface, start);
            assert!((fu - u).abs() < 1e-9 && (fv - v).abs() < 1e-9, "{fu} {fv}");
            assert!((dist - 0.05).abs() < 1e-12);
        }
    }
}

#[cfg(test)]
mod closed_form_tests {
    use super::*;
    use crate::geometry::curve::{Circle, Ellipse, Hyperbola, Line, Parabola};
    use crate::geometry::curve2::{Circle2, Ellipse2, Hyperbola2, Parabola2};
    use crate::math::{Direction, Direction2, Frame, Frame2};
    use set14::Form;

    /// The point of a closed form at `t`.
    fn at(form: Form, t: f64) -> [f64; 3] {
        let along = |o: [f64; 3], terms: &[(f64, [f64; 3])]| {
            let mut p = o;
            for (k, d) in terms {
                for i in 0..3 {
                    p[i] += k * d[i];
                }
            }
            p
        };
        match form {
            Form::Line { origin, direction } => along(origin, &[(t, direction)]),
            Form::Circle { centre, x, y, radius } => along(centre, &[(radius * t.cos(), x), (radius * t.sin(), y)]),
            Form::Ellipse { centre, x, y, major, minor } => along(centre, &[(major * t.cos(), x), (minor * t.sin(), y)]),
            Form::Hyperbola { centre, x, y, major, minor } => along(centre, &[(major * t.cosh(), x), (minor * t.sinh(), y)]),
            Form::Parabola { vertex, x, y, focal } => along(vertex, &[(t * t / (4.0 * focal), x), (t, y)]),
            Form::Other => panic!("no closed form"),
        }
    }

    fn check<C>(curve: C)
    where
        C: ParametricCurve + 'static,
        C::Point: ControlPoint<Vector = C::Vector>,
    {
        let form = closed_form(&curve as &dyn std::any::Any);
        for t in [-1.3, -0.2, 0.0, 0.7, 2.9] {
            let (a, b) = (at(form, t), curve.point(t).coords());
            assert!((0..3).all(|i| (a[i] - b[i]).abs() < 1e-12), "{form:?} at {t}: {a:?} against {b:?}");
        }
    }

    /// Every line and conic's closed form runs through the curve's own points.
    #[test]
    fn closed_forms_follow_the_curves() {
        let frame = Frame::new(Point::new(0.3, -1.0, 2.0), Direction::new(0.2, 0.5, 1.0), Direction::new(1.0, -0.4, 0.1));
        let frame2 = Frame2::new(Point2::new(0.4, -0.7), Direction2::new(0.6, 0.8), false);
        check(Line { origin: Point::new(1.0, 2.0, 3.0), direction: Direction::new(1.0, -2.0, 0.5) });
        check(Circle::new(frame, 1.7));
        check(Ellipse::new(frame, 2.5, 0.8));
        check(Hyperbola::new(frame, 1.5, 0.6));
        check(Parabola::new(frame, 0.4));
        check(Curve::Ellipse(Ellipse::new(frame, 2.5, 0.8)));
        check(Curve2::Circle(Circle2::new(frame2, 1.1)));
        check(Ellipse2::new(frame2, 2.0, 1.2));
        check(Hyperbola2::new(frame2, 1.0, 2.0));
        check(Parabola2::new(frame2, 0.3));
    }
}
