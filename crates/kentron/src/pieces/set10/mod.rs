//! Rational basis derivatives, a sphere meeting a cone about its
//! axis, drafted surfaces and curve-view defaults, written in a clean room from behavioural
//! requirements (2026-12-21).

pub type P3 = [f64; 3];

/// A frame: origin and three unit axes, mutually perpendicular (`y` is `z × x` or its
/// opposite: frames may be left-handed).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub origin: P3,
    pub x: P3,
    pub y: P3,
    pub z: P3,
}

#[cfg(test)]
mod tests;

fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: P3, s: f64) -> P3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: P3, b: P3) -> P3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: P3) -> f64 {
    dot(a, a).sqrt()
}

/// `a` made unit, unless it is no longer than `least` (or not a number).
fn unit(a: P3, least: f64) -> Option<P3> {
    let length = norm(a);
    if length > least && length.is_finite() {
        Some(scale(a, 1.0 / length))
    } else {
        None
    }
}

// ---------------------------------------------------------------------------------------
// B. Numbers
// ---------------------------------------------------------------------------------------

// ---------------------------------------------------------------------------------------
// D. Surfaces
// ---------------------------------------------------------------------------------------
//
// A plane: the frame's xy plane, `S(u, v) = O + u·X + v·Y`.
// A cylinder: `S(u, v) = O + r (cos u·X + sin u·Y) + v·Z`, r > 0.
// A cone: `S(u, v) = O + (r + v sin α)(cos u·X + sin u·Y) + v cos α·Z`, with semi-angle
// `0 < |α| < π/2` and `r ≥ 0` its radius at v = 0 (its apex at `v = −r / sin α`).
// A sphere: centre O and radius R > 0.
// Each surface's normal is `S_u × S_v` (so it depends on the frame's handedness).

/// The kinds of surface D1 and D2 deal with.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Surface {
    Plane { frame: Frame },
    Cylinder { frame: Frame, radius: f64 },
    Cone { frame: Frame, semi_angle: f64, radius: f64 },
    Sphere { frame: Frame, radius: f64 },
    /// Any other surface.
    Other,
}

/// A circle: centre, the unit normal of its plane, a unit vector in that plane (where its
/// parameter starts), radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circle {
    pub center: P3,
    pub normal: P3,
    pub x: P3,
    pub radius: f64,
}

/// Where a sphere meets a cone.
#[derive(Clone, Debug, PartialEq)]
pub enum SphereCone {
    Empty,
    Circles(Vec<Circle>),
    /// Isolated points only.
    Points(Vec<P3>),
    CirclesAndPoints(Vec<Circle>, Vec<P3>),
}

/// D1. Where a sphere (`Surface::Sphere`) meets a cone (`Surface::Cone`, both of its
/// nappes: the whole double cone through its apex) whose axis passes through the sphere's
/// centre (the caller has checked that, to `tolerance`): circles about the axis (normal the
/// cone's z, x the cone's x), in increasing position along the axis. Where the apex lies on
/// the sphere (within `tolerance`), the apex as an isolated point. Where the sphere touches
/// the cone along a circle (tangent), that one circle. Accurate to rounding.
pub fn sphere_cone(sphere: &Surface, cone: &Surface, tolerance: f64) -> SphereCone {
    let (
        Surface::Sphere { frame: ball, radius: big },
        Surface::Cone { frame, semi_angle, radius },
    ) = (sphere, cone)
    else {
        return SphereCone::Empty;
    };
    let (big, radius) = (*big, *radius);
    let (sin, cos) = semi_angle.sin_cos();

    // In a half-plane through the axis, extended to signed distances ρ from it, the double
    // cone is one line: through (ρ, z) = (radius, 0), along (sin, cos). The sphere is the
    // circle about (0, height). `offset` is the centre's signed distance from the line.
    let height = dot(sub(ball.origin, frame.origin), frame.z);
    let offset = radius * cos + height * sin;
    let gap = big - offset.abs();

    // What rounding (of the given coordinates, too) can do to `offset`.
    let extent = |p: P3| p[0].abs() + p[1].abs() + p[2].abs();
    let size = big + radius + height.abs() + extent(ball.origin) + extent(frame.origin);
    let noise = 8.0 * f64::EPSILON * size;

    let circle = |z: f64, rho: f64| Circle {
        center: add(frame.origin, scale(frame.z, z)),
        normal: frame.z,
        x: frame.x,
        radius: rho.abs(),
    };
    let foot_z = height - offset * sin;
    let foot_rho = offset * cos;

    let apex_distance = (offset / sin).abs();
    let at_apex = (apex_distance - big).abs() <= tolerance + noise / sin.abs();
    let apex = || add(frame.origin, scale(frame.z, -radius * cos / sin));

    if !at_apex {
        if gap < -tolerance.max(noise) {
            return SphereCone::Empty;
        }
        if gap <= noise {
            let touching = circle(foot_z, foot_rho);
            return SphereCone::Circles(vec![touching]);
        }
    } else if gap < 0.0 {
        return SphereCone::Points(vec![apex()]);
    }

    // The line's two crossings are at ± half from its foot. Of their signed radii, the
    // larger is a sum; the smaller follows from their product, offset² − (big·sin)²,
    // without cancellation.
    let half = (gap * (big + offset.abs())).sqrt();
    let swing = half * sin;
    let larger = foot_rho + swing.abs().copysign(foot_rho);
    let reach = big * sin.abs();
    let smaller = if larger == 0.0 {
        0.0
    } else {
        (offset.abs() - reach) * ((offset.abs() + reach) / larger)
    };
    let larger_is_upper = (swing < 0.0) == larger.is_sign_negative();
    let (lower_rho, upper_rho) = if larger_is_upper { (smaller, larger) } else { (larger, smaller) };
    let lower = circle(foot_z - half * cos, lower_rho);
    let upper = circle(foot_z + half * cos, upper_rho);

    if !at_apex {
        return SphereCone::Circles(vec![lower, upper]);
    }
    // The crossing nearer the axis is the apex.
    let other = if larger_is_upper { upper } else { lower };
    if other.radius > 0.0 {
        SphereCone::CirclesAndPoints(vec![other], vec![apex()])
    } else {
        SphereCone::Points(vec![apex()])
    }
}

/// D2. The surface of a face drafted by `angle` (radians, |angle| < π/2) against the pull
/// `direction` (unit), staying in place where it meets the `neutral` plane (`Surface::Plane`).
/// The face's outward normal is its surface's normal, or the opposite where `reversed`.
///
/// - A plane: turned about its line of intersection with the neutral plane (the hinge) so
///   that its outward normal `n′` has `n′ · direction = sin angle` (the side of the hinge
///   it turns to is the one its outward normal points to); the result's frame is the
///   input's rotated about the hinge line, origin included (same handedness). `None` where
///   the plane is parallel to the
///   neutral plane, contains the pull direction's line through the hinge (hinge along the
///   pull), or no plane through the hinge has such a normal.
/// - A cylinder or cone whose axis is parallel to the pull direction and to the neutral
///   plane's normal: the cone through the circle where the input meets the neutral plane,
///   about the same axis, whose outward normal has `n′ · direction = sin angle` everywhere
///   (a cylinder where that is zero); the result's frame the input's moved along its axis
///   onto the neutral plane, its radius that circle's. `None` where the axis is not so
///   parallel.
/// - Any other surface: `None`.
///
/// The result's outward side (with the same `reversed`) faces as the input's did.
pub fn drafted_surface(surface: &Surface, reversed: bool, direction: P3, angle: f64, neutral: &Surface) -> Option<Surface> {
    let Surface::Plane { frame: neutral } = neutral else {
        return None;
    };
    if angle.is_nan() || angle.abs() >= std::f64::consts::FRAC_PI_2 {
        return None;
    }
    let pull = unit(direction, 0.0)?;
    match *surface {
        Surface::Plane { frame } => {
            let frame = drafted_plane(&frame, reversed, pull, angle, neutral)?;
            Some(Surface::Plane { frame })
        }
        Surface::Cylinder { frame, radius } => {
            drafted_round(&frame, radius, 0.0, reversed, pull, angle, neutral)
        }
        Surface::Cone { frame, semi_angle, radius } => {
            drafted_round(&frame, radius, semi_angle.tan(), reversed, pull, angle, neutral)
        }
        Surface::Sphere { .. } | Surface::Other => None,
    }
}

/// Sines of angles below this count as zero in D2 (planes parallel, hinge along the pull).
const PARALLEL: f64 = 1e-12;
/// How far (as a sine) a cylinder's or cone's axis may lean from the pull direction and
/// the neutral plane's normal.
const AXIS_LEAN: f64 = 1e-9;

fn drafted_plane(frame: &Frame, reversed: bool, pull: P3, angle: f64, neutral: &Frame) -> Option<Frame> {
    let surface_normal = unit(cross(frame.x, frame.y), 0.0)?;
    let outward = if reversed { scale(surface_normal, -1.0) } else { surface_normal };

    let across = cross(outward, neutral.z);
    let hinge = unit(across, PARALLEL)?;

    // Normals of planes through the hinge are the unit vectors square to it: spanned by
    // `up`, the pull seen along the hinge, and `aside`.
    let seen = sub(pull, scale(hinge, dot(pull, hinge)));
    let up = unit(seen, PARALLEL)?;
    let mut aside = cross(hinge, up);
    let rise = angle.sin() / norm(seen);
    if rise.abs() > 1.0 + PARALLEL {
        return None;
    }
    let rise = rise.clamp(-1.0, 1.0);

    // Two normals rise alike, one to either side of the pull. Keep the outward normal's
    // side; where it has none, the side it is on within the neutral plane; else the side
    // of the neutral plane's normal.
    let within_neutral = sub(outward, scale(neutral.z, dot(outward, neutral.z)));
    let lean = [outward, within_neutral, neutral.z]
        .iter()
        .map(|v| dot(*v, aside))
        .find(|s| s.abs() > PARALLEL)
        .unwrap_or(1.0);
    if lean < 0.0 {
        aside = scale(aside, -1.0);
    }
    let turned = add(scale(up, rise), scale(aside, ((1.0 - rise) * (1.0 + rise)).sqrt()));

    // The rotation about the hinge taking `outward` to `turned`; 1 − cos from the chord.
    let sin = dot(cross(outward, turned), hinge);
    let chord = sub(turned, outward);
    let versine = 0.5 * dot(chord, chord);
    let rotate = |v: P3| {
        let square = sub(v, scale(hinge, dot(v, hinge)));
        let moved = sub(scale(cross(hinge, v), sin), scale(square, versine));
        add(v, moved)
    };

    // The hinge is at `distance` from the origin along `toward`, which lies in the face's
    // plane, square to the hinge; `hinge × toward` is minus the outward normal.
    let toward = cross(hinge, outward);
    let distance = dot(neutral.z, sub(neutral.origin, frame.origin)) / dot(neutral.z, toward);
    let shift = add(scale(toward, versine), scale(outward, sin));
    Some(Frame {
        origin: add(frame.origin, scale(shift, distance)),
        x: rotate(frame.x),
        y: rotate(frame.y),
        z: rotate(frame.z),
    })
}

/// A cylinder (`slope` 0) or cone (`slope` the tangent of its semi-angle), drafted.
fn drafted_round(frame: &Frame, radius: f64, slope: f64, reversed: bool, pull: P3, angle: f64, neutral: &Frame) -> Option<Surface> {
    let axis = frame.z;
    if !(norm(cross(axis, pull)) <= AXIS_LEAN && norm(cross(axis, neutral.z)) <= AXIS_LEAN) {
        return None;
    }
    let along = dot(neutral.z, sub(neutral.origin, frame.origin)) / dot(neutral.z, axis);
    let growth = along * slope;
    let signed = radius + growth;
    if signed.abs() <= 4.0 * f64::EPSILON * (radius + growth.abs()) {
        return None; // the neutral plane passes through the apex: no circle to keep
    }
    let frame = Frame { origin: add(frame.origin, scale(axis, along)), ..*frame };
    let radius = signed.abs();
    if angle.abs() <= PARALLEL {
        return Some(Surface::Cylinder { frame, radius });
    }

    // With E the direction away from the axis, S_u × S_v on a cone of semi-angle β is along
    // ±(cos β·E − sin β·Z), + in a right-handed frame. This holds at the kept circle for the
    // input too, on either nappe, so `reversed` keeps its meaning.
    let mut semi_angle = -angle;
    let left_handed = dot(cross(frame.x, frame.y), axis) < 0.0;
    for flips in [left_handed, reversed, dot(axis, pull) < 0.0] {
        if flips {
            semi_angle = -semi_angle;
        }
    }
    Some(Surface::Cone { frame, semi_angle, radius })
}
