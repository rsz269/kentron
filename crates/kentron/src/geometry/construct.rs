//! Constructing curves and surfaces from points, distances and other geometry.
//!
//! The constructors live on the constructed types; they report invalid input through
//! [`ConstructionError`] instead of panicking.

use std::fmt;

use crate::math::{Axis, Direction, Direction2, Frame, Frame2, Point, Point2, Vector};

use super::curve::Hyperbola;
use super::curve2::{Hyperbola2, Line2, TrimmedCurve2};
use super::surface::{Cone, Cylinder, Plane};

/// Why a construction failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ConstructionError {
    /// Points that must be distinct coincide.
    CoincidentPoints,
    /// Points that must span a plane are collinear.
    CollinearPoints,
    /// A radius, or the radius implied by the input, is negative.
    NegativeRadius,
    /// An angle is out of range (e.g. a cone half-angle of zero or ±π/2).
    AngleOutOfRange,
}

impl fmt::Display for ConstructionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::CoincidentPoints => "coincident points",
            Self::CollinearPoints => "collinear points",
            Self::NegativeRadius => "negative radius",
            Self::AngleOutOfRange => "angle out of range",
        })
    }
}

impl std::error::Error for ConstructionError {}

pub type Result<T> = std::result::Result<T, ConstructionError>;

fn check_radius(radius: f64) -> Result<()> {
    if radius < 0.0 { Err(ConstructionError::NegativeRadius) } else { Ok(()) }
}

impl Hyperbola {
    /// Like [`new`](Self::new), without panicking. The major radius may be smaller than
    /// the minor one.
    pub fn try_new(frame: Frame, major_radius: f64, minor_radius: f64) -> Result<Hyperbola> {
        check_radius(major_radius)?;
        check_radius(minor_radius)?;
        Ok(Self::new(frame, major_radius, minor_radius))
    }
}

impl Hyperbola2 {
    /// Like [`new`](Self::new), without panicking.
    pub fn try_new(frame: Frame2, major_radius: f64, minor_radius: f64) -> Result<Hyperbola2> {
        check_radius(major_radius)?;
        check_radius(minor_radius)?;
        Ok(Self::new(frame, major_radius, minor_radius))
    }
}

impl Line2 {
    /// The segment from `p1` to `p2`.
    pub fn segment(p1: Point2, p2: Point2) -> Result<TrimmedCurve2> {
        let length = p1.distance(p2);
        if !(length > crate::tolerance::RESOLUTION) {
            return Err(ConstructionError::CoincidentPoints);
        }
        let direction = Direction2::try_new(p2.x - p1.x, p2.y - p1.y).ok_or(ConstructionError::CoincidentPoints)?;
        Ok(TrimmedCurve2::new(super::curve2::Curve2::Line(Line2::new(p1, direction)), 0.0, length))
    }
}

impl Plane {
    /// The plane through three points, with its origin at `a` and its X axis towards `b`, its
    /// normal along `(b - a) × (c - a)`. Fails where the points coincide
    /// ([`ConstructionError::CoincidentPoints`]) or lie on a line
    /// ([`ConstructionError::CollinearPoints`]), within the linear tolerance.
    pub fn through_points(a: Point, b: Point, c: Point) -> Result<Plane> {
        let (ab, ac) = (b - a, c - a);
        let normal = ab.cross(ac);
        let longest = ab.length().max(ac.length()).max((c - b).length());
        // (The normal's length is twice the triangle's area: over the longest side, its
        // height.)
        if longest <= crate::tolerance::LINEAR {
            return Err(ConstructionError::CoincidentPoints);
        }
        if normal.length() / longest <= crate::tolerance::LINEAR {
            return Err(ConstructionError::CollinearPoints);
        }
        Ok(Plane::from_frame(Frame::new(a, Direction::from_vector(normal), Direction::from_vector(ab))))
    }

    /// The plane through `axis.origin` normal to the axis.
    pub fn from_axis(axis: Axis) -> Plane {
        Plane::new(axis.origin, axis.direction)
    }

    /// The parallel plane at signed `distance` along the normal.
    pub fn offset(&self, distance: f64) -> Plane {
        let f = self.frame();
        Plane::from_frame(Frame::new(f.origin() + Vector::from(f.z()) * distance, f.z(), f.x()))
    }
}

impl Cylinder {
    /// Like [`new`](Self::new), without panicking.
    pub fn try_new(frame: Frame, radius: f64) -> Result<Cylinder> {
        check_radius(radius)?;
        Ok(Self::new(frame, radius))
    }

}

impl Cone {
    /// Like [`new`](Self::new), without panicking.
    pub fn try_new(frame: Frame, semi_angle: f64, radius: f64) -> Result<Cone> {
        let max = std::f64::consts::FRAC_PI_2 - crate::tolerance::RESOLUTION;
        if semi_angle.abs() <= crate::tolerance::RESOLUTION || semi_angle.abs() >= max {
            return Err(ConstructionError::AngleOutOfRange);
        }
        check_radius(radius)?;
        Ok(Self::new(frame, semi_angle, radius))
    }

    /// The parallel cone at distance `distance` (measured perpendicular to the generating
    /// lines; positive outwards).
    pub fn offset(&self, distance: f64) -> Result<Cone> {
        let radius = self.radius() + distance / self.semi_angle().cos();
        check_radius(radius)?;
        Ok(Cone::new(*self.frame(), self.semi_angle(), radius))
    }

}
