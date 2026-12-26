//! The kernel's geometry types as the topology model uses them, plus the few helpers the
//! model needs from them.

pub use crate::geometry::curve::Curve;
pub use crate::geometry::curve2::Curve2;
pub use crate::geometry::surface::Surface;
pub use crate::math::{BoundingBox, Point, Point2, Transform, Transformable, Vector};
pub use crate::mesh::{Polyline, TriangleMesh};

/// Composition and application of transforms in the order the model reads them.
pub trait Motion {
    /// `self` first, then `other`.
    fn then(&self, other: &Transform) -> Transform;
    /// The point moved by `self`.
    fn apply(&self, p: Point) -> Point;
}

impl Motion for Transform {
    fn then(&self, other: &Transform) -> Transform {
        *other * *self
    }
    fn apply(&self, p: Point) -> Point {
        p.transformed(self)
    }
}

/// A translation by `(x, y, z)`.
pub fn shift(x: f64, y: f64, z: f64) -> Transform {
    Transform::translation(Vector::new(x, y, z))
}

#[cfg(test)]
pub mod testing {
    //! Distinct plain geometry for the model's own tests; `tag` tells them apart.
    use super::*;
    use crate::geometry::curve::Line;
    use crate::geometry::curve2::Line2;
    use crate::geometry::surface::Plane;
    use crate::math::{Direction, Direction2, Vector2};

    pub fn curve(tag: u32) -> Curve {
        Curve::Line(Line::new(Point::new(tag as f64, 0.0, 0.0), Direction::Z))
    }
    pub fn curve2(tag: u32) -> Curve2 {
        Curve2::Line(Line2::new(Point2::new(tag as f64, 0.0), Direction2::X))
    }
    pub fn surface(tag: u32) -> Surface {
        Surface::Plane(Plane::XY.transformed(&shift(0.0, 0.0, tag as f64)))
    }
    #[allow(dead_code)]
    fn _unused(_: Vector2) {}
}
