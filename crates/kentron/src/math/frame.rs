use super::{Axis, Axis2, Direction, Direction2, Point, Point2, Transform2, Transformable2, Vector};

/// A local coordinate system: an origin and three orthonormal axes. Usually right-handed
/// (`z = x × y`); flipping one axis makes it left-handed, which for a surface positioned by
/// the frame reverses its normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Frame {
    origin: Point,
    x: Direction,
    y: Direction,
    z: Direction,
}

impl Default for Frame {
    fn default() -> Self {
        Self::WORLD
    }
}

impl Frame {
    /// The global coordinate system.
    pub const WORLD: Frame =
        Frame { origin: Point::ORIGIN, x: Direction::X, y: Direction::Y, z: Direction::Z };

    /// Right-handed frame with main axis `z` and X axis from `x_hint` (projected to be
    /// perpendicular to `z`). Panics if `x_hint` is parallel to `z`.
    pub fn new(origin: Point, z: Direction, x_hint: Direction) -> Self {
        let zv = Vector::from(z);
        let hint = Vector::from(x_hint);
        let x = Direction::try_from_vector(hint - zv * hint.dot(zv))
            .expect("frame X hint parallel to its Z axis");
        let y = Direction::from_vector(zv.cross(Vector::from(x)));
        Self { origin, x, y, z }
    }

    /// A frame from axes known to be orthonormal (e.g. transformed ones).
    pub(crate) fn from_axes_unchecked(origin: Point, x: Direction, y: Direction, z: Direction) -> Self {
        Self { origin, x, y, z }
    }

    /// The frame with main axis `z` at `origin` and the default X axis
    /// [`default_x_axis`]`(z)`. Circles, conics and elementary surfaces built from an axis
    /// alone take their angular origin from it.
    pub fn from_z(origin: Point, z: Direction) -> Self {
        Frame::new(origin, z, default_x_axis(z))
    }

    pub fn origin(&self) -> Point {
        self.origin
    }

    pub fn x(&self) -> Direction {
        self.x
    }

    pub fn y(&self) -> Direction {
        self.y
    }

    /// The main direction (normal of the frame's XY plane).
    pub fn z(&self) -> Direction {
        self.z
    }

    /// The main axis: origin and Z direction.
    pub fn z_axis(&self) -> Axis {
        Axis::new(self.origin, self.z)
    }

    pub fn is_right_handed(&self) -> bool {
        self.x.cross(self.y).dot(Vector::from(self.z)) > 0.0
    }

    pub fn flip_x(&mut self) {
        self.x = -self.x;
    }

    pub fn flip_y(&mut self) {
        self.y = -self.y;
    }

    pub fn flip_z(&mut self) {
        self.z = -self.z;
    }

}

/// A 2D coordinate system: an origin and two orthonormal axes, counter-clockwise
/// (`y` is `x` turned by +90°) or clockwise. Conics in 2D are placed by one; a clockwise
/// frame reverses their direction of travel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Frame2 {
    origin: Point2,
    x: Direction2,
    y: Direction2,
}

impl Default for Frame2 {
    fn default() -> Self {
        Self::WORLD
    }
}

impl Frame2 {
    /// The global 2D coordinate system.
    pub const WORLD: Frame2 = Frame2 { origin: Point2::ORIGIN, x: Direction2::X, y: Direction2::Y };

    /// The frame at `origin` with X axis `x`, counter-clockwise if `ccw`.
    pub fn new(origin: Point2, x: Direction2, ccw: bool) -> Self {
        let turned = Direction2::new(-x.y(), x.x());
        Self { origin, x, y: if ccw { turned } else { -turned } }
    }

    /// The frame with X axis `x_axis`, counter-clockwise if `ccw`.
    pub fn from_axis(x_axis: Axis2, ccw: bool) -> Self {
        Self::new(x_axis.origin, x_axis.direction, ccw)
    }

    /// The frame with the given axes; `None` unless they are perpendicular.
    pub fn from_axes(origin: Point2, x: Direction2, y: Direction2) -> Option<Self> {
        x.is_perpendicular(y, crate::tolerance::ANGULAR).then_some(Self { origin, x, y })
    }

    pub fn origin(&self) -> Point2 {
        self.origin
    }

    pub fn x(&self) -> Direction2 {
        self.x
    }

    pub fn y(&self) -> Direction2 {
        self.y
    }

    pub fn x_axis(&self) -> Axis2 {
        Axis2::new(self.origin, self.x)
    }

    pub fn y_axis(&self) -> Axis2 {
        Axis2::new(self.origin, self.y)
    }

    /// True if `y` is `x` turned counter-clockwise.
    pub fn is_ccw(&self) -> bool {
        self.x.cross(self.y) > 0.0
    }
}

impl Transformable2 for Frame2 {
    /// The frame's origin and axes moved by `t` (a reflection makes a counter-clockwise
    /// frame clockwise).
    fn transformed(&self, t: &Transform2) -> Self {
        Frame2 { origin: self.origin.transformed(t), x: self.x.transformed(t), y: self.y.transformed(t) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn xyz(d: Direction) -> (f64, f64, f64) {
        // (Signed zeros compare equal.)
        (d.x(), d.y(), d.z())
    }

    #[test]
    fn default_frames_are_orthonormal_and_right_handed() {
        // A deterministic spread of directions over the sphere.
        for i in 0..500 {
            let t = i as f64 * 0.618_033_988_749_895;
            let z = 1.0 - 2.0 * ((i as f64 + 0.5) / 500.0);
            let r = (1.0 - z * z).sqrt();
            let d = Direction::new(r * (t * std::f64::consts::TAU).cos(), r * (t * std::f64::consts::TAU).sin(), z);
            let f = Frame::from_z(Point::new(1.0, 2.0, 3.0), d);
            assert!(f.x().dot(d).abs() < 1e-15);
            assert!(f.y().dot(d).abs() < 1e-15);
            assert!(f.x().dot(f.y()).abs() < 1e-15);
            assert!(f.is_right_handed());
            assert_eq!(f.z(), d);
        }
    }

    fn assert_orthonormal(f: &Frame) {
        for (a, b) in [(f.x(), f.y()), (f.y(), f.z()), (f.z(), f.x())] {
            assert!(a.dot(b).abs() < 1e-12, "{f:?}");
        }
    }

    fn frames() -> [Frame; 2] {
        let right = Frame::new(Point::new(1.0, 2.0, 3.0), Direction::new(1.0, 2.0, 2.0), Direction::new(0.0, 1.0, -1.0));
        let mut left = right;
        left.flip_y();
        [right, left]
    }

}

/// The X axis a frame gets when only its Z axis is given, the one CadQuery users' models
/// expect ([`crate::pieces::set36::default_x`]). World +Z gives world +X.
pub fn default_x_axis(z: Direction) -> Direction {
    let [x, y, w] = crate::pieces::set36::default_x([z.x(), z.y(), z.z()]);
    // `+ 0.0` folds −0.0 into 0.0 so results compare cleanly with world axes.
    Direction::new(x + 0.0, y + 0.0, w + 0.0)
}
