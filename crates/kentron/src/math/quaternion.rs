use super::{Matrix3, Vector};

/// A rotation quaternion `w + xi + yj + zk`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quaternion {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub w: f64,
}

impl Default for Quaternion {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl Quaternion {
    pub const IDENTITY: Quaternion = Quaternion::new(0.0, 0.0, 0.0, 1.0);

    pub const fn new(x: f64, y: f64, z: f64, w: f64) -> Self {
        Self { x, y, z, w }
    }

    fn pieces(&self) -> crate::pieces::set14::Quaternion {
        crate::pieces::set14::Quaternion { x: self.x, y: self.y, z: self.z, w: self.w }
    }

    /// Rotation by `angle` (radians) about `axis`.
    pub fn from_axis_angle(axis: Vector, angle: f64) -> Self {
        let n = axis.length();
        let a = if n > 0.0 { axis * (1.0 / n) } else { Vector::new(0.0, 0.0, 1.0) };
        let (sin, cos) = (0.5 * angle).sin_cos();
        Self::new(a.x * sin, a.y * sin, a.z * sin, cos)
    }

    pub fn to_matrix(&self) -> Matrix3 {
        Matrix3::from_rows(self.pieces().to_matrix())
    }

    /// Rotates `v`.
    pub fn rotate(&self, v: Vector) -> Vector {
        let [x, y, z] = self.pieces().rotate([v.x, v.y, v.z]);
        Vector::new(x, y, z)
    }
}

impl Quaternion {
    /// The rotation of a rotation matrix.
    pub(crate) fn from_matrix(m: &Matrix3) -> Self {
        let q = crate::pieces::set14::Quaternion::from_matrix(std::array::from_fn(|i| std::array::from_fn(|j| m[(i, j)])));
        Quaternion::new(q.x, q.y, q.z, q.w)
    }
}
