use crate::pieces::set40::{cross, P3};

/// The direction of ∂S/∂t × ∂S/∂θ at θ = 0 on an IGES surface of revolution (entity 120), of any length. Zero where
/// the curve meets the axis, since ∂S/∂θ vanishes there.
pub fn revolved_normal(axis: P3, from_axis: P3, along: P3) -> P3 {
    // A point turning right-handed about the axis moves along axis × (point - axis point).
    cross(along, cross(axis, from_axis))
}

#[cfg(test)]
mod tests {
    use super::revolved_normal;
    use crate::pieces::set40::{cross, dot, P3};

    #[test]
    fn cylinder() {
        // A line going up at x = 2: ∂t = z, ∂θ = 2y, and z × y = -x.
        assert_eq!(revolved_normal([0.0, 0.0, 1.0], [2.0, 0.0, 7.0], [0.0, 0.0, 1.0]), [-2.0, 0.0, 0.0]);
    }

    #[test]
    fn agrees_with_differences_of_the_surface() {
        let axis: P3 = [2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0];
        let curve = |t: f64| -> P3 { [3.0 + t, t * t - 1.0, 0.5 * t + 2.0] };
        // Turning by an angle: the part along the axis stays, the rest turns in its plane.
        let surface = |t: f64, angle: f64| -> P3 {
            let p = curve(t);
            let up = dot(axis, p);
            let side = cross(axis, p);
            [0, 1, 2].map(|i| axis[i] * up + (p[i] - axis[i] * up) * angle.cos() + side[i] * angle.sin())
        };
        let step = 1e-5;
        let slope = |a: P3, b: P3| -> P3 { [0, 1, 2].map(|i| (b[i] - a[i]) / (2.0 * step)) };
        for t in [-1.0, 0.0, 0.4, 2.0] {
            let expected = cross(slope(surface(t - step, 0.0), surface(t + step, 0.0)), slope(surface(t, -step), surface(t, step)));
            let normal = revolved_normal(axis, curve(t), [1.0, 2.0 * t, 0.5]);
            for i in 0..3 {
                assert!((normal[i] - expected[i]).abs() < 1e-7);
            }
        }
    }
}
