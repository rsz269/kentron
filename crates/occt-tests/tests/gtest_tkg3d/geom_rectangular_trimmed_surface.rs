//! Geom_RectangularTrimmedSurface_Test.cxx (`TrimmedSurface`).
//!
//! A trim in one direction is a `TrimmedSurface` with the basis' bounds in the other
//! (OCCT's test of uninitialized flags in raw storage has no counterpart; the bounds and
//! the evaluation are checked). OCCT's `SetTrim` on a copy becomes a new trim of the basis.

use kentron::geometry::surface::{Cylinder, OffsetSurface, Surface, TrimmedSurface};
use kentron::geometry::ParametricSurface;
use kentron::math::Frame;
use occt_tests::assert_double_eq;

fn cylinder() -> Surface {
    Surface::Cylinder(Cylinder::new(Frame::WORLD, 5.0))
}

/// The trim of `basis` to `[a, b]` in u (or v), with the basis' bounds in the other direction.
fn single_trim(basis: &Surface, a: f64, b: f64, in_u: bool) -> TrimmedSurface {
    let (u1, u2, v1, v2) = basis.bounds();
    if in_u {
        TrimmedSurface::new(basis.clone(), a, b, v1, v2)
    } else {
        TrimmedSurface::new(basis.clone(), u1, u2, a, b)
    }
}

#[test]
fn single_direction_trim_initializes_state() {
    for offset in [false, true] {
        let basis = if offset { Surface::Offset(OffsetSurface::new(cylinder(), 1.0)) } else { cylinder() };
        for in_u in [false, true] {
            let trim = Surface::Trimmed(single_trim(&basis, 0.5, 1.5, in_u));
            let (u1, u2, v1, v2) = trim.bounds();
            let (bu1, bu2, bv1, bv2) = basis.bounds();
            assert_double_eq!(u1, if in_u { 0.5 } else { bu1 });
            assert_double_eq!(u2, if in_u { 1.5 } else { bu2 });
            assert_double_eq!(v1, if in_u { bv1 } else { 0.5 });
            assert_double_eq!(v2, if in_u { bv2 } else { 1.5 });
            assert!(trim.point(1.0, 1.0).distance(basis.point(1.0, 1.0)) <= 1e-12, "offset {offset} u {in_u}");
        }
    }
}

#[test]
fn complementary_trim_and_copy_preserve_bounds() {
    for in_u in [false, true] {
        let first = single_trim(&cylinder(), 0.5, 1.5, in_u);
        // The copy trimmed again in the other direction, and a trim of the trim.
        let (u1, u2, v1, v2) = first.trim();
        let copy = if in_u { TrimmedSurface::new(cylinder(), u1, u2, 2.0, 3.0) } else { TrimmedSurface::new(cylinder(), 2.0, 3.0, v1, v2) };
        let nested = single_trim(&Surface::Trimmed(first), 2.0, 3.0, !in_u);
        for trim in [Surface::Trimmed(copy), Surface::Trimmed(nested)] {
            let (u1, u2, v1, v2) = trim.bounds();
            assert_double_eq!(u1, if in_u { 0.5 } else { 2.0 });
            assert_double_eq!(u2, if in_u { 1.5 } else { 3.0 });
            assert_double_eq!(v1, if in_u { 2.0 } else { 0.5 });
            assert_double_eq!(v2, if in_u { 3.0 } else { 1.5 });
        }
    }
}
