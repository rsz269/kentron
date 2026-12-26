//! Extending and reshaping bounded curves and surfaces.


use super::convert;
use super::curve::{BSplineCurve, Curve};
use super::knots::Spline;
use super::surface::{BSplineSurface, Surface};
use super::{ParametricCurve, ParametricSurface};

/// A boundary of a surface's parameter rectangle.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SurfaceSide {
    UMin,
    UMax,
    VMin,
    VMax,
}

/// Extends a bounded surface across `side` by about `length` (measured along the
/// surface), joining with continuity C`continuity` (0 to 3). The original surface is
/// reproduced exactly over its old domain. `None` if the surface is unbounded.
pub fn surface_by_length(
    surface: &Surface,
    length: f64,
    continuity: u32,
    side: SurfaceSide,
) -> Option<BSplineSurface> {
    let mut margins = [[false; 2]; 2];
    let axis = usize::from(matches!(side, SurfaceSide::VMin | SurfaceSide::VMax));
    let end = usize::from(matches!(side, SurfaceSide::UMax | SurfaceSide::VMax));
    margins[axis][end] = true;
    surface_with_margins(surface, length, continuity, margins)
}

/// Extend a bounded patch in one spline conversion. Each pair selects the low and high
/// ends of an axis, first U then V.
pub fn surface_with_margins(
    surface: &Surface,
    length: f64,
    continuity: u32,
    margins: [[bool; 2]; 2],
) -> Option<BSplineSurface> {
    let (u0, u1, v0, v1) = surface.bounds();
    if ![u0, u1, v0, v1].iter().all(|x| x.is_finite() && x.abs() < 1e50) {
        return None;
    }
    let mut bspline = convert::surface_to_bspline(surface)?;
    bspline.set_u_not_periodic();
    bspline.set_v_not_periodic();
    let k = continuity.min(3) as usize;
    let grow = |patch: &mut BSplineSurface, [low, high]: [bool; 2]| {
        patch.edit_u(|rows| {
            let (lo, hi) = rows.domain();
            rows.segment(lo, hi);
            if high {
                extend_rows(rows, length, k);
            }
            if low {
                let anchor = rows.domain().1;
                *rows = rows.reversed();
                extend_rows(rows, length, k);
                *rows = rows.reversed();
                // Reversal reanchors the longer interval. Restore the original parameters.
                let shift = rows.domain().1 - anchor;
                for knot in &mut rows.flat {
                    *knot -= shift;
                }
            }
        });
    };
    let [u, v] = margins;
    if u.contains(&true) {
        grow(&mut bspline, u);
    }
    if v.contains(&true) {
        bspline.along_v(|patch| grow(patch, v));
    }
    Some(bspline)
}

/// Carries a spline whose rows are homogeneous points about `length` on past its end, C`k`
/// there ([`crate::pieces::set44::extended`]).
fn extend_rows(spline: &mut Spline, length: f64, k: usize) {
    use crate::pieces::set44::{extended, Rows};
    let rows = Rows { degree: spline.degree, knots: std::mem::take(&mut spline.flat), poles: std::mem::take(&mut spline.poles) };
    let out = extended(&rows, length, k);
    *spline = Spline { degree: out.degree, flat: out.knots, poles: out.poles };
}

/// A bounded curve as a B-spline clamped at its ends.
fn clamped_bspline(curve: &Curve) -> Option<BSplineCurve> {
    let (a, b) = (curve.first_parameter(), curve.last_parameter());
    if !(a.is_finite() && b.is_finite() && a.abs() < 1e50 && b.abs() < 1e50) {
        return None;
    }
    let mut bspline = convert::curve_to_bspline(curve)?;
    bspline.set_not_periodic();
    Some(bspline.clamped())
}
