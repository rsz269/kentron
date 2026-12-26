//! The pipe frame with a fixed binormal.

use crate::error::{Error, Result};
use crate::geometry::ranged::{RangedCurve, CurveOnRange};
use crate::geometry::curve::Curve;
use crate::geometry::Continuity;
use crate::math::Vector;
use crate::pieces::set37;

use super::frenet::{travelled, unit, vector, xyz, Jet};

/// The frame whose binormal is a fixed direction: its tangent the way the spine advances
/// seen along the direction ([`set37::level_tangent`]).
#[derive(Clone, Debug)]
pub(super) struct ConstantBinormalLaw {
    view: CurveOnRange,
    /// The stretches the spine is smooth on.
    breaks: Vec<f64>,
    binormal: Vector,
}

impl ConstantBinormalLaw {
    /// The law along `curve` travelled from `first` to `last`, keeping `binormal` (made unit).
    pub(super) fn new(curve: &Curve, first: f64, last: f64, binormal: Vector) -> ConstantBinormalLaw {
        let (view, _, _) = travelled(curve, first, last);
        ConstantBinormalLaw { breaks: view.intervals(Continuity::C1), view, binormal: unit(binormal) }
    }

    /// (tangent, normal) at fraction `fraction` of the way; an error where the spine runs
    /// along the binormal.
    pub(super) fn at_fraction(&self, fraction: f64) -> Result<(Vector, Vector)> {
        let (a, b) = (self.view.first_parameter(), self.view.last_parameter());
        let u = if fraction == 1.0 { b } else { a + (b - a) * fraction };
        let i = self.breaks.partition_point(|&x| x <= u).clamp(1, self.breaks.len() - 1) - 1;
        let view = self.view.trim(self.breaks[i], self.breaks[i + 1]);
        let t = set37::level_tangent(&Jet::new(&view, u), xyz(self.binormal), u)
            .map(vector)
            .ok_or_else(|| Error::Failed("a pipe's spine running along its fixed binormal".into()))?;
        Ok((t, self.binormal.cross(t)))
    }
}

#[cfg(test)]
#[path = "trihedra_tests.rs"]
mod tests;
