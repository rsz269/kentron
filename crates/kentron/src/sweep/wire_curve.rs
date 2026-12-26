//! A wire viewed as one curve.

use crate::math::{Point, Vector};

use crate::topo::{Model, Ref};

use super::shapes;

/// The curve running along a wire's edges, in wire order and orientation, parametrized by
/// the concatenation of the edges' parameter ranges.
#[derive(Debug, Clone)]
pub struct WireCurve<'a> {
    model: &'a Model,
    wire: Ref,
}

impl<'a> WireCurve<'a> {
    pub fn new(model: &'a Model, wire: Ref) -> Self {
        Self { model, wire }
    }

    /// The wire's edges in order, each with its range and where it starts on the wire's
    /// parameter.
    fn pieces(&self) -> Vec<(Ref, f64, f64, f64)> {
        let mut out = Vec::new();
        let mut at = 0.0;
        for edge in shapes::wire_edges(self.model, &self.wire).unwrap_or_default() {
            let Ok(Some((_, first, last))) = shapes::curve_of(self.model, &edge) else { continue };
            out.push((edge, first, last, at));
            at += last - first;
        }
        out
    }

    pub fn first_parameter(&self) -> f64 {
        0.0
    }

    pub fn last_parameter(&self) -> f64 {
        self.pieces().last().map_or(0.0, |&(_, first, last, at)| at + (last - first))
    }

    pub fn point(&self, t: f64) -> Point {
        self.d1(t).0
    }

    /// Point and first derivative at `t`.
    pub fn d1(&self, t: f64) -> (Point, Vector) {
        use crate::geometry::ParametricCurve;
        let (edge, u) = self.edge_at(t);
        let (curve, _, _) = shapes::curve_of(self.model, &edge).ok().flatten().expect("an edge with a curve");
        let (p, d) = curve.d1(u);
        (p, if edge.reversed { -d } else { d })
    }

    /// The edge containing parameter `t`, and the corresponding parameter on that edge.
    pub fn edge_at(&self, t: f64) -> (Ref, f64) {
        let pieces = self.pieces();
        let piece = pieces
            .iter()
            .find(|&&(_, first, last, at)| t <= at + (last - first))
            .or(pieces.last())
            .copied()
            .expect("a wire with edges");
        let (edge, first, last, at) = piece;
        let s = t - at;
        let u = if edge.reversed { last - s } else { first + s };
        (edge, u)
    }
}
