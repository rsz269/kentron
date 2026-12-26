//! The edges of a wire as it runs them, for the guided pipe frames.
//!
//! [`EdgeWire`] is a light, owned copy of a wire: its edges in connection order, each with
//! its curve, range, the direction the wire runs it and its end vertices. Guide preparation
//! turns, opens and cuts such copies without touching the [`Model`].

use crate::error::{Error, Result};
use crate::geometry::ranged::{RangedCurve, CurveOnRange};
use crate::math::{Point, Transform, Vector};

use crate::topo::{AnyId, Kind, Model, Ref};

use super::shapes;

/// Identities for wire vertices: model vertices (node and placement) and vertices made by
/// cutting edges.
#[derive(Clone, Debug, Default)]
pub(crate) struct ShapeKeys {
    known: Vec<(AnyId, Transform)>,
    fresh: usize,
}

impl ShapeKeys {
    pub(crate) fn new() -> ShapeKeys {
        ShapeKeys::default()
    }

    /// The identity of a model vertex.
    pub(crate) fn of(&mut self, shape: Ref) -> usize {
        let at = shape.transform();
        if let Some(i) = self.known.iter().position(|&(n, t)| n == shape.id && t == at) {
            return 2 * i;
        }
        self.known.push((shape.id, at));
        2 * (self.known.len() - 1)
    }

}

/// An end of a wire edge.
#[derive(Clone, Copy, Debug)]
pub(crate) struct WireVertex {
    pub key: usize,
    pub point: Point,
    pub tolerance: f64,
}

/// An edge of a wire as the wire runs it.
#[derive(Clone, Debug)]
pub(crate) struct WireEdge {
    /// The edge's curve over its range; `None` for a degenerate edge.
    pub curve: Option<CurveOnRange>,
    pub first: f64,
    pub last: f64,
    /// The wire runs the edge from `last` to `first`.
    pub reversed: bool,
    /// The vertices the wire enters and leaves the edge at.
    pub start: Option<WireVertex>,
    pub end: Option<WireVertex>,
    pub degenerate: bool,
}

impl WireEdge {
    /// The edge run the other way.
    pub(crate) fn reversed(&self) -> WireEdge {
        WireEdge { reversed: !self.reversed, start: self.end, end: self.start, ..self.clone() }
    }

    /// The parameter the wire enters the edge at, and the one it leaves it at.
    pub(crate) fn run(&self) -> (f64, f64) {
        if self.reversed { (self.last, self.first) } else { (self.first, self.last) }
    }

    /// The point at the curve parameter `t`.
    pub(crate) fn point(&self, t: f64) -> Option<Point> {
        self.curve.as_ref().map(|c| c.value(t))
    }

    /// The derivative along the run at the curve parameter `t`.
    pub(crate) fn run_derivative(&self, t: f64) -> Option<Vector> {
        let (_, d) = self.curve.as_ref()?.d1(t);
        Some(if self.reversed { -d } else { d })
    }

}

/// A wire's edges in connection order, each as the wire runs it.
#[derive(Clone, Debug)]
pub(crate) struct EdgeWire {
    pub edges: Vec<WireEdge>,
    pub closed: bool,
}

impl EdgeWire {
    /// The wire (or lone edge) `wire` of `model`, its curves placed.
    pub(crate) fn from_model(model: &Model, wire: Ref, keys: &mut ShapeKeys) -> Result<EdgeWire> {
        let (edges, closed) = match wire.kind() {
            Kind::Edge | Kind::Wire => (shapes::wire_edges(model, &wire)?, shapes::wire_closed(model, &wire)?),
            kind => return Err(Error::InvalidInput(format!("a guide or spine that is a {kind:?}"))),
        };
        let mut out = Vec::with_capacity(edges.len());
        for edge in edges {
            let degenerate = shapes::is_degenerate(model, &edge)?;
            let (curve, first, last) = match shapes::curve_of(model, &edge)? {
                Some((c, f, l)) => (Some(CurveOnRange::new(&c, f, l)), f, l),
                None if degenerate => (None, 0.0, 0.0),
                None => return Err(Error::InvalidInput("an edge without a curve".into())),
            };
            let (a, b) = shapes::ends_of(model, &edge)?;
            let mut vertex = |v: Ref| -> Result<WireVertex> {
                Ok(WireVertex { key: keys.of(v), point: shapes::point_of(model, &v)?, tolerance: shapes::tolerance_of(model, &v)? })
            };
            let (start, end) = (vertex(a)?, vertex(b)?);
            let reversed = edge.reversed;
            out.push(WireEdge { curve, first, last, reversed, start: Some(start), end: Some(end), degenerate });
        }
        if out.is_empty() {
            return Err(Error::InvalidInput("a wire without edges".into()));
        }
        Ok(EdgeWire { edges: out, closed })
    }

    /// The wire run the other way.
    pub(crate) fn reversed(&self) -> EdgeWire {
        EdgeWire { edges: self.edges.iter().rev().map(WireEdge::reversed).collect(), closed: self.closed }
    }
}
