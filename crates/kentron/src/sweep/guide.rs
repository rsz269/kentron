//! Frames steered by a guide wire: along each spine piece, the tangent is the spine's and
//! the normal points from the spine point towards a matched point of the guide (curvilinear
//! matching: the guide point at the same reduced arc length; plane matching: where the plane
//! square to the spine meets the guide). The laws and the guide's orientation are the
//! clean-room pieces' (`pieces::set23`); this module adapts the kernel's curves to them.

use crate::error::{Error, Result};
use crate::geometry::ranged::{RangedCurve, CurveOnRange};
use crate::geometry::extrema::nearby;
use crate::geometry::Continuity;
use crate::math::{Point, Vector};
use crate::pieces::{set23, set37, set44};
use crate::sweep::edge_wire::{EdgeWire, ShapeKeys, WireEdge};
use crate::topo::{Model, Ref};

use super::frenet::travelled;
use super::pipe::SpinePiece;

fn xyz(v: Vector) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn vector(a: [f64; 3]) -> Vector {
    Vector::new(a[0], a[1], a[2])
}

/// The parameters strictly inside `curve`'s range where it is only C0.
fn corners(curve: &dyn RangedCurve) -> Vec<f64> {
    let breaks = curve.intervals(Continuity::C1);
    if breaks.len() <= 2 { Vec::new() } else { breaks[1..breaks.len() - 1].to_vec() }
}

/// A kernel curve as the guide law sees it.
struct Traced<C> {
    curve: C,
    corners: Vec<f64>,
    closed: bool,
}

impl<C: RangedCurve> set23::Path for Traced<C> {
    fn range(&self) -> (f64, f64) {
        (self.curve.first_parameter(), self.curve.last_parameter())
    }

    fn d2(&self, t: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
        let (p, d1, d2) = self.curve.d2(t);
        (xyz(p - Point::ORIGIN), xyz(d1), xyz(d2))
    }

    fn corners(&self) -> Vec<f64> {
        self.corners.clone()
    }

    fn closed(&self) -> bool {
        self.closed
    }
}

/// The frames of every spine piece towards a guide.
pub(super) struct GuideFraming {
    law: set23::GuideLaw,
    pieces: Vec<Traced<CurveOnRange>>,
    guide: set37::GuideChain<EdgeCurve>,
}

/// An edge's curve over its range, as the path end to end sees it.
struct EdgeCurve(CurveOnRange);

impl EdgeCurve {
    fn jet(view: &CurveOnRange, t: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
        let (p, d1, d2) = view.d2(t);
        (xyz(p - Point::ORIGIN), xyz(d1), xyz(d2))
    }
}

impl set37::PieceCurve for EdgeCurve {
    fn d2(&self, t: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
        Self::jet(&self.0, t)
    }

    fn d2_beside(&self, t: f64, above: bool) -> ([f64; 3], [f64; 3], [f64; 3]) {
        let (first, last) = (self.0.first_parameter(), self.0.last_parameter());
        match above {
            true if t < last => Self::jet(&self.0.trim(t, last), t),
            false if t > first => Self::jet(&self.0.trim(first, t), t),
            _ => Self::jet(&self.0, t),
        }
    }

    fn breaks(&self) -> Vec<f64> {
        corners(&self.0)
    }
}

/// The edges of `wire` as one path, closed as `closed` says.
fn as_one_path(wire: EdgeWire, closed: bool) -> Result<set37::GuideChain<EdgeCurve>> {
    let pieces = wire
        .edges
        .into_iter()
        .filter(|e| !e.degenerate)
        .filter_map(|e| {
            let (from, to) = e.run();
            e.curve.map(|c| set37::RunPiece { curve: EdgeCurve(c.trim(e.first, e.last)), from, to })
        })
        .collect();
    set37::guide_chain(pieces, closed).ok_or_else(|| Error::InvalidInput("the wire has no edge with a curve to follow, or one of no extent".into()))
}

/// A wire's edge as the clean-room wire pieces see it.
struct Piece<'a>(&'a CurveOnRange);

impl set44::Piece for Piece<'_> {
    fn point(&self, t: f64) -> [f64; 3] {
        xyz(self.0.value(t) - Point::ORIGIN)
    }

    fn derivative(&self, t: f64) -> [f64; 3] {
        xyz(self.0.d1(t).1)
    }

    fn nearest(&self, p: [f64; 3]) -> Vec<(f64, f64)> {
        let (first, last) = (self.0.first_parameter(), self.0.last_parameter());
        let found = nearby(self.0.curve(), first, last, Point::new(p[0], p[1], p[2]), 1e-10, false).unwrap_or_default();
        found.iter().filter(|e| e.parameter > first && e.parameter < last).map(|e| (e.parameter, e.distance)).collect()
    }
}

/// The closed wire `wire` opened at its point nearest `p`, run the way of `dir` there.
fn opened(wire: &EdgeWire, p: [f64; 3], dir: [f64; 3]) -> Result<EdgeWire> {
    let edges: Vec<&WireEdge> = wire.edges.iter().filter(|e| !e.degenerate && e.curve.is_some()).collect();
    let views: Vec<&CurveOnRange> = edges.iter().map(|e| e.curve.as_ref().expect("a curve")).collect();
    let pieces: Vec<Piece> = views.iter().map(|v| Piece(v)).collect();
    let refs: Vec<&dyn set44::Piece> = pieces.iter().map(|p| p as &dyn set44::Piece).collect();
    let runs: Vec<set44::Run> = edges.iter().map(|e| set44::Run { first: e.first, last: e.last, reversed: e.reversed }).collect();
    // (Imported wires' edges end a little apart, within their vertices.)
    let ends: Vec<(Point, Point)> = edges.iter().zip(&views).map(|(e, v)| (v.value(e.run().0), v.value(e.run().1))).collect();
    let gap = (0..ends.len()).map(|i| ends[i].1.distance(ends[(i + 1) % ends.len()].0)).fold(0.0, f64::max);
    let stretches = set44::open_guide(&refs, &runs, p, dir, crate::tolerance::LINEAR.max(1.01 * gap)).map_err(|e| Error::Failed(format!("a closed guide could not be opened: {e:?}")))?;
    let out = stretches
        .into_iter()
        .map(|s| WireEdge { curve: Some(views[s.piece].clone()), first: s.lo, last: s.hi, reversed: s.reversed, start: None, end: None, degenerate: false })
        .collect();
    Ok(EdgeWire { edges: out, closed: true })
}

/// The guide `guide` as one path run with the spine.
fn prepared_guide(model: &Model, spine: &EdgeWire, guide: Ref) -> Result<set37::GuideChain<EdgeCurve>> {
    let wire = EdgeWire::from_model(model, Ref { reversed: false, ..guide }, &mut ShapeKeys::new())?;
    let closed = wire.closed;
    let point = |e: &WireEdge, t: f64| e.point(t).ok_or_else(|| Error::Failed("a wire edge without a curve".into()));
    let along = spine.edges.iter().find(|e| !e.degenerate && e.curve.is_some()).ok_or_else(|| Error::InvalidInput("a spine without a curve to follow".into()))?;
    let start = point(along, along.run().0)?;
    let tangent = along.run_derivative(along.run().0).ok_or_else(|| Error::Failed("a wire edge without a curve".into()))?;
    let (Some(c), Some(d)) = (wire.edges.first(), wire.edges.last()) else { return Err(Error::Failed("a guide without edges".into())) };
    let (ga, gb) = (point(c, c.run().0)?, point(d, d.run().1)?);
    let o = |q: Point| xyz(q - Point::ORIGIN);
    let prepared = match set23::opening(spine.closed, o(start), xyz(tangent), closed, o(ga), o(gb)) {
        set23::Opening::Keep => wire,
        set23::Opening::Reverse => wire.reversed(),
        set23::Opening::OpenAt { at, direction } => opened(&wire, at, direction)?,
    };
    as_one_path(prepared, closed)
}

impl GuideFraming {
    /// The laws along the spine `spine` (its edges `pieces`, in connection order) towards
    /// `guide`, by curvilinear abscissa or by planes.
    pub(super) fn new(model: &Model, spine: Ref, pieces: &[SpinePiece], guide: Ref, curvilinear: bool) -> Result<GuideFraming> {
        let spine_wire = EdgeWire::from_model(model, Ref { reversed: false, ..spine }, &mut ShapeKeys::new())?;
        let guide = prepared_guide(model, &spine_wire, guide)?;
        let pieces: Vec<Traced<CurveOnRange>> = pieces
            .iter()
            .map(|p| {
                let (view, a, b) = travelled(&p.curve, p.first, p.last);
                let closed = view.value(a).distance(view.value(b)) <= crate::tolerance::LINEAR;
                Traced { corners: corners(&view), closed, curve: view }
            })
            .collect();
        let refs: Vec<&dyn set23::Path> = pieces.iter().map(|p| p as &dyn set23::Path).collect();
        let matching = if curvilinear { set23::Matching::Curvilinear } else { set23::Matching::Plane };
        let law = set23::GuideLaw::new(&refs, &guide, matching);
        Ok(GuideFraming { law, pieces, guide })
    }

    /// `Err` where a plane square to the spine misses the guide (plane matching).
    pub(super) fn status(&self) -> Result<()> {
        if self.law.missed() { Err(Error::Failed("a plane square to the spine misses the guide".into())) } else { Ok(()) }
    }

    /// (tangent, normal) at fraction `s` of spine piece `k`.
    pub(super) fn at_fraction(&self, k: usize, s: f64) -> Result<(Vector, Vector)> {
        let refs: Vec<&dyn set23::Path> = self.pieces.iter().map(|p| p as &dyn set23::Path).collect();
        match self.law.frame(&refs, &self.guide, k, s) {
            Ok((t, n)) => Ok((vector(t), vector(n))),
            Err(set23::GuideError::Missed) => Err(Error::Failed("no point of the guide on the plane square to the spine".into())),
            Err(set23::GuideError::Degenerate) => Err(Error::Failed("a guide point on the spine, or straight ahead of it".into())),
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::geometry::ranged::RangedCurve;
    use crate::geometry::curve::Curve;
    use crate::geometry::ParametricCurve;
    use crate::make;
    use crate::math::{Point, Vector};
    use crate::topo::Model;

    /// A straight spine up the axis of a helical guide (a fitted B-spline, one and a half
    /// turns): by curvilinear abscissa the normal points at the guide point at the same
    /// fraction of the guide's length, by planes at the guide point at the same height.
    #[test]
    fn a_coaxial_helix_guides_the_normal_round_the_axis() {
        let mut model = Model::new();
        let (r, height, turns) = (2.0, 9.0, 1.5);
        let points: Vec<Point> = (0..=96)
            .map(|i| {
                let a = std::f64::consts::TAU * turns * i as f64 / 96.0;
                Point::new(r * a.cos(), r * a.sin(), height * i as f64 / 96.0)
            })
            .collect();
        let helix = crate::geometry::fit::interpolate(&points, false, 1e-9).unwrap();
        let curve = Curve::BSpline(helix);
        let guide = make::edge_from_curve(&mut model, curve.clone()).unwrap();
        let spine = make::edge_between(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, height)).unwrap();
        let fractions: Vec<f64> = (0..=12).map(|i| i as f64 / 12.0).collect();
        let by_length = super::super::guided_frames(&model, spine, guide, true, &fractions).unwrap();
        let by_planes = super::super::guided_frames(&model, spine, guide, false, &fractions).unwrap();
        let view = crate::geometry::ranged::CurveOnRange::new(&curve, ParametricCurve::first_parameter(&curve), ParametricCurve::last_parameter(&curve));
        let total = crate::geometry::abscissa::length(&view, None);
        for (i, &f) in fractions.iter().enumerate() {
            let p = Point::new(0.0, 0.0, height * f);
            // (The guide point at the fraction f of its length.)
            let u = if f == 0.0 {
                view.first_parameter()
            } else {
                crate::geometry::measure::parameter_at_length(&curve, view.first_parameter(), f * total)
            };
            let q = curve.point(u);
            let (t, n) = by_length[0][i];
            let towards = (q - p).normalized();
            assert!((n - towards).length() < 1e-6, "by length at {f}: {n:?} vs {towards:?}");
            assert!(t.dot(n).abs() < 1e-12);
            // (By planes: the guide point at the spine point's height, level with it.)
            let (t, n) = by_planes[0][i];
            assert!((t - Vector::new(0.0, 0.0, 1.0)).length() < 1e-12);
            assert!(n.z.abs() < 1e-6, "by planes at {f}: {n:?}");
            let a = std::f64::consts::TAU * turns * f;
            assert!((n - Vector::new(a.cos(), a.sin(), 0.0)).length() < 1e-4, "by planes at {f}: {n:?}");
        }
    }
}
