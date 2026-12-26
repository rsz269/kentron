//! Pipes along general spines: the profile moved rigidly along the spine, carried by a
//! trihedron law (a rotation-minimizing one by default, see `corrected`), a guide, a fixed
//! direction, or turning with the tangent and no more (a rotation-minimizing frame).

use std::collections::HashMap;

use crate::error::{Error, Result};
use crate::geometry::curve::{BSplineCurve, Curve, TrimmedCurve};
use crate::geometry::surface::{BSplineSurface, KnotVector};
use crate::geometry::curve2::{Curve2, Line2};
use crate::geometry::surface::Surface;
use crate::geometry::ranged::{RangedCurve, CurveOnRange};
use crate::geometry::{Continuity, ParametricCurve};
use crate::math::{Axis, Direction, Direction2, Frame, Point, Point2, Transform, Transformable, Vector};
use crate::pieces::set37;
use crate::properties;
use crate::tolerance;
use crate::topo::{AnyId, Directed, EdgeId, FaceId, Kind, Model, Ref, VertexId};

use super::frenet::{vector, xyz};
use super::shapes::{self, Bound};

use super::Sweep;

/// One edge of the spine, run from `first` to `last` (which may be the smaller).
pub(super) struct SpinePiece {
    pub curve: Curve,
    pub first: f64,
    pub last: f64,
    /// How far its start may lie from the previous piece's end: the tolerance of the
    /// vertex they share, if they share one (else nothing beyond kentron's own).
    pub gap: f64,
}

impl SpinePiece {
    fn at(&self, s: f64) -> f64 {
        self.first + (self.last - self.first) * s
    }

    /// The point at fraction `s`.
    pub(super) fn point(&self, s: f64) -> Point {
        self.curve.point(self.at(s))
    }

    /// The point and unit tangent (in the direction of travel) at fraction `s`.
    pub(super) fn point_tangent(&self, s: f64) -> Result<(Point, Vector)> {
        let (p, d) = self.curve.d1(self.at(s));
        let d = if self.last < self.first { -d } else { d };
        let length = d.length();
        if !(length > 1e-300) {
            return Err(Error::InvalidInput("a pipe's spine with no tangent".into()));
        }
        Ok((p, d * (1.0 / length)))
    }
}

/// The rigid motions along one spine piece: at fractions `params` (from 0 to 1), the
/// transforms taking the start of the whole spine to there.
pub(super) struct PieceMotion {
    pub params: Vec<f64>,
    pub transforms: Vec<Transform>,
    /// Where the motion is known in closed form: the first and second derivatives (in the
    /// fraction) of the point the profile's `p` is moved to at fraction `s`, so that each
    /// point's path is the quintic matching them at the samples, not the cubic through them.
    pub rates: Option<Box<dyn Fn(f64, Point) -> (Vector, Vector) + Sync>>,
}

/// How the frames carrying a pipe's profile turn about the spine.
pub(super) enum Framing {
    /// The Frenet frame (a pipe's Frenet mode), each piece's.
    Frenet(Vec<super::corrected::FrenetLaw>),
    /// The normal pointing at a point of a guide.
    Guide(super::guide::GuideFraming),
    /// Not turning at all: tangent and normal.
    Fixed(Vector, Vector),
    /// The rotation-minimizing frame (the pipes' default), each piece's.
    Corrected(Vec<super::corrected::CorrectedFrenet>),
    /// The binormal kept.
    Binormal(Vec<super::trihedra::ConstantBinormalLaw>),
    /// Adaptive transport without a closing twist.
    Discrete(Vec<super::corrected::CorrectedFrenet>),
}

impl Framing {
    /// The trihedron law's tangent and normal at fraction `s` of piece `k` (as the piece's
    /// law gives it, before setting into continuity with the pieces before).
    pub(super) fn frame(&self, pieces: &[SpinePiece], k: usize, s: f64) -> Result<(Vector, Vector)> {
        Ok(match self {
            Framing::Frenet(laws) => laws[k].at_fraction(s)?,
            Framing::Corrected(laws) => laws[k].at_fraction(s),
            Framing::Binormal(laws) => laws[k].at_fraction(s)?,
            Framing::Discrete(laws) => laws[k].at_fraction(s),
            Framing::Fixed(t, n) => (*t, *n),
            Framing::Guide(laws) => laws.at_fraction(k, s)?,
        })
    }
}

/// A turn of the frames about the tangent growing evenly with arc length along the whole
/// spine, from none at its start to `angle` at its end.
pub(super) struct Twist {
    angle: f64,
    /// Each piece's lengths up to its curve's breaks (over its range, lower end first).
    tables: Vec<crate::geometry::measure::LengthTable>,
    /// The length of the spine before each piece, and the whole length last.
    before: Vec<f64>,
}

impl Twist {
    pub(super) fn new(pieces: &[SpinePiece], angle: f64) -> Result<Twist> {
        let tables: Vec<_> = pieces.iter().map(|p| crate::geometry::measure::LengthTable::new(&p.curve, p.first.min(p.last), p.first.max(p.last))).collect();
        let mut before = vec![0.0];
        for table in &tables {
            before.push(before.last().expect("a length") + table.total());
        }
        if !(*before.last().expect("a length") > 0.0) {
            return Err(Error::InvalidInput("a twisted pipe along a spine of no length".into()));
        }
        Ok(Twist { angle, tables, before })
    }

    /// The turn at fraction `s` of piece `k`.
    fn at(&self, pieces: &[SpinePiece], k: usize, s: f64) -> f64 {
        let (piece, table) = (&pieces[k], &self.tables[k]);
        let from_low = table.length_to(&piece.curve, piece.at(s));
        let along = if piece.last < piece.first { table.total() - from_low } else { from_low };
        self.angle * (self.before[k] + along) / self.before[self.tables.len()]
    }
}

/// The rigid motions carrying the frame at `anchor` (piece, fraction) to the frames of
/// `framing` at `samples` points per piece, and to the points halfway between them (to
/// check fits). Across each junction between spine pieces, the previous piece's end normal
/// is parallel-transported to the next piece's start tangent via the minimal rotation
/// mapping the outgoing tangent onto the incoming tangent, and the next piece's frames are
/// rolled about their own tangent to match — keeping every frame's tangent aligned with the
/// spine's tangent.
pub(super) fn motions(pieces: &[SpinePiece], samples: usize, anchor: (usize, f64), framing: &Framing) -> Result<(Vec<PieceMotion>, Vec<Vec<Transform>>)> {
    twisted_motions(pieces, samples, anchor, framing, None)
}

/// [`motions`], each frame (once set into continuity) turned about its tangent by `twist`.
fn twisted_motions(pieces: &[SpinePiece], samples: usize, anchor: (usize, f64), framing: &Framing, twist: Option<&Twist>) -> Result<(Vec<PieceMotion>, Vec<Vec<Transform>>)> {
    let frame = |p: Point, (t, r): (Vector, Vector)| -> Frame { Frame::new(p, Direction::from_vector(t), Direction::from_vector(r)) };
    let mut roll = 0.0_f64;
    let mut end: Option<(Point, (Vector, Vector))> = None;
    let mut anchor_frame = None;
    let mut sampled: Vec<(Vec<f64>, Vec<Frame>, Vec<Frame>)> = Vec::with_capacity(pieces.len());
    for (k, piece) in pieces.iter().enumerate() {
        let start = framing.frame(pieces, k, 0.0)?;
        let p = piece.point(0.0);
        if let Some((x, last)) = end {
            if p.distance(x) > (1e3 * tolerance::LINEAR).max(2.0 * piece.gap) {
                return Err(Error::InvalidInput("a pipe's spine whose edges do not meet".into()));
            }
            roll = corner_roll(last, start);
        }
        let at = |s: f64| -> Result<Frame> {
            let x = piece.point(s);
            let (t, r) = framing.frame(pieces, k, s)?;
            let angle = match twist {
                Some(twist) => roll + twist.at(pieces, k, s),
                None => roll,
            };
            let r = roll_normal(t, r, angle);
            Ok(frame(x, (t, r)))
        };
        if anchor.0 == k {
            anchor_frame = Some(at(anchor.1.clamp(0.0, 1.0))?);
        }
        let mut params = Vec::with_capacity(samples + 1);
        let mut frames = Vec::with_capacity(samples + 1);
        let mut half = Vec::with_capacity(samples);
        for i in 0..=samples {
            let s = i as f64 / samples as f64;
            params.push(s);
            frames.push(at(s)?);
            if i < samples {
                half.push(at((i as f64 + 0.5) / samples as f64)?);
            }
        }
        let x = piece.point(1.0);
        let (t, r) = framing.frame(pieces, k, 1.0)?;
        end = Some((x, (t, roll_normal(t, r, roll))));
        sampled.push((params, frames, half));
    }
    let anchor_frame = anchor_frame.ok_or_else(|| Error::Failed("a pipe's profile placed off its spine".into()))?;
    let to = |f: &Frame| Transform::frame_to_frame(&anchor_frame, f);
    let mut out = Vec::with_capacity(pieces.len());
    let mut halves = Vec::with_capacity(pieces.len());
    for (params, frames, half) in sampled {
        out.push(PieceMotion { params, transforms: frames.iter().map(to).collect(), rates: None });
        halves.push(half.iter().map(to).collect());
    }
    Ok((out, halves))
}

/// Rotate the reference normal `r` about the unit tangent `t` by `angle` radians.
fn roll_normal(t: Vector, r: Vector, angle: f64) -> Vector {
    if angle == 0.0 {
        return r;
    }
    r * angle.cos() + t.cross(r) * angle.sin()
}

/// Scalar roll angle about `t_cur` that aligns `(t_cur, r_cur)` with the minimal-rotation
/// parallel transport of `(t_prev, r_prev)` across a spine junction.
fn corner_roll((t_prev, r_prev): (Vector, Vector), (t_cur, r_cur): (Vector, Vector)) -> f64 {
    let t_prev = t_prev.normalized();
    let t_cur = t_cur.normalized();
    let c = t_prev.dot(t_cur);
    let axis = t_prev.cross(t_cur);
    let sin_a = axis.length();
    let r_target = if sin_a > 1e-12 {
        let u = axis * (1.0 / sin_a);
        // Rodrigues' rotation formula taking `t_prev` onto `t_cur`.
        r_prev * c + u.cross(r_prev) * sin_a + u * (u.dot(r_prev) * (1.0 - c))
    } else {
        // Nearly parallel (identity) or anti-parallel (180 deg turn about `r_prev` keeps `r_prev`).
        r_prev
    };
    t_cur.cross(r_cur).dot(r_target).atan2(r_cur.dot(r_target))
}

/// The cubic through the moved copies of `p` at the samples, parametrized by the fraction
/// along the piece.
pub(super) fn path(motion: &PieceMotion, p: Point) -> Result<BSplineCurve> {
    let points: Vec<Point> = motion.transforms.iter().map(|t| p.transformed(t)).collect();
    let Some(rates) = &motion.rates else {
        return crate::geometry::fit::interpolate_with_parameters(&points, &motion.params);
    };
    // The quintic Hermite pieces between the samples, as Bézier pieces end to end (their joins
    // knots of multiplicity five: smooth to second order by the derivatives they match).
    let n = points.len() - 1;
    let mut poles = Vec::with_capacity(5 * n + 1);
    poles.push(points[0]);
    for i in 0..n {
        let h = motion.params[i + 1] - motion.params[i];
        let ((d0, a0), (d1, a1)) = (rates(motion.params[i], p), rates(motion.params[i + 1], p));
        let (p0, p1) = (points[i], points[i + 1]);
        poles.push(p0 + d0 * (h / 5.0));
        poles.push(p0 + d0 * (2.0 * h / 5.0) + a0 * (h * h / 20.0));
        poles.push(p1 - d1 * (2.0 * h / 5.0) + a1 * (h * h / 20.0));
        poles.push(p1 - d1 * (h / 5.0));
        poles.push(p1);
    }
    let mut multiplicities = vec![5; n + 1];
    multiplicities[0] = 6;
    multiplicities[n] = 6;
    BSplineCurve::try_new(poles, motion.params.clone(), multiplicities, 5)
}

/// The state of one pipe: the copies of the profile at the spine's junctions (the start,
/// between pieces, the end), what its vertices and edges sweep along each piece.
struct Piper<'m> {
    model: &'m mut Model,
    motions: Vec<PieceMotion>,
    /// The spine closes on itself, the profile coming back to where it started: the last
    /// junction is the first.
    closed: bool,
    vertex_copies: HashMap<(VertexId, usize), VertexId>,
    edge_copies: HashMap<(EdgeId, usize), EdgeId>,
    paths: HashMap<(VertexId, usize), EdgeId>,
    faces: HashMap<(EdgeId, usize), Option<FaceId>>,
    generated: Vec<(AnyId, Vec<Ref>)>,
    /// Each profile face with its copies closing the start and the end.
    ends: Vec<(AnyId, Ref, Ref)>,
}

impl Piper<'_> {
    /// The motion to junction `j` (0 the start).
    fn junction(&self, j: usize) -> Transform {
        let j = self.junction_index(j);
        if j < self.motions.len() {
            self.motions[j].transforms[0]
        } else {
            *self.motions[j - 1].transforms.last().expect("samples")
        }
    }

    /// Junction `j`, the last being the first on a closed spine.
    fn junction_index(&self, j: usize) -> usize {
        if self.closed && j == self.motions.len() { 0 } else { j }
    }

    /// True where the profile stands at junction `j` as it is.
    fn unmoved(&self, j: usize) -> bool {
        let t = self.junction(j);
        let rows = t.rows();
        let identity = Transform::IDENTITY.rows();
        rows.iter().flatten().zip(identity.iter().flatten()).all(|(a, b)| (a - b).abs() <= 1e-12)
    }

    fn record(&mut self, input: impl Into<AnyId>, output: Ref) {
        let input = input.into();
        match self.generated.iter_mut().find(|(n, _)| *n == input) {
            Some((_, list)) => list.push(output),
            None => self.generated.push((input, vec![output])),
        }
    }

    fn edge_vertices(&self, e: EdgeId) -> Result<(VertexId, VertexId)> {
        let edge = self.model.edge(e)?;
        Ok((edge.start(), edge.end()))
    }

    fn vertex_copy(&mut self, v: VertexId, j: usize) -> Result<VertexId> {
        let j = self.junction_index(j);
        if self.unmoved(j) {
            return Ok(v);
        }
        if let Some(&c) = self.vertex_copies.get(&(v, j)) {
            return Ok(c);
        }
        let vertex = self.model.vertex(v)?;
        let (p, tol) = (vertex.point().transformed(&self.junction(j)), vertex.tolerance());
        let c = self.model.add_vertex(p, tol)?;
        self.vertex_copies.insert((v, j), c);
        Ok(c)
    }

    fn edge_copy(&mut self, e: EdgeId, j: usize) -> Result<EdgeId> {
        let j = self.junction_index(j);
        if self.unmoved(j) {
            return Ok(e);
        }
        if let Some(&c) = self.edge_copies.get(&(e, j)) {
            return Ok(c);
        }
        let (a, b) = self.edge_vertices(e)?;
        let (a, b) = (self.vertex_copy(a, j)?, self.vertex_copy(b, j)?);
        let edge = self.model.edge(e)?;
        let (tol, range) = (edge.tolerance(), edge.range());
        let curve = edge.curve().map(|c| c.transformed(&self.junction(j)));
        let c = self.model.add_edge(a, b, curve, range, tol)?;
        self.edge_copies.insert((e, j), c);
        Ok(c)
    }

    /// The edge swept by vertex `v` along piece `k`, parametrized by the fraction along it.
    fn vertex_path(&mut self, v: VertexId, k: usize) -> Result<EdgeId> {
        if let Some(&e) = self.paths.get(&(v, k)) {
            return Ok(e);
        }
        let (a, b) = (self.vertex_copy(v, k)?, self.vertex_copy(v, k + 1)?);
        let curve = path(&self.motions[k], self.model.vertex(v)?.point())?;
        let edge = self.model.add_edge(a, b, Some(Curve::BSpline(curve)), (0.0, 1.0), tolerance::LINEAR)?;
        self.paths.insert((v, k), edge);
        self.record(v, Ref::to(edge));
        Ok(edge)
    }

    /// The face swept by edge `e` along piece `k`: on the surface `(u, s)`, u the edge's
    /// parameter and s the fraction along the piece, its normal `∂u × ∂s`; `None` for an
    /// edge without a curve.
    fn edge_face(&mut self, e: EdgeId, k: usize) -> Result<Option<FaceId>> {
        if let Some(&f) = self.faces.get(&(e, k)) {
            return Ok(f);
        }
        let Some((curve, (a, b))) = self.model.edge(e).map(|edge| edge.curve().cloned().map(|c| (c, edge.range())))? else {
            self.faces.insert((e, k), None);
            return Ok(None);
        };
        // The profile edge as a B-spline with its own parameter: exact where the conversion
        // keeps it, otherwise a cubic through points along it (closer and closer).
        let exact = crate::geometry::convert::curve_to_bspline(&Curve::Trimmed(TrimmedCurve::new(curve.clone(), a, b)));
        let size = curve.point(a).distance(curve.point(0.5 * (a + b))) + curve.point(0.5 * (a + b)).distance(curve.point(b));
        let keeps = |bs: &BSplineCurve| {
            (bs.first_parameter() - a).abs() <= 1e-12 * (1.0 + a.abs())
                && (bs.last_parameter() - b).abs() <= 1e-12 * (1.0 + b.abs())
                && (0..=8).all(|i| {
                    let t = a + (b - a) * i as f64 / 8.0;
                    curve.point(t).distance(bs.point(t)) <= 1e-9 * (1.0 + size)
                })
        };
        // A closed edge, smooth across its ends, sweeps a surface periodic round it.
        let smooth_loop = {
            let ((pa, da), (pb, db)) = (curve.d1(a), curve.d1(b));
            pa.distance(pb) <= tolerance::LINEAR && da.length() > 1e-12 && db.length() > 1e-12 && da.normalized().dot(db.normalized()) > 1.0 - 1e-9
        };
        let profile = match exact.filter(|bs| keeps(bs)) {
            Some(bs) => bs,
            None => {
                let mut n = 32;
                loop {
                    let fit = if smooth_loop {
                        let params: Vec<f64> = (0..n).map(|i| a + (b - a) * i as f64 / n as f64).collect();
                        let points: Vec<Point> = params.iter().map(|&t| curve.point(t)).collect();
                        crate::geometry::fit::interpolate_periodic_with_parameters(&points, &params, b - a)?
                    } else {
                        let params: Vec<f64> = (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).collect();
                        let points: Vec<Point> = params.iter().map(|&t| curve.point(t)).collect();
                        crate::geometry::fit::interpolate_with_parameters(&points, &params)?
                    };
                    let error = (0..n).map(|i| {
                        let t = a + (b - a) * (i as f64 + 0.5) / n as f64;
                        curve.point(t).distance(fit.point(t))
                    }).fold(0.0, f64::max);
                    if error <= 1e-7 * size.max(1.0) || n >= 1024 {
                        break fit;
                    }
                    n *= 2;
                }
            }
        };
        // Each pole moved along the piece (the same knots for all).
        let motion = &self.motions[k];
        let paths: Vec<BSplineCurve> = profile.poles().iter().map(|&q| path(motion, q)).collect::<Result<_>>()?;
        let v = KnotVector::new(paths[0].knots().to_vec(), paths[0].multiplicities().to_vec(), paths[0].degree());
        let u = if profile.is_periodic() {
            KnotVector::periodic(profile.knots().to_vec(), profile.multiplicities().to_vec(), profile.degree())
        } else {
            KnotVector::new(profile.knots().to_vec(), profile.multiplicities().to_vec(), profile.degree())
        };
        let poles: Vec<Vec<Point>> = paths.iter().map(|p: &BSplineCurve| p.poles().to_vec()).collect();
        let mut swept = BSplineSurface::try_new(poles, u, v)?;
        if let Some(w) = profile.weights() {
            let rows = paths[0].poles().len();
            swept = swept.with_weights(w.iter().map(|&wi| vec![wi; rows]).collect());
        }
        // (A swept surface lying in a plane, as a straight edge carried in its plane by
        // translations sweeps: that plane, its edges' pcurves found from it.)
        let planar = planar_surface(&swept);
        let surface = planar.clone().map(Surface::Plane).unwrap_or(Surface::BSpline(swept));
        let (u0, u1) = (a, b);
        let (start, end) = self.edge_vertices(e)?;
        let (start_path, end_path) = (self.vertex_path(start, k)?, self.vertex_path(end, k)?);
        let (bottom, top) = (self.edge_copy(e, k)?, self.edge_copy(e, k + 1)?);
        let line = |x: f64, y: f64, dx: f64, dy: f64| Curve2::Line(Line2::new(Point2::new(x, y), Direction2::new(dx, dy)));
        let across = |s: f64| line(0.0, s, 1.0, 0.0);
        // Counter-clockwise in (u, s): the edge at the start, its end vertex's path, the
        // edge at the end backwards, its start vertex's path backwards.
        let uses = [
            (bottom, false, across(0.0), a, b),
            (end_path, false, line(u1, 0.0, 0.0, 1.0), 0.0, 1.0),
            (top, true, across(1.0), a, b),
            (start_path, true, line(u0, 0.0, 0.0, 1.0), 0.0, 1.0),
        ];
        let bounds: Vec<Bound> = uses
            .into_iter()
            .map(|(edge, reversed, pcurve, first, last)| match planar {
                None => Bound::new(edge, reversed, Some(pcurve), Some((first, last))),
                Some(_) => Bound::new(edge, reversed, None, None),
            })
            .collect();
        let id = shapes::add_face(self.model, surface, tolerance::LINEAR, &[bounds])?;
        self.faces.insert((e, k), Some(id));
        self.record(e, Ref::to(id));
        Ok(Some(id))
    }

    /// The faces swept by edge `e` (used with `orientation`) along every piece.
    fn edge_faces(&mut self, e: EdgeId, reversed: bool) -> Result<Vec<Ref>> {
        let mut out = Vec::new();
        for k in 0..self.motions.len() {
            if let Some(face) = self.edge_face(e, k)? {
                out.push(Ref::oriented(face, reversed));
            }
        }
        Ok(out)
    }

    /// The face at junction `j`: the profile face, or a moved copy of it (its edges the
    /// copies at the junction, its pcurves the same on the moved surface).
    fn face_copy(&mut self, face: FaceId, j: usize) -> Result<Ref> {
        if self.unmoved(self.junction_index(j)) {
            return Ok(Ref::to(face));
        }
        let record = self.model.face(face)?;
        let (tol, flipped) = (record.tolerance(), record.flipped());
        let surface = record.surface().transformed(&self.junction(j));
        let mut loops = Vec::new();
        for l in record.loops().to_vec() {
            let role = self.model.loop_(l)?.role();
            let mut uses = Vec::new();
            for u in self.model.loop_(l)?.uses().to_vec() {
                let (edge, reversed) = { let eu = self.model.edge_use(u)?; (eu.edge(), eu.reversed()) };
                let moved = self.edge_copy(edge, j)?;
                let c = match shapes::curve2_of(self.model, u)? {
                    Some((pcurve, first, last)) => {
                        let c = self.model.add_edge_use(moved, reversed, Some(pcurve))?;
                        if self.model.edge(moved)?.range() != (first, last) {
                            self.model.set_edge_use_curve2_range(c, Some((first, last)))?;
                        }
                        c
                    }
                    None => self.model.add_edge_use(moved, reversed, None)?,
                };
                uses.push(c);
            }
            loops.push(self.model.add_loop(&uses, role)?);
        }
        Ok(Ref::to(self.model.add_face(surface, tol, flipped, &loops)?))
    }

    /// The flux of the motion's velocity as it sets off through the planar profile `face` (as
    /// `orientation` turns it), at its start: `None` for a profile on another surface, or one
    /// the motion sets off along.
    fn start_flux(&self, face: FaceId, reversed: bool) -> Option<f64> {
        let record = self.model.face(face).ok()?;
        let crate::geometry::surface::Surface::Plane(plane) = record.surface() else { return None };
        let against = record.flipped() != reversed;
        let [t0, t1] = [self.motions.first()?.transforms.first()?, self.motions.first()?.transforms.get(1)?];
        let shape = Ref::to(face);
        let props = properties::area(self.model, shape);
        let sign = if against { -1.0 } else { 1.0 };
        let normal = crate::math::Vector::from(plane.normal()).transformed(t0) * sign;
        let centroid = props.center_of_mass;
        let velocity = centroid.transformed(t1) - centroid.transformed(t0);
        let flux = props.mass * normal.dot(velocity);
        // (Setting off along the profile's plane: no way round to tell.)
        (flux.abs() > 1e-9 * props.mass * velocity.length()).then_some(flux)
    }

    /// The solid swept by a face used with `orientation`: closed by the face's copies at
    /// the start and the end (none along a closed spine).
    fn face_solid(&mut self, face: FaceId, reversed: bool) -> Result<Ref> {
        let m = self.motions.len();
        let mut faces = Vec::new();
        let mut first = None;
        if !self.closed {
            let start = self.face_copy(face, 0)?;
            faces.push(Ref { reversed: start.reversed != reversed, ..start });
            first = Some(start);
        }
        for (_, side) in shapes::face_sides(self.model, &Ref::oriented(face, reversed))? {
            // (A side runs along the edge where the face it closes runs the other way.)
            let e: EdgeId = shapes::id_of(&side)?;
            faces.extend(self.edge_faces(e, !side.reversed)?);
        }
        if !self.closed {
            // The copy at the end closes it, facing the other way.
            let end = self.face_copy(face, m)?;
            faces.push(Ref { reversed: end.reversed == reversed, ..end });
            if let Some(start) = first {
                self.ends.push((face.into(), start, end));
            }
        }
        // The shell's way round: its start, the profile facing as the shell has it, faces back
        // against the way the profile sets off (for a planar profile, the flux of the motion's
        // velocity through it, its area times the normal's part of the velocity at its centroid,
        // the velocity being affine; else the volume the shell bounds, by its sign).
        let shell = shapes::add_shell(self.model, &faces)?;
        let inside_out = match self.start_flux(face, reversed) {
            Some(flux) => flux > 0.0,
            None => properties::closed_shell_volume(self.model, shell) < 0.0,
        };
        let solid = shapes::add_solid(self.model, &[if inside_out { shell.flipped() } else { shell }])?;
        self.record(face, solid);
        Ok(solid)
    }
}

/// Sweeps `profile` (unplaced) along the spine's `pieces`, in order.
pub(super) fn pipe_along(model: &mut Model, profile: Ref, pieces: &[SpinePiece], framing: &Framing, twist: f64) -> Result<Sweep> {
    if pieces.is_empty() {
        return Err(Error::InvalidInput("a pipe needs a spine".into()));
    }
    let twist = if twist != 0.0 { Some(Twist::new(pieces, twist)?) } else { None };
    // Enough samples for the profile's farthest points to follow their paths closely.
    let size = {
        let b = properties::bounding_box(model, profile);
        let spine: f64 = pieces.iter().map(|p| {
            let (a, b) = (p.curve.point(p.first), p.curve.point(p.last));
            a.distance(p.curve.point(0.5 * (p.first + p.last))) + p.curve.point(0.5 * (p.first + p.last)).distance(b)
        }).sum();
        (b.max - b.min).length() + spine
    };
    let probes: Vec<Point> = {
        let b = properties::bounding_box(model, profile);
        vec![b.min, b.max, Point::new(b.min.x, b.max.y, b.min.z), Point::new(b.max.x, b.min.y, b.max.z)]
    };
    let anchor = section_placement(model, profile, pieces)?;
    let mut samples = 16;
    let motions = loop {
        let (motions, halves) = twisted_motions(pieces, samples, anchor, framing, twist.as_ref())?;
        let mut error = 0.0f64;
        for (motion, half) in motions.iter().zip(&halves) {
            for &p in &probes {
                let fitted = path(motion, p)?;
                for (i, t) in half.iter().enumerate() {
                    let s = 0.5 * (motion.params[i] + motion.params[i + 1]);
                    error = error.max(fitted.point(s).distance(p.transformed(t)));
                }
            }
        }
        if error <= 1e-7 * size.max(1.0) || samples >= 512 {
            break motions;
        }
        samples *= 2;
    };
    // A closed spine (smoothly), the profile coming back to where it started: no ends.
    let closed = {
        let (start, t0) = pieces[0].point_tangent(0.0)?;
        let (end, t1) = pieces[pieces.len() - 1].point_tangent(1.0)?;
        let (first, last) = (motions[0].transforms[0], *motions[motions.len() - 1].transforms.last().expect("samples"));
        let same = first.rows().iter().flatten().zip(last.rows().iter().flatten()).all(|(a, b)| (a - b).abs() <= 1e-7 * (1.0 + a.abs()));
        start.distance(end) <= tolerance::LINEAR && t0.dot(t1) >= 1.0 - 1e-9 && same
    };
    if twist.is_none() && bend_tighter_than(model, profile, pieces, &motions) {
        return Err(Error::InvalidInput("a profile reaching past the axis of a bend it is swept round: the sweep would cross itself".into()));
    }
    let sweep = sweep_by_motions(model, profile, motions, closed)?;
    // (Where the spine's edges meet only within their shared vertices' tolerances, the
    // pieces' sweeps meet as closely: the tolerances raised to cover that.)
    if pieces.iter().any(|p| p.gap > 1e3 * tolerance::LINEAR) {
        cover_gaps(model, sweep.shape)?;
    }
    Ok(sweep)
}

/// Whether the face `profile`, carried square to the spine round one of its arcs, reaches to
/// both sides of the arc's axis: what lies past the axis is swept backwards, into what is
/// swept before the bend (a spine of one arc is a revolution, which looks for itself).
fn bend_tighter_than(model: &Model, profile: Ref, pieces: &[SpinePiece], motions: &[PieceMotion]) -> bool {
    if profile.kind() != Kind::Face || pieces.len() < 2 || !pieces.iter().any(|p| matches!(p.curve, Curve::Circle(_))) {
        return false;
    }
    let points = super::boundary_points(model, profile, 64);
    pieces.iter().zip(motions).any(|(piece, motion)| {
        let Curve::Circle(circle) = &piece.curve else { return false };
        let (centre, normal) = (circle.frame().origin(), Vector::from(circle.frame().z()));
        // Across the axis, towards the spine, where the arc starts.
        let out = piece.curve.point(piece.first) - centre;
        let (out, tangent) = (out.normalized(), normal.cross(out).normalized());
        let Some(start) = motion.transforms.first() else { return false };
        let (mut near, mut off) = (f64::INFINITY, 0.0f64);
        for p in &points {
            let d = p.transformed(start) - centre;
            near = near.min(d.dot(out));
            off = off.max(d.dot(tangent).abs());
        }
        off <= 1e3 * tolerance::LINEAR && near < -10.0 * tolerance::LINEAR
    })
}

/// Sweeps `profile` (unplaced) through the rigid `motions`, one after another (each starting
/// where the one before ends): its vertices sweep the cubics through their moved copies,
/// its edges the surfaces through their poles' paths, its faces solids closed by their
/// copies at the start and the end (none if `closed`, the motion coming back to where it
/// started).
pub(super) fn sweep_by_motions(model: &mut Model, profile: Ref, motions: Vec<PieceMotion>, closed: bool) -> Result<Sweep> {
    let mut piper = Piper {
        model,
        motions,
        closed,
        vertex_copies: HashMap::new(),
        edge_copies: HashMap::new(),
        paths: HashMap::new(),
        faces: HashMap::new(),
        generated: Vec::new(),
        ends: Vec::new(),
    };
    let shape = match profile.kind() {
        Kind::Vertex => {
            let v: VertexId = shapes::id_of(&profile)?;
            let edges: Vec<EdgeId> = (0..piper.motions.len()).map(|k| piper.vertex_path(v, k)).collect::<Result<_>>()?;
            if let [edge] = edges[..] {
                Ref::to(edge)
            } else {
                let directed: Vec<Directed<EdgeId>> = edges.iter().map(|&e| Directed::forward(e)).collect();
                Ref::to(piper.model.add_wire(&directed)?)
            }
        }
        Kind::Edge => {
            let e: EdgeId = shapes::id_of(&profile)?;
            let faces = piper.edge_faces(e, profile.reversed)?;
            match faces[..] {
                [face] => face,
                _ => shapes::add_shell(piper.model, &faces)?,
            }
        }
        Kind::Wire => {
            let mut faces = Vec::new();
            for edge in shapes::wire_edges(piper.model, &Ref { placement: None, ..profile })? {
                faces.extend(piper.edge_faces(shapes::id_of(&edge)?, edge.reversed)?);
            }
            shapes::add_shell(piper.model, &faces)?
        }
        Kind::Face => {
            let face: FaceId = shapes::id_of(&profile)?;
            piper.face_solid(face, profile.reversed)?
        }
        Kind::Shell | Kind::Compound => {
            // Each face (or sub-shape) swept on its own, together: a face's solid, a loose
            // wire's or edge's shell (sharing what their shared vertices sweep).
            let mut members = Vec::new();
            let faces: Vec<Ref> = piper.model.refs_below(&profile, Kind::Face)?;
            for f in faces {
                members.push(piper.face_solid(shapes::id_of(&f)?, f.reversed)?);
            }
            if profile.kind() == Kind::Compound {
                let loose: Vec<Ref> = shapes::parts(piper.model, &profile)?.into_iter().filter(|c| matches!(c.kind(), Kind::Wire | Kind::Edge)).collect();
                for part in loose {
                    let edges = shapes::wire_edges(piper.model, &Ref { placement: None, ..part })?;
                    let mut faces = Vec::new();
                    for edge in edges {
                        faces.extend(piper.edge_faces(shapes::id_of(&edge)?, edge.reversed)?);
                    }
                    members.push(shapes::add_shell(piper.model, &faces)?);
                }
            }
            shapes::add_compound(piper.model, &members)?
        }
        kind => return Err(Error::InvalidInput(format!("a pipe of a {kind:?}"))),
    };
    let generated = std::mem::take(&mut piper.generated);
    let ends = std::mem::take(&mut piper.ends);
    Ok(Sweep { shape, generated, ends, copies: Vec::new() })
}

/// Raises the tolerances of `shape`'s edges to cover how far their faces' surfaces along
/// their pcurves stray from them, then the rest to match.
pub(super) fn cover_gaps(model: &mut Model, shape: Ref) -> Result<()> {
    for face in model.below::<FaceId>(shape.id)? {
        let record = model.face(face)?;
        let (surface, face_tolerance) = (record.surface().clone(), record.tolerance());
        let coedges: Vec<_> = shapes::face_sides(model, &Ref::to(face))?.into_iter().map(|(u, _)| u).collect();
        for coedge in coedges {
            let Some((pcurve, first, last)) = shapes::curve2_of(model, coedge)? else { continue };
            let edge = model.edge_use(coedge)?.edge();
            let deviation = match shapes::curve_of(model, &Ref::to(edge))? {
                Some((curve, a, b)) => {
                    if (a - first).abs() > 1e-9 || (b - last).abs() > 1e-9 {
                        continue;
                    }
                    crate::geometry::measure::curve_on_surface_deviation(&curve, &pcurve, &surface, first, last).max_distance
                }
                // (A degenerate edge: its pcurve's points against its vertex.)
                None => {
                    let pole = model.vertex(model.edge(edge)?.start())?.point();
                    (0..=8).map(|i| pcurve.point(first + (last - first) * i as f64 / 8.0)).map(|q| crate::geometry::ParametricSurface::point(&surface, q.x, q.y).distance(pole)).fold(0.0, f64::max)
                }
            };
            let needed = 1.01 * (deviation - face_tolerance);
            if needed > model.edge(edge)?.tolerance() {
                model.set_edge_tolerance(edge, needed)?;
            }
        }
    }
    crate::modify::update_tolerances(model, shape)
}

/// Calls `f` with `profile`'s edges (split where their curves turn a corner) and vertices.
fn with_profile<R>(model: &Model, profile: Ref, f: impl FnOnce(&set37::Profile) -> R) -> Result<R> {
    let mut curves: Vec<CurveOnRange> = Vec::new();
    for e in model.occurrences(&profile, Kind::Edge)? {
        if let Some((c, (a, b))) = model.placed_curve(&e)? {
            let view = CurveOnRange::new(&c, a, b);
            curves.extend(view.intervals(Continuity::C1).windows(2).map(|w| view.trim(w[0], w[1])));
        }
    }
    let mut vertices = Vec::new();
    for v in model.occurrences(&profile, Kind::Vertex)? {
        vertices.push(xyz(model.placed_point(&v)? - Point::ORIGIN));
    }
    let points: Vec<_> = curves.iter().map(|c| move |t: f64| xyz(c.value(t) - Point::ORIGIN)).collect();
    let edges: Vec<(&dyn Fn(f64) -> set37::P3, (f64, f64))> = points.iter().zip(&curves).map(|(p, c)| (p as &dyn Fn(f64) -> set37::P3, (c.first_parameter(), c.last_parameter()))).collect();
    Ok(f(&set37::Profile { edges: &edges, vertices: &vertices }))
}

/// Where along the spine `profile` stands ([`set37::stand`]): the piece and the fraction of it.
pub(super) fn section_placement(model: &Model, profile: Ref, pieces: &[SpinePiece]) -> Result<(usize, f64)> {
    struct Piece<'a>(&'a SpinePiece);
    impl set37::PathPiece for Piece<'_> {
        fn point(&self, s: f64) -> set37::P3 {
            xyz(self.0.point(s) - Point::ORIGIN)
        }
        fn tangent(&self, s: f64) -> Option<set37::P3> {
            let d = xyz(self.0.curve.d1(self.0.at(s)).1 * (self.0.last - self.0.first));
            d.iter().all(|x| x.is_finite()).then_some(d)
        }
    }
    if pieces.is_empty() {
        return Err(Error::InvalidInput("a pipe without a spine".into()));
    }
    let wrapped: Vec<Piece> = pieces.iter().map(Piece).collect();
    let refs: Vec<&dyn set37::PathPiece> = wrapped.iter().map(|p| p as &dyn set37::PathPiece).collect();
    with_profile(model, profile, |profile| set37::stand(&refs, profile))
}

/// The centre and normal of a flat profile; `None` for any other.
pub(super) fn profile_plane(model: &Model, profile: Ref) -> Option<(Point, Vector)> {
    let (centre, normal) = with_profile(model, profile, set37::profile_plane).ok()??;
    Some((Point::ORIGIN + vector(centre), vector(normal)))
}

/// The motion bringing `profile` to the spine's point `at` ([`set37::place`]): turned square to
/// `tangent` where `square`, moved to touch the point where `touch`.
pub(super) fn placed_at(model: &Model, profile: Ref, at: Point, tangent: Vector, square: bool, touch: bool) -> Result<Transform> {
    let placement = with_profile(model, profile, |p| set37::place(xyz(at - Point::ORIGIN), xyz(tangent), p, square, touch))?;
    let turn = match placement.turn {
        Some((centre, [a, b, c], angle)) => match Direction::try_new(a, b, c) {
            Some(axis) => Transform::rotation(Axis::new(Point::ORIGIN + vector(centre), axis), angle),
            None => Transform::IDENTITY,
        },
        None => Transform::IDENTITY,
    };
    Ok(Transform::translation(vector(placement.shift)) * turn)
}

/// The plane a swept surface lies in (all its poles within a hair of it), facing as the
/// surface does; `None` if it is not planar.
pub(super) fn planar_surface(surface: &BSplineSurface) -> Option<crate::geometry::surface::Plane> {
    use crate::geometry::ParametricSurface;
    let poles: Vec<Point> = surface.poles().iter().flatten().copied().collect();
    let (center, normal) = plane_of_inertia(&poles)?;
    let size = poles.iter().map(|p| p.distance(center)).fold(0.0, f64::max);
    if poles.iter().any(|p| (*p - center).dot(normal).abs() > 1e-10 * size.max(1.0)) {
        return None;
    }
    // (Facing as the surface does, where its derivatives give it a normal.)
    let (u0, u1, v0, v1) = surface.bounds();
    let facing = (1..4).flat_map(|i| (1..4).map(move |j| (i, j))).find_map(|(i, j)| {
        let (_, du, dv) = surface.d1(u0 + (u1 - u0) * i as f64 / 4.0, v0 + (v1 - v0) * j as f64 / 4.0);
        let n = du.cross(dv);
        (n.length() > 1e-12 * du.length() * dv.length()).then_some(n)
    })?;
    let normal = if facing.dot(normal) < 0.0 { -normal } else { normal };
    Some(crate::geometry::surface::Plane::new(center, Direction::from_vector(normal)))
}

/// The plane through the points' centroid with the least spread across it (the normal
/// the direction of least inertia), `None` if they lie on a line.
fn plane_of_inertia(points: &[Point]) -> Option<(Point, Vector)> {
    if points.len() < 3 {
        return None;
    }
    let n = points.len() as f64;
    let c = points.iter().fold(Point::ORIGIN, |acc, p| acc + (*p - Point::ORIGIN) * (1.0 / n));
    let mut m = [[0.0f64; 3]; 3];
    for p in points {
        let d = [p.x - c.x, p.y - c.y, p.z - c.z];
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += d[i] * d[j];
            }
        }
    }
    // Jacobi rotations to diagonalize the symmetric matrix.
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..50 {
        let (mut p, mut q, mut largest) = (0, 1, 0.0f64);
        for i in 0..3 {
            for j in i + 1..3 {
                if m[i][j].abs() > largest {
                    (p, q, largest) = (i, j, m[i][j].abs());
                }
            }
        }
        if largest <= 1e-300 {
            break;
        }
        let theta = 0.5 * (2.0 * m[p][q]).atan2(m[q][q] - m[p][p]);
        let (sn, cs) = theta.sin_cos();
        for k in 0..3 {
            let (a, b) = (m[k][p], m[k][q]);
            m[k][p] = cs * a - sn * b;
            m[k][q] = sn * a + cs * b;
        }
        for k in 0..3 {
            let (a, b) = (m[p][k], m[q][k]);
            m[p][k] = cs * a - sn * b;
            m[q][k] = sn * a + cs * b;
        }
        for k in 0..3 {
            let (a, b) = (v[k][p], v[k][q]);
            v[k][p] = cs * a - sn * b;
            v[k][q] = sn * a + cs * b;
        }
    }
    let mut order = [0usize, 1, 2];
    order.sort_by(|&a, &b| m[a][a].total_cmp(&m[b][b]));
    let scale = m[order[2]][order[2]].max(1e-300);
    if m[order[1]][order[1]] <= 1e-12 * scale {
        return None;
    }
    let k = order[0];
    Some((c, Vector::new(v[0][k], v[1][k], v[2][k])))
}
