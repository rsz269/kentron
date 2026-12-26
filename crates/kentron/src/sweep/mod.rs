//! Sweeping a profile through space: extrusion, revolution and pipes.
//!
//! The dimension goes up by one: a vertex sweeps an edge, an edge a face, a face a solid.
//! [`cut_by_motion`] sweeps a solid: a blank less everything a tool passes through as it moves
//! rigidly.

pub(crate) mod edge_wire;
mod corner;
mod corrected;
mod frenet;
mod guide;
mod draft;
mod cells;
pub(crate) use cells::interior_point;
use cells::joined;
pub use draft::extrude_drafted;
mod motion;
pub use motion::{cut_by_motion, screw_extrude, Blank, MeridianPiece, Motion, MotionStep, Tool};
mod pipe;
mod section;
mod solid;
pub use solid::{cut, solid, Carriage, RigidMotion};
pub(crate) use solid::helix_arc;
mod pipe_shell;
// (For the guide-plane trihedron, not wired in yet.)
#[cfg_attr(not(test), allow(dead_code))]
mod skeleton;
mod tube;
mod trihedra;
pub(crate) mod shapes;
mod wire_curve;
pub use wire_curve::WireCurve;
pub use tube::tube_between;

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, TAU};

use crate::error::{Error, Result};
use crate::geometry::curve::{Circle, Curve, Line, TrimmedCurve};
use crate::geometry::curve2::{Curve2, Line2};
use crate::geometry::project;
use crate::geometry::surface::{Cone, Cylinder, ExtrusionSurface, Plane, RevolutionSurface, Sphere, Surface, Torus};
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Axis, Direction, Direction2, Frame, Point, Point2, Transform, Transformable, Vector};
use crate::properties;
use crate::tolerance::{self, ANGULAR};
use crate::topo::{AnyId, EdgeId, FaceId, Kind, Model, Ref, TypedId, VertexId, WireId};

use shapes::{id_of, Bound};

/// The result of a sweep, with the history linking profile sub-shapes to what they swept.
#[derive(Debug, Clone, PartialEq)]
pub struct Sweep {
    pub shape: Ref,
    generated: Vec<(AnyId, Vec<Ref>)>,
    /// Each profile face's first and last faces in the result (the face itself, closing the
    /// start, and its copy closing the end), where the sweep made them.
    ends: Vec<(AnyId, Ref, Ref)>,
    /// Each profile edge and vertex with its copy at the end (an extrusion's).
    copies: Vec<(AnyId, Ref)>,
}

impl Sweep {
    /// The same sweep with every resulting shape moved by `t`.
    fn placed(self, t: &Transform) -> Sweep {
        let generated = self.generated.into_iter().map(|(n, s)| (n, s.iter().map(|s| s.placed(t)).collect())).collect();
        let ends = self.ends.into_iter().map(|(n, a, b)| (n, a.placed(t), b.placed(t))).collect();
        let copies = self.copies.into_iter().map(|(n, c)| (n, c.placed(t))).collect();
        Sweep { shape: self.shape.placed(t), generated, ends, copies }
    }

    /// The shapes swept by `input` (a sub-shape of the profile); empty if `input` is not
    /// part of the profile.
    pub fn generated(&self, input: Ref) -> Vec<Ref> {
        self.generated.iter().filter(|(node, _)| *node == input.id).flat_map(|(_, s)| s.clone()).collect()
    }

    /// Every profile sub-shape (by node) with the shapes it swept.
    pub fn history(&self) -> &[(AnyId, Vec<Ref>)] {
        &self.generated
    }

    /// Each profile face (by node) with the result's first and last faces made from it.
    pub fn ends(&self) -> &[(AnyId, Ref, Ref)] {
        &self.ends
    }

    /// Each profile edge and vertex (by node) with its copy at the end of an extrusion.
    pub fn copies(&self) -> &[(AnyId, Ref)] {
        &self.copies
    }
}

/// Sweeps `profile` along the vector `v`.
///
/// A vertex sweeps a straight edge, an edge a face, a wire a shell and a face a solid,
/// closed by the profile at the start and a translated copy at the end; a shell a
/// compsolid (a solid for each face, sharing the faces their common edges sweep); a
/// compound a compound of its parts' sweeps. Straight edges
/// sweep planes and circles swept along their axis cylinders; other edges are not
/// supported yet.
pub fn extrude(model: &mut Model, profile: Ref, v: Vector) -> Result<Sweep> {
    if !(v.length() > tolerance::LINEAR) || !v.length().is_finite() {
        return Err(Error::InvalidInput(format!("extrusion vector must be non-zero, got {v:?}")));
    }
    if let Some(placement) = profile.placement {
        // Sweep the shape where it is defined, then place the result like the profile.
        let local = v.transformed(&placement.inverse());
        let sweep = extrude(model, Ref { placement: None, ..profile }, local)?;
        return Ok(sweep.placed(&placement));
    }
    if let Some(fault) = profile_fault(model, profile) {
        return Err(Error::InvalidInput(fault));
    }
    let mut x = Extruder {
        model,
        v,
        translation: Transform::translation(v),
        vertex_paths: HashMap::new(),
        end_vertices: HashMap::new(),
        end_edges: HashMap::new(),
        faces: HashMap::new(),
        generated: Vec::new(),
        ends: Vec::new(),
        copies: Vec::new(),
    };
    let shape = match profile.kind() {
        Kind::Vertex => {
            let vertex = id_of::<VertexId>(&profile)?;
            x.model.vertex(vertex)?;
            Ref::to(x.vertex_path(vertex)?)
        }
        Kind::Edge => {
            let edge = id_of::<EdgeId>(&profile)?;
            x.model.edge(edge)?;
            let (face, orientation) =
                x.edge_face(edge)?.ok_or_else(|| Error::InvalidInput("a degenerate edge sweeps nothing".into()))?;
            Ref::oriented(face, orientation != profile.reversed)
        }
        Kind::Wire => {
            let wire = id_of::<WireId>(&profile)?;
            let edges = x.model.wire(wire)?.edges().to_vec();
            let mut faces = Vec::with_capacity(edges.len());
            for d in edges {
                let orientation = d.reversed != profile.reversed;
                if let Some((face, canonical)) = x.edge_face(d.id)? {
                    faces.push(Ref::oriented(face, canonical != orientation));
                }
            }
            shapes::add_shell(x.model, &faces)?
        }
        Kind::Face => {
            let face = id_of::<FaceId>(&profile)?;
            x.model.face(face)?;
            x.face_solid(face, profile.reversed)?
        }
        // A compound: each of its parts swept, as a compound.
        Kind::Compound => {
            let parts: Vec<Ref> = shapes::parts(x.model, &profile)?;
            let mut members = Vec::with_capacity(parts.len());
            let (mut generated, mut ends, mut copies) = (Vec::new(), Vec::new(), Vec::new());
            for part in parts {
                let sweep = extrude(x.model, part, v)?;
                generated.extend(sweep.generated);
                ends.extend(sweep.ends);
                copies.extend(sweep.copies);
                members.push(sweep.shape);
            }
            let compound = shapes::add_compound(x.model, &members)?;
            return Ok(Sweep { shape: compound, generated, ends, copies });
        }
        // A shell: each of its faces swept into a solid, those of neighbouring faces sharing
        // the face their common edge sweeps, as a compsolid.
        Kind::Shell => {
            let faces: Vec<Ref> = x.model.children(profile.id)?;
            let mut solids = Vec::with_capacity(faces.len());
            for f in faces {
                let face = FaceId::from_any(f.id).ok_or_else(|| Error::InvalidInput("a shell holds faces".into()))?;
                solids.push(x.face_solid(face, f.reversed != profile.reversed)?);
            }
            shapes::add_solid_group(x.model, &solids)?
        }
        kind => return Err(Error::InvalidInput(format!("extruding a {kind:?}"))),
    };
    let generated = std::mem::take(&mut x.generated);
    let ends = std::mem::take(&mut x.ends);
    let copies = std::mem::take(&mut x.copies);
    Ok(Sweep { shape, generated, ends, copies })
}

/// Sweeps `profile` along the `spine` (an edge, or a wire of edges meeting smoothly),
/// keeping its relation to the spine's tangent (a rotation-minimizing frame: the profile
/// turns with the tangent and no more): along a straight spine the profile is translated,
/// along a circular arc it turns about the arc's axis, along other curves its faces sweep
/// B-spline surfaces.
pub fn pipe(model: &mut Model, profile: Ref, spine: Ref) -> Result<Sweep> {
    pipe_framed(model, profile, spine, &PipeOptions::default())
}

/// [`pipe`], the profile carried in the spine's Frenet frame where `options.frenet` (turning
/// with its principal normal, as about a helix's axis; where the spine runs straight,
/// turning no more than its tangent), or as `options.guide` turns it.
fn pipe_framed(model: &mut Model, profile: Ref, spine: Ref, options: &PipeOptions) -> Result<Sweep> {
    use crate::geometry::ParametricCurve;
    let pieces = spine_pieces(model, spine)?;
    let framing = framing(model, spine, &pieces, options)?;
    // (Along a single line or arc both frames give an extrusion or a revolution.)
    // (Not twisted: a twist turns the profile about the line or the arc as it goes.)
    if let ([piece], pipe::Framing::Frenet(_) | pipe::Framing::Corrected(_), true) = (&pieces[..], &framing, options.twist == 0.0) {
        let (curve, first, last) = (&piece.curve, piece.first, piece.last);
        // (From the profile carried back to the spine's start from where it stands on it,
        // as the pipe carries it.)
        let at = || -> Result<f64> {
            let (_, s) = pipe::section_placement(model, profile, &pieces)?;
            Ok(first + (last - first) * s)
        };
        match curve {
            Curve::Line(_) => {
                let back = curve.point(first) - curve.point(at()?);
                return extrude(model, profile.placed(&Transform::translation(back)), curve.point(last) - curve.point(first));
            }
            Curve::Circle(c) => {
                let axis = c.frame().z_axis();
                let axis = if last >= first { axis } else { Axis::new(axis.origin, -axis.direction) };
                let back = Transform::rotation(axis, -(at()? - first).abs());
                return revolve(model, profile.placed(&back), axis, (last - first).abs());
            }
            _ => {}
        }
    }
    if let Some(placement) = profile.placement {
        // Sweep the shape where it is defined, then place the result like the profile.
        let inverse = placement.inverse();
        let local: Vec<pipe::SpinePiece> = pieces.iter().map(|p| pipe::SpinePiece { curve: p.curve.transformed(&inverse), first: p.first, last: p.last, gap: p.gap }).collect();
        let local_options = PipeOptions { guide: options.guide.map(|g| g.moved(&inverse)), ..*options };
        let framing = self::framing(model, spine.placed(&inverse), &local, &local_options)?;
        let sweep = pipe::pipe_along(model, Ref { placement: None, ..profile }, &local, &framing, options.twist)?;
        return Ok(sweep.placed(&placement));
    }
    pipe::pipe_along(model, profile, &pieces, &framing, options.twist)
}

/// The frames `options` carry a profile in along the spine's `pieces`.
fn framing(model: &Model, spine: Ref, pieces: &[pipe::SpinePiece], options: &PipeOptions) -> Result<pipe::Framing> {
    Ok(match options.guide {
        Some(Guide::Wire { wire, curvilinear }) => {
            let laws = guide::GuideFraming::new(model, spine, pieces, wire, curvilinear)?;
            laws.status()?;
            pipe::Framing::Guide(laws)
        }
        Some(Guide::Fixed(d)) => {
            let t = Vector::from(d);
            let a = if t.x.abs() < 0.9 { Vector::new(1.0, 0.0, 0.0) } else { Vector::new(0.0, 1.0, 0.0) };
            let n = a - t * a.dot(t);
            pipe::Framing::Fixed(t, n * (1.0 / n.length()))
        }
        Some(Guide::Binormal(b)) => pipe::Framing::Binormal(pieces.iter().map(|p| trihedra::ConstantBinormalLaw::new(&p.curve, p.first, p.last, Vector::from(b))).collect()),
        Some(Guide::Discrete) => pipe::Framing::Discrete(pieces.iter().map(|p| corrected::CorrectedFrenet::discrete(&p.curve, p.first, p.last)).collect::<Result<_>>()?),
        None if options.frenet => pipe::Framing::Frenet(pieces.iter().map(|p| corrected::FrenetLaw::new(&p.curve, p.first, p.last)).collect()),
        None => pipe::Framing::Corrected(pieces.iter().map(|p| corrected::CorrectedFrenet::new(&p.curve, p.first, p.last)).collect::<Result<_>>()?),
    })
}

/// The default pipe frames (rotation-minimizing) along `curve` from `first` to `last`, at
/// fractions `fractions` of the way: tangent and normal each. For checking the law.
#[doc(hidden)]
pub fn corrected_frenet_frames(curve: &Curve, first: f64, last: f64, fractions: &[f64]) -> Result<Vec<(Vector, Vector)>> {
    let law = corrected::CorrectedFrenet::new(curve, first, last)?;
    Ok(fractions.iter().map(|&f| law.at_fraction(f)).collect())
}

/// The Frenet frames (a pipe's Frenet mode) along `curve` from `first` to `last`, at
/// fractions `fractions` of the way. For checking the law.
#[doc(hidden)]
pub fn frenet_frames(curve: &Curve, first: f64, last: f64, fractions: &[f64]) -> Result<Vec<(Vector, Vector)>> {
    let law = corrected::FrenetLaw::new(curve, first, last);
    fractions.iter().map(|&f| law.at_fraction(f)).collect()
}

/// The guided frames (by curvilinear abscissa, else by planes square to the spine) along
/// each edge of `spine` towards `guide`, at fractions `fractions` of each edge's way:
/// tangent and normal. For checking the laws.
#[doc(hidden)]
pub fn guided_frames(model: &Model, spine: Ref, guide: Ref, curvilinear: bool, fractions: &[f64]) -> Result<Vec<Vec<(Vector, Vector)>>> {
    let pieces = spine_pieces(model, spine)?;
    let laws = guide::GuideFraming::new(model, spine, &pieces, guide, curvilinear)?;
    (0..pieces.len()).map(|k| fractions.iter().map(|&f| laws.at_fraction(k, f)).collect()).collect()
}

/// The edges of a pipe's spine, in order, each run in the direction the spine takes it.
fn spine_pieces(model: &Model, spine: Ref) -> Result<Vec<pipe::SpinePiece>> {
    let edges: Vec<Ref> = match spine.kind() {
        Kind::Edge => vec![spine],
        Kind::Wire => model.refs_below(&spine, Kind::Edge)?,
        kind => return Err(Error::InvalidInput(format!("a pipe's spine is an edge or a wire, not a {kind:?}"))),
    };
    let mut pieces = Vec::with_capacity(edges.len());
    // (The vertex each edge starts at and the one it ends at, as it runs.)
    let ends = |edge: &Ref| shapes::ends_of(model, edge);
    let mut previous_end = None;
    let first_start = match edges.first() {
        Some(e) => Some(ends(e)?.0),
        None => None,
    };
    for edge in edges {
        let (curve, first, last) = shapes::curve_of(model, &edge)?.ok_or_else(|| Error::InvalidInput("a pipe's spine has no curve".into()))?;
        let (first, last) = if edge.reversed { (last, first) } else { (first, last) };
        let (start, end) = ends(&edge)?;
        let gap = match previous_end {
            Some::<Ref>(v) if v.id == start.id => shapes::tolerance_of(model, &start)?,
            _ => 0.0,
        };
        previous_end = Some(end);
        pieces.push(pipe::SpinePiece { curve, first, last, gap });
    }
    // (A wire closing on the vertex it starts at: the first piece's start may lie as far
    // from the last's end.)
    if let (Some(start), Some(end), true) = (first_start, previous_end, pieces.len() > 1) {
        if start.id == end.id {
            pieces[0].gap = shapes::tolerance_of(model, &start)?;
        }
    }
    Ok(pieces)
}

/// What turns a pipe's profile about its spine, in place of the spine alone.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Guide {
    /// A wire (or edge) the profile keeps facing: the frame's second axis points from the
    /// spine's point to the guide's point dividing its length as the spine's point divides
    /// the spine's (`curvilinear`), else where the plane square to the spine there meets
    /// the guide.
    Wire { wire: Ref, curvilinear: bool },
    /// No turning at all: the profile carried along the spine by translations alone, the
    /// frame's first axis this direction (what `correction` turns the profile square to).
    Fixed(Direction),
    /// The spine's Frenet frame turned about the tangent so that its binormal is this
    /// direction (the tangent turned square to it where the spine is not).
    Binormal(Direction),
    /// Parallel transport with adaptive samples and no closing twist. The initial
    /// normal is the X axis of the frame built from the starting tangent.
    Discrete,
}

impl Guide {
    fn moved(self, t: &Transform) -> Guide {
        match self {
            Guide::Wire { wire, curvilinear } => Guide::Wire { wire: wire.placed(t), curvilinear },
            Guide::Fixed(d) => Guide::Fixed(d.transformed(t)),
            Guide::Binormal(d) => Guide::Binormal(d.transformed(t)),
            Guide::Discrete => Guide::Discrete,
        }
    }
}

/// How a pipe places its profile on the spine, beyond keeping it where it is.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PipeOptions {
    /// Moves the profile onto the spine by translating its point nearest the placement point
    /// on the spine to that placement point.
    pub contact: bool,
    /// Turns the profile about its centre to be square to the spine there.
    pub correction: bool,
    /// Carries the profile in the spine's Frenet frame (see [`pipe`]'s frame otherwise).
    pub frenet: bool,
    /// What else turns the profile (in place of `frenet`).
    pub guide: Option<Guide>,
    /// A turn of the profile about the spine's tangent on top of its frame's, growing evenly
    /// with arc length from none at the spine's start to this (radians, right-handed about
    /// the tangent) at its end. For [`pipe_with`].
    pub twist: f64,
}

/// [`pipe`], the profile first placed on the spine as `options` say.
pub fn pipe_with(model: &mut Model, profile: Ref, spine: Ref, options: &PipeOptions) -> Result<Sweep> {
    if !options.contact && !options.correction {
        return pipe_framed(model, profile, spine, options);
    }
    let pieces = spine_pieces(model, spine)?;
    let placing = placing(model, profile, spine, &pieces, options)?;
    pipe_framed(model, profile.placed(&placing), spine, options)
}

/// How a pipe goes round a corner of its spine (where the tangent jumps).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Corner {
    /// The profile is carried on unturned (and the pipe's surfaces are not cut or filled):
    /// what [`pipe`] does.
    #[default]
    Unturned,
    /// The profile turns with the spine, and the sweeps on either side meet in the plane
    /// bisecting the corner.
    Mitred,
    /// The profile turns with the spine, turned about the corner to fill its outside.
    Rounded,
}

/// [`pipe_with`], going round the spine's corners as `corner` says: the profile turned at
/// each by the least rotation taking the tangent before it onto the tangent after it. A
/// face sweeps a solid, a closed planar wire the shell bounding the solid its face would
/// sweep, less the ends. Along lines and arcs for mitred corners. An error where the pieces
/// on both sides of a corner cross inside it without cutting each other apart.
pub fn pipe_cornered(model: &mut Model, profile: Ref, spine: Ref, options: &PipeOptions, corner: Corner) -> Result<Ref> {
    if corner == Corner::Unturned {
        return Ok(pipe_with(model, profile, spine, options)?.shape);
    }
    if options.twist != 0.0 {
        return Err(Error::InvalidInput("a twisted pipe turning at its spine's corners".into()));
    }
    let pieces = spine_pieces(model, spine)?;
    let placing = placing(model, profile, spine, &pieces, options)?;
    corner::pipe_cornered(model, profile.placed(&placing), &pieces, corner)
}

/// Sweeps several `sections` (wires of as many edges, or vertices, each placed as its
/// options say) along `spine`: each section seen in the spine's frame where it stands,
/// the sections blended along the spine (linearly between them, carried on past the first
/// and the last) and carried by its frame. A shell, or with `solid` a solid closed by
/// planar faces at the ends.
pub fn pipe_through(model: &mut Model, sections: &[(Ref, PipeOptions)], spine: Ref, solid: bool) -> Result<Ref> {
    pipe_through_with(model, sections, spine, solid, None).map(|s| s.shape)
}

/// A pipe from `first` to `last`, both sections given where the spine starts: `last`
/// carried by the spine's frame to its end, the sections then blended along it. A shell.
pub fn pipe_evolving(model: &mut Model, first: Ref, last: Ref, spine: Ref) -> Result<Ref> {
    let pieces = spine_pieces(model, spine)?;
    // (The default trihedron: the rotation-minimizing one.)
    let framing = framing(model, spine, &pieces, &PipeOptions::default())?;
    let (motion, _) = pipe::motions(&pieces, 64, (0, 0.0), &framing)?;
    let to_end = *motion.last().and_then(|m| m.transforms.last()).ok_or_else(|| Error::InvalidInput("a pipe needs a spine".into()))?;
    let options = PipeOptions::default();
    pipe_through(model, &[(first, options), (last.placed(&to_end), options)], spine, false)
}

/// [`pipe_through`], the frames turned by `guide` (if any), with its history: the faces
/// each section edge swept (or part of one, where sections were split to match), and the
/// first section's (as a profile face's) first and last faces, the caps of a solid.
pub fn pipe_through_with(model: &mut Model, sections: &[(Ref, PipeOptions)], spine: Ref, solid: bool, guide: Option<Guide>) -> Result<Sweep> {
    if sections.iter().any(|(_, o)| o.twist != 0.0) {
        return Err(Error::InvalidInput("a twist is for a pipe of one profile".into()));
    }
    let pieces = spine_pieces(model, spine)?;
    // (In Frenet's frame if the sections say so.)
    let frenet = sections.iter().any(|(_, o)| o.frenet);
    let framing = framing(model, spine, &pieces, &PipeOptions { guide, frenet, ..Default::default() })?;
    // (Each section corrected square to the guide's fixed direction, where it has one.)
    let sections: Vec<(Ref, PipeOptions)> = sections.iter().map(|&(s, o)| (s, PipeOptions { guide: guide.or(o.guide), ..o })).collect();
    pipe_shell::pipe_shell(model, &sections, spine, &pieces, solid, &framing)
}

/// The motion placing `profile` on the spine as `options` say (contact, correction).
fn placing(model: &Model, profile: Ref, spine: Ref, pieces: &[pipe::SpinePiece], options: &PipeOptions) -> Result<Transform> {
    if !options.contact && !options.correction {
        return Ok(Transform::IDENTITY);
    }
    let (k, s) = pipe::section_placement(model, profile, pieces)?;
    // The direction the profile is to face: the frame's, where a guide turns it or the spine
    // stands still.
    let tangent: Vector = match options.guide {
        Some(Guide::Fixed(direction)) => Vector::from(direction),
        Some(Guide::Wire { .. }) | Some(Guide::Binormal(_)) => framing(model, spine, pieces, options)?.frame(pieces, k, s)?.0,
        _ => match pieces[k].point_tangent(s) {
            Ok((_, t)) => t,
            Err(_) => framing(model, spine, pieces, options)?.frame(pieces, k, s)?.0,
        },
    };
    pipe::placed_at(model, profile, pieces[k].point(s), tangent, options.correction, options.contact)
}

/// Sweeps `profile` around `axis` by `angle` (radians). Where possible the swept surfaces
/// are recognized as elementary ones (a circle revolved about a coplanar axis gives a
/// torus, not a general surface of revolution).
///
/// A vertex sweeps an edge (a circular arc, or a degenerate edge if it lies on the axis),
/// an edge a face, a wire a shell and a face a solid. A partial revolution of a face is
/// closed by the profile itself at the start and by a rotated copy at the end; a full one
/// has no caps (the swept faces close on themselves along seams). Edges lying on
/// the axis sweep nothing. A negative angle revolves the other way. A shell sweeps a
/// compsolid (a solid for each face, sharing the faces their common edges sweep), a
/// compound a compound of its parts' sweeps.
pub fn revolve(model: &mut Model, profile: Ref, axis: Axis, angle: f64) -> Result<Sweep> {
    if !(angle.is_finite() && angle != 0.0 && angle.abs() <= TAU + tolerance::PARAMETRIC) {
        return Err(Error::InvalidInput(format!("revolution angle must be non-zero and at most 2π in size, got {angle}")));
    }
    let (axis, angle) =
        if angle < 0.0 { (Axis::new(axis.origin, -axis.direction), -angle) } else { (axis, angle.min(TAU)) };
    if let Some(placement) = profile.placement {
        // Sweep the shape where it is defined, then place the result like the profile.
        let local = axis.transformed(&placement.inverse());
        let sweep = revolve(model, Ref { placement: None, ..profile }, local, angle)?;
        return Ok(sweep.placed(&placement));
    }
    if let Some(fault) = profile_fault(model, profile) {
        return Err(Error::InvalidInput(fault));
    }
    // A face crossing the axis: turned through half a turn at most, each side of it turned on
    // its own (each sweeps its own side of the axis, the far side's points turning opposite
    // the near side's, the two sectors apart), the two joined. Further, the two sides sweep
    // over each other: the revolution runs into itself, refused. (The faces made are the
    // union's: none is said to be generated by a piece of the profile.)
    if crosses_axis(model, profile, axis) {
        if angle > std::f64::consts::PI + tolerance::PARAMETRIC {
            return Err(Error::InvalidInput("a profile crossing the axis it is revolved about, turned past half a turn (its sides sweeping over each other)".into()));
        }
        let halves = halves_about_axis(model, profile, axis)?;
        let mut turned = Vec::with_capacity(2);
        for half in halves {
            for face in shapes::distinct(model, &half, Kind::Face)? {
                turned.push(revolve(model, face, axis, angle)?.shape);
            }
        }
        let Some((&first, rest)) = turned.split_first() else {
            return Err(Error::InvalidInput("a profile crossing the axis it is revolved about, not split there".into()));
        };
        let mut shape = first;
        for &other in rest {
            shape = crate::boolean::union(model, shape, other)?;
        }
        return Ok(Sweep { shape, generated: Vec::new(), ends: Vec::new(), copies: Vec::new() });
    }
    // A wire crossing the axis: each part on either side sweeps a cone of its own, the two
    // meeting at the apex (as one face, the cone's two nappes through its apex, it would
    // not be a valid face).
    if profile.kind() == Kind::Wire {
        if let Some(split) = split_at_axis(model, profile, axis)? {
            return revolve(model, split, axis, angle);
        }
    }
    let mut r = Revolver {
        model,
        axis,
        angle,
        full: angle >= TAU - tolerance::PARAMETRIC,
        rotation: Transform::rotation(axis, angle),
        vertex_paths: HashMap::new(),
        end_vertices: HashMap::new(),
        end_edges: HashMap::new(),
        faces: HashMap::new(),
        generated: Vec::new(),
        ends: Vec::new(),
        copies: Vec::new(),
    };
    let shape = match profile.kind() {
        Kind::Vertex => {
            let vertex = id_of::<VertexId>(&profile)?;
            r.model.vertex(vertex)?;
            Ref::to(r.vertex_path(vertex)?)
        }
        Kind::Edge => {
            let edge = id_of::<EdgeId>(&profile)?;
            r.model.edge(edge)?;
            let (face, orientation) = r
                .edge_face(edge)?
                .ok_or_else(|| Error::InvalidInput("the edge lies on the axis".into()))?;
            Ref::oriented(face, orientation != profile.reversed)
        }
        Kind::Wire => {
            let wire = id_of::<WireId>(&profile)?;
            let edges = r.model.wire(wire)?.edges().to_vec();
            let mut faces = Vec::with_capacity(edges.len());
            for d in edges {
                let orientation = d.reversed != profile.reversed;
                if let Some((face, canonical)) = r.edge_face(d.id)? {
                    faces.push(Ref::oriented(face, canonical != orientation));
                }
            }
            shapes::add_shell(r.model, &faces)?
        }
        Kind::Face => {
            let face = id_of::<FaceId>(&profile)?;
            r.model.face(face)?;
            r.face_solid(face, profile.reversed)?
        }
        // A shell: each of its faces swept into a solid, those of neighbouring faces sharing
        // the face their common edge sweeps, as a compsolid.
        Kind::Shell => {
            let faces: Vec<Ref> = r.model.children(profile.id)?;
            let mut solids = Vec::with_capacity(faces.len());
            for f in faces {
                let face = FaceId::from_any(f.id).ok_or_else(|| Error::InvalidInput("a shell holds faces".into()))?;
                solids.push(r.face_solid(face, f.reversed != profile.reversed)?);
            }
            shapes::add_solid_group(r.model, &solids)?
        }
        // A compound: each of its parts swept, as a compound.
        Kind::Compound => {
            let parts: Vec<Ref> = shapes::parts(r.model, &profile)?;
            let mut members = Vec::with_capacity(parts.len());
            let (mut generated, mut ends, mut copies) = (Vec::new(), Vec::new(), Vec::new());
            for part in parts {
                let sweep = revolve(r.model, part, axis, angle)?;
                generated.extend(sweep.generated);
                ends.extend(sweep.ends);
                copies.extend(sweep.copies);
                members.push(sweep.shape);
            }
            let compound = shapes::add_compound(r.model, &members)?;
            return Ok(Sweep { shape: compound, generated, ends, copies });
        }
        kind => return Err(Error::InvalidInput(format!("revolving a {kind:?}"))),
    };
    let generated = std::mem::take(&mut r.generated);
    let (ends, copies) = (std::mem::take(&mut r.ends), std::mem::take(&mut r.copies));
    Ok(Sweep { shape, generated, ends, copies })
}

/// Why `profile`, a face to sweep, has no region to sweep: a loop of it crosses itself, as a
/// bow tie does, or a hole lies wholly outside its outer loop. `None` for other faces and
/// for shapes other than faces. (Holes crossing the outline or one another are swept, the
/// booleans after resolving them, as CadQuery models rely on.)
pub(crate) fn profile_fault(model: &Model, profile: Ref) -> Option<String> {
    if profile.kind() != Kind::Face {
        return None;
    }
    // (Or an edge runs round its closed curve more than once, over itself.)
    let laps = |e: Ref| shapes::curve_of(model, &e).ok().flatten().is_some_and(|(curve, first, last)| curve.period().is_some_and(|p| (last - first).abs() > p * (1.0 + 1e-9)));
    if shapes::distinct(model, &profile, Kind::Edge).unwrap_or_default().into_iter().any(laps) || !crate::validity::self_crossing_loops(model, profile).is_empty() {
        return Some("a profile whose loop crosses itself".into());
    }
    if !crate::validity::holes_outside(model, profile).is_empty() {
        return Some("a profile with a hole outside it".into());
    }
    None
}

/// Points along the edges bounding `profile`, `per_edge` intervals along each.
pub(crate) fn boundary_points(model: &Model, profile: Ref, per_edge: usize) -> Vec<Point> {
    let mut points = Vec::new();
    for edge in shapes::distinct(model, &profile, Kind::Edge).unwrap_or_default() {
        let Ok(Some((curve, first, last))) = shapes::curve_of(model, &edge) else { continue };
        let n = if matches!(curve, Curve::Line(_)) { 1 } else { per_edge };
        points.extend((0..=n).map(|i| curve.point(first + (last - first) * i as f64 / n as f64)));
    }
    points
}

/// Whether the face `profile` lies on both sides of `axis` in its plane, the axis lying in
/// that plane: its revolution about the axis would pass through itself. (The profile of a
/// solid of revolution lies in a half-plane the axis bounds; it may touch the axis.)
pub(crate) fn crosses_axis(model: &Model, profile: Ref, axis: Axis) -> bool {
    if profile.kind() != Kind::Face {
        return false;
    }
    let Ok(Surface::Plane(plane)) = shapes::surface_of(model, &profile) else { return false };
    let (n, z) = (Vector::from(plane.normal()), Vector::from(axis.direction));
    if n.dot(z).abs() > tolerance::ANGULAR || (axis.origin - plane.origin()).dot(n).abs() > tolerance::LINEAR {
        return false;
    }
    // Across the axis within the plane.
    let across = n.cross(z).normalized();
    let sides = boundary_points(model, profile, 32).iter().map(|&p| (p - axis.origin).dot(across)).fold((0.0_f64, 0.0_f64), |(lo, hi), s| (lo.min(s), hi.max(s)));
    sides.0 < -tolerance::LINEAR && sides.1 > tolerance::LINEAR
}

/// The parts of a planar face crossing `axis` (which lies in its plane) on either side of the
/// axis: the face cut by a box on each side, reaching from the axis past the face.
fn halves_about_axis(model: &mut Model, face: Ref, axis: Axis) -> Result<[Ref; 2]> {
    let Ok(Surface::Plane(plane)) = shapes::surface_of(model, &face).cloned() else {
        return Err(Error::InvalidInput("a profile crossing its axis off a plane".into()));
    };
    let bounds = properties::bounding_box(model, face);
    let reach = 4.0 * (bounds.max - bounds.min).length() + 4.0 * (axis.origin - bounds.min).length() + 1.0;
    let along = Vector::from(axis.direction);
    let normal = Vector::from(plane.normal());
    let across = normal.cross(along).normalized();
    let mut halves = Vec::with_capacity(2);
    for side in [across, -across] {
        let frame = Frame::new(axis.origin, Direction::from_vector(side), axis.direction);
        let (x, y) = (Vector::from(frame.x()), Vector::from(frame.y()));
        let corner = axis.origin - x * reach - y * reach;
        let block = crate::primitives::Cuboid::new(2.0 * reach, 2.0 * reach, reach).with_frame(Frame::new(corner, frame.z(), frame.x())).build(model)?;
        halves.push(crate::boolean::intersection(model, face, block)?);
    }
    Ok([halves[0], halves[1]])
}

/// `wire` with its straight edges crossing `axis` between their ends split there (copied,
/// its other edges too), or `None` where none does.
fn split_at_axis(model: &mut Model, wire: Ref, axis: Axis) -> Result<Option<Ref>> {
    let z = Vector::from(axis.direction);
    let radial = |v: Vector| v - z * v.dot(z);
    let edges: Vec<Ref> = shapes::wire_edges(model, &wire)?;
    // Where each edge crosses the axis (its parameter there), if it does.
    let mut crossings = Vec::with_capacity(edges.len());
    for &e in &edges {
        let crossing = match shapes::curve_of(model, &e)? {
            Some((curve @ Curve::Line(_), a, b)) => {
                let (pa, pb) = (curve.point(a), curve.point(b));
                let (r0, rd) = (radial(pa - axis.origin), radial(pb - pa));
                let length = (pb - pa).length();
                (rd.dot(rd) > 1e-18 * length * length)
                    .then(|| -r0.dot(rd) / rd.dot(rd))
                    .filter(|&s| (r0 + rd * s).length() <= tolerance::LINEAR && s * length > 10.0 * tolerance::LINEAR && (1.0 - s) * length > 10.0 * tolerance::LINEAR)
                    .map(|s| (curve, a, b, a + (b - a) * s))
            }
            _ => None,
        };
        crossings.push(crossing);
    }
    if crossings.iter().all(Option::is_none) {
        return Ok(None);
    }
    let mut parts = Vec::with_capacity(edges.len() + 1);
    for (&e, crossing) in edges.iter().zip(crossings) {
        match crossing {
            Some((curve, a, b, t)) => {
                let first = crate::make::edge_from_curve_range(model, curve.clone(), a, t)?;
                let second = crate::make::edge_from_curve_range(model, curve, t, b)?;
                if e.reversed {
                    parts.extend([second.flipped(), first.flipped()]);
                } else {
                    parts.extend([first, second]);
                }
            }
            None => parts.push(crate::modify::copy(model, e, false)?),
        }
    }
    crate::make::wire(model, &parts).map(Some)
}

/// The state of one revolution: what each profile vertex and edge has swept, and their
/// rotated copies at the end of a partial revolution.
struct Revolver<'m> {
    model: &'m mut Model,
    axis: Axis,
    angle: f64,
    full: bool,
    rotation: Transform,
    vertex_paths: HashMap<VertexId, EdgeId>,
    end_vertices: HashMap<VertexId, VertexId>,
    end_edges: HashMap<EdgeId, EdgeId>,
    /// The face swept by each edge (none for edges on the axis or degenerate edges), with
    /// the orientation that makes its normal `∂u × ∂v` of the sweep.
    faces: HashMap<EdgeId, Option<(FaceId, bool)>>,
    generated: Vec<(AnyId, Vec<Ref>)>,
    ends: Vec<(AnyId, Ref, Ref)>,
    copies: Vec<(AnyId, Ref)>,
}

/// How a swept edge's face is parametrized: an elementary surface with `u` the rotation
/// angle and `v = v0 + sigma·t` along the edge's curve, or a plane (perpendicular to the
/// axis) whose pcurves are computed from the 3D curves.
pub(crate) enum SweptSurface {
    Ruled { surface: Surface, v0: f64, sigma: f64 },
    Planar(Surface),
}

/// The surface `curve` sweeps turned about `axis`, parametrized as described at [`SweptSurface`].
pub(crate) fn turned_surface(axis: Axis, curve: &Curve, first: f64, last: f64) -> SweptSurface {
    let radial = |p: Point| {
        let z = Vector::from(axis.direction);
        let foot = axis.origin + z * (p - axis.origin).dot(z);
        (foot, p - foot)
    };
    let z = Vector::from(axis.direction);
    let tol = tolerance::LINEAR;
    // (An unbounded basis (a parabola, a hyperbola, a line askew of the axis) trimmed to
    // the edge's range: a curve
    // running on across the axis, as a parabola turned about its own axis does past its
    // vertex, turned half a turn passes through the same points again, and the surface's
    // parameters (and so the side its normal points to) would be found on either half.)
    let unbounded = curve.first_parameter() <= -tolerance::INFINITE || curve.last_parameter() >= tolerance::INFINITE;
    let general = || SweptSurface::Ruled {
        surface: Surface::Revolution(RevolutionSurface::new(
            if unbounded { Curve::Trimmed(TrimmedCurve::new(curve.clone(), first, last)) } else { curve.clone() },
            axis,
        )),
        v0: 0.0,
        sigma: 1.0,
    };
    match curve {
        Curve::Line(line) => {
            let d = Vector::from(line.direction);
            let (foot, radial) = radial(line.origin);
            if d.cross(z).length() <= ANGULAR {
                // Parallel to the axis: a cylinder, with v the height above `foot`.
                let Some(x) = Direction::try_from_vector(radial) else { return general() };
                let cylinder = Cylinder::new(Frame::new(foot, axis.direction, x), radial.length());
                return SweptSurface::Ruled { surface: Surface::Cylinder(cylinder), v0: 0.0, sigma: d.dot(z) };
            }
            if d.dot(z).abs() <= ANGULAR {
                return SweptSurface::Planar(Surface::Plane(Plane::from_frame(Frame::from_z(foot, axis.direction))));
            }
            if (line.origin - axis.origin).dot(d.cross(z)).abs() > tol {
                return general(); // skew: a hyperboloid
            }
            // Coplanar with the axis: a cone around it, with v along the line (pointing
            // away from the axis direction's negative side). Its first axis runs the way
            // the line crosses the axis, toward the line's origin (its radius there not
            // negative): from the line, not from the origin's own offset from the axis,
            // whose direction is noise where the origin lies next to the axis.
            let across = d - z * d.dot(z);
            let Some(mut x) = Direction::try_from_vector(across) else { return general() };
            if radial.dot(Vector::from(x)) < 0.0 {
                x = -x;
            }
            let sigma = d.dot(z).signum();
            let g = d * sigma;
            let semi_angle = g.dot(Vector::from(x)).atan2(g.dot(z));
            let cone = Cone::new(Frame::new(foot, axis.direction, x), semi_angle, radial.dot(Vector::from(x)));
            SweptSurface::Ruled { surface: Surface::Cone(cone), v0: 0.0, sigma }
        }
        Curve::Circle(circle) => {
            let f = circle.frame();
            let (c, n) = (f.origin(), Vector::from(f.z()));
            let coplanar = n.dot(z).abs() <= ANGULAR && (c - axis.origin).dot(n).abs() <= tol;
            if !coplanar {
                return general();
            }
            // The circle lies in a plane through the axis: a sphere if centered on it,
            // otherwise a torus. `v` is the angle in the meridian plane from the radial
            // direction `e`.
            let (center_foot, center_radial) = radial(c);
            let on_axis = center_radial.length() <= tol;
            let mid = circle.point(0.5 * (first + last));
            let e = if on_axis { radial(mid).1 } else { center_radial };
            let Some(e) = Direction::try_from_vector(e) else { return general() };
            let (ev, x, y) = (Vector::from(e), Vector::from(f.x()), Vector::from(f.y()));
            let sigma = (x.dot(ev) * y.dot(z) - x.dot(z) * y.dot(ev)).signum();
            let phase = x.dot(z).atan2(x.dot(ev));
            let frame = Frame::new(center_foot, axis.direction, e);
            if on_axis {
                // Latitudes must stay within [-π/2, π/2] (one side of the axis).
                let latitude = |t: f64| phase + sigma * t;
                let shift = (latitude(0.5 * (first + last)) / TAU).round() * TAU;
                let (lo, hi) = {
                    let (a, b) = (latitude(first) - shift, latitude(last) - shift);
                    (a.min(b), a.max(b))
                };
                if lo < -FRAC_PI_2 - tolerance::PARAMETRIC || hi > FRAC_PI_2 + tolerance::PARAMETRIC {
                    return general();
                }
                let sphere = Sphere::new(frame, circle.radius());
                SweptSurface::Ruled { surface: Surface::Sphere(sphere), v0: phase - shift, sigma }
            } else if circle.radius() <= center_radial.length() + tol {
                // (A horn torus, its centre as far from the axis as its radius, made a
                // hair short of it by rounding as a corner's frame turned off the
                // coordinate axes leaves it: a horn torus still.)
                let torus = Torus::new(frame, center_radial.length().max(circle.radius()), circle.radius());
                SweptSurface::Ruled { surface: Surface::Torus(torus), v0: phase, sigma }
            } else {
                general()
            }
        }
        _ => general(),
    }
}

impl Revolver<'_> {
    fn tolerance(&self) -> f64 {
        tolerance::LINEAR
    }

    /// The foot of `p` on the axis and the vector from it to `p`.
    fn radial(&self, p: Point) -> (Point, Vector) {
        let z = Vector::from(self.axis.direction);
        let foot = self.axis.origin + z * (p - self.axis.origin).dot(z);
        (foot, p - foot)
    }

    fn on_axis(&self, p: Point) -> bool {
        self.radial(p).1.length() <= self.tolerance()
    }

    fn point(&self, v: VertexId) -> Point {
        self.model.vertex(v).expect("a live vertex").point()
    }

    fn edge_vertices(&self, e: EdgeId) -> (VertexId, VertexId) {
        let edge = self.model.edge(e).expect("a live edge");
        (edge.start(), edge.end())
    }

    fn record(&mut self, input: impl Into<AnyId>, output: Ref) {
        self.generated.push((input.into(), vec![output]));
    }

    /// The vertex at the end of the revolution (the same one for a full revolution or a
    /// vertex on the axis).
    fn end_vertex(&mut self, v: VertexId) -> Result<VertexId> {
        if self.full || self.on_axis(self.point(v)) {
            return Ok(v);
        }
        if let Some(&end) = self.end_vertices.get(&v) {
            return Ok(end);
        }
        let p = self.point(v).transformed(&self.rotation);
        let tol = self.model.vertex(v)?.tolerance();
        let end = self.model.add_vertex(p, tol)?;
        self.end_vertices.insert(v, end);
        self.copies.push((v.into(), Ref::to(end)));
        Ok(end)
    }

    /// The arc swept by a vertex (degenerate on the axis), from it to its end copy,
    /// parametrized by the rotation angle. Arcs are shared by the faces meeting along them;
    /// a degenerate edge is not: each face
    /// gets its own, as a degenerate edge shared by several faces is not valid.
    fn vertex_path(&mut self, v: VertexId) -> Result<EdgeId> {
        if let Some(&e) = self.vertex_paths.get(&v) {
            return Ok(e);
        }
        let p = self.point(v);
        let end = self.end_vertex(v)?;
        let tol = self.tolerance();
        // (At least the vertex's tolerance.)
        let edge_tol = self.model.vertex(v)?.tolerance().max(tol);
        let (center, radial) = self.radial(p);
        let edge = if let Some(x) = Direction::try_from_vector(radial).filter(|_| radial.length() > tol) {
            let circle = Circle::new(Frame::new(center, self.axis.direction, x), radial.length());
            let edge = self.model.add_edge(v, end, Some(Curve::Circle(circle)), (0.0, self.angle), edge_tol)?;
            self.vertex_paths.insert(v, edge);
            edge
        } else {
            self.model.add_edge(v, end, None, (0.0, self.angle), edge_tol)?
        };
        self.record(v, Ref::to(edge));
        Ok(edge)
    }

    /// True for a straight edge lying on the axis (it sweeps nothing).
    fn is_on_axis(&self, e: EdgeId) -> bool {
        let (a, b) = self.edge_vertices(e);
        let straight = matches!(self.model.edge(e).ok().and_then(|x| x.curve()), Some(Curve::Line(_)));
        straight && self.on_axis(self.point(a)) && self.on_axis(self.point(b))
    }

    /// The edge at the end of the revolution: a rotated copy, or the edge itself for a
    /// full revolution or an edge on the axis.
    fn end_edge(&mut self, e: EdgeId) -> Result<EdgeId> {
        if self.full || self.is_on_axis(e) {
            return Ok(e);
        }
        if let Some(&end) = self.end_edges.get(&e) {
            return Ok(end);
        }
        let (a, b) = self.edge_vertices(e);
        let (a, b) = (self.end_vertex(a)?, self.end_vertex(b)?);
        let source = self.model.edge(e)?;
        let (tol, range) = (source.tolerance(), source.range());
        let curve = source.curve().map(|c| c.transformed(&self.rotation));
        let end = self.model.add_edge(a, b, curve, range, tol)?;
        self.end_edges.insert(e, end);
        self.copies.push((e.into(), Ref::to(end)));
        Ok(end)
    }

    /// The surface swept by `curve`, parametrized as described at [`SweptSurface`].
    fn swept_surface(&self, curve: &Curve, first: f64, last: f64) -> SweptSurface {
        turned_surface(self.axis, curve, first, last)
    }

    /// The face swept by an edge, with the orientation (reversed or not) that makes its
    /// normal the sweep's `∂u × ∂v` (u the angle, v the edge's parameter); `None` for an
    /// edge on the axis or a degenerate edge.
    fn edge_face(&mut self, e: EdgeId) -> Result<Option<(FaceId, bool)>> {
        if let Some(&face) = self.faces.get(&e) {
            return Ok(face);
        }
        let source = self.model.edge(e)?;
        let Some(curve) = source.curve().cloned() else {
            self.faces.insert(e, None);
            return Ok(None);
        };
        let (a, b) = source.range();
        if self.is_on_axis(e) {
            self.faces.insert(e, None);
            return Ok(None);
        }
        let (start, end) = self.edge_vertices(e);
        let (start_path, end_path) = (self.vertex_path(start)?, self.vertex_path(end)?);
        let end_edge = self.end_edge(e)?;
        let swept = self.swept_surface(&curve, a, b);
        let angle = self.angle;
        let line = |origin: (f64, f64), direction: (f64, f64)| {
            Curve2::Line(Line2::new(Point2::new(origin.0, origin.1), Direction2::new(direction.0, direction.1)))
        };
        // The loop, counter-clockwise in (angle, edge parameter): the start vertex's arc, the
        // end copy, the end vertex's arc backwards, the edge backwards.
        let mut uses: Vec<Bound> = Vec::new();
        let surface = match &swept {
            SweptSurface::Ruled { surface, v0, sigma } => {
                let v = |t: f64| v0 + sigma * t;
                uses.push(Bound::new(start_path, false, Some(line((0.0, v(a)), (1.0, 0.0))), Some((0.0, angle))));
                uses.push(Bound::new(end_edge, false, Some(line((angle, *v0), (0.0, *sigma))), Some((a, b))));
                uses.push(Bound::new(end_path, true, Some(line((0.0, v(b)), (1.0, 0.0))), Some((0.0, angle))));
                uses.push(Bound::new(e, true, Some(line((0.0, *v0), (0.0, *sigma))), Some((a, b))));
                surface.clone()
            }
            SweptSurface::Planar(plane) => {
                // On a plane, pcurves follow from the 3D curves; arcs of vertices on the axis
                // collapse to points and are left out. A full revolution gives an annulus
                // (or a disc) bounded by the two circles alone, as separate loops: no seam on
                // a plane.
                let mut boundary = vec![(start_path, false)];
                if !self.full {
                    boundary.push((end_edge, false));
                }
                boundary.push((end_path, true));
                if !self.full {
                    boundary.push((e, true));
                }
                for (edge, reversed) in boundary {
                    let edge_record = self.model.edge(edge)?;
                    if let Some(c) = edge_record.curve() {
                        let pcurve = project::analytic_pcurve(c, plane).expect("edge in the plane");
                        uses.push(Bound::new(edge, reversed, Some(pcurve), Some(edge_record.range())));
                    }
                }
                plane.clone()
            }
        };
        // Orient the loop counter-clockwise about the surface's normal.
        let t = 0.5 * (a + b);
        let (p, dp) = curve.d1(t);
        let sweep_normal = Vector::from(self.axis.direction).cross(p - self.axis.origin).cross(dp);
        let surface_normal = match &swept {
            SweptSurface::Ruled { surface, v0, sigma } => {
                let (_, su, sv) = surface.d1(0.0, v0 + sigma * t);
                su.cross(sv)
            }
            SweptSurface::Planar(Surface::Plane(plane)) => Vector::from(plane.normal()),
            SweptSurface::Planar(_) => unreachable!("planar sweeps are planes"),
        };
        let canonical = if sweep_normal.dot(surface_normal) < 0.0 {
            uses = shapes::run_back(uses);
            true
        } else {
            false
        };
        let tol = self.tolerance();
        // One loop, or one loop per circle for a full planar sweep.
        let separate = self.full && matches!(swept, SweptSurface::Planar(_));
        let loops: Vec<Vec<Bound>> = if separate { uses.into_iter().map(|u| vec![u]).collect() } else { vec![uses] };
        let id = shapes::add_face(self.model, surface, tol, &loops)?;
        self.faces.insert(e, Some((id, canonical)));
        self.record(e, Ref::oriented(id, canonical));
        Ok(Some((id, canonical)))
    }

    /// The solid swept by a face used reversed or not.
    fn face_solid(&mut self, face: FaceId, reversed: bool) -> Result<Ref> {
        let mut faces = Vec::new();
        // A partial revolution is closed by the profile at its start and a rotated copy at
        // its end; a full one needs no caps (the profile's edges become seams).
        if !self.full {
            faces.push(Ref::oriented(face, reversed));
        }
        let source = self.model.face(face)?;
        let (loops, flipped, tol) = (source.loops().to_vec(), source.flipped(), source.tolerance());
        let surface = source.surface().transformed(&self.rotation);
        let mut end_loops = Vec::new();
        for l in loops {
            let role = self.model.loop_(l)?.role();
            let uses = self.model.loop_(l)?.uses().to_vec();
            let mut end_uses = Vec::new();
            for u in uses {
                let (edge, use_reversed) = {
                    let eu = self.model.edge_use(u)?;
                    (eu.edge(), eu.reversed())
                };
                if let Some((side, canonical)) = self.edge_face(edge)? {
                    faces.push(Ref::oriented(side, canonical != (use_reversed != reversed)));
                }
                if !self.full {
                    let end = self.end_edge(edge)?;
                    let pcurve = shapes::curve2_of(self.model, u)?;
                    let (curve2, range) = match pcurve {
                        Some((c, first, last)) => (Some(c), Some((first, last))),
                        None => (None, None),
                    };
                    end_uses.push(Bound::new(end, use_reversed, curve2, range));
                }
            }
            end_loops.push((end_uses, role));
        }
        if !self.full {
            // The rotated copy of the face closes the end, facing the other way.
            let mut ids = Vec::with_capacity(end_loops.len());
            for (bounds, role) in &end_loops {
                ids.push(shapes::add_loop(self.model, bounds, *role)?);
            }
            let end_face = self.model.add_face(surface, tol, flipped, &ids)?;
            faces.push(Ref::oriented(end_face, !reversed));
            self.ends.push((face.into(), Ref::to(face), Ref::to(end_face)));
        }
        let shell = shapes::add_shell(self.model, &faces)?;
        // Orient the shell so that the solid has a positive volume.
        let volume = properties::closed_shell_volume(self.model, shell);
        let solid = shapes::add_solid(self.model, &[if volume < 0.0 { shell.flipped() } else { shell }])?;
        self.record(face, solid);
        Ok(solid)
    }
}


/// The state of one extrusion: what each profile vertex and edge has swept, and their
/// translated copies at the end.
struct Extruder<'m> {
    model: &'m mut Model,
    v: Vector,
    translation: Transform,
    vertex_paths: HashMap<VertexId, EdgeId>,
    end_vertices: HashMap<VertexId, VertexId>,
    end_edges: HashMap<EdgeId, EdgeId>,
    /// The face swept by each edge (none for degenerate edges), with the orientation that
    /// makes its normal `v × (edge tangent)`.
    faces: HashMap<EdgeId, Option<(FaceId, bool)>>,
    generated: Vec<(AnyId, Vec<Ref>)>,
    ends: Vec<(AnyId, Ref, Ref)>,
    copies: Vec<(AnyId, Ref)>,
}

impl Extruder<'_> {
    fn point(&self, v: VertexId) -> Point {
        self.model.vertex(v).expect("a live vertex").point()
    }

    fn edge_vertices(&self, e: EdgeId) -> (VertexId, VertexId) {
        let edge = self.model.edge(e).expect("a live edge");
        (edge.start(), edge.end())
    }

    fn record(&mut self, input: impl Into<AnyId>, output: Ref) {
        self.generated.push((input.into(), vec![output]));
    }

    /// The translated copy of a vertex.
    fn end_vertex(&mut self, v: VertexId) -> Result<VertexId> {
        if let Some(&end) = self.end_vertices.get(&v) {
            return Ok(end);
        }
        let tol = self.model.vertex(v)?.tolerance();
        let end = self.model.add_vertex(self.point(v) + self.v, tol)?;
        self.end_vertices.insert(v, end);
        self.copies.push((v.into(), Ref::to(end)));
        Ok(end)
    }

    /// The straight edge swept by a vertex, from it to its copy, parametrized by length.
    fn vertex_path(&mut self, v: VertexId) -> Result<EdgeId> {
        if let Some(&e) = self.vertex_paths.get(&v) {
            return Ok(e);
        }
        let end = self.end_vertex(v)?;
        // (At least the vertex's tolerance.)
        let tol = self.model.vertex(v)?.tolerance().max(tolerance::LINEAR);
        let line = Line::new(self.point(v), Direction::from_vector(self.v));
        let edge = self.model.add_edge(v, end, Some(Curve::Line(line)), (0.0, self.v.length()), tol)?;
        self.vertex_paths.insert(v, edge);
        self.record(v, Ref::to(edge));
        Ok(edge)
    }

    /// The translated copy of an edge.
    fn end_edge(&mut self, e: EdgeId) -> Result<EdgeId> {
        if let Some(&end) = self.end_edges.get(&e) {
            return Ok(end);
        }
        let (a, b) = self.edge_vertices(e);
        let (a, b) = (self.end_vertex(a)?, self.end_vertex(b)?);
        let source = self.model.edge(e)?;
        let (tol, range) = (source.tolerance(), source.range());
        let curve = source.curve().map(|c| c.transformed(&self.translation));
        let end = self.model.add_edge(a, b, curve, range, tol)?;
        self.end_edges.insert(e, end);
        self.copies.push((e.into(), Ref::to(end)));
        Ok(end)
    }

    /// The face swept by an edge, with the orientation (reversed or not) that makes its
    /// normal `v × (edge tangent)`; `None` for a degenerate edge. A straight edge sweeps a
    /// plane (u along the edge, v across), a circle swept along its axis a cylinder (u the
    /// circle's angle, v the height).
    fn edge_face(&mut self, e: EdgeId) -> Result<Option<(FaceId, bool)>> {
        if let Some(&face) = self.faces.get(&e) {
            return Ok(face);
        }
        let source = self.model.edge(e)?;
        let Some(curve) = source.curve().cloned() else {
            self.faces.insert(e, None);
            return Ok(None);
        };
        let (a, b) = source.range();
        let (start, end) = self.edge_vertices(e);
        let (start_path, end_path) = (self.vertex_path(start)?, self.vertex_path(end)?);
        let end_edge = self.end_edge(e)?;
        let len = self.v.length();
        let line = |origin: (f64, f64), direction: (f64, f64)| {
            Curve2::Line(Line2::new(Point2::new(origin.0, origin.1), Direction2::new(direction.0, direction.1)))
        };
        // The surface and, in its (u, v), the origin of the edge's pcurve `(t + u0, 0)` and
        // the offset `(du, dv)` of the end copy; the paths run from `(t + u0, 0)` to there.
        let (surface, u0, du, dv) = match &curve {
            Curve::Line(l) => {
                let x = Vector::from(l.direction);
                let across = self.v - x * self.v.dot(x);
                let y = Direction::try_from_vector(across)
                    .filter(|_| across.length() > tolerance::LINEAR)
                    .ok_or_else(|| Error::InvalidInput("a straight edge extruded along itself".into()))?;
                let plane = Plane::from_frame(Frame::new(l.origin, Direction::from_vector(x.cross(across)), l.direction));
                (Surface::Plane(plane), 0.0, self.v.dot(x), self.v.dot(Vector::from(y)))
            }
            Curve::Circle(c) if Vector::from(c.frame().z()).cross(self.v).length() <= ANGULAR * len.max(1.0) => {
                let height = self.v.dot(Vector::from(c.frame().z()));
                (Surface::Cylinder(Cylinder::new(*c.frame(), c.radius())), 0.0, 0.0, height)
            }
            // Any other curve sweeps a surface of linear extrusion: u the curve's parameter,
            // v the distance along the vector.
            other => {
                let extrusion = ExtrusionSurface::new(other.clone(), Direction::from_vector(self.v));
                (Surface::Extrusion(extrusion), 0.0, 0.0, len)
            }
        };
        let path = |edge: EdgeId, reversed: bool, t: f64| Bound::new(edge, reversed, Some(line((t + u0, 0.0), (du / len, dv / len))), Some((0.0, len)));
        let mut uses: Vec<Bound> = vec![
            Bound::new(e, false, Some(line((u0, 0.0), (1.0, 0.0))), Some((a, b))),
            path(end_path, false, b),
            Bound::new(end_edge, true, Some(line((u0 + du, dv), (1.0, 0.0))), Some((a, b))),
            path(start_path, true, a),
        ];
        // Counter-clockwise in (u, v) when the copy is on the +v side.
        if dv < 0.0 {
            uses = shapes::run_back(uses);
        }
        let (_, dp) = curve.d1(0.5 * (a + b));
        let (_, su, sv) = surface.d1(0.5 * (a + b) + u0, 0.0);
        let canonical = self.v.cross(dp).dot(su.cross(sv)) < 0.0;
        let id = shapes::add_face(self.model, surface, tolerance::LINEAR, &[uses])?;
        self.faces.insert(e, Some((id, canonical)));
        self.record(e, Ref::oriented(id, canonical));
        Ok(Some((id, canonical)))
    }

    /// The solid swept by a face used reversed or not: the face, the faces its edges sweep,
    /// and its translated copy.
    fn face_solid(&mut self, face: FaceId, reversed: bool) -> Result<Ref> {
        let mut faces = vec![Ref::oriented(face, reversed)];
        let source = self.model.face(face)?;
        let (loops, flipped, tol) = (source.loops().to_vec(), source.flipped(), source.tolerance());
        let surface = source.surface().transformed(&self.translation);
        let mut end_loops = Vec::new();
        for l in loops {
            let role = self.model.loop_(l)?.role();
            let uses = self.model.loop_(l)?.uses().to_vec();
            let mut end_uses = Vec::new();
            for u in uses {
                let (edge, use_reversed) = {
                    let eu = self.model.edge_use(u)?;
                    (eu.edge(), eu.reversed())
                };
                if let Some((side, canonical)) = self.edge_face(edge)? {
                    faces.push(Ref::oriented(side, canonical != (use_reversed != reversed)));
                }
                let end = self.end_edge(edge)?;
                let (curve2, range) = match shapes::curve2_of(self.model, u)? {
                    Some((c, first, last)) => (Some(c), Some((first, last))),
                    None => (None, None),
                };
                end_uses.push(Bound::new(end, use_reversed, curve2, range));
            }
            end_loops.push((end_uses, role));
        }
        // The translated copy of the face closes the end, facing the other way.
        let mut ids = Vec::with_capacity(end_loops.len());
        for (bounds, role) in &end_loops {
            ids.push(shapes::add_loop(self.model, bounds, *role)?);
        }
        let end_face = self.model.add_face(surface, tol, flipped, &ids)?;
        faces.push(Ref::oriented(end_face, !reversed));
        let shell = shapes::add_shell(self.model, &faces)?;
        // Orient the shell so that the solid has a positive volume.
        let volume = properties::closed_shell_volume(self.model, shell);
        let solid = shapes::add_solid(self.model, &[if volume < 0.0 { shell.flipped() } else { shell }])?;
        self.record(face, solid);
        self.ends.push((face.into(), Ref::to(face), Ref::to(end_face)));
        Ok(solid)
    }
}


/// A curve's kind, for messages.
fn curve_kind(curve: &Curve) -> String {
    format!("{curve:?}").split('(').next().unwrap_or_default().to_lowercase()
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_PI_2, PI, TAU};

    use super::*;
    use crate::make;
    use crate::validity;
    use crate::topo::LoopRole;

    /// A planar face through the points (x, 0, z), in order.
    fn polygon(model: &mut Model, points: &[(f64, f64)]) -> Ref {
        let vertices: Vec<Ref> = points.iter().map(|&(x, z)| make::vertex(model, Point::new(x, 0.0, z))).collect();
        let edges: Vec<Ref> = (0..vertices.len())
            .map(|i| make::edge(model, vertices[i], vertices[(i + 1) % vertices.len()]).unwrap())
            .collect();
        let wire = make::wire(model, &edges).unwrap();
        let p: Vec<Point> = points.iter().map(|&(x, z)| Point::new(x, 0.0, z)).collect();
        let normal = (p[1] - p[0]).cross(p[2] - p[1]);
        face_on_plane(model, wire, Plane::new(p[0], Direction::from_vector(normal)))
    }

    fn face_on_plane(model: &mut Model, wire: Ref, plane: Plane) -> Ref {
        let w = id_of::<WireId>(&wire).unwrap();
        let n = model.wire(w).unwrap().edges().len();
        let l = model.loop_from_wire(w, vec![None; n], LoopRole::Outer).unwrap();
        Ref::to(model.add_face(Surface::Plane(plane), tolerance::LINEAR, false, &[l]).unwrap())
    }

    /// The square of half-width `half` in the xy plane about the origin, facing +z.
    fn square_across_z(model: &mut Model, half: f64) -> Ref {
        let vertices: Vec<Ref> = [(-half, -half), (half, -half), (half, half), (-half, half)]
            .iter()
            .map(|&(x, y)| make::vertex(model, Point::new(x, y, 0.0)))
            .collect();
        let edges: Vec<Ref> = (0..4).map(|i| make::edge(model, vertices[i], vertices[(i + 1) % 4]).unwrap()).collect();
        let wire = make::wire(model, &edges).unwrap();
        face_on_plane(model, wire, Plane::new(Point::ORIGIN, Direction::Z))
    }

    fn twisted(twist: f64) -> PipeOptions {
        PipeOptions { guide: Some(Guide::Discrete), twist, ..Default::default() }
    }

    #[test]
    fn a_square_twisted_along_a_line_keeps_its_volume_and_has_the_helicoids_area() {
        // Along a line the side's element is √(|b′|² + φ′²(b·b′)²): on the side x = h, y from
        // −h to h, √(1 + φ′²y²), integrated here numerically (Gauss on many pieces).
        let (half, length, twist) = (1.0, 6.0, 2.5);
        let mut model = Model::new();
        let square = square_across_z(&mut model, half);
        let line = Curve::Line(crate::geometry::curve::Line::new(Point::ORIGIN, Direction::Z));
        let spine = make::edge_from_curve_range(&mut model, line, 0.0, length).unwrap();
        let solid = pipe_with(&mut model, square, spine, &twisted(twist)).unwrap().shape;
        let report = validity::check(&model, solid);
        assert!(report.is_valid(), "{report:?}");
        let rate = twist / length;
        let pieces = 1000;
        let side: f64 = (0..pieces)
            .map(|i| {
                let (a, b) = (-half + 2.0 * half * i as f64 / pieces as f64, -half + 2.0 * half * (i + 1) as f64 / pieces as f64);
                let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
                crate::geometry::measure::GAUSS.iter().map(|&(x, w)| w * h * (1.0 + (rate * (m + h * x)).powi(2)).sqrt()).sum::<f64>()
            })
            .sum::<f64>()
            * length;
        let expected_area = 4.0 * side + 2.0 * (2.0 * half).powi(2);
        let volume = properties::volume(&model, solid).mass;
        let area = properties::area(&model, solid).mass;
        let expected_volume = (2.0 * half).powi(2) * length;
        assert!((volume - expected_volume).abs() < 1e-8 * expected_volume, "{volume} vs {expected_volume}");
        assert!((area - expected_area).abs() < 1e-8 * expected_area, "{area} vs {expected_area}");
        // The far end turned by the twist: its corner (h, h) at (h, h) turned.
        let (c, s) = (twist.cos(), twist.sin());
        let corner = Point::new(half * (c - s), half * (s + c), length);
        let nearest = model.refs_below(&solid, Kind::Vertex).unwrap().iter().map(|v| shapes::point_of(&model, v).unwrap().distance(corner)).fold(f64::INFINITY, f64::min);
        assert!(nearest < 1e-12, "{nearest}");
    }

    #[test]
    fn a_square_twisted_along_a_curve_keeps_its_pappus_volume() {
        // The square centred on the cubic: volume A·ℓ whatever the twist; untwisted, the side
        // is the square's perimeter times ℓ too.
        use crate::geometry::curve::BezierCurve;
        let cubic = Curve::Bezier(BezierCurve::new(vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(0.0, 0.0, 5.0),
            Point::new(3.0, 0.0, 10.0),
            Point::new(8.0, 0.0, 12.0),
        ]));
        for twist in [0.0, 1.3, -2.0] {
            let mut model = Model::new();
            let square = square_across_z(&mut model, 1.0);
            let spine = make::edge_from_curve(&mut model, cubic.clone()).unwrap();
            let solid = pipe_with(&mut model, square, spine, &twisted(twist)).unwrap().shape;
            let report = validity::check(&model, solid);
            assert!(report.is_valid(), "{twist}: {report:?}");
            let length = properties::length(&model, spine).mass;
            let volume = properties::volume(&model, solid).mass;
            assert!((volume - 4.0 * length).abs() < 1e-8 * 4.0 * length, "{twist}: {volume} vs {}", 4.0 * length);
            if twist == 0.0 {
                let area = properties::area(&model, solid).mass;
                let expected = 8.0 * length + 8.0;
                assert!((area - expected).abs() < 1e-8 * expected, "{area} vs {expected}");
            }
        }
    }

    #[test]
    fn only_an_untwisted_pipe_along_a_line_is_an_extrusion() {
        let sweep = |twist: f64| {
            let mut model = Model::new();
            let square = square_across_z(&mut model, 1.0);
            let line = Curve::Line(crate::geometry::curve::Line::new(Point::ORIGIN, Direction::Z));
            let spine = make::edge_from_curve_range(&mut model, line, 0.0, 3.0).unwrap();
            let solid = pipe_with(&mut model, square, spine, &PipeOptions { twist, ..Default::default() }).unwrap().shape;
            (surfaces(&model, solid), properties::volume(&model, solid).mass)
        };
        let (flat, volume) = sweep(0.0);
        assert_eq!(flat, vec!["plane"; 6]);
        assert!((volume - 12.0).abs() < 1e-12, "{volume}");
        let (turned, volume) = sweep(1.0);
        assert_eq!(turned.iter().filter(|&&k| k == "plane").count(), 2, "{turned:?}");
        assert!((volume - 12.0).abs() < 1e-7 * 12.0, "{volume}");
    }

    #[test]
    fn a_square_piped_along_a_planar_s_curve_keeps_its_area_across() {
        use crate::geometry::curve::BezierCurve;
        // The square across the spine at its start (the spine starts along +y), its centre
        // on it: the volume is the square's area times the spine's length (Pappus).
        let mut model = Model::new();
        let half = 0.5;
        let vertices: Vec<Ref> = [(-half, -half), (half, -half), (half, half), (-half, half)]
            .iter()
            .map(|&(x, z)| make::vertex(&mut model, Point::new(x, 0.0, z)))
            .collect();
        let edges: Vec<Ref> = (0..4).map(|i| make::edge(&mut model, vertices[i], vertices[(i + 1) % 4]).unwrap()).collect();
        let wire = make::wire(&mut model, &edges).unwrap();
        let square = face_on_plane(&mut model, wire, Plane::new(Point::ORIGIN, Direction::new(0.0, -1.0, 0.0)));
        let s_curve = Curve::Bezier(BezierCurve::new(vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(0.0, 10.0, 0.0),
            Point::new(10.0, 0.0, 0.0),
            Point::new(10.0, 10.0, 0.0),
        ]));
        let spine = make::edge_from_curve(&mut model, s_curve).unwrap();
        let solid = pipe(&mut model, square, spine).unwrap().shape;
        let report = validity::check(&model, solid);
        assert!(report.is_valid(), "{report:?}");
        let length = properties::length(&model, spine).mass;
        let volume = properties::volume(&model, solid).mass;
        assert!((volume - length).abs() < 1e-4 * length, "{volume} vs {length}");
    }

    fn surfaces(model: &Model, shape: Ref) -> Vec<&'static str> {
        let mut kinds: Vec<&'static str> = model
            .refs_below(&shape, Kind::Face)
            .unwrap()
            .iter()
            .map(|f| match shapes::surface_of(model, f).unwrap() {
                Surface::Plane(_) => "plane",
                Surface::Cylinder(_) => "cylinder",
                Surface::Cone(_) => "cone",
                Surface::Sphere(_) => "sphere",
                Surface::Torus(_) => "torus",
                Surface::Revolution(_) => "revolution",
                _ => "other",
            })
            .collect();
        kinds.sort();
        kinds
    }

    #[track_caller]
    fn assert_valid_solid(model: &Model, shape: Ref, volume: f64) {
        let report = validity::check(model, shape);
        assert!(report.problems.is_empty(), "{report:?}");
        let props = properties::volume(model, shape);
        assert!((props.mass - volume).abs() <= 1e-9 * volume.max(1.0), "{} != {volume}", props.mass);
    }

    #[test]
    fn sections_turned_or_started_apart_are_matched() {
        // Equal circles across a straight spine, the middle one started a quarter turn on
        // and the last one running the other way round: still a cylinder.
        let mut model = Model::new();
        let spine = make::edge_between(&mut model, Point::ORIGIN, Point::new(10.0, 0.0, 0.0)).unwrap();
        let mut sections = Vec::new();
        for (x, normal, start) in [(0.0, Direction::X, Direction::Y), (5.0, Direction::X, Direction::Z), (10.0, -Direction::X, Direction::Y)] {
            let circle = Curve::Circle(Circle::new(Frame::new(Point::new(x, 0.0, 0.0), normal, start), 1.0));
            let edge = make::edge_from_curve(&mut model, circle).unwrap();
            sections.push((make::wire(&mut model, &[edge]).unwrap(), PipeOptions::default()));
        }
        let solid = pipe_through(&mut model, &sections, spine, true).unwrap();
        let report = validity::check(&model, solid);
        assert!(report.is_valid(), "{report:?}");
        let volume = properties::volume(&model, solid).mass;
        assert!((volume - 10.0 * PI).abs() < 1e-6 * volume, "{volume}");
    }

    /// Circles of radius 1.5, 1.5, 1 and 1 at the ends of a spine of a line (5 long), a half
    /// circle (radius 4) and a line (CadQuery's multi-section sweep example): the radius is
    /// the cubic through them by how far along the spine each stands, not by their places among
    /// its edges; the volume π ∫ r² along it.
    #[test]
    fn sections_blend_by_how_far_along_the_spine_they_stand() {
        let mut model = Model::new();
        let first = make::edge_between(&mut model, Point::new(-5.0, 0.0, 4.0), Point::new(0.0, 0.0, 4.0)).unwrap();
        let half = Curve::Circle(Circle::new(Frame::new(Point::ORIGIN, Direction::Y, Direction::Z), 4.0));
        let half = make::edge_from_curve_range(&mut model, half, 0.0, PI).unwrap();
        let last = make::edge_between(&mut model, Point::new(0.0, 0.0, -4.0), Point::new(-5.0, 0.0, -4.0)).unwrap();
        let spine = make::wire(&mut model, &[first, half, last]).unwrap();
        let mut sections = Vec::new();
        for (x, z, r) in [(-5.0, 4.0, 1.5), (0.0, 4.0, 1.5), (0.0, -4.0, 1.0), (-5.0, -4.0, 1.0)] {
            let circle = Curve::Circle(Circle::new(Frame::new(Point::new(x, 0.0, z), Direction::X, Direction::Y), r));
            let edge = make::edge_from_curve(&mut model, circle).unwrap();
            sections.push((make::wire(&mut model, &[edge]).unwrap(), PipeOptions::default()));
        }
        let solid = pipe_through(&mut model, &sections, spine, true).unwrap();
        let report = validity::check(&model, solid);
        assert!(report.is_valid(), "{report:?}");
        let at = [0.0, 5.0, 5.0 + 4.0 * PI, 10.0 + 4.0 * PI];
        let radius = |s: f64| {
            (0..4)
                .map(|i| [1.5, 1.5, 1.0, 1.0][i] * (0..4).filter(|&j| j != i).map(|j| (s - at[j]) / (at[i] - at[j])).product::<f64>())
                .sum::<f64>()
        };
        // (Simpson's rule, far finer than the cubic needs.)
        let n = 2000;
        let h = at[3] / n as f64;
        let expected = PI * h / 3.0 * (0..=n).map(|i| radius(i as f64 * h).powi(2) * if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 }).sum::<f64>();
        let volume = properties::volume(&model, solid).mass;
        assert!((volume - expected).abs() < 1e-5 * expected, "{volume} vs {expected}");
    }

    /// Two unit squares side by side in the XZ plane (x from 1 to 3), sewn into a shell
    /// sharing their middle edge.
    fn two_squares(model: &mut Model) -> Ref {
        let a = polygon(model, &[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0)]);
        let b = polygon(model, &[(2.0, 0.0), (3.0, 0.0), (3.0, 1.0), (2.0, 1.0)]);
        let sewn = crate::sew::sew(model, &[a, b], &Default::default()).unwrap();
        shapes::distinct(model, &sewn, Kind::Shell).unwrap()[0]
    }

    /// The solids of a compsolid share the faces between them: a face used by two solids.
    fn shared_faces(model: &Model, compsolid: Ref) -> usize {
        let all: Vec<AnyId> = shapes::distinct(model, &compsolid, Kind::Solid).unwrap().iter().flat_map(|s| shapes::distinct(model, s, Kind::Face).unwrap()).map(|f| f.id).collect();
        let unique: std::collections::HashSet<AnyId> = all.iter().copied().collect();
        all.len() - unique.len()
    }

    /// A shell of two squares extruded: a compsolid of two unit cubes sharing the face their
    /// common edge sweeps.
    #[test]
    fn a_shell_extruded_into_solids_sharing_a_face() {
        let mut model = Model::new();
        let shell = two_squares(&mut model);
        let sweep = extrude(&mut model, shell, Vector::new(0.0, 1.0, 0.0)).unwrap();
        assert_eq!(sweep.shape.kind(), Kind::SolidGroup);
        let solids = shapes::distinct(&model, &sweep.shape, Kind::Solid).unwrap();
        assert_eq!(solids.len(), 2);
        assert_eq!(shared_faces(&model, sweep.shape), 1);
        for s in solids {
            assert!(validity::check(&model, s).is_valid());
            assert!((properties::volume(&model, s).mass - 1.0).abs() < 1e-9);
        }
    }

    /// The same shell revolved a quarter turn about Z: two solids sharing the face of the
    /// common edge, each a quarter ring (π/4 · (r2² - r1²) · 1).
    #[test]
    fn a_shell_revolved_into_solids_sharing_a_face() {
        let mut model = Model::new();
        let shell = two_squares(&mut model);
        let sweep = revolve(&mut model, shell, Axis::new(Point::ORIGIN, Direction::Z), FRAC_PI_2).unwrap();
        assert_eq!(sweep.shape.kind(), Kind::SolidGroup);
        let solids = shapes::distinct(&model, &sweep.shape, Kind::Solid).unwrap();
        assert_eq!(solids.len(), 2);
        assert_eq!(shared_faces(&model, sweep.shape), 1);
        let mut volumes: Vec<f64> = solids.iter().map(|&s| properties::volume(&model, s).mass).collect();
        volumes.sort_by(f64::total_cmp);
        for (v, (r1, r2)) in volumes.iter().zip([(1.0, 2.0), (2.0, 3.0)]) {
            assert!((v - PI / 4.0 * (r2 * r2 - r1 * r1)).abs() < 1e-9, "{v}");
        }
        assert!(solids.iter().all(|&s| validity::check(&model, s).is_valid()));
    }

    /// A compound of two faces apart revolved: a compound of two solids.
    #[test]
    fn a_compound_revolved_part_by_part() {
        let mut model = Model::new();
        let a = polygon(&mut model, &[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0)]);
        let b = polygon(&mut model, &[(3.0, 0.0), (4.0, 0.0), (4.0, 1.0), (3.0, 1.0)]);
        let compound = shapes::add_compound(&mut model, &[a, b]).unwrap();
        let sweep = revolve(&mut model, compound, Axis::new(Point::ORIGIN, Direction::Z), PI).unwrap();
        assert_eq!(sweep.shape.kind(), Kind::Compound);
        let volume: f64 = shapes::distinct(&model, &sweep.shape, Kind::Solid).unwrap().iter().map(|&s| properties::volume(&model, s).mass).sum();
        assert!((volume - PI / 2.0 * ((4.0 - 1.0) + (16.0 - 9.0))).abs() < 1e-9, "{volume}");
    }

    /// The face of the polygon through `points` (in the XY plane).
    fn polygon_xy(model: &mut Model, points: &[(f64, f64)]) -> Ref {
        let p: Vec<Point> = points.iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect();
        let edges: Vec<Ref> = (0..p.len()).map(|i| make::edge_between(model, p[i], p[(i + 1) % p.len()]).unwrap()).collect();
        let wire = make::wire(model, &edges).unwrap();
        make::planar_face(model, wire).unwrap()
    }

    /// A square along a straight spine, its frames pointing at a guide that turns a quarter
    /// round the spine: the square turns with it (a twisted prism, of the square's volume
    /// all the same), its corner at (1, 0) ending at (0, 1).
    #[test]
    fn a_guide_turns_the_profile() {
        let mut model = Model::new();
        let square = polygon_xy(&mut model, &[(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)]);
        let spine = make::edge_between(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 10.0)).unwrap();
        // (A quarter turn of a helix about the spine, as a B-spline.)
        let points: Vec<Point> = (0..=32).map(|i| { let a = FRAC_PI_2 * i as f64 / 32.0; Point::new(2.0 * a.cos(), 2.0 * a.sin(), 10.0 * i as f64 / 32.0) }).collect();
        let helix = crate::geometry::fit::interpolate(&points, false, 1e-9).unwrap();
        let guide = make::edge_from_curve(&mut model, Curve::BSpline(helix)).unwrap();
        let options = PipeOptions { guide: Some(Guide::Wire { wire: guide, curvilinear: true }), ..Default::default() };
        let swept = pipe_with(&mut model, square, spine, &options).unwrap();
        assert!(validity::check(&model, swept.shape).is_valid());
        let volume = properties::volume(&model, swept.shape).mass;
        assert!((volume - 20.0).abs() < 1e-3 * 20.0, "{volume}");
        let &(_, _, last) = swept.ends().first().unwrap();
        let corner = model.refs_below(&last, Kind::Vertex).unwrap().iter().map(|v| shapes::point_of(&model, v).unwrap()).min_by(|a, b| a.distance(Point::new(0.0, 1.0, 10.0)).total_cmp(&b.distance(Point::new(0.0, 1.0, 10.0)))).unwrap();
        assert!(corner.distance(Point::new(0.0, 1.0, 10.0)) < 1e-4, "{corner:?}");
    }

    /// A valid solid of about `volume` (to 1e-5) whose tight box is `bounds` (to 1e-4).
    #[track_caller]
    fn assert_valid_solid_near(model: &Model, shape: Ref, volume: f64, bounds: [f64; 6]) {
        assert!(validity::check(model, shape).is_valid());
        let v = properties::volume(model, shape).mass;
        assert!((v - volume).abs() <= 1e-5 * volume, "{v} vs {volume}");
        let b = properties::tight_bounding_box(model, shape);
        let got = [b.min.x, b.min.y, b.min.z, b.max.x, b.max.y, b.max.z];
        assert!(got.iter().zip(bounds).all(|(g, e)| (g - e).abs() <= 1e-4), "{got:?} vs {bounds:?}");
    }

    /// A round tube about a spine (its profile square to it, centred on it) holds its
    /// cross-section times the spine's length (Pappus), whatever the spine: a volume found
    /// from its surface fitted through hundreds of sections, with as many knot spans.
    #[test]
    fn a_round_tube_holds_its_section_times_its_length() {
        use crate::geometry::curve::Circle;
        use crate::math::Frame;
        let mut model = Model::new();
        let points: Vec<Point> = [0.0, 0.3, 0.5, 2.0, 2.2, 4.5, 5.0, 7.5, 7.6, 8.0].iter().map(|&t: &f64| Point::new(10.0 * t, 6.0 * (0.7 * t).sin(), 0.4 * t * t)).collect();
        let spine = crate::geometry::fit::interpolate(&points, false, 1e-9).unwrap();
        let (_, d) = Curve::BSpline(spine.clone()).d1(spine.knots()[0]);
        let edge = make::edge_from_curve(&mut model, Curve::BSpline(spine)).unwrap();
        let radius = 1.5;
        let frame = Frame::new(points[0], Direction::from_vector(d), Direction::from_vector(d.cross(Vector::new(0.0, 0.0, 1.0))));
        let circle = make::edge_from_curve(&mut model, Curve::Circle(Circle::new(frame, radius))).unwrap();
        let wire = make::wire(&mut model, &[circle]).unwrap();
        let disc = make::planar_face(&mut model, wire).unwrap();
        let swept = pipe(&mut model, disc, edge).unwrap();
        let length = properties::length(&model, edge).mass;
        let v = properties::volume(&model, swept.shape).mass;
        let exact = PI * radius * radius * length;
        assert!((v - exact).abs() <= 1e-6 * exact, "{v} vs {exact} ({:e})", (v - exact) / exact);
    }

    /// A fixed frame carries a rectangle by translations alone, corrected square to the
    /// frame's direction first: along an arc, the rectangle turned to face X sweeps its area
    /// times how far the arc goes along X.
    #[test]
    fn a_fixed_frame_translates_the_profile() {
        let mut model = Model::new();
        let rect = polygon_xy(&mut model, &[(-0.5, -0.25), (0.5, -0.25), (0.5, 0.25), (-0.5, 0.25)]);
        let arc = Curve::Circle(Circle::new(Frame::new(Point::new(2.0, 0.0, 0.0), -Direction::Y, Direction::X), 2.0));
        let spine = make::edge_from_curve_range(&mut model, arc, PI / 2.0, PI).unwrap();
        let spine = make::wire(&mut model, &[spine]).unwrap();
        let options = PipeOptions { correction: true, guide: Some(Guide::Fixed(Direction::X)), ..Default::default() };
        let swept = pipe_with(&mut model, rect, spine, &options).unwrap();
        assert!(validity::check(&model, swept.shape).is_valid());
        let (a, b) = {
            let (a, b) = shapes::ends_of(&model, &model.refs_below(&spine, Kind::Edge).unwrap()[0]).unwrap();
            (shapes::point_of(&model, &a).unwrap(), shapes::point_of(&model, &b).unwrap())
        };
        let volume = properties::volume(&model, swept.shape).mass;
        let expected = 0.5 * (b.x - a.x).abs();
        assert!((volume - expected).abs() < 1e-4 * expected, "{volume} {expected}");
        for (_, first, last) in swept.ends() {
            for f in [first, last] {
                let n = match shapes::placed_surface_of(&model, f).unwrap() { Surface::Plane(p) => p.normal(), other => panic!("{other:?}") };
                assert!(n.dot(Direction::X).abs() > 1.0 - 1e-9, "{n:?}");
            }
        }
        // (The sides swept by the edges along Z lie in the planes y = ±0.25: planes.)
        assert_eq!(surfaces(&model, swept.shape).iter().filter(|s| **s == "plane").count(), 4);
    }

    /// A profile off a straight spine, its plane meeting the spine's end: it stands there,
    /// and sweeps back from it (the spine's start carrying it below its plane).
    #[test]
    fn a_profile_standing_at_the_spine_end_sweeps_back() {
        let mut model = Model::new();
        let square = polygon_xy(&mut model, &[(4.0, 4.0), (5.0, 4.0), (5.0, 5.0), (4.0, 5.0)]);
        let spine = make::edge_between(&mut model, Point::new(0.0, -3.0, -3.0), Point::ORIGIN).unwrap();
        let swept = pipe(&mut model, square, spine).unwrap();
        let b = properties::bounding_box(&model, swept.shape);
        assert!((b.min.z + 3.0).abs() < 1e-6 && b.max.z.abs() < 1e-6, "{b:?}");
        assert!((b.min.y - 1.0).abs() < 1e-6 && (b.max.y - 5.0).abs() < 1e-6, "{b:?}");
    }

    /// A square swept through to a larger one: each edge of either sweeps one side, the
    /// first section's caps its first and last faces.
    #[test]
    fn sweeps_through_sections_record_their_sides_and_caps() {
        let mut model = Model::new();
        let spine = make::edge_between(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 1.0)).unwrap();
        let square = |model: &mut Model, h: f64, z: f64| {
            let p = [(-h, -h), (h, -h), (h, h), (-h, h)].map(|(x, y)| Point::new(x, y, z));
            let edges: Vec<Ref> = (0..4).map(|i| make::edge_between(model, p[i], p[(i + 1) % 4]).unwrap()).collect();
            make::wire(model, &edges).unwrap()
        };
        let (small, large) = (square(&mut model, 0.5, 0.0), square(&mut model, 1.0, 1.0));
        let swept = pipe_through_with(&mut model, &[(small, PipeOptions::default()), (large, PipeOptions::default())], spine, true, None).unwrap();
        let faces = shapes::distinct(&model, &swept.shape, Kind::Face).unwrap();
        assert_eq!(faces.len(), 6);
        for (a, b) in shapes::distinct(&model, &small, Kind::Edge).unwrap().into_iter().zip(shapes::distinct(&model, &large, Kind::Edge).unwrap()) {
            let (sa, sb) = (swept.generated(a), swept.generated(b));
            assert_eq!(sa.len(), 1);
            assert_eq!(sa, sb);
            assert!(faces.iter().any(|f| f.id == sa[0].id));
        }
        let &(source, first, last) = swept.ends().first().unwrap();
        assert_eq!(source, small.id);
        assert!((properties::area(&model, first).mass - 1.0).abs() < 1e-9);
        assert!((properties::area(&model, last).mass - 4.0).abs() < 1e-9);
    }

    #[test]
    fn extruded_polygon_is_a_prism() {
        // An L-shaped profile (area 3) in the XZ plane, extruded straight and slanted:
        // volume = area x height.
        for v in [Vector::new(0.0, 2.0, 0.0), Vector::new(1.0, 2.0, 0.5), Vector::new(0.0, -2.0, 0.0)] {
            let mut model = Model::new();
            let face = polygon(&mut model, &[(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 2.0), (0.0, 2.0)]);
            let solid = extrude(&mut model, face, v).unwrap().shape;
            assert_valid_solid(&model, solid, 6.0);
            assert_eq!(surfaces(&model, solid), vec!["plane"; 8]);
        }
    }

    /// An extruded face's history: it closes the start itself, its copy moved along the
    /// extrusion closes the end, and each of its edges sweeps one of the side faces.
    #[test]
    fn extrusions_record_their_ends_and_sides() {
        let mut model = Model::new();
        let face = polygon(&mut model, &[(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)]);
        let v = Vector::new(0.0, 3.0, 0.0);
        let swept = extrude(&mut model, face, v).unwrap();
        let &(source, first, last) = swept.ends().first().unwrap();
        assert_eq!(source, face.id);
        assert_eq!(first.id, face.id);
        let (a, b) = (properties::area(&model, first).center_of_mass, properties::area(&model, last).center_of_mass);
        assert!((b - a - v).length() < 1e-9, "{a:?} {b:?}");
        let faces = shapes::distinct(&model, &swept.shape, Kind::Face).unwrap();
        for edge in shapes::distinct(&model, &face, Kind::Edge).unwrap() {
            let sides = swept.generated(edge);
            assert_eq!(sides.len(), 1);
            assert!(faces.iter().any(|f| f.id == sides[0].id));
            // (Its copy at the end: the edge moved along the extrusion.)
            let &(_, copy) = swept.copies().iter().find(|(n, _)| *n == edge.id).unwrap();
            let (a, b) = (properties::length(&model, edge).center_of_mass, properties::length(&model, copy).center_of_mass);
            assert!((b - a - v).length() < 1e-9);
        }
    }

    #[test]
    fn placed_profiles() {
        // A profile moved by a placement sweeps the same solid as the profile built there.
        let t = Transform::rotation(Axis::new(Point::new(1.0, 2.0, 0.0), Direction::Z), 0.7)
            * Transform::translation(Vector::new(3.0, 0.0, 1.0));
        let mut model = Model::new();
        let face = polygon(&mut model, &[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0)]);
        let placed = face.placed(&t);
        // The unit square (in the XZ plane, 1 to 2 from the Z axis) swept along its normal
        // makes a 1 x 1 x 2 box; revolved about the Z axis, a ring of volume 2π·1.5.
        let prism = extrude(&mut model, placed, Vector::new(0.0, 2.0, 0.0).transformed(&t)).unwrap().shape;
        assert_valid_solid(&model, prism, 2.0);
        let ring = revolve(&mut model, placed, Axis::Z.transformed(&t), TAU).unwrap().shape;
        assert_valid_solid(&model, ring, 3.0 * PI);
        assert_eq!(ring.placement, Some(t));
    }

    #[test]
    fn extruded_disc_is_a_cylinder() {
        let mut model = Model::new();
        let circle = make::edge_from_curve(
            &mut model,
            Curve::Circle(Circle::new(Frame::new(Point::ORIGIN, Direction::Z, Direction::X), 2.0)),
        )
        .unwrap();
        let wire = make::wire(&mut model, &[circle]).unwrap();
        let disc = make::planar_face(&mut model, wire).unwrap();
        let solid = extrude(&mut model, disc, Vector::new(0.0, 0.0, 3.0)).unwrap().shape;
        assert_valid_solid(&model, solid, 12.0 * PI);
        assert_eq!(surfaces(&model, solid), vec!["cylinder", "plane", "plane"]);
        let area = properties::area(&model, solid).mass;
        assert!((area - (8.0 * PI + 12.0 * PI)).abs() < 1e-9, "{area}");
    }

    #[test]
    fn extruded_vertex_and_wire() {
        let mut model = Model::new();
        let p = make::vertex(&mut model, Point::new(1.0, 2.0, 3.0));
        let edge = extrude(&mut model, p, Vector::new(0.0, 0.0, 4.0)).unwrap().shape;
        assert_eq!(shapes::range_of(&model, &edge).unwrap(), (0.0, 4.0));
        let (a, b) = shapes::ends_of(&model, &edge).unwrap();
        assert_eq!(shapes::point_of(&model, &b).unwrap() - shapes::point_of(&model, &a).unwrap(), Vector::new(0.0, 0.0, 4.0));
        let face = polygon(&mut model, &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]);
        let outer = model.face(id_of::<FaceId>(&face).unwrap()).unwrap().loops()[0];
        let wire = Ref::to(model.wire_from_loop(outer).unwrap());
        let shell = extrude(&mut model, wire, Vector::new(0.0, 3.0, 0.0)).unwrap().shape;
        // The square lies in the XZ plane: swept along Y its four sides make a tube.
        assert!((properties::area(&model, shell).mass - 12.0).abs() < 1e-9);
        assert!(extrude(&mut model, face, Vector::ZERO).is_err());
    }

    #[test]
    fn rectangle_sweeps_a_ring() {
        for angle in [TAU, FRAC_PI_2, 4.0] {
            let mut model = Model::new();
            let face = polygon(&mut model, &[(2.0, 0.0), (3.0, 0.0), (3.0, 1.0), (2.0, 1.0)]);
            let solid = revolve(&mut model, face, Axis::Z, angle).unwrap().shape;
            assert_valid_solid(&model, solid, 5.0 * PI * angle / TAU);
            let mut expected = vec!["cylinder", "cylinder", "plane", "plane"];
            if angle < TAU {
                expected.extend(["plane", "plane"]);
            }
            expected.sort();
            assert_eq!(surfaces(&model, solid), expected, "angle {angle}");
        }
    }

    #[test]
    fn triangle_on_the_axis_sweeps_a_cone() {
        for angle in [TAU, 1.0] {
            let mut model = Model::new();
            let face = polygon(&mut model, &[(0.0, 0.0), (2.0, 0.0), (0.0, 3.0)]);
            let solid = revolve(&mut model, face, Axis::Z, angle).unwrap().shape;
            assert_valid_solid(&model, solid, 4.0 * PI * angle / TAU);
            assert!(surfaces(&model, solid).contains(&"cone"));
        }
    }

    #[test]
    fn a_segment_starting_next_to_the_axis_sweeps_a_cone() {
        // A segment starting a few tolerances off the axis, in the plane through it: a cone
        // whose first axis runs along the segment, not along the start's own offset (a
        // direction of noise), the same as the segment starting on the axis sweeps.
        let axis = Axis::new(Point::new(31.0, -14.2174568, 11.0391998), Direction::X);
        let end = Point::new(36.0, -13.7913627, 10.9402049);
        let mut areas = Vec::new();
        for off in [0.0, 6e-7] {
            let mut model = Model::new();
            let edge = make::edge_between(&mut model, axis.origin + Vector::new(0.0, off, 0.0), end).unwrap();
            let wire = make::wire(&mut model, &[edge]).unwrap();
            let face = revolve(&mut model, wire, axis, 0.431).unwrap().shape;
            assert!(crate::validity::check(&model, face).is_valid());
            assert_eq!(surfaces(&model, face), ["cone"]);
            areas.push(properties::area(&model, face).mass);
        }
        assert!((areas[0] - areas[1]).abs() < 1e-5, "{areas:?}");
    }

    #[test]
    fn faces_meeting_on_the_axis_get_their_own_degenerate_edges() {
        // Two cones meet at the origin: each has its own degenerate edge there.
        let mut model = Model::new();
        let face = polygon(&mut model, &[(0.0, 0.0), (2.0, 1.0), (1.0, 2.0)]);
        let solid = revolve(&mut model, face, Axis::Z, TAU).unwrap().shape;
        assert_valid_solid(&model, solid, 3.0 * PI);
        let degenerate: Vec<_> = model
            .below::<EdgeId>(solid.id)
            .unwrap()
            .into_iter()
            .filter(|&e| model.edge(e).unwrap().is_degenerate())
            .collect();
        assert_eq!(degenerate.len(), 2);
        let faces: Vec<FaceId> = model.below(solid.id).unwrap();
        for &e in &degenerate {
            let users = faces.iter().filter(|&&f| model.below::<EdgeId>(f).unwrap().contains(&e));
            assert_eq!(users.count(), 1);
        }
    }

    #[test]
    fn half_disc_sweeps_a_sphere() {
        let mut model = Model::new();
        let r = 2.0;
        let arc = make::edge_from_curve_range(
            &mut model,
            Curve::Circle(Circle::new(Frame::new(Point::ORIGIN, Direction::NEG_Y, Direction::X), r)),
            -FRAC_PI_2,
            FRAC_PI_2,
        )
        .unwrap();
        let (bottom, top) = {
            let e = model.edge(id_of::<EdgeId>(&arc).unwrap()).unwrap();
            (Ref::to(e.start()), Ref::to(e.end()))
        };
        let axis_edge = make::edge(&mut model, top, bottom).unwrap();
        let wire = make::wire(&mut model, &[arc, axis_edge]).unwrap();
        let face = face_on_plane(&mut model, wire, Plane::new(Point::ORIGIN, Direction::NEG_Y));
        let solid = revolve(&mut model, face, Axis::Z, TAU).unwrap().shape;
        assert_valid_solid(&model, solid, 4.0 / 3.0 * PI * r * r * r);
        assert_eq!(surfaces(&model, solid), ["sphere"], "a full revolution has no caps");
    }

    #[test]
    fn circle_sweeps_a_torus() {
        for angle in [TAU, FRAC_PI_2] {
            let mut model = Model::new();
            let frame = Frame::new(Point::new(5.0, 0.0, 0.0), Direction::Y, Direction::X);
            let circle = make::edge_from_curve(&mut model, Curve::Circle(Circle::new(frame, 1.0))).unwrap();
            let wire = make::wire(&mut model, &[circle]).unwrap();
            let face = face_on_plane(&mut model, wire, Plane::from_frame(frame));
            let solid = revolve(&mut model, face, Axis::Z, angle).unwrap().shape;
            assert_valid_solid(&model, solid, 10.0 * PI * PI * angle / TAU);
            assert!(surfaces(&model, solid).contains(&"torus"));
        }
    }

    #[test]
    fn negative_angle_revolves_the_other_way() {
        let mut model = Model::new();
        let face = polygon(&mut model, &[(2.0, 0.0), (3.0, 0.0), (3.0, 1.0), (2.0, 1.0)]);
        let solid = revolve(&mut model, face, Axis::Z, -1.0).unwrap().shape;
        assert_valid_solid(&model, solid, 5.0 * PI / TAU);
        let center = properties::volume(&model, solid).center_of_mass;
        assert!(center.y < 0.0, "{center:?}");
    }

    #[test]
    fn vertex_and_edge_profiles() {
        let mut model = Model::new();
        let v = make::vertex(&mut model, Point::new(3.0, 0.0, 1.0));
        let sweep = revolve(&mut model, v, Axis::Z, FRAC_PI_2).unwrap();
        let (curve, first, last) = shapes::curve_of(&model, &sweep.shape).unwrap().unwrap();
        assert!(curve.point(last).distance(Point::new(0.0, 3.0, 1.0)) <= 1e-12);
        assert!(curve.point(first).distance(Point::new(3.0, 0.0, 1.0)) <= 1e-12);
        assert_eq!(sweep.generated(v), [sweep.shape]);

        // A slanted segment sweeps a conical band: Pappus' area 2π·d·L.
        let e = make::edge_between(&mut model, Point::new(1.0, 0.0, 0.0), Point::new(2.0, 0.0, 1.0)).unwrap();
        let face = revolve(&mut model, e, Axis::Z, TAU).unwrap().shape;
        assert!(validity::check(&model, face).problems.is_empty());
        assert_eq!(surfaces(&model, face), ["cone"]);
        let area = properties::area(&model, face).mass;
        assert!((area - TAU * 1.5 * 2f64.sqrt()).abs() <= 1e-9, "{area}");
    }

    #[test]
    fn invalid_angles_are_rejected() {
        let mut model = Model::new();
        let v = make::vertex(&mut model, Point::new(1.0, 0.0, 0.0));
        assert!(revolve(&mut model, v, Axis::Z, 0.0).is_err());
        assert!(revolve(&mut model, v, Axis::Z, 7.0).is_err());
        assert!(revolve(&mut model, v, Axis::Z, f64::NAN).is_err());
    }

    /// A bow tie, its loop crossing itself, has no region to extrude: refused.
    #[test]
    fn a_profile_crossing_itself_is_refused() {
        let mut model = Model::new();
        let p: Vec<Point> = [(0.0, 0.0), (4.0, 0.0), (0.0, 4.0), (4.0, 4.0)].iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect();
        let edges: Vec<Ref> = (0..4).map(|i| make::edge_between(&mut model, p[i], p[(i + 1) % 4]).unwrap()).collect();
        let wire = make::wire(&mut model, &edges).unwrap();
        let bow = make::face_bounded_on(&mut model, Surface::Plane(Plane::new(Point::ORIGIN, Direction::Z)), &[wire]).unwrap();
        assert!(extrude(&mut model, bow, Vector::new(0.0, 0.0, 4.0)).is_err());
    }

    /// A loop running back over itself without crossing: down a spike of no width and up it
    /// again (its sides split at other points), on to a small triangle, and back along the top
    /// over its own way out, round the rectangle 3..10 x 0..10. It winds once round the
    /// rectangle and the triangles (2, 10), (3, 9), (3, 10) and (0, 10), (0, 9), (1, 10), never
    /// the other way or twice, so it bounds them: 71 by the height, on a plane placed off
    /// the axes (where its pieces along one line meet within rounding, any way round).
    #[test]
    fn a_profile_running_back_over_itself_is_swept() {
        let points = [
            (0.0, 10.0), (0.0, 7.0), (0.0, 4.0), (0.0, 1.0), (0.0, 2.5), (0.0, 5.5), (0.0, 9.0), (1.0, 10.0), (2.0, 10.0), (3.0, 9.0),
            (3.0, 0.0), (10.0, 0.0), (10.0, 10.0), (4.0, 10.0), (2.5, 10.0),
        ];
        for frame in [Frame::new(Point::ORIGIN, Direction::Z, Direction::X), Frame::new(Point::new(-22.0 / 3.0, 3.1, 100.0 / 7.0), Direction::new(1.0, 2.0, 3.0), Direction::new(3.0, 0.0, -1.0))] {
            let mut model = Model::new();
            let p: Vec<Point> = points.iter().map(|&(x, y)| frame.origin() + Vector::from(frame.x()) * x + Vector::from(frame.y()) * y).collect();
            let edges: Vec<Ref> = (0..p.len()).map(|i| make::edge_between(&mut model, p[i], p[(i + 1) % p.len()]).unwrap()).collect();
            let wire = make::wire(&mut model, &edges).unwrap();
            let face = face_on_plane(&mut model, wire, Plane::from_frame(frame));
            let solid = extrude(&mut model, face, Vector::from(frame.z()) * 2.0).unwrap().shape;
            let volume = properties::volume(&model, solid).mass;
            assert!((volume - 142.0).abs() <= 1e-9 * 142.0, "{volume}");
        }
    }

    /// A 4 x 4 square with a 1 x 1 hole: inside it, the plate with its hole, 15 by the height;
    /// outside it, refused (a hole outside the profile is no hole of it). Two holes crossing
    /// each other inside it are swept as they stand (a boolean after resolves them).
    #[test]
    fn a_hole_outside_its_profile_is_refused() {
        {
            let mut model = Model::new();
            let square = |model: &mut Model, lo: [f64; 2], hi: [f64; 2], ccw: bool| {
                let mut p: Vec<Point> = [(lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1]), (lo[0], hi[1])].iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect();
                if !ccw {
                    p.reverse();
                }
                let edges: Vec<Ref> = (0..4).map(|i| make::edge_between(model, p[i], p[(i + 1) % 4]).unwrap()).collect();
                make::wire(model, &edges).unwrap()
            };
            let outer = square(&mut model, [0.0, 0.0], [4.0, 4.0], true);
            let a = square(&mut model, [1.0, 1.0], [2.5, 2.5], false);
            let b = square(&mut model, [2.0, 1.5], [3.0, 3.0], false);
            let face = make::face_bounded_on(&mut model, Surface::Plane(Plane::new(Point::ORIGIN, Direction::Z)), &[outer, a, b]).unwrap();
            assert!(extrude(&mut model, face, Vector::new(0.0, 0.0, 2.0)).is_ok());
        }
        for (at, inside) in [(1.5, true), (6.0, false)] {
            let mut model = Model::new();
            let square = |model: &mut Model, lo: f64, hi: f64, ccw: bool| {
                let mut p: Vec<Point> = [(lo, lo), (hi, lo), (hi, hi), (lo, hi)].iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect();
                if !ccw {
                    p.reverse();
                }
                let edges: Vec<Ref> = (0..4).map(|i| make::edge_between(model, p[i], p[(i + 1) % 4]).unwrap()).collect();
                make::wire(model, &edges).unwrap()
            };
            let outer = square(&mut model, 0.0, 4.0, true);
            let hole = square(&mut model, at, at + 1.0, false);
            let face = make::face_bounded_on(&mut model, Surface::Plane(Plane::new(Point::ORIGIN, Direction::Z)), &[outer, hole]).unwrap();
            let result = extrude(&mut model, face, Vector::new(0.0, 0.0, 2.0));
            assert_eq!(result.is_ok(), inside, "{result:?}");
            if let Ok(s) = result {
                assert!((properties::volume(&model, s.shape).mass - 30.0).abs() < 1e-9);
            }
        }
    }

    /// A rectangle 2 high from `x0` to 3 out along x, revolved about z by `angle`: from the axis
    /// on, a cylinder of radius 3 (π·9·2) or its sector; reaching 1 across the axis, each side
    /// turned on its own and the two joined, a quarter turn a quarter of the cylinder of radius 3
    /// with a quarter of that of radius 1 on the axis's other side ((π/4)·(9 + 1)·2), half a turn
    /// half of each; a whole turn, its sides sweeping over each other, refused.
    #[test]
    fn a_profile_across_its_axis_turns_each_side_on_its_own() {
        let mut model = Model::new();
        let face = polygon(&mut model, &[(-1.0, 0.0), (3.0, 0.0), (3.0, 2.0), (-1.0, 2.0)]);
        assert!(revolve(&mut model, face, Axis::Z, TAU).is_err());
        for (x0, angle, expected) in [(0.0, TAU, PI * 9.0 * 2.0), (-1.0, FRAC_PI_2, FRAC_PI_2 / 2.0 * 10.0 * 2.0), (-1.0, PI, PI / 2.0 * 10.0 * 2.0)] {
            let mut model = Model::new();
            let face = polygon(&mut model, &[(x0, 0.0), (3.0, 0.0), (3.0, 2.0), (x0, 2.0)]);
            let result = revolve(&mut model, face, Axis::Z, angle);
            assert!(validity::check(&model, result.as_ref().unwrap().shape).is_valid());
            let v = properties::volume(&model, result.unwrap().shape).mass;
            assert!((v - expected).abs() < 1e-9 * expected, "{x0} {angle}: {v} against {expected}");
        }
    }

    /// A disc swept along a line, a quarter turn of radius 5 and a line: up to the bend's
    /// radius built (its volume, by Pappus, the disc's area times the path), past it refused,
    /// as the sweep would cross itself at the bend's axis.
    #[test]
    fn a_profile_wider_than_the_bend_it_is_swept_round_is_refused() {
        use crate::geometry::curve::Circle;
        use crate::math::Direction;
        let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X);
        let disc = |model: &mut Model, r: f64| {
            let edge = crate::make::edge_from_curve_range(model, Curve::Circle(Circle::new(frame, r)), 0.0, std::f64::consts::TAU).unwrap();
            let wire = crate::make::wire(model, &[edge]).unwrap();
            crate::make::planar_face(model, wire).unwrap()
        };
        for (r, fits) in [(2.5, true), (4.99, true), (5.01, false)] {
            let mut model = Model::new();
            let face = disc(&mut model, r);
            let quarter = std::f64::consts::FRAC_PI_2;
            let up = crate::make::edge_between(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 10.0)).unwrap();
            let bend = Circle::new(Frame::new(Point::new(5.0, 0.0, 10.0), Direction::Y, -Direction::X), 5.0);
            let arc = crate::make::edge_from_curve_range(&mut model, Curve::Circle(bend), 0.0, quarter).unwrap();
            let on = crate::make::edge_between(&mut model, Point::new(5.0, 0.0, 15.0), Point::new(15.0, 0.0, 15.0)).unwrap();
            let spine = crate::make::wire(&mut model, &[up, arc, on]).unwrap();
            let swept = pipe(&mut model, face, spine);
            assert_eq!(swept.is_ok(), fits, "{r}: {:?}", swept.as_ref().err());
            if let Ok(s) = swept {
                let expected = std::f64::consts::PI * r * r * (20.0 + 5.0 * quarter);
                let v = properties::volume(&model, s.shape).mass;
                assert!((v - expected).abs() < 1e-6 * expected, "{v}, not {expected}");
            }
        }
    }
}
