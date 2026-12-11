//! Sweeping a profile through space: extrusion, revolution and pipes.
//!
//! The dimension goes up by one: a vertex sweeps an edge, an edge a face, a face a solid.
//! [`cut_by_motion`] sweeps a solid: a blank less everything a tool passes through as it moves
//! rigidly.

mod corner;
mod corrected;
mod frenet;
mod guide;
pub(crate) mod guide_wire;
mod draft;
mod evolved;
pub use evolved::{evolved, EvolvedOptions};
pub(crate) use evolved::interior_point;
use evolved::joined;
pub use draft::extrude_drafted;
mod middle;
mod motion;
pub use motion::{cut_by_motion, screw_extrude, Blank, MeridianPiece, Motion, MotionStep, Tool};
mod pipe;
mod section;
mod solid;
pub use solid::{cut, solid, Carriage, RigidMotion};
pub(crate) use solid::helix_arc;
pub use middle::middle_path;
mod pipe_shell;
// (For the guide-plane trihedron, not wired in yet.)
#[cfg_attr(not(test), allow(dead_code))]
mod plan_func;
mod skeleton;
mod tube;
mod trihedra;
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
use crate::topology::{EdgeId, FaceId, Model, NodeId, NodeKind, Orientation, Shape, VertexId, WireId};

/// The result of a sweep, with the history linking profile sub-shapes to what they swept.
#[derive(Debug, Clone, PartialEq)]
pub struct Sweep {
    pub shape: Shape,
    generated: Vec<(NodeId, Vec<Shape>)>,
    /// Each profile face's first and last faces in the result (the face itself, closing the
    /// start, and its copy closing the end), where the sweep made them.
    ends: Vec<(NodeId, Shape, Shape)>,
    /// Each profile edge and vertex with its copy at the end (an extrusion's).
    copies: Vec<(NodeId, Shape)>,
}

impl Sweep {
    /// The same sweep with every resulting shape moved by `t`.
    fn moved(self, t: &Transform) -> Sweep {
        let generated = self.generated.into_iter().map(|(n, s)| (n, s.iter().map(|s| s.moved(t)).collect())).collect();
        let ends = self.ends.into_iter().map(|(n, a, b)| (n, a.moved(t), b.moved(t))).collect();
        let copies = self.copies.into_iter().map(|(n, c)| (n, c.moved(t))).collect();
        Sweep { shape: self.shape.moved(t), generated, ends, copies }
    }

    /// The shapes swept by `input` (a sub-shape of the profile); empty if `input` is not
    /// part of the profile.
    pub fn generated(&self, input: Shape) -> Vec<Shape> {
        self.generated.iter().filter(|(node, _)| *node == input.node).flat_map(|(_, s)| s.clone()).collect()
    }

    /// Every profile sub-shape (by node) with the shapes it swept.
    pub fn history(&self) -> &[(NodeId, Vec<Shape>)] {
        &self.generated
    }

    /// Each profile face (by node) with the result's first and last faces made from it.
    pub fn ends(&self) -> &[(NodeId, Shape, Shape)] {
        &self.ends
    }

    /// Each profile edge and vertex (by node) with its copy at the end of an extrusion.
    pub fn copies(&self) -> &[(NodeId, Shape)] {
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
#[doc(alias = "BRepPrimAPI_MakePrism")]
pub fn extrude(model: &mut Model, profile: Shape, v: Vector) -> Result<Sweep> {
    if !(v.length() > tolerance::LINEAR) || !v.length().is_finite() {
        return Err(Error::InvalidInput(format!("extrusion vector must be non-zero, got {v:?}")));
    }
    if profile.placement != Transform::IDENTITY {
        // Sweep the shape where it is defined, then place the result like the profile.
        let local = v.transformed(&profile.placement.inverse());
        let sweep = extrude(model, Shape { placement: Transform::IDENTITY, ..profile }, local)?;
        return Ok(sweep.moved(&profile.placement));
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
        NodeKind::Vertex => {
            let vertex = VertexId::from_index(profile.node.index);
            x.check(vertex)?;
            Shape::from(x.vertex_path(vertex)?)
        }
        NodeKind::Edge => {
            let edge = EdgeId::from_index(profile.node.index);
            x.check(edge)?;
            let (face, orientation) =
                x.edge_face(edge)?.ok_or_else(|| Error::InvalidInput("a degenerate edge sweeps nothing".into()))?;
            Shape { orientation: orientation.compose(profile.orientation), ..Shape::from(face) }
        }
        NodeKind::Wire => {
            let wire = WireId::from_index(profile.node.index);
            x.check(wire)?;
            let shell = x.model.new_empty(NodeKind::Shell);
            let coedges = x.model[wire].coedges.clone();
            for coedge in coedges {
                let c = &x.model[coedge];
                let (edge, orientation) = (c.edge, c.orientation.compose(profile.orientation));
                if let Some((face, canonical)) = x.edge_face(edge)? {
                    x.model.add(shell, Shape { orientation: canonical.compose(orientation), ..Shape::from(face) })?;
                }
            }
            shell
        }
        NodeKind::Face => {
            let face = FaceId::from_index(profile.node.index);
            x.check(face)?;
            x.face_solid(face, profile.orientation)?
        }
        // A compound: each of its parts swept, as a compound.
        NodeKind::Compound => {
            let parts: Vec<Shape> = x.model.children(profile).collect();
            let compound = x.model.new_empty(NodeKind::Compound);
            let (mut generated, mut ends, mut copies) = (Vec::new(), Vec::new(), Vec::new());
            for part in parts {
                let sweep = extrude(x.model, part, v)?;
                generated.extend(sweep.generated);
                ends.extend(sweep.ends);
                copies.extend(sweep.copies);
                x.model.add(compound, sweep.shape)?;
            }
            return Ok(Sweep { shape: compound, generated, ends, copies });
        }
        // A shell: each of its faces swept into a solid, those of neighbouring faces sharing
        // the face their common edge sweeps, as a compsolid (as OCCT's).
        NodeKind::Shell => {
            let faces: Vec<Shape> = x.model.children(profile).collect();
            let out = x.model.new_empty(NodeKind::CompSolid);
            for f in faces {
                let face = FaceId::try_from(f.node).map_err(|_| Error::InvalidInput("a shell holds faces".into()))?;
                x.check(face)?;
                let solid = x.face_solid(face, f.orientation.compose(profile.orientation))?;
                x.model.add(out, solid)?;
            }
            out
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
/// turns with the tangent and no more; off a planar spine this differs from OCCT's corrected
/// Frenet frame, by design): along a straight spine the profile is
/// translated, along a circular arc it turns about the arc's axis, along other curves its
/// faces sweep B-spline surfaces.
#[doc(alias = "BRepOffsetAPI_MakePipe")]
pub fn pipe(model: &mut Model, profile: Shape, spine: Shape) -> Result<Sweep> {
    pipe_framed(model, profile, spine, &PipeOptions::default())
}

/// [`pipe`], the profile carried in the spine's Frenet frame where `options.frenet` (turning
/// with its principal normal, as about a helix's axis; where the spine runs straight,
/// turning no more than its tangent), or as `options.guide` turns it.
fn pipe_framed(model: &mut Model, profile: Shape, spine: Shape, options: &PipeOptions) -> Result<Sweep> {
    use crate::geometry::ParametricCurve;
    let pieces = spine_pieces(model, spine)?;
    let framing = framing(model, spine, &pieces, options)?;
    // (Along a single line or arc, OCCT's trihedra are its Frenet frame: an extrusion or a
    // revolution.)
    // (Not twisted: a twist turns the profile about the line or the arc as it goes.)
    if let ([piece], pipe::Framing::Frenet(_) | pipe::Framing::Corrected(_), true) = (&pieces[..], &framing, options.twist == 0.0) {
        let (curve, first, last) = (&piece.curve, piece.first, piece.last);
        // (From the profile carried back to the spine's start from where it stands on it,
        // as the pipe carries it: by OCCT's placement an end, or another point along it.)
        let at = || -> Result<f64> {
            let (_, s) = pipe::section_placement(model, profile, &pieces)?;
            Ok(first + (last - first) * s)
        };
        match curve {
            Curve::Line(_) => {
                let back = curve.point(first) - curve.point(at()?);
                return extrude(model, profile.moved(&Transform::translation(back)), curve.point(last) - curve.point(first));
            }
            Curve::Circle(c) => {
                let axis = c.frame().z_axis();
                let axis = if last >= first { axis } else { Axis::new(axis.origin, -axis.direction) };
                let back = Transform::rotation(axis, -(at()? - first).abs());
                return revolve(model, profile.moved(&back), axis, (last - first).abs());
            }
            _ => {}
        }
    }
    if profile.placement != Transform::IDENTITY {
        // Sweep the shape where it is defined, then place the result like the profile.
        let inverse = profile.placement.inverse();
        let local: Vec<pipe::SpinePiece> = pieces.iter().map(|p| pipe::SpinePiece { curve: p.curve.transformed(&inverse), first: p.first, last: p.last, gap: p.gap }).collect();
        let local_options = PipeOptions { guide: options.guide.map(|g| g.moved(&inverse)), ..*options };
        let framing = self::framing(model, spine.moved(&inverse), &local, &local_options)?;
        let sweep = pipe::pipe_along(model, Shape { placement: Transform::IDENTITY, ..profile }, &local, &framing, options.twist)?;
        return Ok(sweep.moved(&profile.placement));
    }
    pipe::pipe_along(model, profile, &pieces, &framing, options.twist)
}

/// The frames `options` carry a profile in along the spine's `pieces`.
fn framing(model: &Model, spine: Shape, pieces: &[pipe::SpinePiece], options: &PipeOptions) -> Result<pipe::Framing> {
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
        Some(Guide::Discrete) => pipe::Framing::Discrete(pieces.iter().map(|p| trihedra::DiscreteLaw::new(&p.curve, p.first, p.last)).collect::<Result<_>>()?),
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
pub fn frenet_frames(curve: &Curve, first: f64, last: f64, fractions: &[f64]) -> Vec<(Vector, Vector)> {
    let law = corrected::FrenetLaw::new(curve, first, last);
    fractions.iter().map(|&f| law.at_fraction(f)).collect()
}

/// The guided frames (by curvilinear abscissa, else by planes square to the spine) along
/// each edge of `spine` towards `guide`, at fractions `fractions` of each edge's way:
/// tangent and normal. For checking the laws.
#[doc(hidden)]
pub fn guided_frames(model: &Model, spine: Shape, guide: Shape, curvilinear: bool, fractions: &[f64]) -> Result<Vec<Vec<(Vector, Vector)>>> {
    let pieces = spine_pieces(model, spine)?;
    let laws = guide::GuideFraming::new(model, spine, &pieces, guide, curvilinear)?;
    (0..pieces.len()).map(|k| fractions.iter().map(|&f| laws.at_fraction(k, f)).collect()).collect()
}

/// The edges of a pipe's spine, in order, each run in the direction the spine takes it.
fn spine_pieces(model: &Model, spine: Shape) -> Result<Vec<pipe::SpinePiece>> {
    let edges: Vec<Shape> = match spine.kind() {
        NodeKind::Edge => vec![spine],
        NodeKind::Wire => model.explore(spine, NodeKind::Edge).collect(),
        kind => return Err(Error::InvalidInput(format!("a pipe's spine is an edge or a wire, not a {kind:?}"))),
    };
    let mut pieces = Vec::with_capacity(edges.len());
    // (The vertex each edge starts at and the one it ends at, as it runs.)
    let ends = |edge: Shape| model.edge_vertices(edge);
    let mut previous_end = None;
    let first_start = edges.first().map(|&e| ends(e).0);
    for edge in edges {
        let (curve, first, last) = model.edge_curve(edge).ok_or_else(|| Error::InvalidInput("a pipe's spine has no curve".into()))?;
        let (first, last) = if edge.orientation == Orientation::Reversed { (last, first) } else { (first, last) };
        let (start, end) = ends(edge);
        let gap = match previous_end {
            Some::<Shape>(v) if v.node == start.node => model.tolerance(start),
            _ => 0.0,
        };
        previous_end = Some(end);
        pieces.push(pipe::SpinePiece { curve, first, last, gap });
    }
    // (A wire closing on the vertex it starts at: the first piece's start may lie as far
    // from the last's end.)
    if let (Some(start), Some(end), true) = (first_start, previous_end, pieces.len() > 1) {
        if start.node == end.node {
            pieces[0].gap = model.tolerance(start);
        }
    }
    Ok(pieces)
}

/// What turns a pipe's profile about its spine, in place of the spine alone.
#[doc(alias = "BRepOffsetAPI_MakePipeShell::SetMode")]
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Guide {
    /// A wire (or edge) the profile keeps facing: the frame's second axis points from the
    /// spine's point to the guide's point dividing its length as the spine's point divides
    /// the spine's (`curvilinear`), else where the plane square to the spine there meets
    /// the guide.
    #[doc(alias = "GeomFill_GuideTrihedronAC")]
    Wire { wire: Shape, curvilinear: bool },
    /// No turning at all: the profile carried along the spine by translations alone, the
    /// frame's first axis this direction (what `correction` turns the profile square to).
    #[doc(alias = "GeomFill_Fixed")]
    Fixed(Direction),
    /// The spine's Frenet frame turned about the tangent so that its binormal is this
    /// direction (the tangent turned square to it where the spine is not).
    #[doc(alias = "GeomFill_ConstantBiNormal")]
    Binormal(Direction),
    /// A frame carried along the spine from sample to sample (ten per stretch of the spine's
    /// curve where it is smooth) by the least rotations taking each tangent onto the next,
    /// and between samples from the one before: no turning about the tangent but what the
    /// samples make. Lines and conics keep their Frenet frame.
    #[doc(alias = "GeomFill_DiscreteTrihedron")]
    Discrete,
}

impl Guide {
    fn moved(self, t: &Transform) -> Guide {
        match self {
            Guide::Wire { wire, curvilinear } => Guide::Wire { wire: wire.moved(t), curvilinear },
            Guide::Fixed(d) => Guide::Fixed(d.transformed(t)),
            Guide::Binormal(d) => Guide::Binormal(d.transformed(t)),
            Guide::Discrete => Guide::Discrete,
        }
    }
}

/// How a pipe places its profile on the spine, beyond keeping it where it is.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PipeOptions {
    /// Moves the profile onto the spine: its point nearest the spine's start to where the
    /// profile stands on the spine.
    #[doc(alias = "WithContact")]
    pub contact: bool,
    /// Turns the profile about its centre to be square to the spine there.
    #[doc(alias = "WithCorrection")]
    pub correction: bool,
    /// Carries the profile in the spine's Frenet frame (see [`pipe`]'s frame otherwise).
    #[doc(alias = "BRepOffsetAPI_MakePipeShell::SetMode")]
    pub frenet: bool,
    /// What else turns the profile (in place of `frenet`).
    pub guide: Option<Guide>,
    /// A turn of the profile about the spine's tangent on top of its frame's, growing evenly
    /// with arc length from none at the spine's start to this (radians, right-handed about
    /// the tangent) at its end: kentron's own, OCCT's pipes having none. For [`pipe_with`].
    pub twist: f64,
}

/// [`pipe`], the profile first placed on the spine as `options` say.
#[doc(alias = "BRepOffsetAPI_MakePipeShell")]
pub fn pipe_with(model: &mut Model, profile: Shape, spine: Shape, options: &PipeOptions) -> Result<Sweep> {
    if !options.contact && !options.correction {
        return pipe_framed(model, profile, spine, options);
    }
    let pieces = spine_pieces(model, spine)?;
    let placing = placing(model, profile, spine, &pieces, options)?;
    pipe_framed(model, profile.moved(&placing), spine, options)
}

/// How a pipe goes round a corner of its spine (where the tangent jumps).
#[doc(alias = "BRepBuilderAPI_TransitionMode")]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Corner {
    /// The profile is carried on unturned (and the pipe's surfaces are not cut or filled):
    /// what [`pipe`] does.
    #[default]
    #[doc(alias = "BRepBuilderAPI_Transformed")]
    Unturned,
    /// The profile turns with the spine, and the sweeps on either side meet in the plane
    /// bisecting the corner.
    #[doc(alias = "BRepBuilderAPI_RightCorner")]
    Mitred,
    /// The profile turns with the spine, turned about the corner to fill its outside.
    #[doc(alias = "BRepBuilderAPI_RoundCorner")]
    Rounded,
}

/// [`pipe_with`], going round the spine's corners as `corner` says: the profile turned at
/// each by the least rotation taking the tangent before it onto the tangent after it. A
/// face sweeps a solid, a closed planar wire the shell bounding the solid its face would
/// sweep, less the ends. Along lines and arcs for mitred corners.
#[doc(alias = "BRepOffsetAPI_MakePipeShell::SetTransitionMode")]
pub fn pipe_cornered(model: &mut Model, profile: Shape, spine: Shape, options: &PipeOptions, corner: Corner) -> Result<Shape> {
    Ok(pipe_cornered_noting(model, profile, spine, options, corner)?.0)
}

/// [`pipe_cornered`], with whether a round corner's trimming failed: the pieces left whole
/// there, carried on past where they cross (as OCCT's, BRepFill_TrimShellCorner not done).
pub(super) fn pipe_cornered_noting(model: &mut Model, profile: Shape, spine: Shape, options: &PipeOptions, corner: Corner) -> Result<(Shape, bool)> {
    if corner == Corner::Unturned {
        return Ok((pipe_with(model, profile, spine, options)?.shape, false));
    }
    if options.twist != 0.0 {
        return Err(Error::InvalidInput("a twisted pipe turning at its spine's corners".into()));
    }
    let pieces = spine_pieces(model, spine)?;
    let placing = placing(model, profile, spine, &pieces, options)?;
    corner::pipe_cornered(model, profile.moved(&placing), &pieces, corner)
}

/// Sweeps several `sections` (wires of as many edges, or vertices, each placed as its
/// options say) along `spine`: each section seen in the spine's frame where it stands,
/// the sections blended along the spine (linearly between them, carried on past the first
/// and the last) and carried by its frame. A shell, or with `solid` a solid closed by
/// planar faces at the ends.
#[doc(alias = "BRepOffsetAPI_MakePipeShell")]
pub fn pipe_through(model: &mut Model, sections: &[(Shape, PipeOptions)], spine: Shape, solid: bool) -> Result<Shape> {
    pipe_through_with(model, sections, spine, solid, None).map(|s| s.shape)
}

/// A pipe from `first` to `last`, both sections given where the spine starts: `last`
/// carried by the spine's frame to its end, the sections then blended along it (as OCCT's
/// pipe surface of an evolving section is). A shell.
#[doc(alias = "GeomFill_Pipe")]
pub fn pipe_evolving(model: &mut Model, first: Shape, last: Shape, spine: Shape) -> Result<Shape> {
    let pieces = spine_pieces(model, spine)?;
    // (The default trihedron: the rotation-minimizing one.)
    let framing = framing(model, spine, &pieces, &PipeOptions::default())?;
    let (motion, _) = pipe::motions(&pieces, 64, (0, 0.0), &framing)?;
    let to_end = *motion.last().and_then(|m| m.transforms.last()).ok_or_else(|| Error::InvalidInput("a pipe needs a spine".into()))?;
    let options = PipeOptions::default();
    pipe_through(model, &[(first, options), (last.moved(&to_end), options)], spine, false)
}

/// [`pipe_through`], the frames turned by `guide` (if any), with its history: the faces
/// each section edge swept (or part of one, where sections were split to match), and the
/// first section's (as a profile face's) first and last faces, the caps of a solid.
pub fn pipe_through_with(model: &mut Model, sections: &[(Shape, PipeOptions)], spine: Shape, solid: bool, guide: Option<Guide>) -> Result<Sweep> {
    if sections.iter().any(|(_, o)| o.twist != 0.0) {
        return Err(Error::InvalidInput("a twist is for a pipe of one profile".into()));
    }
    let pieces = spine_pieces(model, spine)?;
    // (In Frenet's frame if the sections say so.)
    let frenet = sections.iter().any(|(_, o)| o.frenet);
    let framing = framing(model, spine, &pieces, &PipeOptions { guide, frenet, ..Default::default() })?;
    // (Each section corrected square to the guide's fixed direction, where it has one.)
    let sections: Vec<(Shape, PipeOptions)> = sections.iter().map(|&(s, o)| (s, PipeOptions { guide: guide.or(o.guide), ..o })).collect();
    pipe_shell::pipe_shell(model, &sections, spine, &pieces, solid, &framing)
}

/// The motion placing `profile` on the spine as `options` say (contact, correction).
fn placing(model: &Model, profile: Shape, spine: Shape, pieces: &[pipe::SpinePiece], options: &PipeOptions) -> Result<Transform> {
    use crate::geometry::ParametricCurve;
    let mut placing = Transform::IDENTITY;
    if !options.contact && !options.correction {
        return Ok(placing);
    }
    let (k, s) = pipe::section_placement(model, profile, pieces)?;
    let piece = &pieces[k];
    let t = piece.first + (piece.last - piece.first) * s;
    let (at, d) = piece.curve.d1(t);
    // (Square to the trihedron law's tangent there, as `GeomFill_SectionPlacement` turns
    // it: the spine's but where a guide, a fixed direction or a binormal turns it.)
    let tangent = match options.guide {
        Some(Guide::Fixed(d)) => Vector::from(d),
        Some(Guide::Wire { .. } | Guide::Binormal(_)) => framing(model, spine, pieces, options)?.frame(pieces, k, s)?.0,
        _ if piece.last < piece.first => -d,
        _ => d,
    };
    let tangent = tangent * (1.0 / tangent.length());
    let (center, normal) = pipe::profile_axis(model, profile);
    if options.correction {
        if let Some(n) = normal {
            let axis = n.cross(tangent);
            if axis.length() > ANGULAR {
                let angle = n.dot(tangent).clamp(-1.0, 1.0).acos();
                placing = Transform::rotation(Axis::new(center, Direction::from_vector(axis)), angle);
            }
        }
    }
    if options.contact {
        // The profile's point nearest the spine's start, moved to where it stands.
        let start = pieces[0].curve.point(pieces[0].first);
        let mut nearest = (f64::INFINITY, center);
        for e in model.explore(profile, NodeKind::Edge).collect::<Vec<_>>() {
            if let Some((c, a, b)) = model.edge_curve(e) {
                for i in 0..=200 {
                    let p = c.point(a + (b - a) * i as f64 / 200.0);
                    // (Of points equally near, the last: where it is a tie, OCCT's choice
                    // comes down to rounding; this one matches its results.)
                    if p.distance(start) <= nearest.0 {
                        nearest = (p.distance(start), p);
                    }
                }
            }
        }
        if model.explore(profile, NodeKind::Edge).next().is_none() {
            nearest = (0.0, center);
        }
        let p = nearest.1.transformed(&placing);
        placing = Transform::translation(at - p) * placing;
    }
    Ok(placing)
}

/// Sweeps `profile` around `axis` by `angle` (radians). Where possible the swept surfaces
/// are recognized as elementary ones (a circle revolved about a coplanar axis gives a
/// torus, not a general surface of revolution).
#[doc(alias = "BRepPrimAPI_MakeRevol")]
///
/// A vertex sweeps an edge (a circular arc, or a degenerate edge if it lies on the axis),
/// an edge a face, a wire a shell and a face a solid. A partial revolution of a face is
/// closed by the profile itself at the start and by a rotated copy at the end; a full one
/// has no caps (the swept faces close on themselves along seams). Edges lying on
/// the axis sweep nothing. A negative angle revolves the other way. A shell sweeps a
/// compsolid (a solid for each face, sharing the faces their common edges sweep), a
/// compound a compound of its parts' sweeps.
pub fn revolve(model: &mut Model, profile: Shape, axis: Axis, angle: f64) -> Result<Sweep> {
    if !(angle.is_finite() && angle != 0.0 && angle.abs() <= TAU + tolerance::PARAMETRIC) {
        return Err(Error::InvalidInput(format!("revolution angle must be non-zero and at most 2π in size, got {angle}")));
    }
    let (axis, angle) =
        if angle < 0.0 { (Axis::new(axis.origin, -axis.direction), -angle) } else { (axis, angle.min(TAU)) };
    if profile.placement != Transform::IDENTITY {
        // Sweep the shape where it is defined, then place the result like the profile.
        let local = axis.transformed(&profile.placement.inverse());
        let sweep = revolve(model, Shape { placement: Transform::IDENTITY, ..profile }, local, angle)?;
        return Ok(sweep.moved(&profile.placement));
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
            for face in model.unique_subshapes(half, NodeKind::Face) {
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
    if profile.kind() == NodeKind::Wire {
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
        NodeKind::Vertex => {
            let vertex = VertexId::from_index(profile.node.index);
            r.check(vertex)?;
            Shape::from(r.vertex_path(vertex)?)
        }
        NodeKind::Edge => {
            let edge = EdgeId::from_index(profile.node.index);
            r.check(edge)?;
            let (face, orientation) = r
                .edge_face(edge)?
                .ok_or_else(|| Error::InvalidInput("the edge lies on the axis".into()))?;
            Shape { orientation: orientation.compose(profile.orientation), ..Shape::from(face) }
        }
        NodeKind::Wire => {
            let wire = WireId::from_index(profile.node.index);
            r.check(wire)?;
            let shell = r.model.new_empty(NodeKind::Shell);
            let coedges = r.model[wire].coedges.clone();
            for coedge in coedges {
                let c = &r.model[coedge];
                let (edge, orientation) = (c.edge, c.orientation.compose(profile.orientation));
                if let Some((face, canonical)) = r.edge_face(edge)? {
                    r.model.add(shell, Shape { orientation: canonical.compose(orientation), ..Shape::from(face) })?;
                }
            }
            shell
        }
        NodeKind::Face => {
            let face = FaceId::from_index(profile.node.index);
            r.check(face)?;
            r.face_solid(face, profile.orientation)?
        }
        // A shell: each of its faces swept into a solid, those of neighbouring faces sharing
        // the face their common edge sweeps, as a compsolid (as OCCT's).
        NodeKind::Shell => {
            let faces: Vec<Shape> = r.model.children(profile).collect();
            let out = r.model.new_empty(NodeKind::CompSolid);
            for f in faces {
                let face = FaceId::try_from(f.node).map_err(|_| Error::InvalidInput("a shell holds faces".into()))?;
                r.check(face)?;
                let solid = r.face_solid(face, f.orientation.compose(profile.orientation))?;
                r.model.add(out, solid)?;
            }
            out
        }
        // A compound: each of its parts swept, as a compound.
        NodeKind::Compound => {
            let parts: Vec<Shape> = r.model.children(profile).collect();
            let compound = r.model.new_empty(NodeKind::Compound);
            let (mut generated, mut ends, mut copies) = (Vec::new(), Vec::new(), Vec::new());
            for part in parts {
                let sweep = revolve(r.model, part, axis, angle)?;
                generated.extend(sweep.generated);
                ends.extend(sweep.ends);
                copies.extend(sweep.copies);
                r.model.add(compound, sweep.shape)?;
            }
            return Ok(Sweep { shape: compound, generated, ends, copies });
        }
        kind => return Err(Error::InvalidInput(format!("revolving a {kind:?}"))),
    };
    let generated = std::mem::take(&mut r.generated);
    let (ends, copies) = (std::mem::take(&mut r.ends), std::mem::take(&mut r.copies));
    Ok(Sweep { shape, generated, ends, copies })
}

/// Why `profile`, a face to sweep, has no region to sweep: a loop of it crosses itself, as a
/// bow tie does (OCCT's `BRepCheck_SelfIntersectingWire`), or a hole lies wholly outside its
/// outer loop (`BRepCheck_InvalidImbricationOfWires`). `None` for other faces and for shapes
/// other than faces. (OCCT's sweeps take such a face as it is and make an invalid solid of
/// it, which its checker then finds. Holes crossing the outline or one another are swept as
/// OCCT sweeps them, the booleans after resolving them, as CadQuery models rely on.)
pub(crate) fn profile_fault(model: &Model, profile: Shape) -> Option<String> {
    if profile.kind() != NodeKind::Face {
        return None;
    }
    // (Or an edge runs round its closed curve more than once, over itself.)
    let laps = |e: Shape| model.edge_curve(e).is_some_and(|(curve, first, last)| curve.period().is_some_and(|p| (last - first).abs() > p * (1.0 + 1e-9)));
    if model.unique_subshapes(profile, NodeKind::Edge).into_iter().any(laps) || !crate::validity::self_crossing_loops(model, profile).is_empty() {
        return Some("a profile whose loop crosses itself".into());
    }
    if !crate::validity::holes_outside(model, profile).is_empty() {
        return Some("a profile with a hole outside it".into());
    }
    None
}

/// Points along the edges bounding `profile`, `per_edge` intervals along each.
pub(crate) fn boundary_points(model: &Model, profile: Shape, per_edge: usize) -> Vec<Point> {
    let mut points = Vec::new();
    for edge in model.unique_subshapes(profile, NodeKind::Edge) {
        let Some((curve, first, last)) = model.edge_curve(Shape { orientation: Orientation::Forward, ..edge }) else { continue };
        let n = if matches!(curve, Curve::Line(_)) { 1 } else { per_edge };
        points.extend((0..=n).map(|i| curve.point(first + (last - first) * i as f64 / n as f64)));
    }
    points
}

/// Whether the face `profile` lies on both sides of `axis` in its plane, the axis lying in
/// that plane: its revolution about the axis would pass through itself. (The profile of a
/// solid of revolution lies in a half-plane the axis bounds; it may touch the axis. OCCT's
/// `BRepPrimAPI_MakeRevol` does not look, and makes a solid passing through itself.)
pub(crate) fn crosses_axis(model: &Model, profile: Shape, axis: Axis) -> bool {
    if profile.kind() != NodeKind::Face {
        return false;
    }
    let Some(Surface::Plane(plane)) = model.surface(profile) else { return false };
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
fn halves_about_axis(model: &mut Model, face: Shape, axis: Axis) -> Result<[Shape; 2]> {
    let Some(Surface::Plane(plane)) = model.surface(face) else {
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
fn split_at_axis(model: &mut Model, wire: Shape, axis: Axis) -> Result<Option<Shape>> {
    let z = Vector::from(axis.direction);
    let radial = |v: Vector| v - z * v.dot(z);
    let edges: Vec<Shape> = model.explore(wire, NodeKind::Edge).collect();
    // Where each edge crosses the axis (its parameter there), if it does.
    let mut crossings = Vec::with_capacity(edges.len());
    for &e in &edges {
        let crossing = match model.edge_curve(e) {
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
                if e.orientation == Orientation::Reversed {
                    parts.extend([second.reversed(), first.reversed()]);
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
    faces: HashMap<EdgeId, Option<(FaceId, Orientation)>>,
    generated: Vec<(NodeId, Vec<Shape>)>,
    ends: Vec<(NodeId, Shape, Shape)>,
    copies: Vec<(NodeId, Shape)>,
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
    // the edge's range, as OCCT's BRepSweep_Rotation trims the basis it turns: a curve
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
    fn check<T: crate::topology::Node>(&self, id: crate::topology::Id<T>) -> Result<()> {
        self.model.get(id).map(|_| ()).ok_or_else(|| Error::InvalidInput(format!("no {id:?}")))
    }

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
        self.model[v].point
    }

    fn edge_vertices(&self, e: EdgeId) -> (VertexId, VertexId) {
        let edge = &self.model[e];
        (self.model[edge.start].vertex, self.model[edge.end].vertex)
    }

    fn record(&mut self, input: impl Into<NodeId>, output: Shape) {
        self.generated.push((input.into(), vec![output]));
    }

    /// The vertex at the end of the revolution (the same one for a full revolution or a
    /// vertex on the axis).
    fn end_vertex(&mut self, v: VertexId) -> VertexId {
        if self.full || self.on_axis(self.point(v)) {
            return v;
        }
        if let Some(&end) = self.end_vertices.get(&v) {
            return end;
        }
        let p = self.point(v).transformed(&self.rotation);
        let end = self.model.add_vertex(p, self.model[v].tolerance);
        self.end_vertices.insert(v, end);
        self.copies.push((v.into(), Shape::from(end)));
        end
    }

    /// The arc swept by a vertex (degenerate on the axis), from it to its end copy,
    /// parametrized by the rotation angle. Arcs are shared by the faces meeting along them;
    /// a degenerate edge is not: like OCCT's `BRepPrimAPI_MakeRevol`, each call (each face)
    /// gets its own, as a degenerate edge shared by several faces is not valid.
    fn vertex_path(&mut self, v: VertexId) -> Result<EdgeId> {
        if let Some(&e) = self.vertex_paths.get(&v) {
            return Ok(e);
        }
        let p = self.point(v);
        let end = self.end_vertex(v);
        let tol = self.tolerance();
        // (At least the vertex's tolerance, as OCCT's sweeps give the edges they generate.)
        let edge_tol = self.model[v].tolerance.max(tol);
        let edge = self.model.add_edge(v, end, edge_tol)?;
        let (center, radial) = self.radial(p);
        if let Some(x) = Direction::try_from_vector(radial).filter(|_| radial.length() > tol) {
            let circle = Circle::new(Frame::new(center, self.axis.direction, x), radial.length());
            self.model.set_edge_curve(edge.into(), Curve::Circle(circle), edge_tol)?;
            self.model.set_edge_range(edge.into(), 0.0, self.angle)?;
            self.vertex_paths.insert(v, edge);
        }
        self.record(v, edge.into());
        Ok(edge)
    }

    /// True for a straight edge lying on the axis (it sweeps nothing).
    fn is_on_axis(&self, e: EdgeId) -> bool {
        let (a, b) = self.edge_vertices(e);
        let straight = matches!(self.model.get(self.model[e].curve).map(|s| &s.curve), Some(Curve::Line(_)));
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
        let (a, b) = (self.end_vertex(a), self.end_vertex(b));
        let tol = self.model[e].tolerance;
        let end = self.model.add_edge(a, b, tol)?;
        if let Some(slot) = self.model.get(self.model[e].curve) {
            let (curve, first, last) = (slot.curve.transformed(&self.rotation), slot.first, slot.last);
            self.model.set_edge_curve(end.into(), curve, tol)?;
            self.model.set_edge_range(end.into(), first, last)?;
        }
        self.end_edges.insert(e, end);
        self.copies.push((e.into(), Shape::from(end)));
        Ok(end)
    }

    /// The surface swept by `curve`, parametrized as described at [`SweptSurface`].
    fn swept_surface(&self, curve: &Curve, first: f64, last: f64) -> SweptSurface {
        turned_surface(self.axis, curve, first, last)
    }

    /// The face swept by an edge, with the orientation that makes its normal the sweep's
    /// `∂u × ∂v` (u the angle, v the edge's parameter); `None` for an edge on the axis or
    /// a degenerate edge.
    fn edge_face(&mut self, e: EdgeId) -> Result<Option<(FaceId, Orientation)>> {
        if let Some(&face) = self.faces.get(&e) {
            return Ok(face);
        }
        let Some(slot) = self.model.get(self.model[e].curve).cloned() else {
            self.faces.insert(e, None);
            return Ok(None);
        };
        if self.is_on_axis(e) {
            self.faces.insert(e, None);
            return Ok(None);
        }
        let (curve, a, b) = (slot.curve, slot.first, slot.last);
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
        let mut uses: Vec<(EdgeId, Orientation, Option<(Curve2, f64, f64)>)> = Vec::new();
        let surface = match &swept {
            SweptSurface::Ruled { surface, v0, sigma } => {
                let v = |t: f64| v0 + sigma * t;
                uses.push((start_path, Orientation::Forward, Some((line((0.0, v(a)), (1.0, 0.0)), 0.0, angle))));
                uses.push((end_edge, Orientation::Forward, Some((line((angle, *v0), (0.0, *sigma)), a, b))));
                uses.push((end_path, Orientation::Reversed, Some((line((0.0, v(b)), (1.0, 0.0)), 0.0, angle))));
                uses.push((e, Orientation::Reversed, Some((line((0.0, *v0), (0.0, *sigma)), a, b))));
                surface.clone()
            }
            SweptSurface::Planar(plane) => {
                // On a plane, pcurves follow from the 3D curves; arcs of vertices on the axis
                // collapse to points and are left out. A full revolution gives an annulus
                // (or a disc) bounded by the two circles alone, as separate wires: like OCCT,
                // no seam on a plane.
                let mut boundary = vec![(start_path, Orientation::Forward)];
                if !self.full {
                    boundary.push((end_edge, Orientation::Forward));
                }
                boundary.push((end_path, Orientation::Reversed));
                if !self.full {
                    boundary.push((e, Orientation::Reversed));
                }
                for (edge, orientation) in boundary {
                    if let Some(slot) = self.model.get(self.model[edge].curve) {
                        let pcurve = project::analytic_pcurve(&slot.curve, plane).expect("edge in the plane");
                        uses.push((edge, orientation, Some((pcurve, slot.first, slot.last))));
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
            uses.reverse();
            for u in &mut uses {
                u.1 = u.1.reversed();
            }
            Orientation::Reversed
        } else {
            Orientation::Forward
        };
        let tol = self.tolerance();
        let face = self.model.new_empty(NodeKind::Face);
        self.model.set_face_surface(face, surface, tol)?;
        // One loop, or one wire per circle for a full planar sweep.
        let separate = self.full && matches!(swept, SweptSurface::Planar(_));
        let loops: Vec<Vec<_>> = if separate { uses.into_iter().map(|u| vec![u]).collect() } else { vec![uses] };
        for uses in loops {
            let mut coedges = Vec::with_capacity(uses.len());
            for (edge, orientation, pcurve) in uses {
                let coedge = self.model.add_coedge(edge, orientation)?;
                if let Some((curve, first, last)) = pcurve {
                    self.model.set_pcurve_with_range(coedge, curve, first, last)?;
                }
                coedges.push(coedge);
            }
            let wire = self.model.add_wire(&coedges)?;
            self.model.add(face, wire.into())?;
        }
        let id = FaceId::from_index(face.node.index);
        self.faces.insert(e, Some((id, canonical)));
        self.record(e, Shape { orientation: canonical, ..face });
        Ok(Some((id, canonical)))
    }

    /// The solid swept by a face used with `orientation`.
    fn face_solid(&mut self, face: FaceId, orientation: Orientation) -> Result<Shape> {
        let shell = self.model.new_empty(NodeKind::Shell);
        // A partial revolution is closed by the profile at its start and a rotated copy at
        // its end; a full one needs no caps (the profile's edges become seams).
        if !self.full {
            self.model.add(shell, Shape { orientation, ..Shape::from(face) })?;
        }
        let wire_uses = self.model[face].wires.clone();
        let mut end_wires = Vec::new();
        for wire_use in wire_uses {
            let (wire, wire_orientation) = (self.model[wire_use].wire, self.model[wire_use].orientation);
            let coedges = self.model[wire].coedges.clone();
            let mut end_coedges = Vec::new();
            for coedge in coedges {
                let (edge, coedge_orientation) = (self.model[coedge].edge, self.model[coedge].orientation);
                let used = coedge_orientation.compose(wire_orientation).compose(orientation);
                if let Some((side, canonical)) = self.edge_face(edge)? {
                    self.model.add(shell, Shape { orientation: canonical.compose(used), ..Shape::from(side) })?;
                }
                if !self.full {
                    let end = self.end_edge(edge)?;
                    let copy = self.model.add_coedge(end, coedge_orientation)?;
                    if let Some((pcurve, first, last)) = self.model.effective_pcurve(coedge) {
                        self.model.set_pcurve_with_range(copy, pcurve, first, last)?;
                    }
                    end_coedges.push(copy);
                }
            }
            end_wires.push((end_coedges, wire_orientation));
        }
        if !self.full {
            // The rotated copy of the face closes the end, facing the other way.
            let tol = self.model[face].tolerance;
            let surface = self.model.face_surface(face).expect("face with a surface").transformed(&self.rotation);
            let end_face = self.model.new_empty(NodeKind::Face);
            self.model.set_face_surface(end_face, surface, tol)?;
            for (coedges, wire_orientation) in end_wires {
                let wire = self.model.add_wire(&coedges)?;
                self.model.add(end_face, Shape { orientation: wire_orientation, ..Shape::from(wire) })?;
            }
            self.model.add(shell, Shape { orientation: orientation.reversed(), ..end_face })?;
            self.ends.push((face.into(), Shape::from(face), end_face));
        }
        // Orient the shell so that the solid has a positive volume.
        let volume = properties::closed_shell_volume(self.model, shell);
        let solid = self.model.new_empty(NodeKind::Solid);
        self.model.add(solid, if volume < 0.0 { shell.reversed() } else { shell })?;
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
    faces: HashMap<EdgeId, Option<(FaceId, Orientation)>>,
    generated: Vec<(NodeId, Vec<Shape>)>,
    ends: Vec<(NodeId, Shape, Shape)>,
    copies: Vec<(NodeId, Shape)>,
}

impl Extruder<'_> {
    fn check<T: crate::topology::Node>(&self, id: crate::topology::Id<T>) -> Result<()> {
        self.model.get(id).map(|_| ()).ok_or_else(|| Error::InvalidInput(format!("no {id:?}")))
    }

    fn point(&self, v: VertexId) -> Point {
        self.model[v].point
    }

    fn edge_vertices(&self, e: EdgeId) -> (VertexId, VertexId) {
        let edge = &self.model[e];
        (self.model[edge.start].vertex, self.model[edge.end].vertex)
    }

    fn record(&mut self, input: impl Into<NodeId>, output: Shape) {
        self.generated.push((input.into(), vec![output]));
    }

    /// The translated copy of a vertex.
    fn end_vertex(&mut self, v: VertexId) -> VertexId {
        if let Some(&end) = self.end_vertices.get(&v) {
            return end;
        }
        let tol = self.model[v].tolerance;
        let end = self.model.add_vertex(self.point(v) + self.v, tol);
        self.end_vertices.insert(v, end);
        self.copies.push((v.into(), Shape::from(end)));
        end
    }

    /// The straight edge swept by a vertex, from it to its copy, parametrized by length.
    fn vertex_path(&mut self, v: VertexId) -> Result<EdgeId> {
        if let Some(&e) = self.vertex_paths.get(&v) {
            return Ok(e);
        }
        let end = self.end_vertex(v);
        // (At least the vertex's tolerance, as OCCT's sweeps give the edges they generate.)
        let tol = self.model[v].tolerance.max(tolerance::LINEAR);
        let edge = self.model.add_edge(v, end, tol)?;
        let line = Line::new(self.point(v), Direction::from_vector(self.v));
        self.model.set_edge_curve(edge.into(), Curve::Line(line), tol)?;
        self.model.set_edge_range(edge.into(), 0.0, self.v.length())?;
        self.vertex_paths.insert(v, edge);
        self.record(v, edge.into());
        Ok(edge)
    }

    /// The translated copy of an edge.
    fn end_edge(&mut self, e: EdgeId) -> Result<EdgeId> {
        if let Some(&end) = self.end_edges.get(&e) {
            return Ok(end);
        }
        let (a, b) = self.edge_vertices(e);
        let (a, b) = (self.end_vertex(a), self.end_vertex(b));
        let tol = self.model[e].tolerance;
        let end = self.model.add_edge(a, b, tol)?;
        if let Some(slot) = self.model.get(self.model[e].curve) {
            let (curve, first, last) = (slot.curve.transformed(&self.translation), slot.first, slot.last);
            self.model.set_edge_curve(end.into(), curve, tol)?;
            self.model.set_edge_range(end.into(), first, last)?;
        }
        self.end_edges.insert(e, end);
        self.copies.push((e.into(), Shape::from(end)));
        Ok(end)
    }

    /// The face swept by an edge, with the orientation that makes its normal
    /// `v × (edge tangent)`; `None` for a degenerate edge. A straight edge sweeps a plane
    /// (u along the edge, v across), a circle swept along its axis a cylinder (u the
    /// circle's angle, v the height).
    fn edge_face(&mut self, e: EdgeId) -> Result<Option<(FaceId, Orientation)>> {
        if let Some(&face) = self.faces.get(&e) {
            return Ok(face);
        }
        let Some(slot) = self.model.get(self.model[e].curve).cloned() else {
            self.faces.insert(e, None);
            return Ok(None);
        };
        let (curve, a, b) = (slot.curve, slot.first, slot.last);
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
        let path = |t: f64| (line((t + u0, 0.0), (du / len, dv / len)), 0.0, len);
        let mut uses: Vec<(EdgeId, Orientation, (Curve2, f64, f64))> = vec![
            (e, Orientation::Forward, (line((u0, 0.0), (1.0, 0.0)), a, b)),
            (end_path, Orientation::Forward, path(b)),
            (end_edge, Orientation::Reversed, (line((u0 + du, dv), (1.0, 0.0)), a, b)),
            (start_path, Orientation::Reversed, path(a)),
        ];
        // Counter-clockwise in (u, v) when the copy is on the +v side.
        if dv < 0.0 {
            uses.reverse();
            for u in &mut uses {
                u.1 = u.1.reversed();
            }
        }
        let (_, dp) = curve.d1(0.5 * (a + b));
        let (_, su, sv) = surface.d1(0.5 * (a + b) + u0, 0.0);
        let canonical = if self.v.cross(dp).dot(su.cross(sv)) < 0.0 { Orientation::Reversed } else { Orientation::Forward };
        let face = self.model.new_empty(NodeKind::Face);
        self.model.set_face_surface(face, surface, tolerance::LINEAR)?;
        let mut coedges = Vec::with_capacity(uses.len());
        for (edge, orientation, (pcurve, first, last)) in uses {
            let coedge = self.model.add_coedge(edge, orientation)?;
            self.model.set_pcurve_with_range(coedge, pcurve, first, last)?;
            coedges.push(coedge);
        }
        let wire = self.model.add_wire(&coedges)?;
        self.model.add(face, wire.into())?;
        let id = FaceId::from_index(face.node.index);
        self.faces.insert(e, Some((id, canonical)));
        self.record(e, Shape { orientation: canonical, ..face });
        Ok(Some((id, canonical)))
    }

    /// The solid swept by a face used with `orientation`: the face, the faces its edges
    /// sweep, and its translated copy.
    fn face_solid(&mut self, face: FaceId, orientation: Orientation) -> Result<Shape> {
        let shell = self.model.new_empty(NodeKind::Shell);
        self.model.add(shell, Shape { orientation, ..Shape::from(face) })?;
        let wire_uses = self.model[face].wires.clone();
        let mut end_wires = Vec::new();
        for wire_use in wire_uses {
            let (wire, wire_orientation) = (self.model[wire_use].wire, self.model[wire_use].orientation);
            let coedges = self.model[wire].coedges.clone();
            let mut end_coedges = Vec::new();
            for coedge in coedges {
                let (edge, coedge_orientation) = (self.model[coedge].edge, self.model[coedge].orientation);
                let used = coedge_orientation.compose(wire_orientation).compose(orientation);
                if let Some((side, canonical)) = self.edge_face(edge)? {
                    self.model.add(shell, Shape { orientation: canonical.compose(used), ..Shape::from(side) })?;
                }
                let end = self.end_edge(edge)?;
                let copy = self.model.add_coedge(end, coedge_orientation)?;
                if let Some((pcurve, first, last)) = self.model.effective_pcurve(coedge) {
                    self.model.set_pcurve_with_range(copy, pcurve, first, last)?;
                }
                end_coedges.push(copy);
            }
            end_wires.push((end_coedges, wire_orientation));
        }
        // The translated copy of the face closes the end, facing the other way.
        let tol = self.model[face].tolerance;
        let surface = self.model.face_surface(face).expect("face with a surface").transformed(&self.translation);
        let end_face = self.model.new_empty(NodeKind::Face);
        self.model.set_face_surface(end_face, surface, tol)?;
        for (coedges, wire_orientation) in end_wires {
            let wire = self.model.add_wire(&coedges)?;
            self.model.add(end_face, Shape { orientation: wire_orientation, ..Shape::from(wire) })?;
        }
        self.model.add(shell, Shape { orientation: orientation.reversed(), ..end_face })?;
        // Orient the shell so that the solid has a positive volume.
        let volume = properties::closed_shell_volume(self.model, shell);
        let solid = self.model.new_empty(NodeKind::Solid);
        self.model.add(solid, if volume < 0.0 { shell.reversed() } else { shell })?;
        self.record(face, solid);
        self.ends.push((face.into(), Shape::from(face), end_face));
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

    /// A planar face through the points (x, 0, z), in order.
    fn polygon(model: &mut Model, points: &[(f64, f64)]) -> Shape {
        let vertices: Vec<Shape> = points.iter().map(|&(x, z)| make::vertex(model, Point::new(x, 0.0, z))).collect();
        let edges: Vec<Shape> = (0..vertices.len())
            .map(|i| make::edge(model, vertices[i], vertices[(i + 1) % vertices.len()]).unwrap())
            .collect();
        let wire = make::wire(model, &edges).unwrap();
        let p: Vec<Point> = points.iter().map(|&(x, z)| Point::new(x, 0.0, z)).collect();
        let normal = (p[1] - p[0]).cross(p[2] - p[1]);
        face_on_plane(model, wire, Plane::new(p[0], Direction::from_vector(normal)))
    }

    fn face_on_plane(model: &mut Model, wire: Shape, plane: Plane) -> Shape {
        let face = model.new_empty(NodeKind::Face);
        model.set_face_surface(face, Surface::Plane(plane), tolerance::LINEAR).unwrap();
        model.add(face, wire).unwrap();
        face
    }

    /// The square of half-width `half` in the xy plane about the origin, facing +z.
    fn square_across_z(model: &mut Model, half: f64) -> Shape {
        let vertices: Vec<Shape> = [(-half, -half), (half, -half), (half, half), (-half, half)]
            .iter()
            .map(|&(x, y)| make::vertex(model, Point::new(x, y, 0.0)))
            .collect();
        let edges: Vec<Shape> = (0..4).map(|i| make::edge(model, vertices[i], vertices[(i + 1) % 4]).unwrap()).collect();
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
        let nearest = model.explore(solid, NodeKind::Vertex).map(|v| model.point(v).distance(corner)).fold(f64::INFINITY, f64::min);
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
        let vertices: Vec<Shape> = [(-half, -half), (half, -half), (half, half), (-half, half)]
            .iter()
            .map(|&(x, z)| make::vertex(&mut model, Point::new(x, 0.0, z)))
            .collect();
        let edges: Vec<Shape> = (0..4).map(|i| make::edge(&mut model, vertices[i], vertices[(i + 1) % 4]).unwrap()).collect();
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

    fn surfaces(model: &Model, shape: Shape) -> Vec<&'static str> {
        let mut kinds: Vec<&'static str> = model
            .explore(shape, NodeKind::Face)
            .map(|f| match model.face_surface(FaceId::from_index(f.node.index)).unwrap() {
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
    fn assert_valid_solid(model: &Model, shape: Shape, volume: f64) {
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
    /// the cubic through them by how far along the spine each stands (as OCCT's, by their
    /// abscissa), not by their places among its edges; the volume π ∫ r² along it.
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
    fn two_squares(model: &mut Model) -> Shape {
        let a = polygon(model, &[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0)]);
        let b = polygon(model, &[(2.0, 0.0), (3.0, 0.0), (3.0, 1.0), (2.0, 1.0)]);
        let sewn = crate::sew::sew(model, &[a, b], &Default::default()).unwrap();
        model.unique_subshapes(sewn, NodeKind::Shell)[0]
    }

    /// The solids of a compsolid share the faces between them: a face used by two solids.
    fn shared_faces(model: &Model, compsolid: Shape) -> usize {
        let all: Vec<NodeId> = model.unique_subshapes(compsolid, NodeKind::Solid).iter().flat_map(|&s| model.unique_subshapes(s, NodeKind::Face)).map(|f| f.node).collect();
        let unique: std::collections::HashSet<NodeId> = all.iter().copied().collect();
        all.len() - unique.len()
    }

    /// A shell of two squares extruded: a compsolid of two unit cubes sharing the face their
    /// common edge sweeps (as OCCT's).
    #[test]
    fn a_shell_extruded_into_solids_sharing_a_face() {
        let mut model = Model::new();
        let shell = two_squares(&mut model);
        let sweep = extrude(&mut model, shell, Vector::new(0.0, 1.0, 0.0)).unwrap();
        assert_eq!(sweep.shape.kind(), NodeKind::CompSolid);
        let solids = model.unique_subshapes(sweep.shape, NodeKind::Solid);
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
        assert_eq!(sweep.shape.kind(), NodeKind::CompSolid);
        let solids = model.unique_subshapes(sweep.shape, NodeKind::Solid);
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
        let compound = model.new_empty(NodeKind::Compound);
        model.add(compound, a).unwrap();
        model.add(compound, b).unwrap();
        let sweep = revolve(&mut model, compound, Axis::new(Point::ORIGIN, Direction::Z), PI).unwrap();
        assert_eq!(sweep.shape.kind(), NodeKind::Compound);
        let volume: f64 = model.unique_subshapes(sweep.shape, NodeKind::Solid).iter().map(|&s| properties::volume(&model, s).mass).sum();
        assert!((volume - PI / 2.0 * ((4.0 - 1.0) + (16.0 - 9.0))).abs() < 1e-9, "{volume}");
    }

    /// The face of the polygon through `points` (in the XY plane).
    fn polygon_xy(model: &mut Model, points: &[(f64, f64)]) -> Shape {
        let p: Vec<Point> = points.iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect();
        let edges: Vec<Shape> = (0..p.len()).map(|i| make::edge_between(model, p[i], p[(i + 1) % p.len()]).unwrap()).collect();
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
        let corner = model.explore(last, NodeKind::Vertex).map(|v| model.point(v)).min_by(|a, b| a.distance(Point::new(0.0, 1.0, 10.0)).total_cmp(&b.distance(Point::new(0.0, 1.0, 10.0)))).unwrap();
        assert!(corner.distance(Point::new(0.0, 1.0, 10.0)) < 1e-4, "{corner:?}");
    }

    /// A disc of `radius` about (`at`, 0, `at`) facing -y, swept along OCCT's helix (its
    /// `makeHelix`, a B-spline) read from `text`: the solid, the helix's edge and the disc.
    fn disc_along_occt_helix(model: &mut Model, text: &str, at: f64, radius: f64) -> (Shape, Shape, Shape) {
        use crate::geometry::curve::Circle;
        use crate::math::Frame;
        let helix = crate::io::brep::read(model, &mut text.as_bytes()).unwrap();
        let frame = Frame::new(Point::new(at, 0.0, at), Direction::from_vector(Vector::new(0.0, -1.0, 0.0)), Direction::X);
        let circle = make::edge_from_curve(model, Curve::Circle(Circle::new(frame, radius))).unwrap();
        let wire = make::wire(model, &[circle]).unwrap();
        let disc = make::planar_face(model, wire).unwrap();
        let swept = pipe(model, disc, helix).unwrap();
        let edge = model.unique_subshapes(helix, NodeKind::Edge)[0];
        (swept.shape, edge, disc)
    }

    /// Along a spine neither planar nor analytic a pipe carries its profile in the
    /// rotation-minimizing frame (kentron's default by design, 2026-11-23; OCCT's corrected
    /// Frenet frame turns it otherwise off a helix, by some 2% of the volume here). Along
    /// OCCT's helices (CadQuery's `makeHelix`, read from BREP): the law's frames against a
    /// Runge–Kutta transport, and the swept solid against the disc carried in the
    /// transported frames from where it stands on the spine: its volume as the flux of the
    /// disc centroid's velocity through the disc (`A ∫ ċ·n`), its box from the carried
    /// circle sampled densely.
    #[test]
    fn a_profile_beside_a_helix_is_carried_in_the_rotation_minimizing_frame() {
        for (text, at, radius) in [(include_str!("tests/occt_helix_pitch_3.brep"), 2.5, 0.4), (include_str!("tests/occt_helix_pitch_minus_3.brep"), 3.5, 0.8)] {
            let mut model = Model::new();
            let (solid, edge, disc) = disc_along_occt_helix(&mut model, text, at, radius);
            let (curve, first, last) = model.edge_curve(edge).unwrap();
            let pieces = spine_pieces(&model, edge).unwrap();
            let (_, placed) = pipe::section_placement(&model, disc, &pieces).unwrap();
            let samples = 20_000;
            let mut fractions: Vec<f64> = (0..=samples).map(|i| i as f64 / samples as f64).collect();
            fractions.push(placed);
            let reference = corrected::tests::rmf_reference(&curve, first, last, &fractions);
            let law = corrected::CorrectedFrenet::new(&curve, first, last).unwrap();
            for (i, &f) in fractions.iter().enumerate().step_by(97) {
                let (t, n) = law.at_fraction(f);
                let (et, en) = reference[i];
                assert!(t.cross(et).length() < 1e-9 && n.cross(en).length() < 1e-9 && n.dot(en) > 0.0, "at {f}: {n:?} vs {en:?}");
            }
            // (The rigid motion from the frame where the disc stands to the frame at f.)
            let at_fraction = |f: f64| first + (last - first) * f;
            let rotation = |(t, n): (Vector, Vector)| [t, n, t.cross(n)];
            let start = rotation(reference[samples + 1]);
            let origin = curve.point(at_fraction(placed));
            // (A vector at the disc turned with the frames, and a point carried with them.)
            let turn = |k: usize, d: Vector| -> Vector {
                let r = rotation(reference[k]);
                r[0] * start[0].dot(d) + r[1] * start[1].dot(d) + r[2] * start[2].dot(d)
            };
            let carry = |k: usize, q: Point| curve.point(at_fraction(fractions[k])) + turn(k, q - origin);
            let (centre, normal) = (Point::new(at, 0.0, at), Vector::new(0.0, -1.0, 0.0));
            let centroid: Vec<Point> = (0..=samples).map(|k| carry(k, centre)).collect();
            let normals: Vec<Vector> = (0..=samples).map(|k| turn(k, normal)).collect();
            let flux: f64 = (0..samples).map(|k| (centroid[k + 1] - centroid[k]).dot((normals[k] + normals[k + 1]) * 0.5)).sum();
            let volume = PI * radius * radius * flux.abs();
            let (mut lo, mut hi) = (Vector::new(f64::INFINITY, f64::INFINITY, f64::INFINITY), Vector::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY));
            let ring: Vec<Point> = (0..1440).map(|j| { let a = TAU * j as f64 / 1440.0; Point::new(at + radius * a.cos(), 0.0, at + radius * a.sin()) }).collect();
            for k in 0..=samples {
                for &q in &ring {
                    let x = carry(k, q);
                    lo = Vector::new(lo.x.min(x.x), lo.y.min(x.y), lo.z.min(x.z));
                    hi = Vector::new(hi.x.max(x.x), hi.y.max(x.y), hi.z.max(x.z));
                }
            }
            assert_valid_solid_near(&model, solid, volume, [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z]);
        }
    }

    /// The Frenet frames (a pipe's Frenet mode) along a quintic and an offset curve run
    /// backwards, as OCCT 8.1's `GeomFill_Frenet::D0` gives them (after `SetInterval` to
    /// the law's interval holding the parameter; a small C++ driver linked against OCCT
    /// 8.1); and the default (rotation-minimizing) frames along a planar S (its inflection a
    /// singular point of the Frenet frame) and the same S lifted along a slope (still
    /// planar), where they are OCCT's corrected Frenet frames too, and along a twisted Bézier
    /// curve, a cubic with a C1 knot run both ways, a periodic closed curve run backwards
    /// (read from BREP) and an offset of the lifted S, against the Runge–Kutta transport.
    #[test]
    fn trihedra_match_occts_through_every_branch() {
        use crate::geometry::curve::{BSplineCurve, BezierCurve, OffsetCurve};
        let p = |x: f64, y: f64, z: f64| Point::new(x, y, z);
        let cubic = |poles: Vec<Point>, knots: Vec<f64>, mults: Vec<usize>| Curve::BSpline(BSplineCurve::new(poles, knots, mults, 3));
        let planar_s = cubic(vec![p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.0), p(2.0, 2.0, 0.0), p(3.0, -2.0, 0.0), p(4.0, -2.0, 0.0), p(5.0, 0.0, 0.0)], vec![0.0, 1.0, 2.0, 3.0], vec![4, 1, 1, 4]);
        let twisted_s = cubic(vec![p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.5), p(2.0, 2.0, 1.0), p(3.0, -2.0, 1.5), p(4.0, -2.0, 2.0), p(5.0, 0.0, 2.5)], vec![0.0, 1.0, 2.0, 3.0], vec![4, 1, 1, 4]);
        let bezier = Curve::Bezier(BezierCurve::new(vec![p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.0), p(2.0, 1.0, 2.0), p(2.0, -1.0, 3.0), p(0.0, -1.0, 4.0)]));
        let c1_knot = cubic(vec![p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.0), p(2.0, 2.0, 1.0), p(3.0, 0.0, 2.0), p(4.0, -1.0, 1.0), p(5.0, 1.0, 0.0), p(6.0, 2.0, 2.0)], vec![0.0, 1.0, 2.0, 3.0], vec![4, 2, 1, 4]);
        let quintic = Curve::BSpline(BSplineCurve::new(vec![p(0.0, 0.0, 0.0), p(1.0, 1.0, 0.0), p(2.0, 0.0, 1.0), p(3.0, 1.0, 1.0), p(4.0, 0.0, 0.0), p(5.0, 1.0, 2.0), p(6.0, 0.0, 1.0), p(7.0, 1.0, 0.0)], vec![0.0, 1.0, 2.0, 3.0], vec![6, 1, 1, 6], 5));
        let offset = Curve::Offset(OffsetCurve::new(twisted_s.clone(), 0.3, Direction::Z));
        let mut model = Model::new();
        let trefoil = crate::io::brep::read(&mut model, &mut include_str!("tests/occt_periodic_trefoil.brep").as_bytes()).unwrap();
        let (trefoil, t0, t1) = model.edge_curve(model.unique_subshapes(trefoil, NodeKind::Edge)[0]).unwrap();
        let v = Vector::new;
        let fractions = [0.2, 0.5, 0.85, 1.0];
        // (Frenet mode, against OCCT's normals at the fractions.)
        let frenet_cases: [(&Curve, f64, f64, [Vector; 4]); 2] = [
            (&quintic, 3.0, 0.0, [v(0.012886478081126584, -0.2163055536412698, -0.97624067019695915), v(-0.046436312174525041, -0.0010799142366168539, 0.99892066887059239), v(-0.042513435078050374, -0.96932146821463794, -0.24209192282288788), v(0.57735026918962562, -0.57735026918962584, 0.57735026918962573)]),
            (&offset, 3.0, 0.0, [v(-0.15908506708664333, 0.98574135213926573, 0.05482634506047751), v(0.060715256148868607, -0.16190734973030374, -0.98493637752602381), v(0.1257188228919669, -0.77174949529779679, 0.62337588506314101), v(0.75812656356950359, -0.48890901013889027, 0.43152299291614332)]),
        ];
        for (k, (curve, first, last, occt)) in frenet_cases.iter().enumerate() {
            for ((f, normal), (_, n)) in fractions.iter().zip(occt).zip(frenet_frames(curve, *first, *last, &fractions)) {
                assert!(n.dot(*normal) > (1e-7f64).cos(), "Frenet case {k} at {f}: {n:?} vs OCCT's {normal:?}");
            }
        }
        // (Planar: OCCT's corrected Frenet normals, which are rotation-minimizing there.)
        let planar_cases: [(&Curve, f64, f64, [Vector; 4]); 2] = [
            (&planar_s, 0.0, 3.0, [v(0.14393984571411012, -0.98958643928451151, 0.0), v(-0.93632917756904455, -0.3511234415883917, 0.0), v(0.59530327489411039, -0.80350109576798234, 0.0), v(0.89442719099991563, -0.44721359549995782, 0.0)]),
            (&twisted_s, 3.0, 0.0, [v(-0.11539120007750971, 0.99164312566610391, -0.057695600038754923), v(0.82486281956234708, 0.38665444666985022, 0.41243140978117349), v(-0.49407365772832362, 0.83358504420586577, -0.2470368288641617), v(-0.7807200583588263, 0.48795003647426638, -0.39036002917941304)]),
        ];
        for (k, (curve, first, last, occt)) in planar_cases.iter().enumerate() {
            for ((f, normal), (_, n)) in fractions.iter().zip(occt).zip(corrected_frenet_frames(curve, *first, *last, &fractions).unwrap()) {
                assert!(n.dot(*normal) > (1e-7f64).cos(), "planar case {k} at {f}: {n:?} vs OCCT's {normal:?}");
            }
        }
        let rmf_cases: [(&Curve, f64, f64); 6] = [(&planar_s, 0.0, 3.0), (&bezier, 0.0, 1.0), (&c1_knot, 0.0, 3.0), (&c1_knot, 3.0, 0.0), (&trefoil, t1, t0), (&offset, 0.0, 3.0)];
        for (k, (curve, first, last)) in rmf_cases.iter().enumerate() {
            let reference = corrected::tests::rmf_reference(curve, *first, *last, &fractions);
            for ((f, (_, normal)), (_, n)) in fractions.iter().zip(reference).zip(corrected_frenet_frames(curve, *first, *last, &fractions).unwrap()) {
                assert!(n.cross(normal).length() < 1e-9 && n.dot(normal) > 0.0, "case {k} at {f}: {n:?} vs {normal:?}");
            }
        }
    }

    /// Guided trihedra match OCCT 8.1's (`BRepFill_PipeShell::Set(guide, curvilinear,
    /// BRepFill_NoContact)`: the guide made compatible, the laws per spine edge) at the
    /// start, a fifth, half, 85% and the end of each edge: a line then a B-spline spine with
    /// a one-edge guide run the other way, and a twisted B-spline spine with a two-edge
    /// guide, by curvilinear abscissa and by planes.
    #[test]
    #[allow(clippy::excessive_precision, clippy::approx_constant)]
    fn guided_trihedra_match_occts() {
        let v = Vector::new;
        let mut model = Model::new();
        let mut read = |text: &str| crate::io::brep::read(&mut model, &mut text.as_bytes()).unwrap();
        let wire = |model: &Model, s: Shape| model.explore(s, NodeKind::Wire).next().unwrap();
        let (s1, g1) = (read(include_str!("tests/occt_guided_spine1.brep")), read(include_str!("tests/occt_guided_guide1.brep")));
        let (s2, g2) = (read(include_str!("tests/occt_guided_spine2.brep")), read(include_str!("tests/occt_guided_guide2.brep")));
        let (s1, g1, s2, g2) = (wire(&model, s1), wire(&model, g1), wire(&model, s2), wire(&model, g2));
        // (Edge from 1, fraction, OCCT's tangent and normal.)
        let occt: Vec<(&str, Vec<(usize, f64, Vector, Vector)>)> = vec![
            ("ac1", vec![(1, 0.00, v(0.0, 0.0, 1.0), v(0.8944271909999159, -0.4472135954999579, 0.0)), (1, 0.20, v(0.11199757558584492, 0.0012091346964355149, 0.9937077442871113), v(0.9936498383838857, 0.010727522354058413, -0.11200410235264228)), (1, 0.50, v(0.14890225472886137, 0.1765351263443357, 0.9729663240334944), v(0.6273164768943394, 0.7437321463538633, -0.23094703353095763)), (1, 0.85, v(-0.08175088760328468, 0.22845254339272295, 0.9701166052560234), v(-0.326855263843675, 0.9133957873184837, -0.24263918110340063)), (1, 1.00, v(-0.11119283595502778, 0.1461442895046839, 0.9829944048047525), v(-0.5952113306586946, 0.7823052292634607, -0.18363550888254312)), (2, 0.00, v(-0.11119283595502778, 0.1461442895046839, 0.9829944048047525), v(-0.5952113306586946, 0.7823052292634607, -0.18363550888254312)), (2, 0.20, v(0.015957734740819105, 0.028391215761507955, 0.9994695040717977), v(-0.999845401349166, -0.0069289015888459775, 0.016160560748231387)), (2, 0.50, v(0.5309429024280947, -0.13570417941839374, 0.8364711651035027), v(-0.4946392747453249, -0.8511141552013959, 0.17588826764521023)), (2, 0.85, v(0.9284607244341514, 0.18541119442453757, 0.32184370766767706), v(0.10204647212494776, -0.9604870924530259, 0.25894219964691917)), (2, 1.00, v(0.8669214468630179, 0.47286624374344677, 0.15762208124782218), v(0.43643578047197085, -0.8728715609439766, 0.2182178902359924))]),
            ("plan1", vec![(1, 0.00, v(0.0, 0.0, 1.0), v(0.8944271909999159, -0.4472135954999579, 0.0)), (1, 0.20, v(0.0, 0.0, 1.0), v(0.9846310984607183, 0.17464707253211895, -3.819082371619055e-16)), (1, 0.50, v(0.0, 0.0, 1.0), v(0.38400387612345066, 0.9233314806298796, -3.0463990067944494e-16)), (1, 0.85, v(0.0, 0.0, 1.0), v(-0.5255917011571439, 0.8507369532791788, 2.397690547869565e-16)), (1, 1.00, v(0.0, 0.0, 1.0), v(-0.70153965367855, 0.7126304191631033, 0.0)), (2, 0.00, v(0.0, 0.0, 1.0), v(-0.70153965367855, 0.7126304191631033, 0.0)), (2, 0.20, v(0.26300503448406154, 0.029222781609340182, 0.9643517931082258), v(-0.9392185016671852, -0.2208663457320191, 0.26284342002232397)), (2, 0.50, v(0.6882472016116853, 0.22941573387056177, 0.6882472016116853), v(-0.11454945463558708, -0.9024180105792066, 0.41535545816199004)), (2, 0.85, v(0.9317472055275791, 0.14761923358443763, 0.33174644966825223), v(0.06401441163177476, -0.9661014283652787, 0.2501003502876514)), (2, 1.00, v(0.970142500145332, 0.0, 0.242535625036333), v(-0.044293038829553315, -0.9831826656787351, 0.17717215531821043))]),
            ("ac2", vec![(1, 0.00, v(0.447213595499958, 0.894427190999916, -0.0), v(0.0, 0.0, 1.0)), (1, 0.20, v(0.9932772021804727, 0.07454562119487636, 0.08856268960009335), v(-0.09970853989839225, 0.16227134717746505, 0.9816955826306549)), (1, 0.50, v(0.3669726583263472, -0.5674925319802315, 0.7370775360757916), v(-0.09613596750773015, 0.7649798345925445, 0.6368388559267689)), (1, 0.85, v(0.9607276791828682, 0.2770646752809532, 0.015410780751149713), v(-0.19660015674610173, 0.6404197759783085, 0.7424357809961084)), (1, 1.00, v(0.5383819020581662, 0.7537346628814308, -0.3768673314407169), v(0.0, 0.4472135954999594, 0.8944271909999153))]),
            ("plan2", vec![(1, 0.00, v(0.4364357804719847, 0.8728715609439694, 0.21821789023599236), v(-0.09624564277436798, -0.19585192130751383, 0.9758989707787914)), (1, 0.20, v(0.8869525753639098, 0.12901128368929538, 0.4434762876819549), v(-0.4173407997758966, -0.1874390936350486, 0.8892093358819881)), (1, 0.50, v(0.345834250622541, -0.9222246683267759, 0.1729171253112705), v(0.16144403953640898, 0.24002549993718886, 0.9572479205921887)), (1, 0.85, v(0.7455811295485929, 0.5523911422862476, 0.37279056477429645), v(-0.5831352669173484, 0.8115643746120947, -0.036283968053568955)), (1, 1.00, v(0.4364357804719847, 0.8728715609439694, 0.21821789023599236), v(-0.3443791719660621, -0.062005616970099535, 0.9367808118125214))]),
        ];
        let fractions = [0.0, 0.2, 0.5, 0.85, 1.0];
        let mut worst = 0.0f64;
        for (name, frames) in occt {
            let (spine, guide) = if name.ends_with('1') { (s1, g1) } else { (s2, g2) };
            let ours = guided_frames(&model, spine, guide, name.starts_with("ac"), &fractions).unwrap();
            for (edge, f, t, n) in frames {
                let i = fractions.iter().position(|&x| x == f).unwrap();
                let (lt, ln) = ours[edge - 1][i];
                let off = (lt - t).length().max((ln - n).length());
                worst = worst.max(off);
                assert!(off < 1e-7, "{name} edge {edge} at {f}: {lt:?}, {ln:?} vs OCCT's {t:?}, {n:?}");
            }
        }
        eprintln!("largest difference from OCCT: {worst:e}");
    }

    /// A valid solid of about `volume` (to 1e-5) whose tight box is `bounds` (to 1e-4).
    #[track_caller]
    fn assert_valid_solid_near(model: &Model, shape: Shape, volume: f64, bounds: [f64; 6]) {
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
            let (a, b) = model.edge_vertices(model.explore(spine, NodeKind::Edge).next().unwrap());
            (model.point(a), model.point(b))
        };
        let volume = properties::volume(&model, swept.shape).mass;
        let expected = 0.5 * (b.x - a.x).abs();
        assert!((volume - expected).abs() < 1e-4 * expected, "{volume} {expected}");
        for (_, first, last) in swept.ends() {
            for f in [first, last] {
                let n = match model.surface(*f).unwrap().transformed(&f.placement) { Surface::Plane(p) => p.normal(), other => panic!("{other:?}") };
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
            let edges: Vec<Shape> = (0..4).map(|i| make::edge_between(model, p[i], p[(i + 1) % 4]).unwrap()).collect();
            make::wire(model, &edges).unwrap()
        };
        let (small, large) = (square(&mut model, 0.5, 0.0), square(&mut model, 1.0, 1.0));
        let swept = pipe_through_with(&mut model, &[(small, PipeOptions::default()), (large, PipeOptions::default())], spine, true, None).unwrap();
        let faces = model.unique_subshapes(swept.shape, NodeKind::Face);
        assert_eq!(faces.len(), 6);
        for (a, b) in model.unique_subshapes(small, NodeKind::Edge).into_iter().zip(model.unique_subshapes(large, NodeKind::Edge)) {
            let (sa, sb) = (swept.generated(a), swept.generated(b));
            assert_eq!(sa.len(), 1);
            assert_eq!(sa, sb);
            assert!(faces.iter().any(|f| f.node == sa[0].node));
        }
        let &(source, first, last) = swept.ends().first().unwrap();
        assert_eq!(source, small.node);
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
        assert_eq!(source, face.node);
        assert_eq!(first.node, face.node);
        let (a, b) = (properties::area(&model, first).center_of_mass, properties::area(&model, last).center_of_mass);
        assert!((b - a - v).length() < 1e-9, "{a:?} {b:?}");
        let faces = model.unique_subshapes(swept.shape, NodeKind::Face);
        for edge in model.unique_subshapes(face, NodeKind::Edge) {
            let sides = swept.generated(edge);
            assert_eq!(sides.len(), 1);
            assert!(faces.iter().any(|f| f.node == sides[0].node));
            // (Its copy at the end: the edge moved along the extrusion.)
            let &(_, copy) = swept.copies().iter().find(|(n, _)| *n == edge.node).unwrap();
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
        let placed = face.moved(&t);
        // The unit square (in the XZ plane, 1 to 2 from the Z axis) swept along its normal
        // makes a 1 x 1 x 2 box; revolved about the Z axis, a ring of volume 2π·1.5.
        let prism = extrude(&mut model, placed, Vector::new(0.0, 2.0, 0.0).transformed(&t)).unwrap().shape;
        assert_valid_solid(&model, prism, 2.0);
        let ring = revolve(&mut model, placed, Axis::Z.transformed(&t), TAU).unwrap().shape;
        assert_valid_solid(&model, ring, 3.0 * PI);
        assert_eq!(ring.placement, t);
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
        assert_eq!(model.edge_range(edge), (0.0, 4.0));
        let (a, b) = model.edge_vertices(edge);
        assert_eq!(model.point(b) - model.point(a), Vector::new(0.0, 0.0, 4.0));
        let face = polygon(&mut model, &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]);
        let wire = model.children(face).next().unwrap();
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
        // Two cones meet at the origin: each has its own degenerate edge there (OCCT's
        // bugs/modalg_1/bug15036 counts them).
        let mut model = Model::new();
        let face = polygon(&mut model, &[(0.0, 0.0), (2.0, 1.0), (1.0, 2.0)]);
        let solid = revolve(&mut model, face, Axis::Z, TAU).unwrap().shape;
        assert_valid_solid(&model, solid, 3.0 * PI);
        let degenerate: Vec<_> = model
            .unique_subshapes(solid, NodeKind::Edge)
            .into_iter()
            .filter(|&e| model.is_degenerate(e))
            .collect();
        assert_eq!(degenerate.len(), 2);
        let faces = model.unique_subshapes(solid, NodeKind::Face);
        for &e in &degenerate {
            let users = faces.iter().filter(|&&f| model.unique_subshapes(f, NodeKind::Edge).contains(&e));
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
            let e = &model[EdgeId::from_index(arc.node.index)];
            (Shape::from(model[e.start].vertex), Shape::from(model[e.end].vertex))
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
        let (curve, first, last) = model.edge_curve(sweep.shape).unwrap();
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
        let edges: Vec<Shape> = (0..4).map(|i| make::edge_between(&mut model, p[i], p[(i + 1) % 4]).unwrap()).collect();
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
        for frame in [Frame::new(Point::ORIGIN, Direction::Z, Direction::X), Frame::new(Point::new(-8.323699421965317, 3.1, 15.033447633976685), Direction::new(1.0, 2.0, 3.0), Direction::new(3.0, 0.0, -1.0))] {
            let mut model = Model::new();
            let p: Vec<Point> = points.iter().map(|&(x, y)| frame.origin() + Vector::from(frame.x()) * x + Vector::from(frame.y()) * y).collect();
            let edges: Vec<Shape> = (0..p.len()).map(|i| make::edge_between(&mut model, p[i], p[(i + 1) % p.len()]).unwrap()).collect();
            let wire = make::wire(&mut model, &edges).unwrap();
            let face = face_on_plane(&mut model, wire, Plane::from_frame(frame));
            let solid = extrude(&mut model, face, Vector::from(frame.z()) * 2.0).unwrap().shape;
            let volume = properties::volume(&model, solid).mass;
            assert!((volume - 142.0).abs() <= 1e-9 * 142.0, "{volume}");
        }
    }

    /// A 4 x 4 square with a 1 x 1 hole: inside it, the plate with its hole, 15 by the height;
    /// outside it, refused (a hole outside the profile is no hole of it). Two holes crossing
    /// each other inside it are swept as OCCT sweeps them (a boolean after resolves them).
    #[test]
    fn a_hole_outside_its_profile_is_refused() {
        {
            let mut model = Model::new();
            let square = |model: &mut Model, lo: [f64; 2], hi: [f64; 2], ccw: bool| {
                let mut p: Vec<Point> = [(lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1]), (lo[0], hi[1])].iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect();
                if !ccw {
                    p.reverse();
                }
                let edges: Vec<Shape> = (0..4).map(|i| make::edge_between(model, p[i], p[(i + 1) % 4]).unwrap()).collect();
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
                let edges: Vec<Shape> = (0..4).map(|i| make::edge_between(model, p[i], p[(i + 1) % 4]).unwrap()).collect();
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
