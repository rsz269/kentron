//! Form features: a profile swept into a boss (material added) or a pocket (removed) on a
//! base shape, extending a length, up to a face, between two faces, to the end of the shape
//! or right through it.
//!
//! A prism is swept over a span that holds the whole feature, divided where the feature may
//! end (at the base's boundary and the limiting faces, planes taken whole), and the parts
//! that belong to it are kept ([`crate::pieces::set39`]). A revolution is turned past its
//! limits and cut off beyond them. The base is then fused with the body or cut by it.

use crate::error::{Error, Result};
use crate::geometry::surface::{Plane, Surface};
use crate::geometry::ParametricSurface;
use crate::math::{Axis, Direction, Point, Transform, Vector};
use crate::pieces::set39::{self, Extent};
use crate::topo::{FaceId, Kind, Model, Ref, TypedId};

/// How the profile is swept into the feature's tool.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FeatureSweep {
    /// Along a direction.
    Prism(Direction),
    /// Along the profile plane's normal, the sides drafted by an angle (radians; positive
    /// narrows the feature as it goes).
    DraftedPrism(f64),
    /// About an axis, by an angle or right round (not up to a face).
    Revolution(Axis),
}

/// Whether the feature adds material, removes it, or stands alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FeatureMode {
    /// A pocket: the tool cut out of the base.
    Remove,
    /// A boss: the tool fused to the base.
    Add,
    /// The feature's body alone, what of it lies inside the base included.
    ToolOnly,
}

/// How far the feature extends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FeatureExtent {
    /// A length along the sweep (an angle in radians about the axis of a revolution);
    /// negative goes the other way.
    Length(f64),
    /// From the profile to a face, on whichever side of the profile it is; no farther than
    /// `at_most`, if given.
    ToFace { face: Ref, at_most: Option<f64> },
    /// Between two faces, in any order.
    BetweenFaces(Ref, Ref),
    /// As far as the base shape reaches: ahead of the profile only, or both ways.
    AcrossBase { both_ways: bool },
}

/// A form feature on `base`: `profile` (a face, or a planar wire) swept as `sweep` says
/// over `extent`, then fused to the base or cut out of it (`mode`).
pub fn feature(model: &mut Model, base: Ref, profile: Ref, sweep: FeatureSweep, mode: FeatureMode, extent: FeatureExtent) -> Result<Ref> {
    let profile = match profile.kind() {
        Kind::Face => profile,
        Kind::Wire => crate::make::planar_face(model, profile)?,
        _ => *model.occurrences(&profile, Kind::Face)?.first().ok_or_else(|| Error::InvalidInput("a feature profile without faces".into()))?,
    };
    // A length the base and the profile fit in.
    let mut bbox = crate::properties::bounding_box(model, base);
    bbox.add_box(&crate::properties::bounding_box(model, profile));
    let size = (bbox.max - bbox.min).length().max(1e-6);
    let tool = match sweep {
        FeatureSweep::Prism(direction) => prism_body(model, base, profile, Vector::from(direction), None, size, mode, extent)?,
        FeatureSweep::DraftedPrism(angle) => {
            let along = profile_normal(model, profile)?;
            prism_body(model, base, profile, along, Some(angle), size, mode, extent)?
        }
        FeatureSweep::Revolution(axis) => {
            Some(revolution_tool(model, profile, axis, extent)?)
        }
    };
    let Some(tool) = tool else { return Ok(base) };
    match mode {
        FeatureMode::Remove => crate::boolean::difference(model, base, tool),
        FeatureMode::Add => crate::boolean::union(model, base, tool),
        FeatureMode::ToolOnly => Ok(tool),
    }
}

/// The body of a prism along `direction` (drafted by `draft`): the profile swept over a span
/// that holds all of it, divided where the body may end (at the base's boundary and the
/// limiting faces), and of the parts those that belong to it. For a boss without what lies
/// inside the base already, for a pocket only what does; `None` where that is nothing.
#[allow(clippy::too_many_arguments)]
fn prism_body(model: &mut Model, base: Ref, profile: Ref, direction: Vector, draft: Option<f64>, size: f64, mode: FeatureMode, extent: FeatureExtent) -> Result<Option<Ref>> {
    let d = direction * (1.0 / direction.length());
    let Surface::Plane(plane) = model.placed_surface(&profile)? else {
        return Err(Error::InvalidInput("a prism feature of a profile not on a plane".into()));
    };
    let around = Around::new(model, base, profile, plane, d, draft, size, extent)?;
    let wanted = match extent {
        FeatureExtent::Length(l) => Extent::Length(l),
        FeatureExtent::ToFace { at_most: None, .. } => Extent::Until(0),
        FeatureExtent::ToFace { at_most: Some(l), .. } => Extent::UntilLength(0, l),
        FeatureExtent::BetweenFaces(..) => Extent::Between(0, 1),
        FeatureExtent::AcrossBase { both_ways: false } => Extent::ToEnd,
        FeatureExtent::AcrossBase { both_ways: true } => Extent::Through,
    };
    let piece_mode = if mode == FeatureMode::Remove { set39::Mode::Remove } else { set39::Mode::Add };
    let (a, b) = set39::span(&wanted, piece_mode, &around).map_err(|e| Error::Failed(format!("a feature's extent: {e}")))?;
    let tool = swept(model, profile, d, a, b, draft)?;
    if matches!(wanted, Extent::Length(_)) || mode == FeatureMode::Remove && matches!(wanted, Extent::ToEnd | Extent::Through) {
        return Ok(Some(tool));
    }
    let mut parts = Vec::new();
    if mode != FeatureMode::Remove {
        let outside = crate::boolean::difference(model, tool, base)?;
        parts.extend(model.occurrences(&outside, Kind::Solid)?);
    }
    if mode != FeatureMode::Add {
        let inside = crate::boolean::intersection(model, base, tool)?;
        parts.extend(model.occurrences(&inside, Kind::Solid)?);
    }
    if parts.is_empty() {
        return Ok(None);
    }
    let reach = size + a.abs().max(b.abs());
    let ends_at_profile = matches!(wanted, Extent::Until(_) | Extent::UntilLength(..)) && a < 0.0 && b > 0.0;
    let profile_plane = ends_at_profile.then_some(Limit { face: profile, surface: Surface::Plane(plane), caster: None, bounds_base: false });
    for limit in around.limits.iter().chain(&profile_plane) {
        parts = match &limit.surface {
            Surface::Plane(p) => divided_by_plane(model, &parts, p, around.center, reach)?,
            // (A face of the base has divided them already.)
            _ if limit.bounds_base => parts,
            _ => {
                let mut shapes = parts.clone();
                shapes.push(limit.face);
                let count = parts.len();
                let cells = crate::boolean::cells(model, &shapes)?;
                let mut solids = Vec::new();
                for cell in cells.iter().filter(|c| c.inside[..count].contains(&true)) {
                    solids.extend(model.occurrences(&cell.shape, Kind::Solid)?);
                }
                solids
            }
        };
    }
    let mut kept = Vec::new();
    for part in parts {
        if belongs(model, part, &wanted, piece_mode, &around, reach)? {
            kept.push(part);
        }
    }
    match (kept.len(), mode) {
        (0, _) => Err(Error::Failed("a feature with no part of its body where it is to be".into())),
        (1, _) => Ok(Some(kept[0])),
        // (The body whole, not in the parts it was divided into.)
        (_, FeatureMode::ToolOnly) => crate::boolean::union_all(model, &kept).map(Some),
        _ => Ok(Some(Ref::to(model.add_compound(&kept)?))),
    }
}

/// Whether `part` of a prism belongs to the feature's body, asked at points all over it. An
/// error where they disagree, or where the limits leave it open.
fn belongs(model: &Model, part: Ref, extent: &Extent<usize>, mode: set39::Mode, around: &Around, reach: f64) -> Result<bool> {
    let classifier = crate::boolean::PointClassifier::new(model, part)?;
    let caster = crate::raycast::Raycaster::new(model, part)?;
    let step = 1e-3 * {
        let b = crate::properties::bounding_box(model, part);
        (b.max - b.min).length()
    };
    let centre = crate::properties::volume(model, part).center_of_mass;
    let mut points = vec![centre];
    for face in model.occurrences(&part, Kind::Face)? {
        // (Just inside the middle of the face and inside its corners.)
        let Some(p) = crate::sweep::interior_point(model, face) else { continue };
        let surface = model.placed_surface(&face)?;
        let (u, v, _) = crate::geometry::extrema::nearest_on_surface(p, &surface, None);
        let (_, du, dv) = surface.d1(u, v);
        let n = du.cross(dv);
        if n.length() > 0.0 {
            let n = n * (step / n.length());
            points.extend([p + n, p - n]);
        }
        for vertex in model.occurrences(&face, Kind::Vertex)? {
            points.push(model.placed_point(&vertex)? + (p - model.placed_point(&vertex)?) * 0.02);
        }
    }
    for vertex in model.occurrences(&part, Kind::Vertex)? {
        let p = model.placed_point(&vertex)?;
        points.push(p + (centre - p) * 0.01);
    }
    let mut answer: Option<bool> = None;
    for p in points {
        if classifier.locate(p) != crate::boolean::PointLocation::Inside {
            continue;
        }
        // The stretch of the sweep's line through the point that lies in the part, asked
        // near both ends and in the middle.
        let (at, t) = around.on_sweep(p);
        let start = around.at(at, t - 2.0 * reach);
        let hits: Vec<f64> = caster.cast(start, around.d)?.iter().map(|h| h + t - 2.0 * reach).collect();
        let below = hits.iter().copied().filter(|&h| h < t).fold(f64::NEG_INFINITY, f64::max);
        let above = hits.iter().copied().filter(|&h| h > t).fold(f64::INFINITY, f64::min);
        if !(below.is_finite() && above.is_finite()) || above - below < 1e-2 * step {
            continue;
        }
        for f in [0.02, 0.5, 0.98] {
            let t = below + f * (above - below);
            let here = match set39::belongs(at, t, extent, mode, around) {
                Some(here) => here,
                // (Where a limit crosses the profile itself, a line has no side to go to.)
                None if around.limits.iter().enumerate().any(|(i, _)| set39::Surroundings::meets(around, at, &i).iter().any(|s| s.abs() < 1e-6 * reach)) => continue,
                None => return Err(Error::Failed("a feature's limiting face does not reach across it".into())),
            };
            if answer.is_some_and(|a| a != here) {
                return Err(Error::Failed("a feature whose limits do not bound it: part of it would have to end in the open".into()));
            }
            answer = Some(here);
        }
    }
    answer.ok_or_else(|| Error::Failed("a part of a feature too thin to be judged".into()))
}

/// A face limiting a feature.
struct Limit {
    face: Ref,
    surface: Surface,
    /// Of a curved one, for where lines meet it.
    caster: Option<crate::raycast::Raycaster>,
    /// Whether it is a face of the base.
    bounds_base: bool,
}

/// What lies around a prism feature, measured along its direction `d` (a unit vector) from
/// the profile's plane.
struct Around {
    plane: Plane,
    d: Vector,
    center: Point,
    base: crate::raycast::Raycaster,
    material: crate::boolean::PointClassifier,
    base_reach: (f64, f64),
    limits: Vec<Limit>,
    reaches: Vec<Option<(f64, f64)>>,
    /// Farther than anything here.
    far: f64,
}

impl Around {
    #[allow(clippy::too_many_arguments)]
    fn new(model: &mut Model, base: Ref, profile: Ref, plane: Plane, d: Vector, draft: Option<f64>, size: f64, extent: FeatureExtent) -> Result<Around> {
        let n = Vector::from(plane.normal());
        if d.dot(n).abs() <= 1e-9 {
            return Err(Error::InvalidInput("a feature along its own profile's plane".into()));
        }
        let profile_box = crate::properties::bounding_box(model, profile);
        let center = plane.point(plane.parameters(profile_box.min + (profile_box.max - profile_box.min) * 0.5).0, plane.parameters(profile_box.min + (profile_box.max - profile_box.min) * 0.5).1);
        let base_faces: Vec<crate::topo::AnyId> = model.occurrences(&base, Kind::Face)?.iter().map(|f| f.id).collect();
        let faces = match extent {
            FeatureExtent::ToFace { face, .. } => vec![face],
            FeatureExtent::BetweenFaces(one, other) => vec![one, other],
            _ => Vec::new(),
        };
        let mut limits = Vec::new();
        for face in faces {
            let face = model.occurrences(&face, Kind::Face)?.into_iter().next().ok_or_else(|| Error::InvalidInput("a limit without a face".into()))?;
            let surface = model.placed_surface(&face)?;
            let bounds_base = base_faces.contains(&face.id);
            let (face, caster) = match surface {
                Surface::Plane(_) => (face, None),
                _ => {
                    let face = bounded(model, face, center, size)?;
                    (face, Some(crate::raycast::Raycaster::new(model, face)?))
                }
            };
            limits.push(Limit { face, surface, caster, bounds_base });
        }
        let base_reach = reach_across(model, base, &plane, d);
        let half = 0.5 * (profile_box.max - profile_box.min).length();
        let mut reaches = Vec::new();
        for limit in &limits {
            reaches.push(match &limit.surface {
                Surface::Plane(p) => {
                    let across = Vector::from(p.normal());
                    let along = d.dot(across);
                    (along.abs() > 1e-9).then(|| {
                        // Over a square about the profile, as wide as the draft makes the sweep there.
                        let hit = |q: Point| (p.origin() - q).dot(across) / along;
                        let (x, y) = (Vector::from(plane.frame().x()), Vector::from(plane.frame().y()));
                        let over = |w: f64| [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)].iter().map(|(i, j)| hit(center + x * (i * w) + y * (j * w))).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| (lo.min(t), hi.max(t)));
                        let mut range = over(half);
                        for _ in 0..if draft.is_some() { 4 } else { 0 } {
                            range = over(half + draft.unwrap_or(0.0).tan().abs() * range.0.abs().max(range.1.abs()));
                        }
                        range
                    })
                }
                _ => Some(reach_across(model, limit.face, &plane, d)),
            });
        }
        let farthest = reaches.iter().flatten().chain([&base_reach]).fold(0.0f64, |m, r| m.max(r.0.abs()).max(r.1.abs()));
        Ok(Around {
            plane,
            d,
            center,
            base: crate::raycast::Raycaster::new(model, base)?,
            material: crate::boolean::PointClassifier::new(model, base)?,
            base_reach,
            limits,
            reaches,
            far: 2.0 * (size + farthest),
        })
    }

    /// The point at `t` on the sweep's line through the profile plane's `at`.
    fn at(&self, at: [f64; 2], t: f64) -> Point {
        self.plane.point(at[0], at[1]) + self.d * t
    }

    /// The line through `p`, and how far along it `p` is.
    fn on_sweep(&self, p: Point) -> ([f64; 2], f64) {
        let n = Vector::from(self.plane.normal());
        let t = (p - self.plane.origin()).dot(n) / self.d.dot(n);
        let (u, v) = self.plane.parameters(p - self.d * t);
        ([u, v], t)
    }

    fn hits(&self, caster: &crate::raycast::Raycaster, at: [f64; 2]) -> Vec<f64> {
        caster.cast(self.at(at, -self.far), self.d).unwrap_or_default().iter().map(|h| h - self.far).collect()
    }
}

impl set39::Surroundings<usize> for Around {
    fn base_reach(&self) -> (f64, f64) {
        self.base_reach
    }
    fn face_reach(&self, face: &usize) -> Option<(f64, f64)> {
        self.reaches[*face]
    }
    fn meets(&self, at: [f64; 2], face: &usize) -> Vec<f64> {
        let limit = &self.limits[*face];
        match (&limit.surface, &limit.caster) {
            (_, Some(caster)) => self.hits(caster, at),
            (Surface::Plane(p), None) => {
                let n = Vector::from(p.normal());
                vec![(p.origin() - self.at(at, 0.0)).dot(n) / self.d.dot(n)]
            }
            _ => Vec::new(),
        }
    }
    fn material(&self, at: [f64; 2]) -> Vec<(f64, f64)> {
        let hits = self.hits(&self.base, at);
        let inside = |t: f64| self.material.locate(self.at(at, t)) == crate::boolean::PointLocation::Inside;
        hits.windows(2).filter(|w| w[1] > w[0] && inside(0.5 * (w[0] + w[1]))).map(|w| (w[0], w[1])).collect()
    }
}

/// How far along `d` from `plane` the points of `shape` are, at least and at most.
fn reach_across(model: &Model, shape: Ref, plane: &Plane, d: Vector) -> (f64, f64) {
    // (Its box in the plane's own axes.)
    let upright = Transform::frame_to_frame(plane.frame(), &crate::math::Frame::WORLD);
    let b = crate::properties::bounding_box(model, shape.placed(&upright));
    let along = d.dot(Vector::from(plane.normal()));
    let (one, other) = (b.min.z / along, b.max.z / along);
    (one.min(other), one.max(other))
}

/// Solids each divided by a whole plane; `about` and `reach` tell where they are.
fn divided_by_plane(model: &mut Model, solids: &[Ref], plane: &Plane, about: Point, reach: f64) -> Result<Vec<Ref>> {
    let (u, v) = plane.parameters(about);
    let r = 4.0 * reach;
    let sheet = crate::make::face_on_domain(model, Surface::Plane(*plane), u - r, u + r, v - r, v + r)?;
    let half = crate::primitives::half_space(model, sheet, plane.point(u, v) + Vector::from(plane.normal()) * reach)?;
    let mut out = Vec::new();
    for &solid in solids {
        for part in [crate::boolean::difference(model, solid, half)?, crate::boolean::intersection(model, solid, half)?] {
            out.extend(model.occurrences(&part, Kind::Solid)?);
        }
    }
    Ok(out)
}

/// The unit normal of a planar profile, as the face is used.
fn profile_normal(model: &Model, profile: Ref) -> Result<Vector> {
    let surface = model.placed_surface(&profile)?;
    let Surface::Plane(plane) = surface else { return Err(Error::InvalidInput("a drafted prism of a profile not on a plane".into())) };
    let n = Vector::from(plane.normal());
    Ok(if model.outward_against_normal(&profile)? { -n } else { n })
}

/// The profile swept from `a` to `b` along unit `d` (drafted by `draft`, about the plane
/// it starts from).
fn swept(model: &mut Model, profile: Ref, d: Vector, a: f64, b: f64, draft: Option<f64>) -> Result<Ref> {
    let start = if a != 0.0 {
        crate::modify::transform(model, profile, &Transform::translation(d * a), Default::default())?
    } else {
        profile
    };
    let swept = crate::sweep::extrude(model, start, d * (b - a))?;
    // (For the history: the profile's edges and face, through their copies where the
    // profile was moved first, sweeping the tool's sides and closing its end.)
    let uid = model.serial();
    if start.id != profile.id {
        for kind in [Kind::Face, Kind::Edge] {
            for (from, to) in model.occurrences(&profile, kind)?.into_iter().zip(model.occurrences(&start, kind)?) {
                crate::boolean::record(uid, from.id, to.id);
            }
        }
    }
    for (input, outputs) in swept.history() {
        for out in outputs.iter().filter(|o| matches!(o.kind(), Kind::Face | Kind::Edge)) {
            crate::boolean::record(uid, *input, out.id);
        }
    }
    for &(input, _, last) in swept.ends() {
        crate::boolean::record(uid, input, last.id);
    }
    let solid = swept.shape;
    let Some(angle) = draft else { return Ok(solid) };
    // The sides tilted about the profile's plane (the faces of the solid other than its two
    // ends, which are parallel to the profile).
    let Surface::Plane(neutral) = model.placed_surface(&profile)? else {
        return Err(Error::InvalidInput("a drafted prism of a profile not on a plane".into()));
    };
    let direction = Direction::try_from_vector(d).ok_or_else(|| Error::InvalidInput("a null direction".into()))?;
    let sides: Vec<crate::draft::DraftedFace> = model
        .occurrences(&solid, Kind::Face)?
        .into_iter()
        .filter(|f| match model.placed_surface(f) {
            Ok(Surface::Plane(p)) => Vector::from(p.normal()).cross(d).length() > 1e-9,
            _ => true,
        })
        .map(|face| crate::draft::DraftedFace { face, angle, neutral })
        .collect();
    crate::draft::drafted(model, solid, direction, &sides, false)
}

/// `face`, or if it is over an unbounded surface (made from a bare surface) one on the
/// surface around `at` (whole periods round, a few `size`s across), where a cut can be made.
fn bounded(model: &mut Model, face: Ref, at: Point, size: f64) -> Result<Ref> {
    let id = FaceId::from_any(face.id).ok_or_else(|| Error::InvalidInput("a limit without a face".into()))?;
    let b = model.face_uv_bounds(id);
    if b.0.abs().max(b.1.abs()).max(b.2.abs()).max(b.3.abs()) <= 1e6 {
        return Ok(face);
    }
    let surface = model.placed_surface(&face)?;
    let (u, v, _) = crate::geometry::extrema::nearest_on_surface(at, &surface, None);
    let (su0, su1, sv0, sv1) = surface.bounds();
    let r = 4.0 * size;
    let span = |x: f64, lo: f64, hi: f64, periodic: bool| if periodic { (lo, hi) } else { ((x - r).max(lo), (x + r).min(hi)) };
    let (u0, u1) = span(u, su0, su1, surface.is_u_periodic());
    let (v0, v1) = span(v, sv0, sv1, surface.is_v_periodic());
    crate::make::face_on_domain(model, surface, u0, u1, v0, v1)
}

/// The tool of a revolution: the profile turned about `axis` by the extent's angle, or right
/// round. Turning up to a face is not built.
fn revolution_tool(model: &mut Model, profile: Ref, axis: Axis, extent: FeatureExtent) -> Result<Ref> {
    let angle = match extent {
        FeatureExtent::Length(angle) => angle,
        FeatureExtent::AcrossBase { .. } => std::f64::consts::TAU,
        FeatureExtent::ToFace { .. } | FeatureExtent::BetweenFaces(..) => {
            return Err(Error::InvalidInput("a revolved feature takes an angle, not a face to turn up to".into()));
        }
    };
    Ok(crate::sweep::revolve(model, profile, axis, angle)?.shape)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::curve::Curve;
    use crate::primitives::Cuboid;
    use crate::properties::volume;

    /// The face of `shape` on the plane `z = z` (facing either way).
    fn face_at_z(model: &Model, shape: Ref, z: f64) -> Ref {
        model
            .occurrences(&shape, Kind::Face)
            .unwrap()
            .into_iter()
            .find(|f| matches!(model.placed_surface(f), Ok(Surface::Plane(p)) if (p.origin().z - z).abs() < 1e-9 && p.normal().z().abs() > 0.5))
            .expect("a face at z")
    }

    /// A square profile `[x0, x0 + s]²` (in x and y) at height `z`.
    fn square(model: &mut Model, x0: f64, s: f64, z: f64) -> Ref {
        Cuboid::from_corners(Point::new(x0, x0, z), Point::new(x0 + s, x0 + s, z + 1.0))
            .build(model)
            .map(|b| face_at_z(model, b, z))
            .unwrap()
    }

    /// A post on the floor of a closed dome's cavity, up to the dome's inside (a hemisphere,
    /// which the post's centre line meets at its pole): the post's side up to the sphere and
    /// its top the sphere's cap (brep-bench's feature/post-up-to-dome).
    #[test]
    fn a_post_up_to_a_dome_through_its_pole() {
        use crate::math::Frame;
        use crate::primitives::{Cylinder, Sphere};
        use std::f64::consts::{FRAC_PI_2, PI};
        let mut model = Model::new();
        let plate = Cylinder::new(20.0, 2.0).with_frame(Frame::new(Point::new(0.0, 0.0, -2.0), Direction::new(0.0, 0.0, 1.0), Direction::new(1.0, 0.0, 0.0))).build(&mut model).unwrap();
        let outer = Sphere::new(20.0).with_latitudes(0.0, FRAC_PI_2).build(&mut model).unwrap();
        let inner = Sphere::new(18.0).with_latitudes(0.0, FRAC_PI_2).build(&mut model).unwrap();
        let shell = crate::boolean::difference(&mut model, outer, inner).unwrap();
        let dome = crate::boolean::union(&mut model, plate, shell).unwrap();
        let inside = model
            .occurrences(&dome, Kind::Face)
            .unwrap()
            .into_iter()
            .find(|f| matches!(model.placed_surface(f), Ok(Surface::Sphere(s)) if (s.radius() - 18.0).abs() < 1e-9))
            .unwrap();
        let circle = Curve::Circle(crate::geometry::curve::Circle::new(Frame::WORLD, 3.0));
        let edge = crate::make::edge_from_curve(&mut model, circle).unwrap();
        let disc = crate::make::wire(&mut model, &[edge]).unwrap();
        let made = feature(&mut model, dome, disc, FeatureSweep::Prism(Direction::new(0.0, 0.0, 1.0)), FeatureMode::Add, FeatureExtent::ToFace { face: inside, at_most: None }).unwrap();
        let q = 315f64.sqrt();
        let expected = PI * 400.0 * 2.0 + 2.0 / 3.0 * PI * (8000.0 - 5832.0) + 2.0 / 3.0 * PI * (5832.0 - q * q * q);
        let v = volume(&model, made).mass;
        assert!((v - expected).abs() <= 1e-6 * expected, "volume {v}, expected {expected}");
    }

    #[test]
    fn a_pocket_a_hole_and_a_boss() {
        let mut model = Model::new();
        let base = Cuboid::new(10.0, 10.0, 10.0).build(&mut model).unwrap();
        let profile = square(&mut model, 3.0, 4.0, 10.0);
        let down = FeatureSweep::Prism(-Direction::Z);
        // A pocket 2 deep.
        let pocket = feature(&mut model, base, profile, down, FeatureMode::Remove, FeatureExtent::Length(2.0)).unwrap();
        assert!((volume(&model, pocket).mass - (1000.0 - 32.0)).abs() < 1e-6);
        // A hole right through.
        let hole = feature(&mut model, base, profile, down, FeatureMode::Remove, FeatureExtent::AcrossBase { both_ways: true }).unwrap();
        assert!((volume(&model, hole).mass - (1000.0 - 160.0)).abs() < 1e-6);
        // A boss from the top up to a plane at z = 13.
        let lid = Cuboid::from_corners(Point::new(-5.0, -5.0, 13.0), Point::new(15.0, 15.0, 14.0)).build(&mut model).unwrap();
        let until = face_at_z(&model, lid, 13.0);
        let boss = feature(&mut model, base, profile, FeatureSweep::Prism(Direction::Z), FeatureMode::Add, FeatureExtent::ToFace { face: until, at_most: None }).unwrap();
        assert!((volume(&model, boss).mass - (1000.0 + 48.0)).abs() < 1e-6, "{}", volume(&model, boss).mass);
    }

    #[test]
    fn a_quarter_turn_boss() {
        let mut model = Model::new();
        let base = Cuboid::new(10.0, 10.0, 10.0).build(&mut model).unwrap();
        // A 2 × 4 profile on the top at the edge x = 0, turned about that edge (along -y) up.
        let profile = Cuboid::from_corners(Point::new(0.0, 3.0, 10.0), Point::new(2.0, 7.0, 11.0)).build(&mut model).map(|b| face_at_z(&model, b, 10.0)).unwrap();
        let axis = Axis::new(Point::new(0.0, 0.0, 10.0), -Direction::Y);
        let boss = feature(&mut model, base, profile, FeatureSweep::Revolution(axis), FeatureMode::Add, FeatureExtent::Length(std::f64::consts::FRAC_PI_2)).unwrap();
        // A quarter of a cylinder of radius 2 and length 4 on top.
        let expected = 1000.0 + 0.25 * std::f64::consts::PI * 4.0 * 4.0;
        assert!((volume(&model, boss).mass - expected).abs() < 1e-6, "{}", volume(&model, boss).mass);
    }

    /// Tapered 5 degrees inwards and right through a cube of 10: a frustum down to the far side.
    #[test]
    fn a_drafted_pocket_goes_right_through() {
        let mut model = Model::new();
        let base = Cuboid::new(10.0, 10.0, 10.0).build(&mut model).unwrap();
        let profile = square(&mut model, 3.0, 4.0, 10.0);
        let angle = 5f64.to_radians();
        // (Along the profile's normal, which is up or down as the face is used.)
        let up = profile_normal(&model, profile).unwrap().z > 0.0;
        let made = feature(&mut model, base, profile, FeatureSweep::DraftedPrism(if up { -angle } else { angle }), FeatureMode::Remove, FeatureExtent::AcrossBase { both_ways: true }).unwrap();
        let side = |z: f64| 4.0 - 2.0 * z * angle.tan();
        let taken = 10.0 / 3.0 * (side(0.0) * side(0.0) + side(0.0) * side(10.0) + side(10.0) * side(10.0));
        let v = volume(&model, made).mass;
        assert!((v - (1000.0 - taken)).abs() < 1e-6, "{v} against {}", 1000.0 - taken);
        // Six sides and four walls.
        assert_eq!(model.occurrences(&made, Kind::Face).unwrap().len(), 10);
    }

    /// Up to a slanted plane crossing the profile: a wedge on either side of it.
    #[test]
    fn a_boss_up_to_a_plane_through_its_profile() {
        let mut model = Model::new();
        let base = Cuboid::new(10.0, 10.0, 10.0).build(&mut model).unwrap();
        let profile = square(&mut model, 3.0, 4.0, 10.0);
        let slanted = Plane::new(Point::new(5.0, 0.0, 10.0), Direction::from_vector(Vector::new(-1.0, 0.0, 1.0)));
        let limit = crate::make::face_on_domain(&mut model, Surface::Plane(slanted), -20.0, 20.0, -20.0, 20.0).unwrap();
        // Above the top for x > 5: a wedge 2 by 2 by 4 long added; below it nothing new.
        let boss = feature(&mut model, base, profile, FeatureSweep::Prism(Direction::Z), FeatureMode::Add, FeatureExtent::ToFace { face: limit, at_most: None }).unwrap();
        assert!((volume(&model, boss).mass - 1008.0).abs() < 1e-6);
        // A pocket takes the other wedge, below the top for x < 5.
        let pocket = feature(&mut model, base, profile, FeatureSweep::Prism(Direction::Z), FeatureMode::Remove, FeatureExtent::ToFace { face: limit, at_most: None }).unwrap();
        assert!((volume(&model, pocket).mass - 992.0).abs() < 1e-6);
    }

    /// A round bar across the way is met twice: boss and pocket both end at its near side.
    #[test]
    fn features_up_to_a_cylinder_end_where_they_first_meet_it() {
        use crate::math::Frame;
        let mut model = Model::new();
        let base = Cuboid::new(10.0, 10.0, 10.0).build(&mut model).unwrap();
        let bar = |model: &mut Model, z: f64| {
            let frame = Frame::new(Point::new(5.0, -5.0, z), Direction::new(0.0, 1.0, 0.0), Direction::new(1.0, 0.0, 0.0));
            let solid = crate::primitives::Cylinder::new(3.0, 20.0).with_frame(frame).build(model).unwrap();
            model.occurrences(&solid, Kind::Face).unwrap().into_iter().find(|f| matches!(model.placed_surface(f), Ok(Surface::Cylinder(_)))).unwrap()
        };
        // Between the profile's plane, 5 from the bar's axis, and the near side over |x| < 2.
        let near = 4.0 * (5.0 * 4.0 - (2.0 * 5f64.sqrt() + 9.0 * (2.0f64 / 3.0).asin()));
        let profile = square(&mut model, 3.0, 4.0, 10.0);
        let above = bar(&mut model, 15.0);
        let boss = feature(&mut model, base, profile, FeatureSweep::Prism(Direction::Z), FeatureMode::Add, FeatureExtent::ToFace { face: above, at_most: None }).unwrap();
        let v = volume(&model, boss).mass - 1000.0;
        assert!((v - near).abs() < 1e-6, "{v} against {near}");
        let below = bar(&mut model, 5.0);
        let pocket = feature(&mut model, base, profile, FeatureSweep::Prism(-Direction::Z), FeatureMode::Remove, FeatureExtent::ToFace { face: below, at_most: None }).unwrap();
        let v = 1000.0 - volume(&model, pocket).mass;
        assert!((v - near).abs() < 1e-6, "{v} against {near}");
    }
}
