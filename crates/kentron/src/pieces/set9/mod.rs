//! Where lines meet faces' surfaces, and rays cast at many faces, written in a clean room
//! from behavioural requirements (2026-12-21).

mod boxtree;
mod freeform;
#[cfg(test)]
mod tests;
mod vec3;

use boxtree::{Bounds, Layers, Probe};
use freeform::FreeForm;
use vec3::{along, finite, largest, len, sub, Heading};

pub type P3 = [f64; 3];
pub type P2 = [f64; 2];

/// A face's surface, as far as lines need it. The face lies within the parameter box
/// `bounds()` (finite; the surface may extend beyond it).
pub trait LineSurface {
    /// The point at `(u, v)` (defined over the whole box, and a little beyond).
    fn point(&self, uv: P2) -> P3;
    /// `(S_u, S_v)` at `(u, v)`.
    fn derivatives(&self, uv: P2) -> (P3, P3);
    /// `(u0, u1, v0, v1)`.
    fn bounds(&self) -> (f64, f64, f64, f64);
    /// The periods in u and v, where the surface is periodic (a full turn may lie across
    /// the box's ends: a point's parameters are then the ones within the box, plus or minus
    /// whole periods).
    fn periods(&self) -> (Option<f64>, Option<f64>);
    /// For a plane, cylinder, cone, sphere or torus: every line parameter `w` where the
    /// line `origin + w·direction` meets the whole surface (all its sheets), each once,
    /// accurate to rounding; `None` for other (free-form) surfaces.
    fn closed_form(&self, origin: P3, direction: P3) -> Option<Vec<f64>>;
    /// For the surfaces `closed_form` solves: the parameters of a point on the surface
    /// (within the box where it has such parameters, else any).
    fn parameters(&self, p: P3) -> Option<P2>;
}

/// A meeting of a line and a surface: line parameter `w` and surface parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hit {
    pub w: f64,
    pub uv: P2,
}

/// A1's preparation of a free-form surface for many lines (whatever you need: patches,
/// boxes, a tree). Fill in the fields.
pub struct Prepared {
    kind: Kind,
}

enum Kind {
    /// `closed_form` solves the surface; all that is kept is its size within the box.
    Closed { size: f64 },
    Free(FreeForm),
}

/// A surface A1 cannot handle: a free-form box with (nearly) no extent along one of its
/// directions (a degenerate face).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NotReady;

/// A1. Prepares `surface` for [`line_hits`]: nothing for those `closed_form` solves; for
/// others whatever makes many lines fast. `Err(NotReady)` where the box has no extent in
/// u or v (its width under 1e-7 of the surface's size along that direction).
pub fn prepare(surface: &dyn LineSurface) -> Result<Prepared, NotReady> {
    let (u0, _, v0, _) = surface.bounds();
    // Any line does to ask which kind of surface this is.
    let kind = if surface.closed_form(surface.point([u0, v0]), [0.48, 0.6, 0.64]).is_some() {
        let size = freeform::measure(surface).map_or(0.0, |m| m.0);
        Kind::Closed { size }
    } else {
        Kind::Free(FreeForm::new(surface)?)
    };
    Ok(Prepared { kind })
}

/// A2. Where the line `origin + w·direction` (`direction` non-zero, not necessarily unit)
/// meets the surface within its box, for `w` in `[w_min, w_max]` (either may be infinite):
/// each meeting once (meetings within 1e-9 of the surface's size of each other in space
/// are one), in increasing `w`, with its parameters (within the box, allowing 1e-9 of its
/// width beyond each side, periods taken into account).
///
/// - Closed-form surfaces: the `closed_form` roots, kept where their points' parameters lie
///   within the box.
/// - Free-form surfaces: every meeting, including where the line crosses the surface at a
///   shallow angle and two meetings close together (down to 1e-6 of the surface's size
///   apart); a line tangent to the surface (touching it) may give its touching point or
///   not. Points accurate to 1e-9 of the surface's size. Lines that miss the surface's
///   neighbourhood are rejected quickly (well under the cost of one Newton solve per
///   patch).
pub fn line_hits(surface: &dyn LineSurface, prepared: &Prepared, origin: P3, direction: P3, w_min: f64, w_max: f64) -> Vec<Hit> {
    let heading = match Heading::new(direction) {
        Some(heading) if finite(origin) && w_min <= w_max => heading,
        _ => return Vec::new(),
    };
    match &prepared.kind {
        Kind::Closed { size } => closed_hits(surface, *size, origin, direction, &heading, w_min, w_max),
        Kind::Free(form) => form.hits(surface, origin, &heading, w_min, w_max),
    }
}

fn closed_hits(
    surface: &dyn LineSurface,
    size: f64,
    origin: P3,
    direction: P3,
    heading: &Heading,
    w_min: f64,
    w_max: f64,
) -> Vec<Hit> {
    let mut roots = surface.closed_form(origin, direction).unwrap_or_default();
    roots.retain(|w| w.is_finite());
    roots.sort_by(f64::total_cmp);

    // Rounding must not lose a meeting right at an end of the range.
    let rounding = 1e-12 * size + 8.0 * f64::EPSILON * largest(origin);
    let (from, to) = (heading.length(w_min) - rounding, heading.length(w_max) + rounding);
    let (u0, u1, v0, v1) = surface.bounds();
    let (period_u, period_v) = surface.periods();
    let mut hits: Vec<Hit> = Vec::new();
    for w in roots {
        let length = heading.length(w);
        if !(length >= from && length <= to) {
            continue;
        }
        if let Some(last) = hits.last() {
            if length - heading.length(last.w) <= 1e-9 * size {
                continue;
            }
        }
        let uv = match surface.parameters(along(origin, w, direction)) {
            Some(uv) => uv,
            None => continue,
        };
        if let (Some(u), Some(v)) = (into_range(uv[0], u0, u1, period_u), into_range(uv[1], v0, v1, period_v)) {
            hits.push(Hit { w: w.max(w_min).min(w_max), uv: [u, v] });
        }
    }
    hits
}

/// `x`, moved by whole periods if there are any, where that puts it in `[lo, hi]` (with
/// 1e-9 of the width to spare at each side).
fn into_range(x: f64, lo: f64, hi: f64, period: Option<f64>) -> Option<f64> {
    let spare = 1e-9 * (hi - lo);
    let inside = |x: f64| x >= lo - spare && x <= hi + spare;
    if inside(x) {
        return Some(x);
    }
    let period = period.filter(|p| p.is_finite() && *p > 0.0)?;
    // The first copy at or above the lower end; rounding may put it one off.
    let turns = ((lo - x) / period).ceil();
    [turns - 1.0, turns, turns + 1.0]
        .into_iter()
        .map(|n| x + n * period)
        .find(|x| inside(*x))
}

/// A face as rays see it.
pub trait RayFace {
    /// A box holding the face: `(min, max)`.
    fn bounds(&self) -> (P3, P3);
    /// The face's surface's meetings with the line (A2 over the face's surface), or
    /// `Err(NotReady)`.
    fn hits(&self, origin: P3, direction: P3, w_min: f64, w_max: f64) -> Result<Vec<Hit>, NotReady>;
    /// Whether the surface point `p` at parameters `uv` lies within the face's bounds or on
    /// them (within 1e-6).
    fn contains(&self, uv: P2, p: P3) -> bool;
}

/// A3. Rays cast at faces, made ready once.
pub struct Raycaster<F: RayFace> {
    pub faces: Vec<F>,
    boxes: Layers,
}

/// Why a ray was refused.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RayError {
    /// The direction is zero (or not finite).
    ZeroDirection,
}

impl<F: RayFace> Raycaster<F> {
    /// A3. Ready for rays at `faces` (any number, in any arrangement: a few to tens of
    /// thousands).
    pub fn new(faces: Vec<F>) -> Self {
        let boxes: Vec<Bounds> = faces.iter().map(|face| enlarged(face.bounds())).collect();
        let boxes = Layers::new(&boxes);
        Raycaster { faces, boxes }
    }

    /// A4. The distances from `origin` along `direction` (in the units of the points, so
    /// the same whatever the direction's length) to every point where the ray meets a face,
    /// within the face (`contains`), in increasing order; `0` counts (a ray starting on a
    /// face). A ray through an edge or vertex shared by several faces meets each of them
    /// there, so lists the point once per face. Faces whose boxes (enlarged by 1e-6 plus
    /// 1e-9 of the box's size) the ray misses are not asked. Cost: about logarithmic in the
    /// number of faces for a ray that meets few. `Err` as [`RayError`] says.
    pub fn cast(&self, origin: P3, direction: P3) -> Result<Vec<f64>, RayError> {
        let unit = Heading::new(direction).ok_or(RayError::ZeroDirection)?.unit;
        if !finite(origin) {
            return Ok(Vec::new());
        }
        let mut reached = Vec::new();
        self.boxes.collect(&Probe::new(origin, unit), 0.0, f64::INFINITY, &mut reached);
        // A start on a face may come out a little behind the origin.
        let behind = 1e-9 + 1e-14 * largest(origin);
        let mut distances = Vec::new();
        for id in reached {
            let face = &self.faces[id];
            let Ok(hits) = face.hits(origin, unit, -behind, f64::INFINITY) else {
                continue;
            };
            for hit in hits {
                let ahead = hit.w >= -behind && hit.w.is_finite();
                if ahead && face.contains(hit.uv, along(origin, hit.w, unit)) {
                    distances.push(if hit.w > 0.0 { hit.w } else { 0.0 });
                }
            }
        }
        distances.sort_by(f64::total_cmp);
        Ok(distances)
    }
}

/// A face's box with room for tolerances. A box with a NaN is taken as unbounded, so that
/// its face is always asked.
fn enlarged((lo, hi): (P3, P3)) -> Bounds {
    if lo.iter().chain(hi.iter()).any(|x| x.is_nan()) {
        return Bounds { lo: [f64::NEG_INFINITY; 3], hi: [f64::INFINITY; 3] };
    }
    let size = len(sub(hi, lo));
    let room = 1e-6 + if size.is_finite() { 1e-9 * size } else { 0.0 };
    Bounds { lo: lo.map(|x| x - room), hi: hi.map(|x| x + room) }
}
