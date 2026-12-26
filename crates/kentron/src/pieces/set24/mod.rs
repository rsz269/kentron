//! Hidden-line drawings of shapes bounded by planes, cylinders, cones and spheres, a
//! rotation-minimizing frame step and a corner test for pipes, written in a clean room from
//! behavioural requirements (2026-12-22).

mod drawing;
mod surface;
#[cfg(test)]
mod tests;
mod vector;

use vector::{add, along, dot, norm, scale, sub};

pub type P3 = [f64; 3];
pub type P2 = [f64; 2];

/// Points closer than this are the same point.
pub(crate) const LINEAR: f64 = crate::tolerance::LINEAR;
/// Angles closer than this are the same angle.
pub(crate) const ANGULAR: f64 = crate::tolerance::ANGULAR;

// ---------------------------------------------------------------------------------------
// H. Hidden-line drawings
// ---------------------------------------------------------------------------------------

/// A right-handed orthonormal frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub origin: P3,
    pub x: P3,
    pub y: P3,
    pub z: P3,
}

/// The surface a face lies on. Parametrisations (for reference; the scene works in 3D
/// points): a cylinder `origin + r(cos u·x + sin u·y) + v·z`; a cone of half-angle `a`
/// (`|a| < π/2`, non-zero) `origin + (r + v sin a)(cos u·x + sin u·y) + v cos a·z`, its apex
/// at `v = −r / sin a`; a sphere `origin + r(cos v cos u·x + cos v sin u·y + sin v·z)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Surface {
    Plane { frame: Frame },
    Cylinder { frame: Frame, radius: f64 },
    Cone { frame: Frame, radius: f64, half_angle: f64 },
    Sphere { frame: Frame, radius: f64 },
}

/// A shape's faces and edges, as the drawing needs them.
pub trait Scene {
    /// How many faces (numbered from 0).
    fn face_count(&self) -> usize;
    /// The surface face `f` lies on.
    fn surface(&self, f: usize) -> Surface;
    /// Whether the point `p`, lying on face `f`'s surface, lies within the face (its
    /// boundary included, within `LINEAR`).
    fn inside(&self, f: usize, p: P3) -> bool;
    /// The face's outward normal at `p` on it (unit).
    fn normal(&self, f: usize, p: P3) -> P3;
    /// A bounding box of the face, `(min, max)`.
    fn face_box(&self, f: usize) -> (P3, P3);
    /// How many edges (numbered from 0).
    fn edge_count(&self) -> usize;
    /// The parameter range of edge `e`, `first < last`; None for a degenerate edge (no
    /// curve, or one collapsed to a point).
    fn edge_range(&self, e: usize) -> Option<(f64, f64)>;
    /// The point of edge `e` at parameter `t` within its range (a smooth curve).
    fn edge_point(&self, e: usize, t: f64) -> P3;
    /// The faces using edge `e`, once per use (a seam lists its face twice).
    fn edge_faces(&self, e: usize) -> Vec<usize>;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LineKind {
    /// A stretch of an edge between faces meeting at an angle, or of a free edge (used by
    /// one face, or none).
    Sharp,
    /// A stretch of an outline: where the line of sight grazes a curved face.
    Outline,
}

#[derive(Clone, Debug, PartialEq)]
pub struct DrawnLine {
    pub kind: LineKind,
    pub points: Vec<P2>,
}

#[derive(Clone, Debug, PartialEq, Default)]
pub struct Drawing {
    pub visible: Vec<DrawnLine>,
    pub hidden: Vec<DrawnLine>,
}

/// H1. Draws the scene seen along `−view.z`, the viewer on `view`'s positive z side (a
/// parallel view: every line of sight runs along `view.z`), a point `p` drawing at
/// `((p − o)·x, (p − o)·y)`.
///
/// What is drawn: each sharp edge (one whose two faces meet at an angle somewhere along it:
/// their normals there differ by more than 1e-6 rad; an edge used by one face, or none, is
/// sharp everywhere), and each outline (on a cylinder, cone or sphere face, the curve where
/// the line of sight is tangent to the surface, within the face). Not drawn: edges whose
/// faces meet smoothly all along, seams (an edge one face uses twice), degenerate edges, and
/// edges, or stretches of outlines, seen end on (drawing to a point).
///
/// Each drawn curve is cut where it passes from seen to hidden: a point is hidden where a
/// face lies strictly between it and the viewer along its line of sight (more than `LINEAR`
/// nearer the viewer than the point, the face's own point not within `LINEAR` of it, and
/// that point within the face); the faces the point itself lies on do not hide it. The
/// stretches seen go to `visible`, those hidden to `hidden`, each a polyline whose vertices
/// lie on the curve (to `LINEAR`) and whose chords lie within `tolerance` of it in the
/// drawing; the cut points located to within `tolerance` along the curve in the drawing (a
/// stretch's ends may stop short of the exact transition by at most that). Stretches
/// shorter than `tolerance` in the drawing are dropped. The order of the lines in each list:
/// edges in their order first, each from its start, then outlines face by face.
///
/// Err(()) where `tolerance` is not positive and finite. Well under a second for a few
/// hundred faces and edges.
#[allow(clippy::result_unit_err)] // the kernel's signature
pub(crate) fn draw(scene: &dyn Scene, view: &Frame, tolerance: f64) -> Result<Drawing, ()> {
    if !(tolerance > 0.0 && tolerance.is_finite()) {
        return Err(());
    }
    Ok(drawing::draw(scene, view, tolerance, true))
}

// ---------------------------------------------------------------------------------------
// R. A rotation-minimizing frame step
// ---------------------------------------------------------------------------------------

/// R1. The next vector of a frame carried along a curve without twisting about it, by
/// double reflection: from point `p0` with unit tangent `t0` and unit vector `r0` square to
/// it, to the next point `p1` with unit tangent `t1`: `r0` reflected in the plane bisecting
/// `p0p1` (square to `p1 − p0`), then in the plane square to the difference between `t1` and
/// the reflected `t0`. Where a reflection's plane normal is shorter than `LINEAR` (the points
/// the same, or the tangents already matching), that reflection is skipped. The result is
/// square to `t1` to rounding (not re-normalised beyond what the reflections give). (The method:
/// W. Wang, B. Jüttler, D. Zheng, Y. Liu, *Computation of
/// Rotation Minimizing Frames*, ACM Transactions on Graphics 27(1), 2008.)
pub(crate) fn double_reflection(p0: P3, t0: P3, r0: P3, p1: P3, t1: P3) -> P3 {
    // The mirror image of `v` in the plane through the origin square to `across`, whose
    // length is first divided out so that its square cannot overflow.
    let mirrored = |v: P3, across: P3, length: f64| {
        let n = scale(across, 1.0 / length);
        along(v, n, -2.0 * dot(v, n))
    };
    let step = sub(p1, p0);
    let length = norm(step);
    let (t, r) = if length < LINEAR {
        (t0, r0)
    } else {
        (mirrored(t0, step, length), mirrored(r0, step, length))
    };
    let change = sub(t1, t);
    let length = norm(change);
    if length < LINEAR {
        r
    } else {
        mirrored(r, change, length)
    }
}

// ---------------------------------------------------------------------------------------
// T. A pipe's corner
// ---------------------------------------------------------------------------------------

/// T1. Whether a spine turns back on itself at a corner: the unit tangents arriving
/// (`arriving`) and leaving (`leaving`) point opposite ways to within `ANGULAR` (no plane
/// bisects the corner for a mitre).
pub(crate) fn turns_back(arriving: P3, leaving: P3) -> bool {
    // For unit vectors the sum is 2·sin(θ/2) long, θ the angle short of a full turn back.
    norm(add(arriving, leaving)) <= ANGULAR
}
