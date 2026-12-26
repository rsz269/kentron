//! Small helpers shared by the builders: planar 2D curves, edge records, planar faces and
//! the final shell/solid.

use crate::geometry::curve2::{Circle2, Curve2, Line2};
use crate::geometry::curve::{Curve};
use crate::math::{Direction, Direction2, Frame, Frame2, Point, Point2, Vector};
use crate::geometry::surface::{Plane, Surface};
use crate::geometry::ParametricSurface;
use crate::topo::{Child, EdgeId, EdgeUseId, FaceId, LoopRole, Model, Ref};

use crate::tolerance::LINEAR;
use crate::{Error, Result};

/// An edge as created by a builder: its id and (a copy of) its 3D curve, `None` when
/// degenerate.
#[derive(Debug, Clone)]
pub(crate) struct EdgeInfo {
    pub id: EdgeId,
    pub curve: Option<Curve>,
}

/// Coordinates of the vector `v` in the XY plane of `f`.
fn in_plane(f: &Frame, v: Vector) -> (f64, f64) {
    (v.dot(f.x().into()), v.dot(f.y().into()))
}

/// Parameters (u, v) of the point `p` on the plane through the XY plane of `f`.
pub(crate) fn plane_point(f: &Frame, p: Point) -> Point2 {
    let (x, y) = in_plane(f, p - f.origin());
    Point2::new(x, y)
}

/// The 2D curve, in the parameters of the plane `f`, of a 3D curve lying in that plane,
/// with the same parametrisation (the plane's parametrisation is an isometry, so lines
/// keep their unit speed and circles their radius and angle).
pub(crate) fn curve_on_plane(f: &Frame, c: &Curve) -> Result<Curve2> {
    let dir2 = |v: Vector| -> Result<Direction2> {
        let (x, y) = in_plane(f, v);
        if x.hypot(y) < 0.5 {
            return Err(Error::Failed("curve does not lie in the face's plane".into()));
        }
        Ok(Direction2::new(x, y))
    };
    Ok(match c {
        Curve::Line(l) => Curve2::Line(Line2::new(plane_point(f, l.origin), dir2(l.direction.into())?)),
        Curve::Circle(k) => {
            // The circle's Y axis is its Z × X; seen in the plane it turns counter-clockwise
            // from X exactly when the circle's Z agrees with the plane's normal.
            let ccw = k.frame().z().dot(f.z()) > 0.0;
            let frame2 = Frame2::new(plane_point(f, k.frame().origin()), dir2(k.frame().x().into())?, ccw);
            Curve2::Circle(Circle2::new(frame2, k.radius()))
        }
        _ => return Err(Error::InvalidInput("only lines and circles are put on planes here".into())),
    })
}

/// Adds a planar face on the XY plane of `frame` (outward side = the frame's Z, so the
/// face is not flipped) bounded by one outer loop of the given edges, each with its
/// direction of travel (`true` = reversed).
pub(crate) fn planar_face(model: &mut Model, frame: Frame, uses: &[(&EdgeInfo, bool)]) -> Result<FaceId> {
    let mut ids: Vec<EdgeUseId> = Vec::with_capacity(uses.len());
    for (e, reversed) in uses {
        let curve = e.curve.as_ref().ok_or_else(|| Error::Failed("degenerate edge on a planar face".into()))?;
        let c2 = curve_on_plane(&frame, curve)?;
        ids.push(model.add_edge_use(e.id, *reversed, Some(c2))?);
    }
    face_with_loop(model, Surface::Plane(Plane::from_frame(frame)), false, &ids)
}

/// Adds a face on `surface` (outward side against the natural normal if `flipped`),
/// bounded by one outer loop of `uses`.
pub(crate) fn face_with_loop(model: &mut Model, surface: Surface, flipped: bool, uses: &[EdgeUseId]) -> Result<FaceId> {
    let lp = model.add_loop(uses, LoopRole::Outer)?;
    Ok(model.add_face(surface, LINEAR, flipped, &[lp])?)
}

/// One solid with one shell of `faces`, all used forward.
pub(crate) fn solid_of(model: &mut Model, faces: &[FaceId]) -> Result<Ref> {
    let children: Vec<Child<FaceId>> = faces.iter().map(|&f| Child::forward(f)).collect();
    let shell = model.add_shell(&children)?;
    let solid = model.add_solid(&[Child::forward(shell)])?;
    Ok(Ref::to(solid))
}

pub(crate) fn finite(p: Point) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// The natural normal ∂/∂u × ∂/∂v of a surface, normalised; `None` where it vanishes.
pub(crate) trait NaturalNormal {
    fn normal(&self, u: f64, v: f64) -> Option<Direction>;
}

impl NaturalNormal for Surface {
    fn normal(&self, u: f64, v: f64) -> Option<Direction> {
        let (_, du, dv) = self.d1(u, v);
        let n = du.cross(dv);
        (n.length() > 1e-14).then(|| Direction::from_vector(n))
    }
}
