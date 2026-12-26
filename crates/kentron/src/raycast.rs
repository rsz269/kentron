//! Rays cast at a shape: where a ray meets the shape's faces, as distances along it.

use crate::boolean::{PointClassifier, PointLocation};
use crate::error::{Error, Result};
use crate::geometry::int_line_surface::{closed_form_roots, untrimmed};
use crate::geometry::surface::Surface;
use crate::geometry::ParametricSurface;
use crate::math::{Point, Vector};
use crate::pieces::set9;
use crate::topo::{FaceId, Kind, Model, Ref, TypedId};

/// A shape made ready for casting rays at: each face's surface prepared for lines once, the
/// faces' boxes arranged for passing over those a ray misses.
pub struct Raycaster {
    inner: set9::Raycaster<RayFace>,
}

/// A face's surface (placed) over the face's parameter box.
struct Surf {
    surface: Surface,
    bounds: (f64, f64, f64, f64),
}

fn xyz(p: Point) -> [f64; 3] {
    [p.x, p.y, p.z]
}

impl set9::LineSurface for Surf {
    fn point(&self, [u, v]: [f64; 2]) -> [f64; 3] {
        xyz(self.surface.point(u, v))
    }
    fn derivatives(&self, [u, v]: [f64; 2]) -> ([f64; 3], [f64; 3]) {
        let (_, du, dv) = self.surface.d1(u, v);
        ([du.x, du.y, du.z], [dv.x, dv.y, dv.z])
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        self.bounds
    }
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (self.surface.u_period(), self.surface.v_period())
    }
    fn closed_form(&self, [ox, oy, oz]: [f64; 3], [dx, dy, dz]: [f64; 3]) -> Option<Vec<f64>> {
        let basis = untrimmed(&self.surface);
        matches!(basis, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_))
            .then(|| closed_form_roots(basis, Point::new(ox, oy, oz), Vector::new(dx, dy, dz)))
    }
    fn parameters(&self, [x, y, z]: [f64; 3]) -> Option<[f64; 2]> {
        self.surface.parameters(Point::new(x, y, z)).map(|(u, v)| [u, v])
    }
}

struct RayFace {
    surf: Surf,
    prepared: std::result::Result<set9::Prepared, set9::NotReady>,
    classifier: PointClassifier,
    bounds: ([f64; 3], [f64; 3]),
}

impl set9::RayFace for RayFace {
    fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        self.bounds
    }
    fn hits(&self, origin: [f64; 3], direction: [f64; 3], w_min: f64, w_max: f64) -> std::result::Result<Vec<set9::Hit>, set9::NotReady> {
        match &self.prepared {
            Ok(prepared) => Ok(set9::line_hits(&self.surf, prepared, origin, direction, w_min, w_max)),
            Err(e) => Err(*e),
        }
    }
    fn contains(&self, _uv: [f64; 2], [x, y, z]: [f64; 3]) -> bool {
        self.classifier.locate_on_faces(Point::new(x, y, z)) != PointLocation::Outside
    }
}

impl Raycaster {
    /// The faces of `shape`, each made ready for lines.
    pub fn new(model: &Model, shape: Ref) -> Result<Raycaster> {
        let mut faces = Vec::new();
        for face in model.occurrences(&shape, Kind::Face)? {
            let Some(id) = FaceId::from_any(face.id) else { continue };
            let surf = Surf { surface: model.placed_surface(&face)?, bounds: model.face_uv_bounds(id) };
            let prepared = set9::prepare(&surf);
            let b = crate::properties::bounding_box(model, face);
            faces.push(RayFace { surf, prepared, classifier: PointClassifier::new(model, face)?, bounds: (xyz(b.min), xyz(b.max)) });
        }
        Ok(Raycaster { inner: set9::Raycaster::new(faces) })
    }

    /// The distances from `origin` along `direction` (which need not be a unit vector) to
    /// every point where the ray meets a face, in increasing order. A ray through an edge
    /// meets every face there, and lists the point once for each. Errs for a zero direction;
    /// degenerate faces without extent along one of their directions are skipped.
    pub fn cast(&self, origin: Point, direction: Vector) -> Result<Vec<f64>> {
        self.inner.cast(xyz(origin), [direction.x, direction.y, direction.z]).map_err(|e| match e {
            set9::RayError::ZeroDirection => Error::InvalidInput("a ray without a direction".into()),
        })
    }

    /// [`Raycaster::cast`] for each ray, `(origin, direction)`, in the rays' order.
    pub fn cast_all(&self, rays: &[(Point, Vector)]) -> Result<Vec<Vec<f64>>> {
        crate::parallel::map(rays, |&(o, d)| self.cast(o, d)).into_iter().collect()
    }
}

/// The distances from `origin` along `direction` (not necessarily a unit vector) to every
/// point where the ray meets a face of `shape`, in increasing order (see [`Raycaster`], which
/// prepares the shape once for many rays).
pub fn raycast(model: &Model, shape: Ref, origin: Point, direction: Vector) -> Result<Vec<f64>> {
    Raycaster::new(model, shape)?.cast(origin, direction)
}

/// [`raycast`] for each ray, `(origin, direction)`, in the rays' order: the shape prepared
/// once.
pub fn raycast_all(model: &Model, shape: Ref, rays: &[(Point, Vector)]) -> Result<Vec<Vec<f64>>> {
    Raycaster::new(model, shape)?.cast_all(rays)
}

#[cfg(test)]
mod tests;
