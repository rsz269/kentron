//! Where pieces of one operand's boundary lie with respect to the other operand.

use crate::math::{Point, Vector};
use crate::geometry::surface::Surface;

use super::geom::{self, on_tol};
use super::graph::{Graph, Location};

/// Where a piece of one operand's boundary lies with respect to the other operand.
#[doc(alias = "TopAbs_State")]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum State {
    Inside,
    Outside,
    /// On the other operand's boundary, with the same outward normal.
    OnSame,
    /// On the other operand's boundary, with the opposite outward normal.
    OnOpposite,
}

/// Directions for rays, chosen to avoid axis-aligned geometry; a ray grazing an edge or
/// a surface is ambiguous and replaced by the next.
const DIRECTIONS: [(f64, f64, f64); 7] = [
    (0.5773, 0.3141, 0.7536),
    (-0.2718, 0.8414, 0.4142),
    (0.6931, -0.5403, 0.1732),
    (-0.1414, -0.3606, -0.9220),
    (0.8660, 0.1050, -0.4890),
    (0.1234, -0.9123, 0.3901),
    (-0.7071, 0.2236, -0.6708),
];

impl Graph {
    /// Where `p`, inside a piece with outward normal `outward`, lies with respect to
    /// operand `operand`; `drift`, how far the piece's own face's edges may stray from it.
    pub fn classify(&self, p: Point, outward: Vector, operand: usize, drift: f64) -> State {
        self.classify_on(p, outward, operand, drift, None)
    }

    /// [`Graph::classify`], for a point of face `own`: not on a face of the other operand
    /// its surface cannot lie on (a plane and a quadric only touch, along a line or at a
    /// point, two spheres not one sphere meet along a circle, and two quadric faces with a
    /// section edge in common cross there, not one surface; a point near where they touch
    /// or cross is only near it).
    pub fn classify_on(&self, p: Point, outward: Vector, operand: usize, drift: f64, own: Option<usize>) -> State {
        let quadric = |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_));
        let other_spheres = |a: &Surface, b: &Surface| match (a, b) {
            (Surface::Sphere(a), Surface::Sphere(b)) => a.frame().origin().distance(b.frame().origin()) > on_tol() || (a.radius() - b.radius()).abs() > on_tol(),
            _ => false,
        };
        // (Two quadric faces whose sections were found crossing, as cylinders on axes a
        // small angle apart past where they meet a ball they are both tangent to: a sliver
        // of one beyond their section lies within the classifying distance of the other,
        // and inside or outside it all the same. Faces taken as one surface have no section
        // in common.)
        let crossing = |own: &super::graph::Face, other: &super::graph::Face| {
            use crate::geometry::intersect::{quadrics, QuadricIntersection};
            quadric(&own.surface)
                && quadric(&other.surface)
                && own.sections.iter().any(|e| other.sections.contains(e))
                && !matches!(quadrics(&own.surface, &other.surface, on_tol()), QuadricIntersection::Same)
        };
        let only_touching = |other: &super::graph::Face| {
            own.map(|f| &self.faces[f]).is_some_and(|own| {
                let (s, t) = (&own.surface, &other.surface);
                (matches!(s, Surface::Plane(_)) && quadric(t)) || (quadric(s) && matches!(t, Surface::Plane(_))) || other_spheres(s, t) || crossing(own, other)
            })
        };
        let faces = self.faces_of(operand);
        let mut touching = false;
        for g in self.index().faces_containing(operand, p) {
            let face = &self.faces[g];
            // (Provably farther than that, off a free-form face's balls round its cells: its
            // foot, costly, not sought.)
            if geom::surely_farther(&face.surface, p, on_tol()) {
                continue;
            }
            if only_touching(face) {
                touching |= geom::signed_distance(&face.surface, p).abs() <= on_tol() && face.locate(p, &self.edges, &self.vertices) != Location::Outside;
                continue;
            }
            // (Farther than the usual distance, off it either way: its normal, costly on a
            // free-form face, not needed.)
            let distance = geom::signed_distance(&face.surface, p).abs();
            if distance > on_tol() {
                continue;
            }
            // (On it within the usual distance where the piece lies along it (faces a little
            // apart taken as one); across it, as a sliver of a face standing on the other,
            // within a few times the tolerances of the faces' edges, at least the linear
            // tolerance's: faces exact to it are told apart a few times that apart.)
            let n = face.outward_normal(p);
            let along = outward.dot(n).abs() >= 0.9 * outward.length() * n.length();
            let near = if along { on_tol() } else { (3.0 * face.drift.max(drift).max(geom::TOL)).min(on_tol()) };
            if distance <= near
                && face.locate(p, &self.edges, &self.vertices) != Location::Outside
            {
                return if outward.dot(face.outward_normal(p)) > 0.0 { State::OnSame } else { State::OnOpposite };
            }
        }
        // (Where it lies on a face only touching it, from a point just off the piece along
        // its outward normal: clear of that face, which the piece leaves there.)
        let p = if touching { p + outward * (10.0 * on_tol() / outward.length().max(1e-300)) } else { p };
        let inside = if self.open[operand] { self.behind(faces, p) } else { self.contains(operand, faces, p) };
        if inside { State::Inside } else { State::Outside }
    }

    /// For a half-space (an open operand): true if `p` is behind its boundary, on the side
    /// opposite the outward normal of the nearest face's surface.
    pub(super) fn behind(&self, faces: &[usize], p: Point) -> bool {
        // (In order of how near their surfaces may come, by the boxes of free-form ones'
        // poles, which hold them: those whose box is farther than the nearest found are
        // passed over. Of feet as near, the first face's.)
        let bound = |g: usize| {
            crate::properties::control_box(&self.faces[g].surface).map_or(0.0, |b| {
                let gap = |x: f64, lo: f64, hi: f64| (lo - x).max(x - hi).max(0.0);
                Vector::new(gap(p.x, b.min.x, b.max.x), gap(p.y, b.min.y, b.max.y), gap(p.z, b.min.z, b.max.z)).length()
            })
        };
        let mut order: Vec<(f64, usize)> = faces.iter().map(|&g| (bound(g), g)).collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut nearest: Option<(f64, usize, Point)> = None;
        for (gap, g) in order {
            if nearest.is_some_and(|(d, _, _)| gap > d) {
                break;
            }
            let face = &self.faces[g];
            let foot = geom::surface_point(&face.surface, geom::uv_of(&face.surface, p));
            let d = foot.distance(p);
            if nearest.is_none_or(|(best, h, _)| d < best || (d == best && g < h)) {
                nearest = Some((d, g, foot));
            }
        }
        match nearest {
            Some((_, g, foot)) => (p - foot).dot(self.faces[g].outward_normal(foot)) < 0.0,
            None => false,
        }
    }

    /// How many times the faces of `operand` wind round `p` (off them): along a ray from it,
    /// the faces it leaves through less those it enters by (1 inside a solid, 0 outside it;
    /// more inside a shell passing through itself). `None` where every ray grazes an edge,
    /// or the operand has far faces.
    pub(super) fn winding(&self, operand: usize, p: Point) -> Option<i32> {
        if self.far.iter().any(|f| f.operand == operand) {
            return None;
        }
        let faces = self.faces_of(operand);
        'rays: for (x, y, z) in DIRECTIONS {
            let d = Vector::new(x, y, z).normalized();
            let mut winding = 0;
            for g in self.index().faces_along_ray(operand, p, d).into_iter().filter(|g| faces.binary_search(g).is_ok()) {
                let face = &self.faces[g];
                let Some(hits) = geom::ray_hits(&face.surface, p, d, &face.bbox) else { continue 'rays };
                for t in hits {
                    let at = p + d * t;
                    match face.locate_hit(at, &self.edges, &self.vertices) {
                        Location::Inside => {
                            let along = face.outward_normal(at).dot(d);
                            // (Grazing the face: ambiguous.)
                            if along.abs() <= 1e-9 {
                                continue 'rays;
                            }
                            winding += if along > 0.0 { 1 } else { -1 };
                        }
                        Location::Boundary => continue 'rays,
                        Location::Outside => {}
                    }
                }
            }
            return Some(winding);
        }
        None
    }

    /// True if `p` (off their boundary) is inside the solid bounded by `faces` (faces of
    /// `operand`) and the operand's far faces.
    pub(super) fn contains(&self, operand: usize, faces: &[usize], p: Point) -> bool {
        // (Its faces may all be far ones, left out of the graph.)
        if faces.is_empty() && !self.far.iter().any(|f| f.operand == operand) {
            return false;
        }
        // Outside the operand's (tight) box, outside the solid: rays from just beside a
        // nearly coincident surface may miscount.
        if let (Some((lo, hi)), 3, false) = (self.tight_boxes[operand], self.dimension[operand], self.open[operand]) {
            let margin = on_tol();
            if p.x < lo.x - margin || p.x > hi.x + margin || p.y < lo.y - margin || p.y > hi.y + margin || p.z < lo.z - margin || p.z > hi.z + margin {
                return false;
            }
        }
        'rays: for (x, y, z) in DIRECTIONS {
            let d = Vector::new(x, y, z).normalized();
            let mut crossings = 0;
            // Only faces whose box the ray crosses.
            let along = self.index().faces_along_ray(operand, p, d);
            for g in along.into_iter().filter(|g| faces.binary_search(g).is_ok()) {
                let face = &self.faces[g];
                let Some(hits) = geom::ray_hits(&face.surface, p, d, &face.bbox) else { continue 'rays };
                for t in hits {
                    match face.locate_hit(p + d * t, &self.edges, &self.vertices) {
                        Location::Inside => crossings += 1,
                        Location::Boundary => continue 'rays,
                        Location::Outside => {}
                    }
                }
            }
            // The operand's faces left out of the graph count too.
            for g in self.index().far_along_ray(operand, p, d) {
                let far = &self.far[g];
                let data = &far.data;
                // (The ray where the face is unplaced: a placed far face's data is unplaced.)
                let (p, d) = if far.placement == crate::math::Transform::IDENTITY {
                    (p, d)
                } else {
                    use crate::math::Transformable;
                    let inverse = far.placement.inverse();
                    (p.transformed(&inverse), d.transformed(&inverse))
                };
                let Some(hits) = geom::ray_hits(&data.surface, p, d, &data.sample.bbox) else { continue 'rays };
                for t in hits {
                    match data.locate(p + d * t) {
                        Location::Inside => crossings += 1,
                        Location::Boundary => continue 'rays,
                        Location::Outside => {}
                    }
                }
            }
            return crossings % 2 == 1;
        }
        false
    }
}
