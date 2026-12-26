//! Hidden-line drawings: a shape's sharp edges and outlines seen along a direction, each cut
//! into the stretches the viewer sees and the stretches the shape hides.

use crate::boolean::{PointClassifier, PointLocation};
use crate::error::{Error, Result};
use crate::geometry::curve::Curve;
use crate::geometry::surface::Surface;
use crate::geometry::ParametricCurve;
use crate::math::{BoundingBox, Frame, Point, Point2, Transform, Transformable};
use crate::pieces::set24;
use crate::primitives::faces::NaturalNormal;
use crate::topo::{EdgeId, FaceId, Kind, Model, Ref, TypedId};

/// What a drawn line is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LineKind {
    /// A stretch of an edge between faces that meet at an angle, or of a free edge.
    Sharp,
    /// A stretch of where the line of sight grazes a curved face.
    Outline,
}

/// One stretch of a [`HiddenLines`] drawing: points on it in the view plane, every chord
/// within the tolerance asked for.
#[derive(Debug, Clone, PartialEq)]
pub struct DrawnLine {
    pub kind: LineKind,
    pub points: Vec<Point2>,
}

/// A hidden-line drawing (see [`hidden_lines`]).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct HiddenLines {
    pub visible: Vec<DrawnLine>,
    pub hidden: Vec<DrawnLine>,
}

/// Draws `shape` seen along `-view.z()`, the viewer on `view`'s positive z side: each sharp
/// edge and each outline (where the line of sight grazes a curved face), cut into the
/// stretches seen and those hidden behind the shape's faces, as polylines in `view`'s
/// xy plane (a point `p` drawing at `((p - o)·x, (p - o)·y)`) whose vertices lie on the
/// stretches and whose chords lie within `tolerance` of them. Edges between faces meeting
/// smoothly, seams, degenerate edges and edges seen end on are not drawn.
///
/// Refuses a `tolerance` not positive, and a shape with a curved face other than a
/// cylinder, cone or sphere.
pub fn hidden_lines(model: &Model, shape: Ref, view: &Frame, tolerance: f64) -> Result<HiddenLines> {
    if !(tolerance > 0.0 && tolerance.is_finite()) {
        return Err(Error::InvalidInput(format!("a drawing tolerance of {tolerance}")));
    }
    let scene = Scene::new(model, shape)?;
    let frame = set24::Frame { origin: xyz(view.origin() - Point::ORIGIN), x: xyz(view.x()), y: xyz(view.y()), z: xyz(view.z()) };
    let drawing = set24::draw(&scene, &frame, tolerance).map_err(|()| Error::InvalidInput(format!("a drawing tolerance of {tolerance}")))?;
    let lines = |lines: Vec<set24::DrawnLine>| {
        lines
            .into_iter()
            .map(|l| DrawnLine {
                kind: match l.kind {
                    set24::LineKind::Sharp => LineKind::Sharp,
                    set24::LineKind::Outline => LineKind::Outline,
                },
                points: l.points.into_iter().map(|[x, y]| Point2::new(x, y)).collect(),
            })
            .collect()
    };
    Ok(HiddenLines { visible: lines(drawing.visible), hidden: lines(drawing.hidden) })
}

fn xyz(v: impl Into<crate::math::Vector>) -> [f64; 3] {
    let v = v.into();
    [v.x, v.y, v.z]
}

fn point(p: [f64; 3]) -> Point {
    Point::new(p[0], p[1], p[2])
}

/// One face of the drawn shape, placed.
struct Face {
    surface: Surface,
    /// Whether the face's outward side is against its surface's natural normal.
    against: bool,
    classifier: PointClassifier,
    bounds: BoundingBox,
}

/// One edge of the drawn shape, placed: its curve and range (None: degenerate), and the
/// faces using it, once per use.
struct Edge {
    curve: Option<(Curve, f64, f64)>,
    faces: Vec<usize>,
}

/// The shape as the drawing sees it.
struct Scene {
    faces: Vec<Face>,
    edges: Vec<Edge>,
}

impl Scene {
    fn new(model: &Model, shape: Ref) -> Result<Scene> {
        let placed = |placement: &Option<Transform>, s: &Surface| placement.as_ref().map_or_else(|| s.clone(), |t| s.transformed(t));
        let mut faces = Vec::new();
        let mut edges: Vec<Edge> = Vec::new();
        let mut keys: Vec<(EdgeId, Option<Transform>)> = Vec::new();
        for (k, f) in model.refs_below(&shape, Kind::Face)?.into_iter().enumerate() {
            let id = FaceId::from_any(f.id).ok_or_else(|| Error::Failed("a face that is not one".into()))?;
            let record = model.face(id)?;
            let surface = placed(&f.placement, record.surface());
            let basis = match &surface {
                Surface::Trimmed(t) => t.basis().clone(),
                other => other.clone(),
            };
            if !matches!(basis, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)) {
                return Err(Error::InvalidInput("hidden lines of a face other than a plane, cylinder, cone or sphere".into()));
            }
            let bounds = crate::properties::bounding_box(model, f).enlarged(1e-6 + record.tolerance());
            faces.push(Face { surface: basis, against: record.flipped() != f.reversed, classifier: PointClassifier::new(model, f)?, bounds });
            for &l in record.loops() {
                for &u in model.loop_(l)?.uses() {
                    let e = model.edge_use(u)?.edge();
                    let at = match keys.iter().position(|(id, t)| *id == e && *t == f.placement) {
                        Some(at) => at,
                        None => {
                            let record = model.edge(e)?;
                            let curve = match record.curve() {
                                Some(c) if !record.is_degenerate() => {
                                    let (a, b) = record.range();
                                    Some((f.placement.as_ref().map_or_else(|| c.clone(), |t| c.transformed(t)), a, b))
                                }
                                _ => None,
                            };
                            keys.push((e, f.placement));
                            edges.push(Edge { curve, faces: Vec::new() });
                            keys.len() - 1
                        }
                    };
                    edges[at].faces.push(k);
                }
            }
        }
        Ok(Scene { faces, edges })
    }
}

impl set24::Scene for Scene {
    fn face_count(&self) -> usize {
        self.faces.len()
    }

    fn surface(&self, f: usize) -> set24::Surface {
        let frame = |fr: &Frame| set24::Frame { origin: xyz(fr.origin() - Point::ORIGIN), x: xyz(fr.x()), y: xyz(fr.y()), z: xyz(fr.z()) };
        match &self.faces[f].surface {
            Surface::Cylinder(c) => set24::Surface::Cylinder { frame: frame(c.frame()), radius: c.radius() },
            Surface::Cone(c) => set24::Surface::Cone { frame: frame(c.frame()), radius: c.radius(), half_angle: c.semi_angle() },
            Surface::Sphere(s) => set24::Surface::Sphere { frame: frame(s.frame()), radius: s.radius() },
            Surface::Plane(p) => set24::Surface::Plane { frame: frame(p.frame()) },
            _ => unreachable!("refused when the scene was made"),
        }
    }

    fn inside(&self, f: usize, p: [f64; 3]) -> bool {
        self.faces[f].classifier.locate_on_faces(point(p)) != PointLocation::Outside
    }

    fn normal(&self, f: usize, p: [f64; 3]) -> [f64; 3] {
        let face = &self.faces[f];
        let p = point(p);
        let natural = face.surface.parameters(p).and_then(|(u, v)| face.surface.normal(u, v)).map(crate::math::Vector::from).unwrap_or_else(|| {
            // (At a cone's apex or a sphere's pole: along the axis, away from the centre.)
            let fr = match &face.surface {
                Surface::Cone(c) => *c.frame(),
                Surface::Sphere(s) => *s.frame(),
                Surface::Cylinder(c) => *c.frame(),
                Surface::Plane(q) => *q.frame(),
                _ => Frame::default(),
            };
            let z: crate::math::Vector = fr.z().into();
            if (p - fr.origin()).dot(z) < 0.0 { -z } else { z }
        });
        xyz(if face.against { -natural } else { natural })
    }

    fn face_box(&self, f: usize) -> ([f64; 3], [f64; 3]) {
        let b = &self.faces[f].bounds;
        (xyz(b.min - Point::ORIGIN), xyz(b.max - Point::ORIGIN))
    }

    fn edge_count(&self) -> usize {
        self.edges.len()
    }

    fn edge_range(&self, e: usize) -> Option<(f64, f64)> {
        self.edges[e].curve.as_ref().map(|&(_, a, b)| (a, b))
    }

    fn edge_point(&self, e: usize, t: f64) -> [f64; 3] {
        let (curve, _, _) = self.edges[e].curve.as_ref().expect("a drawn edge has a curve");
        xyz(curve.point(t) - Point::ORIGIN)
    }

    fn edge_faces(&self, e: usize) -> Vec<usize> {
        self.edges[e].faces.clone()
    }
}

#[cfg(test)]
mod tests {
    use crate::Error;
    use crate::math::Direction;
    use crate::math::Point;
    use crate::math::Vector;
    use super::*;
    use crate::primitives::{Cuboid, Cylinder, Sphere};
    use std::f64::consts::PI;

    const TOLERANCE: f64 = 0.01;

    fn length(lines: &[DrawnLine], kind: LineKind) -> f64 {
        lines.iter().filter(|l| l.kind == kind).flat_map(|l| l.points.windows(2).map(|w| w[0].distance(w[1]))).sum()
    }

    /// The perimeter of an ellipse of semi-axes `a` and `b`, by the midpoint rule.
    fn perimeter(a: f64, b: f64) -> f64 {
        let n = 200_000;
        (0..n).map(|i| (i as f64 + 0.5) * 2.0 * PI / n as f64).map(|t| (a * t.sin()).hypot(b * t.cos())).sum::<f64>() * 2.0 * PI / n as f64
    }

    /// Looking down at `elevation` above the horizontal, toward +y: x across, the viewer
    /// at -y and above.
    fn tilted(elevation: f64) -> Frame {
        let toward = Direction::new(0.0, -elevation.cos(), elevation.sin());
        Frame::new(Point::ORIGIN, toward, Direction::X)
    }

    #[test]
    fn a_box_seen_from_a_corner_shows_nine_edges_and_hides_the_three_at_the_far_corner() {
        let mut model = Model::new();
        let (a, b, c) = (2.0, 3.0, 4.0);
        let solid = Cuboid::new(a, b, c).build(&mut model).unwrap();
        let toward = Direction::new(1.0, 1.0, 1.0);
        let view = Frame::new(Point::ORIGIN, toward, Direction::new(1.0, -1.0, 0.0));
        let drawn = hidden_lines(&model, solid, &view, TOLERANCE).unwrap();
        assert_eq!((drawn.visible.len(), drawn.hidden.len()), (9, 3));
        // Each edge projects to √(2/3) of its length; the far corner, the origin, draws at 0.
        let k = (2.0f64 / 3.0).sqrt();
        assert!((length(&drawn.hidden, LineKind::Sharp) - (a + b + c) * k).abs() < 1e-9);
        assert!((length(&drawn.visible, LineKind::Sharp) - 3.0 * (a + b + c) * k).abs() < 1e-9);
        for line in &drawn.hidden {
            let ends = [line.points[0], *line.points.last().unwrap()];
            assert!(ends.iter().any(|p| p.distance(Point2::new(0.0, 0.0)) < 1e-12), "{ends:?}");
        }
    }

    #[test]
    fn a_cylinder_seen_from_above_hides_the_far_half_of_its_bottom_rim() {
        let mut model = Model::new();
        let (r, h, elevation) = (2.0, 5.0, 0.6f64);
        let solid = Cylinder::new(r, h).build(&mut model).unwrap();
        let drawn = hidden_lines(&model, solid, &tilted(elevation), TOLERANCE).unwrap();
        // A rim draws as the ellipse of semi-axes r and r·sin(elevation); its far half, y > 0,
        // up the drawing, is hidden between the outlines' feet at (±r, 0).
        let minor = r * elevation.sin();
        let rim = perimeter(r, minor);
        assert!(drawn.hidden.iter().all(|l| l.kind == LineKind::Sharp));
        for p in drawn.hidden.iter().flat_map(|l| &l.points) {
            assert!(((p.x / r).powi(2) + (p.y / minor).powi(2) - 1.0).abs() < 1e-12 && p.y > -1e-12, "{p:?}");
        }
        let hidden = length(&drawn.hidden, LineKind::Sharp);
        assert!(hidden < rim / 2.0 && hidden > rim / 2.0 * (1.0 - TOLERANCE / minor), "{hidden} of {}", rim / 2.0);
        // Seen: the top rim, the near half of the bottom one, and two outlines x = ±r from
        // the bottom rim's to the top rim's, h·cos(elevation) up.
        let seen = length(&drawn.visible, LineKind::Sharp);
        assert!(seen < 1.5 * rim && seen > 1.5 * rim * (1.0 - TOLERANCE / minor), "{seen} of {}", 1.5 * rim);
        let outlines: Vec<&DrawnLine> = drawn.visible.iter().filter(|l| l.kind == LineKind::Outline).collect();
        assert_eq!(outlines.len(), 2);
        for line in outlines {
            assert!(line.points.iter().all(|p| (p.x.abs() - r).abs() < 1e-12));
            let (lo, hi) = line.points.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p.y), hi.max(p.y)));
            // (Ends where the faces' bounds are told apart, within 1e-6 of them.)
            assert!(lo.abs() < 1e-6 && (hi - h * elevation.cos()).abs() < 1e-6, "{lo} {hi}");
        }
    }

    /// A cone seen from the side draws its two outlines from the apex to the base's ends,
    /// seen; seen along its axis from above its apex (inside its opening), it has none. A
    /// cylinder seen along its axis has none either.
    #[test]
    fn a_cones_outlines_run_from_its_apex() {
        use crate::primitives::Cone;
        let (r, h) = (2.0, 3.0);
        let mut model = Model::new();
        let solid = Cone::new(r, 0.0, h).build(&mut model).unwrap();
        let drawn = hidden_lines(&model, solid, &tilted(0.0), TOLERANCE).unwrap();
        let seen = length(&drawn.visible, LineKind::Outline);
        // (Each outline's ends within 1e-6 of the faces' bounds.)
        assert!((seen - 2.0 * r.hypot(h)).abs() < 4e-6, "{seen}");
        assert_eq!(length(&drawn.hidden, LineKind::Outline), 0.0);
        for p in drawn.visible.iter().filter(|l| l.kind == LineKind::Outline).flat_map(|l| &l.points) {
            // On the lines from (±r, 0) to (0, h).
            // (Within 1e-6 at the apex, where the faces' bounds are told apart that well.)
            assert!((p.x.abs() / r + p.y / h - 1.0).abs() < 1e-6, "{p:?}");
        }
        let above = Frame::new(Point::ORIGIN, Direction::Z, Direction::X);
        let drawn = hidden_lines(&model, solid, &above, TOLERANCE).unwrap();
        assert!(drawn.visible.iter().chain(&drawn.hidden).all(|l| l.kind == LineKind::Sharp));
        let solid = Cylinder::new(r, h).build(&mut model).unwrap();
        let drawn = hidden_lines(&model, solid, &above, TOLERANCE).unwrap();
        assert!(drawn.visible.iter().chain(&drawn.hidden).all(|l| l.kind == LineKind::Sharp));
    }

    #[test]
    fn a_ball_draws_as_one_seen_circle() {
        let mut model = Model::new();
        let centre = Point::new(1.0, -2.0, 0.5);
        let solid = Sphere::new(3.0).with_frame(Frame::from_z(centre, Direction::Z)).build(&mut model).unwrap();
        let view = Frame::new(Point::ORIGIN, Direction::new(0.3, -0.5, 0.8), Direction::new(1.0, 0.0, -0.375));
        let drawn = hidden_lines(&model, solid, &view, TOLERANCE).unwrap();
        assert!(drawn.hidden.is_empty());
        assert!(drawn.visible.iter().all(|l| l.kind == LineKind::Outline));
        let w = centre - Point::ORIGIN;
        let c = Point2::new(w.dot(Vector::from(view.x())), w.dot(Vector::from(view.y())));
        assert!(drawn.visible.iter().flat_map(|l| &l.points).all(|p| (p.distance(c) - 3.0).abs() < 1e-12));
        let seen = length(&drawn.visible, LineKind::Outline);
        // A chord of sagitta s shortens its arc by about s/(3ρ) of it.
        assert!(seen < 6.0 * PI && seen > 6.0 * PI * (1.0 - TOLERANCE / 3.0), "{seen}");
    }

    #[test]
    fn a_holes_outlines_are_hidden_by_the_block_round_it() {
        let mut model = Model::new();
        let (side, height, radius, elevation) = (10.0, 2.0, 1.5, 0.9f64);
        let block = Cuboid::new(side, side, height).build(&mut model).unwrap();
        let drill = Cylinder::new(radius, height + 2.0).with_frame(Frame::from_z(Point::new(5.0, 5.0, -1.0), Direction::Z)).build(&mut model).unwrap();
        let drilled = crate::boolean::difference(&mut model, block, drill).unwrap();
        let drawn = hidden_lines(&model, drilled, &tilted(elevation), TOLERANCE).unwrap();
        // The line of sight from the hole's wall where it grazes it runs into the block, out
        // through its top: the two outlines, x = 5 ± r, hidden their whole height.
        assert!(length(&drawn.visible, LineKind::Outline) < 1e-4);
        let outlines: Vec<&DrawnLine> = drawn.hidden.iter().filter(|l| l.kind == LineKind::Outline).collect();
        assert_eq!(outlines.len(), 2);
        assert!(outlines.iter().flat_map(|l| &l.points).all(|p| ((p.x - 5.0).abs() - radius).abs() < 1e-12));
        assert!((length(&drawn.hidden, LineKind::Outline) - 2.0 * height * elevation.cos()).abs() < 1e-4);
    }

    #[test]
    fn a_tolerance_not_positive_is_refused() {
        let mut model = Model::new();
        let solid = Cuboid::new(1.0, 1.0, 1.0).build(&mut model).unwrap();
        assert!(matches!(hidden_lines(&model, solid, &tilted(0.5), 0.0), Err(Error::InvalidInput(_))));
    }
}
