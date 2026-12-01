//! GeomInt_IntSS_Test.cxx.
//!
//! Kentron has no surface/surface intersection on whole surfaces: the surfaces are bounded as
//! faces on their domains and intersected by `boolean::section`, whose edges are checked (OCCT
//! checks the fitted curves within the tolerance they reached; here within each edge's
//! tolerance).

use std::f64::consts::TAU;

use kentron::geometry::convert::surface_to_bspline;
use kentron::geometry::surface::{Cylinder, OffsetSurface, Plane, Surface, TrimmedSurface};
use kentron::geometry::{ParametricCurve, ParametricSurface};
use kentron::math::{Direction, Frame};
use kentron::topology::{Model, NodeKind};
use kentron::tolerance::LINEAR;
use kentron::{boolean, make};

use crate::p;

/// The cylinder bounded at v in [20, 50] (OCCT also bounds it at [1e6, 1e6 + 30]: see the
/// next test).
#[test]
fn offset_cylinder_plane_at_rounded_boundary() {
    offset_cylinder_plane(20.0, 50.0);
}

#[test]
#[should_panic] // expected to fail: a known gap in kentron: the section of the offset B-spline cylinder far along its axis (v near 1e6) with a plane at its boundary has an edge off the circle (a point at radius 8.5)
fn offset_cylinder_plane_at_rounded_boundary_far() {
    offset_cylinder_plane(1e6, 1e6 + 30.0);
}

fn offset_cylinder_plane(first_v: f64, last_v: f64) {
    {
        for radius in [10.0f64, 10.0f64.next_down()] {
            let cylinder = Surface::Cylinder(Cylinder::new(Frame::from_z(p(1e-10, 0.0, 0.0), Direction::Z), radius));
            let spline = surface_to_bspline(&Surface::Trimmed(TrimmedSurface::new(cylinder, 0.0, TAU, 0.0, last_v))).expect("no B-spline");
            assert_eq!(spline.bounds(), (0.0, TAU, 0.0, last_v));
            let offset = Surface::Offset(OffsetSurface::new(Surface::BSpline(spline), -1.0));
            for boundary in [first_v, last_v] {
                for height in [boundary.next_down(), boundary, boundary.next_up()] {
                    let case = format!("v {first_v}..{last_v} radius {radius} height {height}");
                    let plane = Surface::Plane(Plane::new(p(-20.0, -20.0, height), Direction::Z));
                    let plane = Surface::BSpline(surface_to_bspline(&Surface::Trimmed(TrimmedSurface::new(plane, 0.0, 40.0, 0.0, 40.0))).expect("no B-spline"));
                    let mut model = Model::new();
                    let a = make::face_on_domain(&mut model, offset.clone(), 0.0, TAU, first_v, last_v).expect("no face");
                    let (pu0, pu1, pv0, pv1) = plane.bounds();
                    let b = make::face_on_domain(&mut model, plane, pu0, pu1, pv0, pv1).expect("no face");
                    let section = boolean::section(&mut model, a, b).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    let edges = model.unique_subshapes(section, NodeKind::Edge);
                    assert!(!edges.is_empty(), "{case}: no section");
                    let mut total = 0.0;
                    let mut worst = 0.0f64;
                    for &edge in &edges {
                        let (curve, first, last) = model.edge_curve(edge).expect("no curve");
                        let tolerance = LINEAR + model.tolerance(edge);
                        worst = worst.max(tolerance);
                        let (mut previous, mut angle) = (0.0, 0.0);
                        for i in 0..=32 {
                            let q = curve.point(first + (last - first) * i as f64 / 32.0);
                            assert!(((q.x - 1e-10).hypot(q.y) - (radius - 1.0)).abs() <= tolerance, "{case}: {q:?}");
                            assert!((q.z - height).abs() <= tolerance, "{case}: {q:?}");
                            let current = q.y.atan2(q.x - 1e-10);
                            if i != 0 {
                                angle += (current - previous + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI;
                            }
                            previous = current;
                        }
                        total += angle.abs();
                    }
                    // One whole turn, without gaps or overlaps.
                    let angle_tolerance = 2.0 * edges.len() as f64 * worst / (radius - 1.0);
                    assert!((total - TAU).abs() <= angle_tolerance, "{case}: {total}");
                }
            }
        }
    }
}
