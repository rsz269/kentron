//! Hand translations of OCCT's TKFeat GTests (src/ModelingAlgorithms/TKFeat/GTests).
//!
//! `BRepFeat_MakePrism` / `BRepFeat_MakeDPrism` are `feature::feature` with
//! `FeatureSweep::Prism` / `FeatureSweep::DraftedPrism`; OCCT's fuse modes 0, 1, 2 are
//! `FeatureMode::Remove`, `Add` and `ToolOnly`. See GTEST_PORTING.md for what is not ported.

mod brep_feat_make_dprism;
mod brep_feat_make_prism;

use kentron::geometry::surface::{Plane, Surface};
use kentron::math::{Direction, Point};
use kentron::primitives::Cuboid;
use kentron::topology::{Model, Shape};
use kentron::{make, properties, validity};

pub fn volume(model: &Model, shape: Shape) -> f64 {
    properties::volume(model, shape).mass
}

#[track_caller]
pub fn assert_valid(model: &Model, shape: Shape) {
    let report = validity::check(model, shape);
    assert!(report.problems.is_empty(), "{report:?}");
}

/// `BRepPrimAPI_MakeBox(20, 20, 10)`.
pub fn stock(model: &mut Model) -> Shape {
    Cuboid::new(20.0, 20.0, 10.0).build(model).unwrap()
}

/// The square [3, 9] x [3, 9] of the plane z = `z`.
pub fn profile(model: &mut Model, z: f64) -> Shape {
    let plane = Surface::Plane(Plane::new(Point::new(0.0, 0.0, z), Direction::Z));
    make::face_on_domain(model, plane, 3.0, 9.0, 3.0, 9.0).unwrap()
}

/// The whole plane z = `z` (`BRepBuilderAPI_MakeFace(gp_Pln)`).
pub fn plane_at(model: &mut Model, z: f64) -> Shape {
    make::whole_face(model, Surface::Plane(Plane::new(Point::new(0.0, 0.0, z), Direction::Z))).unwrap()
}
