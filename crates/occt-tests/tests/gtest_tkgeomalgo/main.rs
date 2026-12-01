//! Hand translations of OCCT's TKGeomAlgo GTests (src/ModelingAlgorithms/TKGeomAlgo/GTests).
//!
//! `Geom2dAPI_InterCurveCurve` and `Geom2dGcc` are in gtest_tkg2d. See GTEST_PORTING.md for
//! the files that are not ported.

mod geom2d_int_ginter;
mod geom_api;
mod geom_fill_coons_alg_patch;
mod geom_int_int_ss;
mod int_patch_walking;

use kentron::math::{Point, Point2};

pub fn p(x: f64, y: f64, z: f64) -> Point {
    Point::new(x, y, z)
}

pub fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}
