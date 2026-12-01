//! BRepFeat_MakeDPrism_Test.cxx
//!
//! Not ported: the `PerformFromEnd` case of `SeparateFeatureTerminationModes` (no extent from
//! the end of the base towards a face in kentron).

use std::f64::consts::PI;

use kentron::feature::{feature, FeatureExtent, FeatureMode, FeatureSweep};
use kentron::topology::Model;

use crate::{assert_valid, plane_at, profile, stock, volume};

/// The volume of the drafted 6 x 6 square over a signed height; the widening side has
/// rounded corners.
fn draft_volume(height: f64, angle: f64) -> f64 {
    let slope = angle.tan();
    let corner = if height < 0.0 { PI } else { 4.0 };
    36.0 * height - 12.0 * slope * height * height + corner / 3.0 * slope * slope * height.powi(3)
}

#[test]
fn separate_feature_termination_modes() {
    for termination in 0..4 {
        let mut model = Model::new();
        let base = stock(&mut model);
        let face = profile(&mut model, 10.0);
        let mut expected = draft_volume(5.0, 0.05);
        let extent = match termination {
            0 => FeatureExtent::Length(5.0),
            1 => FeatureExtent::Until(plane_at(&mut model, 15.0)),
            2 => {
                expected -= draft_volume(1.0, 0.05);
                FeatureExtent::FromUntil(plane_at(&mut model, 11.0), plane_at(&mut model, 15.0))
            }
            _ => FeatureExtent::UntilLength(plane_at(&mut model, 15.0), 10.0),
        };
        let result =
            feature(&mut model, base, face, FeatureSweep::DraftedPrism(0.05), FeatureMode::ToolOnly, extent).unwrap();
        assert_valid(&model, result);
        let v = volume(&model, result);
        assert!((v - expected).abs() <= 1e-6, "termination {termination}: {v} vs {expected}");
        assert!((volume(&model, base) - 4000.0).abs() <= 1e-6);
        assert_valid(&model, base);
        assert_valid(&model, face);
    }
}

#[test]
fn fuse_and_cut_modes() {
    for (mode, z, sign) in [(FeatureMode::Remove, 0.0, -1.0), (FeatureMode::Add, 10.0, 1.0)] {
        let mut model = Model::new();
        let base = stock(&mut model);
        let face = profile(&mut model, z);
        let result =
            feature(&mut model, base, face, FeatureSweep::DraftedPrism(0.05), mode, FeatureExtent::Length(5.0)).unwrap();
        assert_valid(&model, result);
        let expected = 4000.0 + sign * draft_volume(5.0, 0.05);
        let v = volume(&model, result);
        assert!((v - expected).abs() <= 1e-6, "mode {mode:?}: {v} vs {expected}");
        assert!((volume(&model, base) - 4000.0).abs() <= 1e-6);
    }
}

/// OCCT's widening draft rounds the square's corners (its volume has a disk's pi/3 term);
/// kentron's keeps them sharp, a frustum of a square pyramid: 4/3 instead of pi/3 (see
/// GTEST_PORTING.md).
#[test]
fn outward_separate_feature_has_rounded_corner_volume() {
    let mut model = Model::new();
    let base = stock(&mut model);
    let face = profile(&mut model, 10.0);
    let (height, slope) = (5.0, 0.05f64.tan());
    // The frustum: side 6 + 2 s z at height z, integrated.
    let expected = 36.0 * height + 12.0 * slope * height * height + 4.0 / 3.0 * slope * slope * height.powi(3);
    let result =
        feature(&mut model, base, face, FeatureSweep::DraftedPrism(-0.05), FeatureMode::ToolOnly, FeatureExtent::Length(height))
            .unwrap();
    assert_valid(&model, result);
    let v = volume(&model, result);
    assert!((v - expected).abs() <= 1e-6, "{v} vs {expected}");
    assert!((volume(&model, base) - 4000.0).abs() <= 1e-6);
}

/// `UntilHeightDelegatesOptionalLimits`: no limiting face is a length, a height of 0 a limit
/// face.
#[test]
fn until_height_delegates_optional_limits() {
    for has_limit in [false, true] {
        for mode in [FeatureMode::Remove, FeatureMode::Add, FeatureMode::ToolOnly] {
            let mut model = Model::new();
            let base = stock(&mut model);
            let z = if mode == FeatureMode::Remove { 0.0 } else { 10.0 };
            let face = profile(&mut model, z);
            let extent =
                if has_limit { FeatureExtent::Until(plane_at(&mut model, z + 5.0)) } else { FeatureExtent::Length(5.0) };
            let result = feature(&mut model, base, face, FeatureSweep::DraftedPrism(0.05), mode, extent).unwrap();
            assert_valid(&model, result);
            let tool = draft_volume(5.0, 0.05);
            let expected = match mode {
                FeatureMode::ToolOnly => tool,
                FeatureMode::Remove => 4000.0 - tool,
                FeatureMode::Add => 4000.0 + tool,
            };
            let v = volume(&model, result);
            assert!((v - expected).abs() <= 1e-6, "limit {has_limit} mode {mode:?}: {v} vs {expected}");
            assert!((volume(&model, base) - 4000.0).abs() <= 1e-6);
        }
    }
}
