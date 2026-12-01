//! BRepFeat_MakePrism_Test.cxx

use kentron::feature::{feature, FeatureExtent, FeatureMode, FeatureSweep};
use kentron::math::Direction;
use kentron::topology::Model;

use crate::{assert_valid, plane_at, profile, stock, volume};

/// `UntilHeightDelegatesOptionalLimits`: OCCT's `PerformUntilHeight` with no limiting face is
/// a length, with a height of 0 a limit face; here those extents directly.
#[test]
fn until_height_delegates_optional_limits() {
    for has_limit in [false, true] {
        for (mode, expected) in [(FeatureMode::Remove, 3820.0), (FeatureMode::Add, 4180.0), (FeatureMode::ToolOnly, 180.0)] {
            let mut model = Model::new();
            let base = stock(&mut model);
            let z = if mode == FeatureMode::Remove { 0.0 } else { 10.0 };
            let face = profile(&mut model, z);
            let extent = if has_limit { FeatureExtent::Until(plane_at(&mut model, z + 5.0)) } else { FeatureExtent::Length(5.0) };
            let result = feature(&mut model, base, face, FeatureSweep::Prism(Direction::Z), mode, extent).unwrap();
            assert_valid(&model, result);
            let v = volume(&model, result);
            assert!((v - expected).abs() <= 1e-6, "limit {has_limit} mode {mode:?}: {v}");
            assert!((volume(&model, base) - 4000.0).abs() <= 1e-6);
        }
    }
}
