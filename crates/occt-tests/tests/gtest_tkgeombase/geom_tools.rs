//! GeomTools_Test.cxx.
//!
//! Kentron writes geometry only inside shapes; the read half of the round trip is ported:
//! the 2D curve as OCCT's GeomTools text (a DRAW `DrawTrSurf_Curve2d` record) read with
//! `io::brep::read_saved_geometry`.

use kentron::geometry::curve2::{Circle2, Curve2, TrimmedCurve2};
use kentron::geometry::ParametricCurve;
use kentron::io::brep::{read_saved_geometry, SavedGeometry};
use kentron::math::Frame2;

/// `Curve2dRoundTripPreservesTrimmedPeriodicChart`: a circle trimmed to [7, 11], beyond its
/// first period, keeps that range.
#[test]
fn curve2d_round_trip_preserves_trimmed_periodic_chart() {
    let original = Curve2::Trimmed(TrimmedCurve2::new(Curve2::Circle(Circle2::new(Frame2::WORLD, 2.0)), 7.0, 11.0));
    // Trimmed (8) over [7, 11] of a circle (2): centre, x and y directions, radius.
    let text = "DrawTrSurf_Curve2d\n8 7 11\n2 0 0 1 0 -0 1 2\n";
    let Some(SavedGeometry::Curve2(read)) = read_saved_geometry(&mut text.as_bytes()).unwrap() else {
        panic!("not a 2D curve");
    };
    occt_tests::assert_double_eq!(read.first_parameter(), 7.0);
    occt_tests::assert_double_eq!(read.last_parameter(), 11.0);
    for t in [7.0, 9.0, 11.0] {
        assert!(read.point(t).distance(original.point(t)) <= 1e-12, "t = {t}");
    }
}
