//! GeomAPI_Test.cxx (`GeomAPI::To3d` is `Curve2::to_3d`, `GeomAPI::To2d` the pcurve of a curve
//! on the plane, `project::analytic_pcurve`).

use kentron::geometry::curve2::{Circle2, Curve2, TrimmedCurve2};
use kentron::geometry::surface::{Plane, Surface};
use kentron::geometry::{project, ParametricCurve};
use kentron::math::{Frame, Frame2};

/// `PlaneConversionPreservesPeriodicTrimChart`: a trim starting past one period keeps its
/// parameters through the conversion to 3D and back.
#[test]
fn plane_conversion_preserves_periodic_trim_chart() {
    let circle = Curve2::Circle(Circle2::new(Frame2::WORLD, 1.0));
    for last in [11.0, 21.0] {
        let trim = Curve2::Trimmed(TrimmedCurve2::new(circle.clone(), 7.0, last));
        let (first2, last2) = (trim.first_parameter(), trim.last_parameter());
        assert_eq!(first2, 7.0);
        let curve = trim.to_3d(&Frame::WORLD);
        assert_eq!((curve.first_parameter(), curve.last_parameter()), (first2, last2), "last {last}");
        // (Kentron's pcurve of a trimmed curve is its basis's, trimmed to the curve's range.)
        let pcurve = project::analytic_pcurve(&curve, &Surface::Plane(Plane::XY)).expect("no pcurve");
        let back = TrimmedCurve2::new(pcurve, curve.first_parameter(), curve.last_parameter());
        assert_eq!((back.first_parameter(), back.last_parameter()), (first2, last2), "last {last}");
        for t in [first2, 0.5 * (first2 + last2), last2] {
            assert!(back.point(t).distance(trim.point(t)) <= 1e-12, "last {last} t {t}");
        }
        if last == 11.0 {
            assert_eq!(last2, 11.0);
        }
    }
}
