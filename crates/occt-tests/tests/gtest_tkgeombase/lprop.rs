//! GeomLProp_CLProps2d_Test.cxx, GeomLProp_CurAndInf2d_Test.cxx.
//!
//! The stateful `SetCurve`/`SetParameter` API becomes a plain function call per point.

use std::f64::consts::PI;

use kentron::geometry::curve2::{BSplineCurve2, Circle2, Curve2, Ellipse2, Hyperbola2, Line2, Parabola2, TrimmedCurve2};
use kentron::geometry::ParametricCurve;
use kentron::geometry::props::{
    curvature_extrema2, curvature_features2, curve_point2, inflections2, CurvatureFeature, CurvatureFeatureKind,
};
use kentron::math::{Direction2, Frame2};
use kentron::tolerance::{LINEAR, PARAMETRIC};

use crate::{assert_near, p2};

fn circle() -> Curve2 {
    Curve2::Circle(Circle2::new(Frame2::WORLD, 5.0))
}

fn line() -> Curve2 {
    Curve2::Line(Line2::new(p2(0.0, 0.0), Direction2::X))
}

// ---- GeomLProp_CLProps2d ----

#[test]
fn circle_value() {
    let q = curve_point2(&circle(), 0.0, LINEAR).point;
    assert_near(q.x, 5.0, LINEAR);
    assert_near(q.y, 0.0, LINEAR);
    let q = curve_point2(&circle(), PI / 2.0, LINEAR).point;
    assert_near(q.x, 0.0, LINEAR);
    assert_near(q.y, 5.0, LINEAR);
}

#[test]
fn circle_tangent() {
    let tangent = curve_point2(&circle(), 0.0, LINEAR).tangent.expect("tangent");
    assert_near(tangent.x(), 0.0, LINEAR);
    assert_near(tangent.y(), 1.0, LINEAR);
}

#[test]
fn circle_curvature_constant() {
    for i in 0..8 {
        let t = i as f64 * PI / 4.0;
        assert_near(curve_point2(&circle(), t, LINEAR).curvature, 0.2, LINEAR);
    }
}

#[test]
fn circle_normal_perpendicular_to_tangent() {
    let props = curve_point2(&circle(), 0.0, LINEAR);
    let (n, t) = (props.normal.expect("normal"), props.tangent.expect("tangent"));
    assert_near(n.dot(t).abs(), 0.0, LINEAR);
}

#[test]
fn circle_center_of_curvature() {
    for t in [0.0, PI / 2.0] {
        let center = curve_point2(&circle(), t, LINEAR).center_of_curvature.expect("center");
        assert_near(center.x, 0.0, LINEAR);
        assert_near(center.y, 0.0, LINEAR);
    }
}

#[test]
fn line_tangent() {
    assert!(curve_point2(&line(), 0.0, LINEAR).tangent.is_some());
    let tangent = curve_point2(&line(), 5.0, LINEAR).tangent.unwrap();
    assert_near(tangent.x(), 1.0, LINEAR);
    assert_near(tangent.y(), 0.0, LINEAR);
}

#[test]
fn line_curvature_is_zero_and_center_undefined() {
    let props = curve_point2(&line(), 5.0, LINEAR);
    assert_near(props.curvature, 0.0, LINEAR);
    assert!(props.center_of_curvature.is_none());
}

#[test]
fn ellipse_curvature_at_vertices() {
    let ellipse = Curve2::Ellipse(Ellipse2::new(Frame2::WORLD, 10.0, 5.0));
    assert_near(curve_point2(&ellipse, 0.0, LINEAR).curvature, 10.0 / 25.0, 1e-6);
    assert_near(curve_point2(&ellipse, PI / 2.0, LINEAR).curvature, 5.0 / 100.0, 1e-6);
}

#[test]
fn circle_derivatives() {
    let props = curve_point2(&circle(), 0.0, LINEAR);
    assert_near(props.d1.x, 0.0, LINEAR);
    assert_near(props.d1.y, 5.0, LINEAR);
    assert_near(props.d2.x, -5.0, LINEAR);
    assert_near(props.d2.y, 0.0, LINEAR);
}

// ---- GeomLProp_CurAndInf2d ----

fn ellipse() -> Curve2 {
    Curve2::Ellipse(Ellipse2::new(Frame2::WORLD, 10.0, 3.0))
}

fn hyperbola() -> Curve2 {
    Curve2::Hyperbola(Hyperbola2::new(Frame2::WORLD, 6.0, 3.0))
}

#[test]
fn circle_has_no_features() {
    assert!(curvature_features2(&circle()).is_empty());
    assert!(inflections2(&circle()).is_empty());
    assert!(curvature_extrema2(&circle()).is_empty());
}

#[test]
fn ellipse_curvature_extrema() {
    let extrema = curvature_extrema2(&ellipse());
    assert_eq!(extrema.len(), 4);
    let count = |kind| extrema.iter().filter(|f| f.kind == kind).count();
    assert_eq!(count(CurvatureFeatureKind::MinRadius), 2);
    assert_eq!(count(CurvatureFeatureKind::MaxRadius), 2);
    for (feature, expected) in extrema.iter().zip([0.0, PI / 2.0, PI, 3.0 * PI / 2.0]) {
        assert_near(feature.parameter, expected, 1e-6);
    }
    assert!(extrema.windows(2).all(|w| w[0].parameter < w[1].parameter));
}

#[test]
fn ellipse_has_no_inflections() {
    assert!(inflections2(&ellipse()).is_empty());
    assert_eq!(curvature_features2(&ellipse()).len(), 4);
}

#[test]
fn hyperbola_vertex_only() {
    let extrema = curvature_extrema2(&hyperbola());
    assert_eq!(extrema.len(), 1);
    assert_near(extrema[0].parameter, 0.0, PARAMETRIC);
    assert_eq!(extrema[0].kind, CurvatureFeatureKind::MinRadius);
    assert!(inflections2(&hyperbola()).is_empty());
}

#[test]
fn parabola_vertex_only() {
    let parabola = Curve2::Parabola(Parabola2::new(Frame2::WORLD, 2.0));
    let extrema = curvature_extrema2(&parabola);
    assert_eq!(extrema.len(), 1);
    assert_near(extrema[0].parameter, 0.0, PARAMETRIC);
    assert_eq!(extrema[0].kind, CurvatureFeatureKind::MinRadius);
}

// ---- GeomLProp_CurAndInf2d, tests added upstream at OCCT 4dbfdcc ----

fn kinds_at(features: &[CurvatureFeature], t: f64) -> Vec<CurvatureFeatureKind> {
    features.iter().filter(|f| f.parameter == t).map(|f| f.kind).collect()
}

/// `CurvatureSearchUsesIntervalDerivativeSides`. OCCT searches each knot span with its
/// internal `GeomLProp_NumericCurInf2d`; here the curve is trimmed to the span.
#[test]
fn curvature_search_uses_interval_derivative_sides() {
    let curve = Curve2::BSpline(BSplineCurve2::new_periodic(
        vec![p2(0.0, 0.0), p2(1.0, 2.0), p2(2.0, 0.0)],
        vec![0.0, 1.0, 2.0, 3.0],
        vec![1; 4],
        2,
    ));
    // Each quadratic span has one curvature maximum, where d1 · d2 is zero.
    for (i, expected) in [0.5, 1.0 + 7.0 / 13.0, 2.0 + 6.0 / 13.0].into_iter().enumerate() {
        let span = Curve2::Trimmed(TrimmedCurve2::new(curve.clone(), i as f64, i as f64 + 1.0));
        let extrema = curvature_extrema2(&span);
        assert_eq!(extrema.len(), 1, "span {i}: {extrema:?}");
        assert_near(extrema[0].parameter, expected, PARAMETRIC);
        assert_eq!(extrema[0].kind, CurvatureFeatureKind::MinRadius);
    }
    // The curvature is smallest at the knots, where its derivative jumps.
    let extrema = curvature_extrema2(&curve);
    for knot in [1.0, 2.0] {
        assert_eq!(kinds_at(&extrema, knot), [CurvatureFeatureKind::MaxRadius], "knot {knot}: {extrema:?}");
    }
}

#[test]
fn curvature_maximum_at_c2_knot() {
    for sign in [-1.0, 1.0] {
        for origin in [0.0, 0.37, 100.0] {
            for right_cubic in [1.0, 4.0, 10.0] {
                let span: f64 = 0.1;
                let y = [
                    span * span - span.powi(3),
                    span * span / 3.0,
                    0.0,
                    0.0,
                    0.0,
                    span * span / 3.0,
                    span * span - right_cubic * span.powi(3),
                ];
                let poles = (0..7).map(|i| p2((i as f64 - 3.0) * span / 3.0, sign * y[i])).collect();
                let mut bspline = BSplineCurve2::new(
                    poles,
                    vec![origin - span, origin, origin + span],
                    vec![4, 3, 4],
                    3,
                );
                assert!(bspline.remove_knot(1, 1, 1.0e-12));
                let extrema = curvature_extrema2(&Curve2::BSpline(bspline));
                let at_knot: Vec<_> =
                    extrema.iter().filter(|f| (f.parameter - origin).abs() <= PARAMETRIC).collect();
                let case = format!("sign {sign} origin {origin} right cubic {right_cubic}: {extrema:?}");
                assert_eq!(at_knot.len(), 1, "{case}");
                assert_eq!(at_knot[0].parameter, origin, "{case}");
                assert_eq!(at_knot[0].kind, CurvatureFeatureKind::MinRadius, "{case}");
            }
        }
    }
}

#[test]
fn inflections_with_affine_parameters() {
    for scale in [1.0, 1000.0] {
        let poles = vec![
            p2(-scale, 0.0),
            p2(-2.0 * scale / 3.0, scale / 3.0),
            p2(0.0, -scale / 3.0),
            p2(2.0 * scale / 3.0, scale / 3.0),
            p2(scale, 0.0),
        ];
        for origin in [0.0, 2000000.0] {
            for span in [1.0, 200.0] {
                let mut curve = Curve2::BSpline(BSplineCurve2::new(
                    poles.clone(),
                    vec![origin - span, origin, origin + span],
                    vec![4, 1, 4],
                    3,
                ));
                for reversed in [false, true] {
                    if reversed {
                        curve.reverse();
                    }
                    let inflections = inflections2(&curve);
                    let case = format!("scale {scale} origin {origin} span {span} reversed {reversed}: {inflections:?}");
                    assert_eq!(inflections.len(), 2, "{case}");
                    assert!(((inflections[0] - origin) / span + 1.0 / 3.0).abs() <= LINEAR, "{case}");
                    assert!(((inflections[1] - origin) / span - 1.0 / 3.0).abs() <= LINEAR, "{case}");
                }
            }
        }
    }
}

#[test]
fn concavity_changes_between_circular_arcs() {
    let poles = vec![
        p2(0.0, 0.0),
        p2(1.0, 0.0),
        p2(1.0, 1.0),
        p2(1.0, 2.0),
        p2(0.0, 2.0),
        p2(-1.0, 2.0),
        p2(-1.0, 3.0),
        p2(-1.0, 4.0),
        p2(0.0, 4.0),
        p2(1.0, 4.0),
        p2(1.0, 5.0),
        p2(1.0, 6.0),
        p2(0.0, 6.0),
    ];
    let weights = (0..13).map(|i| if i % 2 == 1 { 0.5f64.sqrt() } else { 1.0 }).collect::<Vec<_>>();
    let mut mults = vec![2; 7];
    mults[0] = 3;
    mults[6] = 3;
    for origin in [0.0, 2000000.0] {
        for span in [1.0, 200.0] {
            let knots: Vec<f64> = (0..7).map(|i| origin + span * i as f64).collect();
            for reversed in [false, true] {
                let mut curve = Curve2::BSpline(
                    BSplineCurve2::new(poles.clone(), knots.clone(), mults.clone(), 2).with_weights(weights.clone()),
                );
                if reversed {
                    curve.reverse();
                }
                let inflections = inflections2(&curve);
                let case = format!("origin {origin} span {span} reversed {reversed}");
                assert_eq!(inflections, [origin + 2.0 * span, origin + 4.0 * span], "{case}");
            }
        }
    }
}

#[test]
fn smooth_inflections_surround_concavity_jump() {
    // Two cubic S curves meeting with the same tangent and opposite signed curvature.
    let curve = Curve2::BSpline(BSplineCurve2::new(
        vec![p2(0.0, 0.0), p2(1.0, 1.0), p2(2.0, -1.0), p2(3.0, 0.0), p2(4.0, 1.0), p2(5.0, -1.0), p2(6.0, 0.0)],
        vec![0.0, 0.5, 1.0],
        vec![4, 3, 4],
        3,
    ));
    let inflections = inflections2(&curve);
    assert_eq!(inflections.len(), 3, "{inflections:?}");
    assert_near(inflections[0], 0.25, PARAMETRIC);
    assert_eq!(inflections[1], 0.5);
    assert_near(inflections[2], 0.75, PARAMETRIC);
    let features = curvature_features2(&curve);
    for t in &inflections {
        assert!(kinds_at(&features, *t).contains(&CurvatureFeatureKind::Inflection));
    }
}
