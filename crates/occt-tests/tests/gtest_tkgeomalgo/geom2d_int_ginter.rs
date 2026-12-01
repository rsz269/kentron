//! Geom2dInt_GInter_Test.cxx (2D curve intersection is `intersect::curves2`).
//!
//! Kentron reports intersection points only, an overlap by its two ends. Not ported: the
//! sampling counts of `DisjointCompositeCurvesAvoidQuadraticSampling` (an adaptor counting
//! OCCT's polygon sampling requests; the empty result is checked), the explicit-domain part of
//! `CompositeSplineCrossings` (no domains beyond a curve's range), and the
//! `IntCurve_IConicTool` tests (`ParabolaDistanceHasLengthUnits`,
//! `DegenerateParabolaUsesItsAxis`: OCCT's implicit-conic helper, internal).

use kentron::geometry::curve2::{BSplineCurve2, Curve2, Line2, Parabola2, TrimmedCurve2};
use kentron::geometry::{intersect, ParametricCurve};
use kentron::math::{Direction2, Frame2};
use kentron::tolerance::{LINEAR, PARAMETRIC};

use crate::p2;

fn zigzag(spans: usize, offset: f64, rational: bool) -> Curve2 {
    let poles = (0..=spans).map(|i| p2(i as f64, offset + (i % 2) as f64)).collect();
    let mut mults = vec![1; spans + 1];
    mults[0] = 2;
    mults[spans] = 2;
    let c = BSplineCurve2::new(poles, (0..=spans).map(|i| i as f64).collect(), mults, 1);
    Curve2::BSpline(if rational { c.with_weights((0..=spans).map(|i| 1.0 + (i % 2) as f64).collect()) } else { c })
}

fn segment(a: kentron::math::Point2, b: kentron::math::Point2) -> Curve2 {
    Curve2::BSpline(BSplineCurve2::new(vec![a, b], vec![0.0, 1.0], vec![2, 2], 1))
}

#[test]
fn disjoint_composite_curves_avoid_quadratic_sampling() {
    for spans in [8, 16, 32] {
        let found = intersect::curves2(&zigzag(spans, 0.0, false), &zigzag(spans, 0.25, false), LINEAR);
        assert!(found.is_empty(), "{spans} spans: {found:?}");
    }
}

#[test]
fn composite_spline_crossings() {
    let spans = 16;
    let line = segment(p2(-1.0, 0.5), p2(spans as f64 + 1.0, 0.5));
    for rational in [false, true] {
        let zig = zigzag(spans, 0.0, rational);
        let found = intersect::curves2(&zig, &line, LINEAR);
        assert_eq!(found.len(), spans, "rational {rational}: {found:?}");
        for x in &found {
            assert!((x.point.y - 0.5).abs() <= LINEAR);
            assert!(zig.point(x.t1).distance(line.point(x.t2)) <= LINEAR);
        }
        let trimmed = Curve2::Trimmed(TrimmedCurve2::new(zig.clone(), 3.25, 6.75));
        assert_eq!(intersect::curves2(&trimmed, &line, LINEAR).len(), 4, "rational {rational}");
    }
    let periodic = Curve2::BSpline(BSplineCurve2::new_periodic(
        vec![p2(0.0, 0.0), p2(1.0, 1.0), p2(2.0, 0.0)],
        vec![0.0, 0.1, 0.9, 1.0],
        vec![1; 4],
        1,
    ));
    assert_eq!(intersect::curves2(&periodic, &line, LINEAR).len(), 2);
}

#[test]
fn composite_spline_endpoint_tolerance() {
    let a = Curve2::BSpline(BSplineCurve2::new(vec![p2(0.0, 0.0), p2(1.0, 0.0), p2(2.0, 0.0)], vec![0.0, 1.0, 2.0], vec![2, 1, 2], 1));
    let b = Curve2::BSpline(BSplineCurve2::new(
        vec![p2(2.0 + 0.5 * LINEAR, 0.0), p2(3.0, 1.0), p2(4.0, 1.0)],
        vec![0.0, 1.0, 2.0],
        vec![2, 1, 2],
        1,
    ));
    let found = intersect::curves2(&a, &b, LINEAR);
    assert_eq!(found.len(), 1, "{found:?}");
}

#[test]
fn small_focal_parabola_crosses_spline() {
    for focal in [1e-11f64, 1e-7, 1.0] {
        let root = -(36.0 * focal).sqrt();
        let first = 2.0 * root;
        let spline = Curve2::BSpline(BSplineCurve2::new(vec![p2(9.0, first), p2(9.0, 0.0)], vec![first, 0.0], vec![2, 2], 1));
        let parabola = Curve2::Trimmed(TrimmedCurve2::new(Curve2::Parabola(Parabola2::new(Frame2::WORLD, focal)), first, 0.0));
        for reversed in [false, true] {
            let found = if reversed { intersect::curves2(&spline, &parabola, LINEAR) } else { intersect::curves2(&parabola, &spline, LINEAR) };
            assert_eq!(found.len(), 1, "focal {focal} reversed {reversed}: {found:?}");
            let (tp, ts) = if reversed { (found[0].t2, found[0].t1) } else { (found[0].t1, found[0].t2) };
            assert!((tp - root).abs() <= PARAMETRIC, "focal {focal} reversed {reversed}: {tp} vs {root}");
            assert!(parabola.point(tp).distance(spline.point(ts)) <= LINEAR);
        }
    }
}

/// `SemiInfiniteCoincidentDomains`: OCCT bounds the line on one side only; here it is
/// trimmed to `[0, 1000]` or `[-1000, 0]`. The overlap is reported by its two ends.
#[test]
fn semi_infinite_coincident_domains() {
    let line = Curve2::Line(Line2::new(p2(0.0, 0.0), Direction2::X));
    for has_first in [false, true] {
        let half = Curve2::Trimmed(if has_first { TrimmedCurve2::new(line.clone(), 0.0, 1000.0) } else { TrimmedCurve2::new(line.clone(), -1000.0, 0.0) });
        for outside in [false, true] {
            let sign = if has_first { -1.0 } else { 1.0 };
            let spline = segment(p2(sign, 0.0), p2(if outside { 2.0 * sign } else { -sign }, 0.0));
            for reversed in [false, true] {
                let found = if reversed { intersect::curves2(&spline, &half, LINEAR) } else { intersect::curves2(&half, &spline, LINEAR) };
                let case = format!("has first {has_first} outside {outside} reversed {reversed}: {found:?}");
                if outside {
                    assert!(found.is_empty(), "{case}");
                } else {
                    assert_eq!(found.len(), 2, "{case}");
                    let xs: Vec<f64> = found.iter().map(|x| x.point.x).collect();
                    let (lo, hi) = (xs[0].min(xs[1]), xs[0].max(xs[1]));
                    assert!((lo - if has_first { 0.0 } else { -1.0 }).abs() <= LINEAR, "{case}");
                    assert!((hi - if has_first { 1.0 } else { 0.0 }).abs() <= LINEAR, "{case}");
                }
            }
        }
    }
}
