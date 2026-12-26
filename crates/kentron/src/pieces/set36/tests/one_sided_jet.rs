use crate::pieces::set36::{one_sided_jet, PiecewiseCurve, P3};

/// A polyline over its knots: piece i starts at heights[i] and rises with slopes[i].
struct Polyline {
    knots: Vec<f64>,
    heights: Vec<f64>,
    slopes: Vec<f64>,
    period: Option<f64>,
}

impl PiecewiseCurve for Polyline {
    fn knots(&self) -> &[f64] {
        &self.knots
    }
    fn period(&self) -> Option<f64> {
        self.period
    }
    fn piece(&self, i: usize, u: f64, order: usize) -> Vec<P3> {
        let value = [u, self.heights[i] + self.slopes[i] * (u - self.knots[i]), 0.0];
        let slope = [1.0, self.slopes[i], 0.0];
        (0..=order).map(|k| [value, slope, [0.0; 3]][k.min(2)]).collect()
    }
}

/// Up with slope 1 on [0, 1], down with slope −1 on [1, 2].
fn roof(period: Option<f64>) -> Polyline {
    Polyline { knots: vec![0.0, 1.0, 2.0], heights: vec![0.0, 1.0], slopes: vec![1.0, -1.0], period }
}

fn slope(curve: &Polyline, first: f64, last: f64, u: f64) -> f64 {
    one_sided_jet(curve, first, last, u, 1)[1][1]
}

const NOISE: [f64; 5] = [-3e-15, -2.3e-16, 0.0, 2.3e-16, 3e-15];

#[test]
fn sides_at_a_corner() {
    let curve = roof(None);
    for a in NOISE {
        for b in NOISE {
            // The end of the range and the parameter miss the corner independently.
            assert_eq!(slope(&curve, 1.0 + a, 2.0, 1.0 + b), -1.0);
            assert_eq!(slope(&curve, 0.0, 1.0 + a, 1.0 + b), 1.0);
        }
        assert_eq!(slope(&curve, 0.0, 2.0, 1.0 + a), slope(&curve, 0.0, 2.0, 1.0));
    }
    // An overlap that is more than rounding counts.
    assert_eq!(slope(&curve, 1.0 - 1e-6, 2.0, 1.0 - 1e-6), 1.0);
    assert_eq!(slope(&curve, 0.0, 1.0 + 1e-6, 1.0 + 1e-6), -1.0);
}

#[test]
fn across_periods() {
    let curve = roof(Some(2.0));
    for turn in [-1000.0f64, -1.0, 0.0, 1.0, 7.0, 1000.0] {
        let start = 2.0 * turn;
        for a in [-1.0, 0.0, 1.0].map(|x| x * 1e-15 * (1.0 + start.abs())) {
            assert_eq!(slope(&curve, start + a, start + 1.0, start), 1.0);
            assert_eq!(slope(&curve, start - 1.0, start + a, start), -1.0);
            assert_eq!(slope(&curve, start + 1.0 + a, start + 5.0, start + 1.0), -1.0);
            assert_eq!(slope(&curve, start - 3.0, start + 1.0 + a, start + 1.0), 1.0);
        }
        for i in 0..40 {
            let u = start - 2.0 + 0.1 * i as f64 + 0.05;
            let height = 1.0 - (u - start - 1.0).rem_euclid(2.0).min(2.0 - (u - start - 1.0).rem_euclid(2.0));
            let jet = one_sided_jet(&curve, start - 2.0, start + 2.0, u, 2);
            assert!((jet[0][1] - height).abs() < 1e-11);
            assert_eq!(jet.len(), 3);
        }
    }
}

#[test]
fn beyond_the_knots_the_end_pieces_go_on() {
    let curve = roof(None);
    assert_eq!(one_sided_jet(&curve, -5.0, 9.0, -3.0, 1), vec![[-3.0, -3.0, 0.0], [1.0, 1.0, 0.0]]);
    assert_eq!(one_sided_jet(&curve, -5.0, 9.0, 8.0, 1), vec![[8.0, -6.0, 0.0], [1.0, -1.0, 0.0]]);
    assert_eq!(slope(&curve, 3.0, 4.0, 3.5), -1.0);
    assert_eq!(slope(&curve, -4.0, -3.0, -3.0), 1.0);
    assert_eq!(slope(&curve, f64::NEG_INFINITY, f64::INFINITY, 0.5), 1.0);
}

#[test]
fn slightly_outside_the_range() {
    let curve = roof(None);
    assert_eq!(slope(&curve, 1.0, 2.0, 0.999), -1.0);
    assert_eq!(slope(&curve, 0.0, 1.0, 1.001), 1.0);
}

/// The knots of the curve are in the millions here, and so is their rounding.
#[test]
fn far_from_zero() {
    let shift = 3e6;
    let knots = vec![shift, shift + 1.0, shift + 2.0];
    let curve = Polyline { knots, heights: vec![0.0, 1.0], slopes: vec![1.0, -1.0], period: None };
    assert_eq!(slope(&curve, shift + 1.0 - 1e-9, shift + 2.0, shift + 1.0), -1.0);
    assert_eq!(slope(&curve, shift, shift + 1.0 + 1e-9, shift + 1.0), 1.0);
}
