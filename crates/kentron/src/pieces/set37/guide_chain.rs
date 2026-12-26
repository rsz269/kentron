//! Card 3: edges end to end as one path.

use crate::pieces::set37::vector::{distance, length, scale};
use crate::pieces::set23::Path;
use crate::pieces::set37::P3;

/// A curve, run from one parameter to another; backwards if `from > to`.
pub struct RunPiece<C> {
    pub curve: C,
    pub from: f64,
    pub to: f64,
}

pub trait PieceCurve {
    /// Point, first and second derivative.
    fn d2(&self, t: f64) -> (P3, P3, P3);
    /// Point and derivatives at a break or an end of a stretch, seen from the side of larger parameters (`above`) or
    /// smaller ones.
    fn d2_beside(&self, t: f64, above: bool) -> (P3, P3, P3);
    /// Parameters where the first derivative may jump, in increasing order, for the whole curve.
    fn breaks(&self) -> Vec<f64>;
}

/// Part of a piece between two corners, and where it begins and ends on the path.
struct Stretch {
    piece: usize,
    from: f64,
    to: f64,
    start: f64,
    end: f64,
}

/// Pieces run one after the other. The parameter is about the arc length: every stretch between corners is run at a
/// mean speed of about 1.
pub struct GuideChain<C> {
    curves: Vec<C>,
    stretches: Vec<Stretch>,
    total: f64,
    closed: bool,
}

/// The path that runs the pieces in their order. None for no pieces, or a piece of no extent.
pub fn guide_chain<C: PieceCurve>(pieces: Vec<RunPiece<C>>, closed: bool) -> Option<GuideChain<C>> {
    let mut curves = Vec::with_capacity(pieces.len());
    let mut stretches = Vec::new();
    for (piece, RunPiece { curve, from, to }) in pieces.into_iter().enumerate() {
        let extent = to - from;
        if !extent.is_finite() || extent == 0.0 {
            return None;
        }
        let rounding = 1e-12 * extent.abs() + 4.0 * f64::EPSILON * from.abs().max(to.abs());
        let mut stops = curve.breaks();
        stops.retain(|b| *b > from.min(to) + rounding && *b < from.max(to) - rounding);
        stops.sort_by(f64::total_cmp);
        stops.dedup();
        if extent < 0.0 {
            stops.reverse();
        }
        stops.push(to);
        let mut begin = from;
        for stop in stops {
            // `end` holds the length until all lengths are known.
            let end = estimated_length(&curve, begin, stop);
            stretches.push(Stretch { piece, from: begin, to: stop, start: 0.0, end });
            begin = stop;
        }
        curves.push(curve);
    }
    if curves.is_empty() {
        return None;
    }
    let sum: f64 = stretches.iter().map(|s| s.end).sum();
    // Even a stretch that stands still gets some room, so that corners stay apart.
    let least = if sum > 0.0 { 1e-9 * sum } else { 1.0 };
    let mut total = 0.0;
    for stretch in &mut stretches {
        stretch.start = total;
        total += stretch.end.max(least);
        stretch.end = total;
    }
    Some(GuideChain { curves, stretches, total, closed })
}

/// Length of a part of a curve, roughly; 0 if it cannot be had.
fn estimated_length(curve: &impl PieceCurve, from: f64, to: f64) -> f64 {
    const SAMPLES: usize = 16;
    let speeds: f64 = (0..SAMPLES).map(|i| length(curve.d2(from + (to - from) * (i as f64 + 0.5) / SAMPLES as f64).1)).sum();
    let run = speeds / SAMPLES as f64 * (to - from).abs();
    if run.is_finite() && run > 0.0 {
        return run;
    }
    let chord = distance(curve.d2_beside(from, to > from).0, curve.d2_beside(to, to < from).0);
    if chord.is_finite() {
        chord
    } else {
        0.0
    }
}

impl<C: PieceCurve> Path for GuideChain<C> {
    fn range(&self) -> (f64, f64) {
        (0.0, self.total)
    }

    fn d2(&self, t: f64) -> (P3, P3, P3) {
        let t = if t > 0.0 { t.min(self.total) } else { 0.0 };
        let index = self.stretches.partition_point(|s| s.start <= t).max(1) - 1;
        let Stretch { piece, from, to, start, end } = self.stretches[index];
        let curve = &self.curves[piece];
        let rounding = 4.0 * f64::EPSILON * self.total;
        let (point, first, second) = if t - start <= rounding {
            curve.d2_beside(from, to > from)
        } else if end - t <= rounding {
            curve.d2_beside(to, to < from)
        } else {
            curve.d2(from + (to - from) * ((t - start) / (end - start)))
        };
        let rate = (to - from) / (end - start);
        (point, scale(first, rate), scale(scale(second, rate), rate))
    }

    fn corners(&self) -> Vec<f64> {
        self.stretches[1..].iter().map(|s| s.start).collect()
    }

    fn closed(&self) -> bool {
        self.closed
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pieces::set37::vector::{add, sub};

    /// A polyline through `points`, one parameter unit times `pace` per side.
    struct Polyline {
        points: Vec<P3>,
        pace: f64,
    }

    impl Polyline {
        fn on(&self, side: usize, t: f64) -> (P3, P3, P3) {
            let side = side.min(self.points.len() - 2);
            let step = sub(self.points[side + 1], self.points[side]);
            (add(self.points[side], scale(step, t / self.pace - side as f64)), scale(step, 1.0 / self.pace), [0.0; 3])
        }
    }

    impl PieceCurve for Polyline {
        fn d2(&self, t: f64) -> (P3, P3, P3) {
            self.on((t / self.pace).max(0.0) as usize, t)
        }
        fn d2_beside(&self, t: f64, above: bool) -> (P3, P3, P3) {
            let near = (t / self.pace).round() as usize;
            self.on(if above { near } else { near.max(1) - 1 }, t)
        }
        fn breaks(&self) -> Vec<f64> {
            (0..self.points.len()).map(|i| i as f64 * self.pace).collect()
        }
    }

    fn chain() -> GuideChain<Polyline> {
        // (0,0) → (3,0) → (3,4), then (3,4) → (13,4) as the middle side of a longer polyline run backwards.
        let first = Polyline { points: vec![[0.0; 3], [3.0, 0.0, 0.0], [3.0, 4.0, 0.0]], pace: 1.0 };
        let points = vec![[13.0, 9.0, 0.0], [13.0, 4.0, 0.0], [3.0, 4.0, 0.0], [3.0, 9.0, 0.0]];
        let second = Polyline { points, pace: 1e3 };
        let pieces = vec![RunPiece { curve: first, from: 0.0, to: 2.0 }, RunPiece { curve: second, from: 2e3, to: 1e3 }];
        guide_chain(pieces, false).unwrap()
    }

    #[test]
    fn runs_the_pieces_in_order() {
        let path = chain();
        let (lo, hi) = path.range();
        assert!((hi - lo - 17.0).abs() < 1e-12);
        let corners = path.corners();
        assert_eq!(corners.len(), 2);
        assert!((corners[0] - 3.0).abs() < 1e-12 && (corners[1] - 7.0).abs() < 1e-12);
        for (t, point, along) in [
            (0.0, [0.0; 3], [1.0, 0.0, 0.0]),
            (2.0, [2.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            (5.0, [3.0, 2.0, 0.0], [0.0, 1.0, 0.0]),
            (10.0, [6.0, 4.0, 0.0], [1.0, 0.0, 0.0]),
            (17.0, [13.0, 4.0, 0.0], [1.0, 0.0, 0.0]),
            (17.0 + 1e-13, [13.0, 4.0, 0.0], [1.0, 0.0, 0.0]),
            (-1e-15, [0.0; 3], [1.0, 0.0, 0.0]),
        ] {
            let (p, d, _) = path.d2(t);
            assert!(distance(p, point) < 1e-11 && distance(d, along) < 1e-11, "{p:?} {d:?} at {t}");
        }
        assert!(!path.closed());
    }

    /// (t², t³, 0): the speed varies and derivatives can be checked by differences.
    struct Cubic;

    impl PieceCurve for Cubic {
        fn d2(&self, t: f64) -> (P3, P3, P3) {
            ([t * t, t * t * t, 0.0], [2.0 * t, 3.0 * t * t, 0.0], [2.0, 6.0 * t, 0.0])
        }
        fn d2_beside(&self, t: f64, _above: bool) -> (P3, P3, P3) {
            self.d2(t)
        }
        fn breaks(&self) -> Vec<f64> {
            vec![-5.0, 1.0, 2.0, 7.0]
        }
    }

    #[test]
    fn derivatives_are_by_the_path_parameter() {
        for (from, to) in [(1.0, 2.0), (2.0, 1.0)] {
            let path = guide_chain(vec![RunPiece { curve: Cubic, from, to }], true).unwrap();
            assert!(path.corners().is_empty() && path.closed());
            let (_, hi) = path.range();
            let (t, h) = (0.4 * hi, 1e-4 * hi);
            let ((before, ..), (_, first, second), (after, ..)) = (path.d2(t - h), path.d2(t), path.d2(t + h));
            assert!(distance(scale(sub(after, before), 0.5 / h), first) < 1e-6);
            let (_, slope_before, _) = path.d2(t - h);
            let (_, slope_after, _) = path.d2(t + h);
            assert!(distance(scale(sub(slope_after, slope_before), 0.5 / h), second) < 1e-6);
            assert_eq!(path.d2(0.0).0, Cubic.d2(from).0);
            assert_eq!(path.d2(hi).0, Cubic.d2(to).0);
        }
    }

    #[test]
    fn refuses_pieces_of_no_extent() {
        assert!(guide_chain(Vec::<RunPiece<Cubic>>::new(), false).is_none());
        for (from, to) in [(1.0, 1.0), (0.0, f64::INFINITY), (f64::NAN, 1.0)] {
            assert!(guide_chain(vec![RunPiece { curve: Cubic, from, to }], false).is_none());
        }
    }
}
