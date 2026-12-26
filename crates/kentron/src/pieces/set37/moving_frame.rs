//! Card 1: the Frenet frame of a curve, with its limits.

use crate::pieces::set37::local::{direction, domain, highest, survey, turning, Departure, Local, Terms};
use crate::pieces::set37::vector::{across, cross, dot, finite, length, scale, unit};
use crate::pieces::set37::P3;

/// A curve known by its derivatives.
pub trait Jet {
    /// The n-th derivative at u (n = 0: the point). Any n; zeros past a polynomial's degree.
    /// At the ends of the range, the derivatives from inside it.
    fn derivative(&self, u: f64, n: u32) -> P3;
    fn range(&self) -> (f64, f64);
}

/// Unit tangent, principal normal and binormal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub tangent: P3,
    pub normal: P3,
    pub binormal: P3,
}

/// What a profile carried along a curve can hold on to at one place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Moving {
    Frame(Frame),
    /// The curve runs straight here, in this direction.
    Straight(P3),
    /// The curve stands still here.
    Nowhere,
}

/// The Frenet frame of `curve` at `u`, or its limit from inside the range where the formulas have no value.
/// Where the sides differ at an inner point, it is the frame of the side on which `derivative` answers, or of the side
/// above if both are one.
pub fn frame_at(curve: &dyn Jet, u: f64) -> Moving {
    let Some((lo, hi, u)) = domain(curve, u) else {
        return Moving::Nowhere;
    };
    let span = hi - lo;
    let velocity = scale(curve.derivative(u, 1), span);
    let acceleration = scale(scale(curve.derivative(u, 2), span), span);
    if let Some(frame) = plain_frame(curve.derivative(u, 0), velocity, acceleration) {
        return Moving::Frame(frame);
    }
    let mut best = Moving::Nowhere;
    survey(curve, (lo, hi, u), &mut |local| {
        let found = limit_frame(local);
        if !matches!(found, Moving::Nowhere) && !matches!((found, best), (Moving::Straight(_), Moving::Straight(_))) {
            best = found;
        }
        matches!(found, Moving::Frame(_))
    });
    best
}

/// The frame by the formulas, if rounding errors of the derivatives cannot matter to it.
fn plain_frame(point: P3, velocity: P3, acceleration: P3) -> Option<Frame> {
    let (speed, change) = (length(velocity), length(acceleration));
    let place = if finite(point) { length(point) } else { 0.0 };
    let rounding = f64::EPSILON * (place + speed + change);
    let turning = cross(velocity, acceleration);
    if length(turning) > rounding * (1e6 * change + 1e8 * speed) {
        frame_from(unit(velocity)?, turning)
    } else {
        None
    }
}

fn frame_from(tangent: P3, turning: P3) -> Option<Frame> {
    let binormal = unit(across(unit(turning)?, tangent))?;
    let normal = unit(cross(binormal, tangent))?;
    Some(Frame { tangent, normal, binormal })
}

fn limit_frame(local: &Local) -> Moving {
    let Some(start) = local.departure() else {
        return Moving::Nowhere;
    };
    let framed = bend(local, &start).and_then(|(order, place, terms)| {
        let leading = terms[start.order];
        // A cusp is placed by the first term that moves the curve, an inflection by the first that bends it.
        let strength = if start.order > 1 { length(leading) } else { length(across(terms[order], unit(leading)?)) };
        let (x, side) = local.offset(place, strength);
        frame_from(direction(&terms, start.order, x, side)?, turning(&terms, start.order, order, x, side))
    });
    if let Some(frame) = framed {
        return Moving::Frame(frame);
    }
    let (x, side) = local.offset(start.place, length(start.terms[start.order]));
    direction(&start.terms, start.order, x, side).map_or(Moving::Nowhere, Moving::Straight)
}

/// The order of the first term that bends the curve, at the cusp or at the inflection nearby if there is one, and the
/// place and terms there. None if the curve is straight.
fn bend(local: &Local, start: &Departure) -> Option<(usize, f64, Terms)> {
    // The part of term `n` that leads off the tangent, if it is more than rounding.
    let sideways = |terms: &Terms, n: usize| -> Option<P3> {
        let leading = terms[start.order];
        let part = across(terms[n], unit(leading)?);
        (length(part) > local.zero() * (1.0 + length(terms[n]) / length(leading))).then_some(part)
    };
    if start.order == 1 {
        for order in (3..=highest()).rev() {
            let settled = local.settle(|terms| {
                let part = sideways(terms, order)?;
                Some(-dot(across(terms[order - 1], unit(terms[1])?), part) / (order as f64 * dot(part, part)))
            });
            if let Some((place, terms)) = settled {
                if (2..order).all(|n| sideways(&terms, n).is_none()) {
                    return Some((order, place, terms));
                }
            }
        }
    }
    let order = (start.order + 1..=highest()).find(|&n| sideways(&start.terms, n).is_some())?;
    Some((order, start.place, start.terms))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::pieces::set37::vector::{add, distance, sub};

    /// Σ coefficients[n]·(t − origin)ⁿ on a range.
    #[derive(Clone)]
    pub(crate) struct Polynomial {
        pub coefficients: Vec<P3>,
        pub origin: f64,
        pub range: (f64, f64),
    }

    impl Jet for Polynomial {
        fn derivative(&self, u: f64, n: u32) -> P3 {
            let n = n as usize;
            let mut sum = [0.0; 3];
            for power in (n..self.coefficients.len()).rev() {
                let factor: f64 = (power - n + 1..=power).map(|i| i as f64).product();
                sum = add(scale(sum, u - self.origin), scale(self.coefficients[power], factor));
            }
            sum
        }
        fn range(&self) -> (f64, f64) {
            self.range
        }
    }

    /// (tᵃ, tᵇ, tᶜ) on a range; a power of 0 leaves the coordinate out.
    pub(crate) fn powers(exponents: [usize; 3], range: (f64, f64)) -> Polynomial {
        let mut coefficients = vec![[0.0; 3]; 10];
        for (axis, &power) in exponents.iter().enumerate() {
            if power > 0 {
                coefficients[power][axis] = 1.0;
            }
        }
        Polynomial { coefficients, origin: 0.0, range }
    }

    /// Two curves joined at a parameter; there the derivatives are those of one side.
    pub(crate) struct Joined {
        pub below: Polynomial,
        pub above: Polynomial,
        pub at: f64,
        pub answers_above: bool,
    }

    impl Jet for Joined {
        fn derivative(&self, u: f64, n: u32) -> P3 {
            if u > self.at || (u == self.at && self.answers_above) {
                self.above.derivative(u, n)
            } else {
                self.below.derivative(u, n)
            }
        }
        fn range(&self) -> (f64, f64) {
            (self.below.range.0, self.above.range.1)
        }
    }

    /// A cubic by its control points, with the rounding errors of differences taken far from the origin.
    pub(crate) struct Bezier(pub [P3; 4], pub (f64, f64));

    impl Jet for Bezier {
        fn derivative(&self, u: f64, n: u32) -> P3 {
            if n > 3 {
                return [0.0; 3];
            }
            let width = self.1 .1 - self.1 .0;
            let x = (u - self.1 .0) / width;
            let mut points = self.0.to_vec();
            for i in 0..n {
                let factor = (3 - i) as f64 / width;
                points = points.windows(2).map(|w| scale(sub(w[1], w[0]), factor)).collect();
            }
            while points.len() > 1 {
                points = points.windows(2).map(|w| add(scale(w[0], 1.0 - x), scale(w[1], x))).collect();
            }
            points[0]
        }
        fn range(&self) -> (f64, f64) {
            self.1
        }
    }

    struct Helix {
        centre: P3,
        range: (f64, f64),
    }

    impl Jet for Helix {
        fn derivative(&self, u: f64, n: u32) -> P3 {
            let phase = u + n as f64 * std::f64::consts::FRAC_PI_2;
            let rise = match n {
                0 => 0.5 * u,
                1 => 0.5,
                _ => 0.0,
            };
            let turning = [2.0 * phase.cos(), 2.0 * phase.sin(), rise];
            if n == 0 {
                add(self.centre, turning)
            } else {
                turning
            }
        }
        fn range(&self) -> (f64, f64) {
            self.range
        }
    }

    fn framed(curve: &dyn Jet, u: f64) -> Frame {
        match frame_at(curve, u) {
            Moving::Frame(frame) => {
                let Frame { tangent: t, normal: n, binormal: b } = frame;
                for (x, y, wanted) in [(t, t, 1.0), (n, n, 1.0), (b, b, 1.0), (t, n, 0.0), (n, b, 0.0), (b, t, 0.0)] {
                    assert!((dot(x, y) - wanted).abs() < 1e-14, "{frame:?}");
                }
                assert!(distance(cross(t, n), b) < 1e-14);
                frame
            }
            other => panic!("no frame at {u}: {other:?}"),
        }
    }

    fn check(curve: &dyn Jet, u: f64, tangent: P3, normal: P3, tolerance: f64) {
        let frame = framed(curve, u);
        assert!(distance(frame.tangent, tangent) < tolerance, "tangent {frame:?} at {u}");
        assert!(distance(frame.normal, normal) < tolerance, "normal {frame:?} at {u}");
    }

    const X: P3 = [1.0, 0.0, 0.0];
    const Y: P3 = [0.0, 1.0, 0.0];
    const MINUS_X: P3 = [-1.0, 0.0, 0.0];
    const MINUS_Y: P3 = [0.0, -1.0, 0.0];

    #[test]
    fn limits_at_the_ends_of_power_curves() {
        // Near 0 the tangent is ± the axis of the lowest power; the normal is the side to which the next power pulls.
        check(&powers([1, 3, 0], (0.0, 1.0)), 0.0, X, Y, 1e-14);
        check(&powers([1, 3, 0], (-1.0, 0.0)), 0.0, X, MINUS_Y, 1e-14);
        check(&powers([1, 4, 0], (0.0, 1.0)), 0.0, X, Y, 1e-14);
        check(&powers([1, 4, 0], (-1.0, 0.0)), 0.0, X, Y, 1e-14);
        for c in [0, 4] {
            check(&powers([2, 3, c], (0.0, 1.0)), 0.0, X, Y, 1e-14);
            check(&powers([2, 3, c], (-1.0, 0.0)), 0.0, MINUS_X, MINUS_Y, 1e-14);
        }
        check(&powers([3, 5, 7], (0.0, 1.0)), 0.0, X, Y, 1e-14);
        check(&powers([3, 5, 7], (-1.0, 0.0)), 0.0, X, MINUS_Y, 1e-14);
    }

    #[test]
    fn frames_beside_a_singular_point_are_those_of_the_curve() {
        // (t², t³): C′/t = (2, 3t), turning anticlockwise as t grows, on both sides.
        let cusp = powers([2, 3, 0], (-1.0, 1.0));
        // (t, t³): turning anticlockwise above 0 and clockwise below.
        let inflection = powers([1, 3, 0], (-1.0, 1.0));
        for exponent in 1..=11 {
            for sign in [-1.0, 1.0] {
                let t = sign * 10f64.powi(-exponent);
                let size = (4.0 + 9.0 * t * t).sqrt();
                let tangent = [sign * 2.0 / size, sign * 3.0 * t / size, 0.0];
                check(&cusp, t, tangent, [-tangent[1], tangent[0], 0.0], 1e-11);
                let size = (1.0 + 9.0 * t.powi(4)).sqrt();
                let normal = [-sign * 3.0 * t * t / size, sign / size, 0.0];
                check(&inflection, t, [1.0 / size, 3.0 * t * t / size, 0.0], normal, 1e-11);
            }
        }
    }

    #[test]
    fn inner_singular_points_answer_alike_when_missed_by_rounding() {
        for exponents in [[2, 3, 0], [1, 3, 0], [2, 3, 4], [3, 5, 7]] {
            let mut curve = powers(exponents, (0.0, 1.0));
            curve.origin = 0.3;
            let there = framed(&curve, 0.3);
            for miss in [-2e-16, -5e-17, 1e-16, 3e-16] {
                let beside = framed(&curve, 0.3 + miss);
                assert!(distance(there.tangent, beside.tangent) < 1e-9);
                assert!(distance(there.normal, beside.normal) < 1e-9);
            }
        }
    }

    #[test]
    fn knots_answer_for_the_side_of_the_derivatives() {
        // |t|³ bends towards +y on both sides of 0.
        let mut below = powers([1, 3, 0], (-1.0, 0.0));
        below.coefficients[3] = MINUS_Y;
        let mut curve = Joined { below, above: powers([1, 3, 0], (0.0, 1.0)), at: 0.0, answers_above: true };
        check(&curve, 0.0, X, Y, 1e-9);
        curve.answers_above = false;
        check(&curve, 0.0, X, Y, 1e-9);
        // Straight on one side: the frame of the other, whichever side answers; straight well inside the first.
        let mut half = Joined { below: powers([1, 0, 0], (-1.0, 0.0)), above: powers([1, 3, 0], (0.0, 1.0)), at: 0.0, answers_above: false };
        check(&half, 0.0, X, Y, 1e-6);
        half.answers_above = true;
        check(&half, 0.0, X, Y, 1e-6);
        assert!(matches!(frame_at(&half, -0.5), Moving::Straight(_)));
    }

    #[test]
    fn a_straight_stretch_is_straight_up_to_its_knot() {
        let on = |exponents, range| Polynomial { origin: 0.3, ..powers(exponents, range) };
        // Straight up to 0.3, then a bend towards +y; and the same run the other way round.
        let mut falling = on([1, 3, 0], (0.0, 0.3));
        falling.coefficients[3] = MINUS_Y;
        for answers_above in [false, true] {
            let bend_after = Joined { below: on([1, 0, 0], (0.0, 0.3)), above: on([1, 3, 0], (0.3, 1.0)), at: 0.3, answers_above };
            let bend_before = Joined { below: falling.clone(), above: on([1, 0, 0], (0.3, 1.0)), at: 0.3, answers_above };
            for (curve, to_straight) in [(&bend_after, -1.0), (&bend_before, 1.0)] {
                check(curve, 0.3, X, Y, 1e-9);
                for exponent in 2..=13 {
                    for factor in [1.0, 3.0] {
                        let off = factor * 10f64.powi(-exponent);
                        let found = frame_at(curve, 0.3 + to_straight * off);
                        assert!(matches!(found, Moving::Straight(t) if distance(t, X) < 1e-9), "{found:?} at {off}");
                        let normal = framed(curve, 0.3 - to_straight * off).normal;
                        assert!(dot(normal, Y) > 0.99, "{normal:?} at {off} on the bend");
                    }
                }
            }
        }
    }

    #[test]
    fn helix_frames_follow_the_closed_form() {
        for centre in [[0.0; 3], [1e4, -2e4, 5e3]] {
            let helix = Helix { centre, range: (0.0, 300.0) };
            for i in 0..=100 {
                let u = 3.0 * i as f64;
                let size = 4.25f64.sqrt();
                let tangent = [-2.0 * u.sin() / size, 2.0 * u.cos() / size, 0.5 / size];
                check(&helix, u, tangent, [-u.cos(), -u.sin(), 0.0], 1e-12);
            }
        }
    }

    #[test]
    fn beziers_with_equal_end_points() {
        let (a, b, c) = ([1.0, 2.0, 0.0], [4.0, 2.0, 0.0], [5.0, 6.0, 0.0]);
        // At the start C ≈ a + 3t²(b − a) + t³(...): along b − a = x, bending towards c, which lies on the +y side.
        check(&Bezier([a, a, b, c], (0.0, 1.0)), 0.0, X, Y, 1e-12);
        // Run the other way it arrives along −x; time reversal keeps the normal.
        check(&Bezier([c, b, a, a], (0.0, 1.0)), 1.0, MINUS_X, Y, 1e-12);
        // Three equal points make a straight line.
        assert!(matches!(frame_at(&Bezier([a, a, a, b], (0.0, 1.0)), 0.0), Moving::Straight(t) if distance(t, X) < 1e-12));
    }

    #[test]
    fn straight_and_still_far_from_the_origin() {
        let base = [1e4, -7e3, 3e3];
        let step = [0.7, 0.31, -0.53];
        let along = unit(step).unwrap();
        let points = [0.0, 1.1, 1.9, 3.3].map(|k| add(base, scale(step, k)));
        for scale_of_parameter in [1.0, 1e-3, 1e5] {
            let line = Bezier(points, (0.0, scale_of_parameter));
            for i in 0..=10 {
                match frame_at(&line, scale_of_parameter * i as f64 / 10.0) {
                    Moving::Straight(tangent) => assert!(distance(tangent, along) < 1e-10),
                    other => panic!("{other:?}"),
                }
            }
        }
        assert_eq!(frame_at(&Bezier([base; 4], (0.0, 1.0)), 0.5), Moving::Nowhere);
    }

    #[test]
    fn units_and_parameters_do_not_matter() {
        for size in [1e-3, 1.0, 1e3] {
            for speed in [1e-4, 1.0, 1e4] {
                for u in [0.0, 1e-7, 0.01, 0.4] {
                    let plain = framed(&powers([2, 3, 4], (0.0, 1.0)), u);
                    let mut curve = powers([2, 3, 4], (0.0, speed));
                    for (n, c) in curve.coefficients.iter_mut().enumerate() {
                        *c = scale(*c, size / speed.powi(n as i32));
                    }
                    let scaled = framed(&curve, u * speed);
                    assert!(distance(plain.tangent, scaled.tangent) < 1e-10);
                    assert!(distance(plain.normal, scaled.normal) < 1e-9);
                }
            }
        }
    }

    /// A curve one of whose derivatives cannot be had at 0.
    struct Holed(Polynomial, u32);

    impl Jet for Holed {
        fn derivative(&self, u: f64, n: u32) -> P3 {
            if u == 0.0 && n == self.1 {
                [f64::NAN; 3]
            } else {
                self.0.derivative(u, n)
            }
        }
        fn range(&self) -> (f64, f64) {
            self.0.range
        }
    }

    #[test]
    fn derivatives_that_are_not_finite() {
        for missing in 1..=4 {
            check(&Holed(powers([1, 3, 0], (0.0, 1.0)), missing), 0.0, X, Y, 1e-6);
        }
        let broken = Polynomial { coefficients: vec![[f64::NAN; 3]; 3], origin: 0.0, range: (0.0, 1.0) };
        assert_eq!(frame_at(&broken, 0.5), Moving::Nowhere);
        assert_eq!(frame_at(&powers([1, 2, 3], (0.0, 1.0)), f64::NAN), Moving::Nowhere);
    }
}
