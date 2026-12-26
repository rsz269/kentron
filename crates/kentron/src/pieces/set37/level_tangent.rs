//! Card 2: the direction in which a curve advances, seen along a fixed one.

use crate::pieces::set37::local::{direction, domain, survey};
use crate::pieces::set37::vector::{across, finite, length, scale, unit};
use crate::pieces::set37::{Jet, P3};

/// The unit direction of the curve's tangent less its part along `up`, or its limit from inside the range where the
/// curve runs along `up`, or stands still, at `u` only. None where it does so all around `u`.
pub fn level_tangent(curve: &dyn Jet, up: P3, u: f64) -> Option<P3> {
    let up = unit(up)?;
    let (lo, hi, u) = domain(curve, u)?;
    // Taking the part along `up` away twice leaves none of it, also when it was nearly all.
    let level = |v: P3| unit(across(unit(across(v, up))?, up));

    let point = curve.derivative(u, 0);
    let velocity = scale(curve.derivative(u, 1), hi - lo);
    if finite(velocity) {
        let place = if finite(point) { length(point) } else { 0.0 };
        if length(across(velocity, up)) > 1e8 * f64::EPSILON * (place + length(velocity)) {
            return level(velocity);
        }
    }

    let mut found = None;
    survey(curve, (lo, hi, u), &mut |local| {
        let seen = local.mapped(|c| across(c, up));
        found = seen.departure().and_then(|start| {
            let (x, side) = seen.offset(start.place, length(start.terms[start.order]));
            level(direction(&start.terms, start.order, x, side)?)
        });
        found.is_some()
    });
    found
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pieces::set37::moving_frame::tests::{powers, Bezier, Joined, Polynomial};
    use crate::pieces::set37::vector::{add, distance, dot};

    const Z: P3 = [0.0, 0.0, 1.0];

    fn check(curve: &dyn Jet, up: P3, u: f64, wanted: P3, tolerance: f64) {
        let found = level_tangent(curve, up, u).expect("a direction");
        assert!(distance(found, wanted) < tolerance, "{found:?} at {u}");
        assert!(dot(found, up).abs() < 1e-15 && (length(found) - 1.0).abs() < 1e-15);
    }

    #[test]
    fn ordinary_and_steep_places() {
        // (t, t², t): seen from above, along (1, 2t).
        let curve = powers([1, 2, 1], (0.0, 1.0));
        for t in [0.0, 0.3, 1.0] {
            let wanted = unit([1.0, 2.0 * t, 0.0]).unwrap();
            check(&curve, Z, t, wanted, 1e-14);
        }
        let mut steep = curve.clone();
        steep.coefficients[1] = [1e-6, 0.0, 1.0];
        steep.coefficients[2] = [0.0; 3];
        check(&steep, Z, 0.5, [1.0, 0.0, 0.0], 1e-9);
    }

    #[test]
    fn limits_where_the_curve_rises_or_stands() {
        // (t², t³, t) rises at 0; seen from above it is a cusp there, left along (2, 3t)·t.
        let rising = powers([2, 3, 1], (-1.0, 1.0));
        for exponent in 1..=11 {
            for sign in [-1.0, 1.0] {
                let t = sign * 10f64.powi(-exponent);
                check(&rising, Z, t, scale(unit([2.0, 3.0 * t, 0.0]).unwrap(), sign), 1e-11);
            }
        }
        check(&powers([2, 3, 1], (0.0, 1.0)), Z, 0.0, [1.0, 0.0, 0.0], 1e-14);
        check(&powers([2, 3, 1], (-1.0, 0.0)), Z, 0.0, [-1.0, 0.0, 0.0], 1e-14);
        check(&powers([3, 5, 2], (-1.0, 0.0)), Z, 0.0, [1.0, 0.0, 0.0], 1e-14);
    }

    #[test]
    fn a_rising_stretch_has_no_direction_up_to_its_knot() {
        // Straight up to t = 0.3, then leaving along +x by the fourth power, which reverses if carried back over the knot.
        let on = |exponents, range| Polynomial { origin: 0.3, ..powers(exponents, range) };
        for answers_above in [false, true] {
            let curve = Joined { below: on([0, 0, 1], (0.0, 0.3)), above: on([4, 5, 1], (0.3, 1.0)), at: 0.3, answers_above };
            check(&curve, Z, 0.3, [1.0, 0.0, 0.0], 1e-9);
            for exponent in 2..=13 {
                for factor in [1.0, 3.0] {
                    let off = factor * 10f64.powi(-exponent);
                    assert_eq!(level_tangent(&curve, Z, 0.3 - off), None, "{off} before the knot");
                    let after = level_tangent(&curve, Z, 0.3 + off).expect("a direction");
                    assert!(after[0] > 0.99, "{after:?} at {off} after the knot");
                }
            }
        }
    }

    #[test]
    fn none_along_up_and_for_bad_input() {
        let up = unit([0.3, -0.4, 0.8]).unwrap();
        let base = [1e4, 5e3, -8e3];
        let line = Bezier([0.0, 1.0, 1.7, 3.1].map(|k| add(base, scale(up, k))), (0.0, 1.0));
        for i in 0..=8 {
            assert_eq!(level_tangent(&line, up, i as f64 / 8.0), None);
        }
        assert_eq!(level_tangent(&Bezier([base; 4], (0.0, 1.0)), up, 0.2), None);
        assert_eq!(level_tangent(&powers([1, 2, 3], (0.0, 1.0)), [0.0; 3], 0.5), None);
        assert_eq!(level_tangent(&powers([1, 2, 3], (0.0, 1.0)), Z, f64::NAN), None);
    }
}
