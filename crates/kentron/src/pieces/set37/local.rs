//! A curve near one parameter, as a Taylor polynomial whose terms are lengths. A term says how far that derivative
//! carries the curve within the stretch on which the polynomial holds, so it can be compared with the rounding of
//! points, whatever the unit of length or the scale of the parameter.

use crate::pieces::set37::vector::{add, cross, distance, dot, finite, length, scale, unit};
use crate::pieces::set37::{Jet, P3};

const TERMS: usize = 12;
/// How far (in stretches) from the asked place a singular one is looked for.
const VICINITY: f64 = 0.1;

pub(crate) type Terms = [P3; TERMS + 1];

pub(crate) struct Local {
    pub(crate) terms: Terms,
    /// The asked parameter, counted from the centre of the expansion in stretches.
    here: f64,
    /// +1 if the polynomial holds above the asked parameter, −1 if below it.
    side: f64,
    /// Rounding error of a point of the curve.
    grain: f64,
    /// Rounding error of the parameter, in stretches.
    blur: f64,
}

/// Terms about a place `place` at which the first non-zero one is that of order `order`.
pub(crate) struct Departure {
    pub(crate) order: usize,
    pub(crate) place: f64,
    pub(crate) terms: Terms,
}

/// Finite range of the curve, and `u` brought into it.
pub(crate) fn domain(curve: &dyn Jet, u: f64) -> Option<(f64, f64, f64)> {
    let (lo, hi) = curve.range();
    if !u.is_finite() || !(lo < hi) {
        return None;
    }
    let room = u.abs().max(1.0);
    let lo = if lo.is_finite() { lo } else { u.min(hi) - room };
    let hi = if hi.is_finite() { hi } else { u.max(lo) + room };
    Some((lo, hi, u.clamp(lo, hi)))
}

/// Shows `visit` the curve about `u`, then its sides just beside `u`, until `visit` returns true.
/// Where derivatives that are not finite leave the curve about `u` unknown, places somewhat further away are shown too.
pub(crate) fn survey(curve: &dyn Jet, (lo, hi, u): (f64, f64, f64), visit: &mut dyn FnMut(&Local) -> bool) {
    let span = hi - lo;
    let magnitude = [lo, u, hi].iter().map(|&t| length(curve.derivative(t, 0))).fold(0.0, f64::max);
    let largest = lo.abs().max(hi.abs());
    let blur = 1e-12 * span + 8.0 * f64::EPSILON * largest;
    // No further than `u` may miss a knot by rounding: the other side of a knot that is further away is not asked.
    let beside = 16.0 * f64::EPSILON * (span + largest);
    let away = 1e-3 * span;
    let mut known_here = false;
    for step in [0.0, beside, -beside, away, -away] {
        if step == away && known_here {
            return;
        }
        let centre = u + step;
        if centre < lo || centre > hi {
            continue;
        }
        let mut derivatives = [[0.0; 3]; TERMS + 1];
        let mut known = 0;
        while known <= TERMS {
            let d = curve.derivative(centre, known as u32);
            if !finite(d) {
                break;
            }
            derivatives[known] = d;
            known += 1;
        }
        if known < 2 {
            continue;
        }
        let above = holds_for(curve, centre, hi, &derivatives, magnitude);
        let below = holds_for(curve, centre, lo, &derivatives, magnitude);
        let reach = above.max(below);
        if !(reach > 10.0 * (centre - u).abs()) {
            continue;
        }
        known_here |= known > TERMS || reach > away;
        // The polynomial of a place just beside `u` may begin at a knot between the two. It says nothing of its other
        // side, so `u` counts as the knot.
        let blur = if step.abs() == beside { blur + 2.0 * beside } else { blur };
        let side = match step {
            s if s > 0.0 => 1.0,
            s if s < 0.0 => -1.0,
            // Not a ratio of simple numbers, so that rounding of `u` does not tip the balance.
            _ if above >= 0.37 * below => 1.0,
            _ => -1.0,
        };
        let terms = as_lengths(&derivatives, reach);
        let size: f64 = terms[1..].iter().map(|&c| length(c)).sum();
        let grain = f64::EPSILON * magnitude.max(size);
        if visit(&Local { terms, here: (u - centre) / reach, side, grain, blur: blur / reach }) {
            return;
        }
    }
}

/// Taylor terms for a parameter that is 1 at the distance `stretch`.
fn as_lengths(derivatives: &Terms, stretch: f64) -> Terms {
    let mut terms = *derivatives;
    for (n, term) in terms.iter_mut().enumerate() {
        for i in 1..=n {
            *term = scale(*term, stretch / i as f64);
        }
    }
    terms
}

/// How far from `centre` towards `end` the curve's points are those of the Taylor polynomial.
fn holds_for(curve: &dyn Jet, centre: f64, end: f64, derivatives: &Terms, magnitude: f64) -> f64 {
    let mut stretch = end - centre;
    for _ in 0..50 {
        if stretch == 0.0 {
            return 0.0;
        }
        let terms = as_lengths(derivatives, stretch);
        let run: f64 = terms.iter().enumerate().map(|(n, &c)| n as f64 * length(c)).sum();
        let rounding = 64.0 * f64::EPSILON * magnitude + 8.0 * f64::EPSILON * (1.0 + centre.abs() / stretch.abs()) * run;
        let fits = [1.0, 0.7, 0.45, 0.2].iter().all(|&x| {
            let t = if x == 1.0 && stretch == end - centre { end } else { centre + x * stretch };
            let modelled = terms.iter().rev().fold([0.0; 3], |sum, &c| add(scale(sum, x), c));
            distance(curve.derivative(t, 0), modelled) <= rounding
        });
        if fits {
            return stretch.abs();
        }
        stretch *= 0.5;
    }
    0.0
}

impl Local {
    /// The same curve with every term put through a linear map.
    pub(crate) fn mapped(&self, map: impl Fn(P3) -> P3) -> Local {
        Local { terms: self.terms.map(map), ..*self }
    }

    /// Terms no longer than this may be rounding errors alone.
    pub(crate) fn zero(&self) -> f64 {
        2048.0 * self.grain
    }

    fn terms_about(&self, place: f64) -> Terms {
        let mut moved = self.terms;
        for done in 0..TERMS {
            for n in (done..TERMS).rev() {
                moved[n] = add(moved[n], scale(moved[n + 1], place));
            }
        }
        moved
    }

    /// Terms about the asked place itself.
    pub(crate) fn terms_here(&self) -> Terms {
        self.terms_about(self.here)
    }

    /// The place near the asked one at which `correction` comes to rest, with the terms about it.
    pub(crate) fn settle(&self, correction: impl Fn(&Terms) -> Option<f64>) -> Option<(f64, Terms)> {
        let mut place = self.here;
        for _ in 0..12 {
            let step = correction(&self.terms_about(place))?;
            place += step;
            if !((place - self.here).abs() <= VICINITY) {
                return None;
            }
            if step.abs() <= 1e-17 {
                break;
            }
        }
        let terms = self.terms_about(place);
        correction(&terms)?;
        Some((place, terms))
    }

    /// The place at or near the asked one where the curve stands still, to the highest order there is, or else the
    /// asked place. None if the curve does not move at all.
    pub(crate) fn departure(&self) -> Option<Departure> {
        let zero = self.zero();
        for order in (2..=TERMS).rev() {
            let settled = self.settle(|terms| {
                let leading = terms[order];
                (length(leading) > zero).then(|| -dot(terms[order - 1], leading) / (order as f64 * dot(leading, leading)))
            });
            if let Some((place, terms)) = settled {
                if terms[1..order].iter().all(|&c| length(c) <= zero) {
                    return Some(Departure { order, place, terms });
                }
            }
        }
        let terms = self.terms_here();
        let order = (1..=TERMS).find(|&n| length(terms[n]) > zero)?;
        Some(Departure { order, place: self.here, terms })
    }

    /// Where the asked place lies as seen from a singular one fixed by a term of length `strength`: how far off, and
    /// on which side. Offsets that may be rounding errors are none, and the side is then the one the curve is known on.
    pub(crate) fn offset(&self, place: f64, strength: f64) -> (f64, f64) {
        let x = self.here - place;
        if x.abs() <= self.blur + 64.0 * self.grain / strength {
            (0.0, self.side)
        } else {
            (x, x.signum())
        }
    }
}

/// `side` to the power `n`.
pub(crate) fn parity(side: f64, n: usize) -> f64 {
    if n % 2 == 0 {
        1.0
    } else {
        side
    }
}

/// Direction of the first derivative at offset `x` from a place where the terms below `order` vanish.
pub(crate) fn direction(terms: &Terms, order: usize, x: f64, side: f64) -> Option<P3> {
    let velocity = (order..=TERMS).rev().fold([0.0; 3], |sum, n| add(scale(sum, x), scale(terms[n], n as f64)));
    unit(scale(velocity, parity(side, order - 1)))
}

/// Direction of the first derivative × the second at offset `x` from a place where the terms below `order` vanish
/// and those below `bend` are parallel to that of `order`.
///
/// With C′ = xᵏ⁻¹·A(x), C′ × C″ = x²ᵏ⁻²·(A × A′), and A × A′ = Σ i·j·(j − i)·(cᵢ × cⱼ)·xⁱ⁺ʲ⁻²ᵏ⁻¹ over i < j, whose first
/// non-zero power is taken out.
pub(crate) fn turning(terms: &Terms, order: usize, bend: usize, x: f64, side: f64) -> P3 {
    let mut sum = [0.0; 3];
    for i in order..TERMS {
        for j in bend.max(i + 1)..=TERMS {
            let weight = (i * j * (j - i)) as f64 * x.powi((i + j - order - bend) as i32);
            sum = add(sum, scale(cross(terms[i], terms[j]), weight));
        }
    }
    scale(sum, parity(side, bend - order - 1))
}

/// Highest order of the terms.
pub(crate) const fn highest() -> usize {
    TERMS
}
