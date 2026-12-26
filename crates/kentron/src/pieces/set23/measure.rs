//! Along one curve: its smooth stretches, its arc length, its unit tangent; and the
//! bracketed root finder used for both arc length and planes.

use super::vector::{along, dot, norm, scaled, sub, unit};
use super::{Path, P3};

/// The ends of the smooth stretches of a path: its range's ends with the corners between.
pub(crate) fn breaks(path: &dyn Path) -> Vec<f64> {
    let (first, last) = path.range();
    let mut out = vec![first];
    for c in path.corners() {
        if c > out[out.len() - 1] && c < last {
            out.push(c);
        }
    }
    out.push(last);
    out
}

/// The zero of an increasing (through the zero) continuous function between `below`, where
/// it is negative, and `above`, where it is positive; either may be the greater number.
/// `eval` gives the value and the slope. The slope is only ever a hint.
///
/// A Newton step is taken as long as it stays in the bracket and the last one cut the value
/// to a quarter; otherwise the bracket is halved, after which Newton gets a fresh chance.
pub(crate) fn settle(eval: &dyn Fn(f64) -> (f64, f64), below: f64, above: f64, floor: f64) -> f64 {
    let (mut below, mut above) = (below, above);
    let mut x = 0.5 * (below + above);
    let mut to_beat = f64::INFINITY;
    for _ in 0..200 {
        let (value, slope) = eval(x);
        if value == 0.0 {
            return x;
        }
        if value < 0.0 {
            below = x;
        } else {
            above = x;
        }
        let middle = 0.5 * (below + above);
        if (above - below).abs() <= floor {
            return middle;
        }
        let guess = x - value / slope;
        if (guess - x).abs() <= floor {
            return x;
        }
        let inside = guess > below.min(above) && guess < below.max(above);
        if inside && value.abs() <= to_beat {
            to_beat = 0.25 * value.abs();
            x = guess;
        } else {
            to_beat = f64::INFINITY;
            x = middle;
        }
    }
    x
}

/// Arc length by the five-point Gauss–Legendre rule. Its nodes are the zeros of the fifth
/// Legendre polynomial, x (63 x⁴ − 70 x² + 15) / 8, written in closed form.
struct Rule {
    node: [f64; 2],
    weight: [f64; 3],
}

impl Rule {
    fn new() -> Rule {
        let inner = 2.0 * (10.0f64 / 7.0).sqrt();
        let spread = 13.0 * 70.0f64.sqrt();
        Rule {
            node: [(5.0 - inner).sqrt() / 3.0, (5.0 + inner).sqrt() / 3.0],
            weight: [128.0 / 225.0, (322.0 + spread) / 900.0, (322.0 - spread) / 900.0],
        }
    }

    fn length(&self, path: &dyn Path, a: f64, b: f64) -> f64 {
        let (centre, half) = (0.5 * (a + b), 0.5 * (b - a));
        let speed = |x: f64| norm(path.d2(centre + half * x).1);
        let mut sum = self.weight[0] * speed(0.0);
        for i in 0..2 {
            sum += self.weight[i + 1] * (speed(-self.node[i]) + speed(self.node[i]));
        }
        half * sum
    }
}

/// Arc length along a path: parameters, and the length from the start to each, close enough
/// together for one application of the rule between two of them.
pub(crate) struct Meter {
    rule: Rule,
    marks: Vec<f64>,
    sums: Vec<f64>,
}

const PANELS: usize = 12;
const LENGTH_TOLERANCE: f64 = 1e-12;
const LENGTH_DEPTH: u32 = 40;

impl Meter {
    pub(crate) fn new(path: &dyn Path) -> Meter {
        let rule = Rule::new();
        let ends = breaks(path);
        let mut panels = Vec::new();
        let mut rough = 0.0;
        for w in ends.windows(2) {
            let mut a = w[0];
            for i in 1..=PANELS {
                let b = if i == PANELS { w[1] } else { w[0] + (w[1] - w[0]) * i as f64 / PANELS as f64 };
                let l = rule.length(path, a, b);
                rough += l;
                panels.push((a, b, l, 0u32));
                a = b;
            }
        }
        let allowed = LENGTH_TOLERANCE * rough;
        let mut marks = vec![ends[0]];
        let mut sums = vec![0.0];
        let mut total = 0.0;
        // The pending panels are taken from the front of the curve on.
        panels.reverse();
        while let Some((a, b, whole, depth)) = panels.pop() {
            let m = 0.5 * (a + b);
            let left = rule.length(path, a, m);
            let right = rule.length(path, m, b);
            if (left + right - whole).abs() > allowed && depth < LENGTH_DEPTH {
                panels.push((m, b, right, depth + 1));
                panels.push((a, m, left, depth + 1));
            } else {
                total += left;
                marks.push(m);
                sums.push(total);
                total += right;
                marks.push(b);
                sums.push(total);
            }
        }
        Meter { rule, marks, sums }
    }

    pub(crate) fn total(&self) -> f64 {
        self.sums[self.sums.len() - 1]
    }

    /// The length from the start to parameter `t`.
    pub(crate) fn length_to(&self, path: &dyn Path, t: f64) -> f64 {
        let n = self.marks.len();
        if t >= self.marks[n - 1] {
            return self.total();
        }
        let i = self.marks.partition_point(|m| *m <= t);
        if i == 0 {
            return 0.0;
        }
        self.sums[i - 1] + self.rule.length(path, self.marks[i - 1], t)
    }

    /// The parameter at `length` from the start.
    pub(crate) fn parameter_at(&self, path: &dyn Path, length: f64) -> f64 {
        let n = self.marks.len();
        if length >= self.total() {
            return self.marks[n - 1];
        }
        let i = self.sums.partition_point(|s| *s <= length);
        if i == 0 {
            return self.marks[0];
        }
        let (a, b) = (self.marks[i - 1], self.marks[i]);
        let wanted = length - self.sums[i - 1];
        if wanted <= 0.0 {
            return a;
        }
        let eval = |u: f64| (self.rule.length(path, a, u) - wanted, norm(path.d2(u).1));
        settle(&eval, a, b, resolution(self.marks[0], self.marks[n - 1]))
    }
}

/// The distance under which two parameters of a range count as the same.
pub(crate) fn resolution(first: f64, last: f64) -> f64 {
    2.0 * f64::EPSILON * first.abs().max(last.abs())
}

/// One smooth stretch of a spine piece.
#[derive(Clone, Copy)]
pub(crate) struct Stretch {
    pub lo: f64,
    pub hi: f64,
    /// Whether `lo`, `hi` are corners inside the piece, where the path's own derivative may
    /// be that of the other side.
    pub lo_corner: bool,
    pub hi_corner: bool,
    /// Mean speed: length over parameter span.
    pub pace: f64,
}

impl Stretch {
    /// Whether the stretch has any length, and so a tangent.
    pub(crate) fn has_length(&self) -> bool {
        self.pace > 0.0
    }
}

/// Speeds under this share of the mean speed count as vanishing.
const STILL: f64 = 1e-9;

/// The unit tangent at `t` of the stretch, taken from inside it; None where it has none.
pub(crate) fn heading(path: &dyn Path, on: &Stretch, t: f64) -> Option<P3> {
    if !on.has_length() {
        return None;
    }
    let span = on.hi - on.lo;
    let at_hi = t >= on.hi;
    let at_lo = !at_hi && t <= on.lo;
    let inward = if at_hi { -1.0 } else { 1.0 };
    let (_, mut velocity, mut bend) = path.d2(t);

    if (at_lo && on.lo_corner) || (at_hi && on.hi_corner) {
        // Taylor from just inside: V(t) = V(t+e) − e V'(t+e) + O(e²). The path's own value
        // is kept where it agrees, being exact.
        let e = inward * 1e-6 * span;
        let (_, v, b) = path.d2(t + e);
        let limit = along(v, -e, b);
        if norm(sub(limit, velocity)) > 1e-9 * on.pace {
            velocity = limit;
            bend = b;
        }
    }

    let speed = norm(velocity);
    if speed > STILL * on.pace {
        return unit(velocity);
    }
    if norm(bend) * span > 1e-6 * on.pace {
        // A simple zero at t0 near t: V ≈ (t − t0) V'. At the stretch's ends the side is
        // known; inside, V itself tells it unless it is mere rounding.
        let side = if !at_lo && !at_hi && speed > 1e-14 * on.pace { dot(velocity, bend) } else { inward };
        return unit(scaled(if side < 0.0 { -1.0 } else { 1.0 }, bend));
    }
    // A zero of higher order: V = hᵐ × (smooth), so the unit tangent is smooth in h; the
    // cubic through its values at h, 2h, 3h, 4h is carried back to h = 0.
    let room = if at_hi { t - on.lo } else { on.hi - t };
    for share in [1e-3, 1e-2, 5e-2] {
        let h = inward * (share * span).min(room / 8.0);
        let look = |i: f64| path.d2(t + i * h).1;
        let near = look(1.0);
        let clear_of_rounding = norm(near) > 1e-8 * on.pace;
        if !clear_of_rounding {
            continue;
        }
        if let (Some(a), Some(b), Some(c), Some(d)) = (unit(near), unit(look(2.0)), unit(look(3.0)), unit(look(4.0))) {
            let mut sum = [0.0; 3];
            for (k, v) in [(4.0, a), (-6.0, b), (4.0, c), (-1.0, d)] {
                sum = along(sum, k, v);
            }
            return unit(sum);
        }
    }
    None
}
