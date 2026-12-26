//! X1: from the critical parameters of the distance to the extrema reported.

use super::conics::{self, Root};
use super::sampled;
use super::vector::{add, dot, largest, norm, scale, sub};
use super::{CurveView, Extremum, Form, INFINITE, P3, PARAMETRIC};
use std::f64::consts::TAU;

/// The domain asked for, and what of it needs searching.
struct Window {
    /// Searched range. For a periodic curve never more than one period: later periods
    /// repeat the same points, which the merging by tolerance would remove again.
    lo: f64,
    hi: f64,
    open_lo: bool,
    open_hi: bool,
    period: Option<f64>,
    /// The searched range is exactly one period.
    cyclic: bool,
    /// The ends that count as ends: bounded, and not of a whole number of periods.
    end_lo: Option<f64>,
    end_hi: Option<f64>,
}

impl Window {
    fn new(first: f64, last: f64, period: Option<f64>) -> Self {
        let open_lo = first <= -INFINITE;
        let open_hi = last >= INFINITE;
        let mut window = Window {
            lo: if open_lo { f64::NEG_INFINITY } else { first },
            hi: if open_hi { f64::INFINITY } else { last },
            open_lo,
            open_hi,
            period,
            cyclic: false,
            end_lo: (!open_lo).then_some(first),
            end_hi: (!open_hi).then_some(last),
        };
        let Some(period) = period else { return window };
        if open_lo || open_hi {
            window.lo = if !open_lo {
                first
            } else if !open_hi {
                last - period
            } else {
                0.0
            };
            window.hi = if !open_lo || open_hi { window.lo + period } else { last };
            window.cyclic = true;
        } else if last - first >= period - PARAMETRIC {
            let span = last - first;
            let rounding = 8.0 * f64::EPSILON * first.abs().max(last.abs());
            if (span - (span / period).round() * period).abs() <= PARAMETRIC + rounding {
                window.end_lo = None;
                window.end_hi = None;
            }
            window.hi = first + period;
            window.cyclic = true;
        }
        window.open_lo = false;
        window.open_hi = false;
        window
    }

    /// The parameter in the searched range that stands for `t`, exactly at an end when
    /// within PARAMETRIC of it; `None` if there is none.
    fn settle(&self, t: f64) -> Option<f64> {
        let mut s = t;
        if let Some(period) = self.period {
            if !(s >= self.lo && s < self.lo + period) {
                s = self.lo + (s - self.lo).rem_euclid(period);
            }
            if self.lo + period - s <= PARAMETRIC {
                s -= period;
            }
        }
        if (s - self.lo).abs() <= PARAMETRIC {
            let only_end_is_hi = self.cyclic && self.end_lo.is_none() && self.end_hi == Some(self.hi);
            return Some(if only_end_is_hi { self.hi } else { self.lo });
        }
        if !self.cyclic && (s - self.hi).abs() <= PARAMETRIC {
            return Some(self.hi);
        }
        (s > self.lo && s < self.hi).then_some(s)
    }
}

/// The point of a conic or line.
fn point_of(form: &Form, t: f64) -> P3 {
    let combine = |c: P3, a: f64, x: P3, b: f64, y: P3| add(c, add(scale(x, a), scale(y, b)));
    match *form {
        Form::Line { origin, direction } => add(origin, scale(direction, t)),
        Form::Circle { centre, x, y, radius } => combine(centre, radius * t.cos(), x, radius * t.sin(), y),
        Form::Ellipse { centre, x, y, major, minor } => combine(centre, major * t.cos(), x, minor * t.sin(), y),
        Form::Hyperbola { centre, x, y, major, minor } => combine(centre, major * t.cosh(), x, minor * t.sinh(), y),
        Form::Parabola { vertex, x, y, focal } => combine(vertex, t * t / (4.0 * focal), x, t, y),
        Form::Other => [f64::NAN; 3],
    }
}

/// The critical parameters for a closed form, `None` when the distance does not vary.
fn conic_roots(form: &Form, p: P3) -> Option<Vec<Root>> {
    let local = |c: P3, x: P3, y: P3| {
        let r = sub(p, c);
        (dot(r, x), dot(r, y), largest(p) + largest(c))
    };
    match *form {
        Form::Line { origin, direction } => {
            Some(vec![(dot(sub(p, origin), direction) / dot(direction, direction), true)])
        }
        Form::Circle { centre, x, y, radius } => {
            let (u, v, size) = local(centre, x, y);
            conics::circle(u, v, radius, size)
        }
        Form::Ellipse { centre, x, y, major, minor } => {
            let (u, v, size) = local(centre, x, y);
            conics::ellipse(u, v, major, minor, size)
        }
        Form::Hyperbola { centre, x, y, major, minor } => {
            let (u, v, size) = local(centre, x, y);
            Some(conics::hyperbola(u, v, major, minor, size))
        }
        Form::Parabola { vertex, x, y, focal } => {
            let (u, v, size) = local(vertex, x, y);
            Some(conics::parabola(u, v, focal, size))
        }
        Form::Other => Some(Vec::new()),
    }
}

pub fn extrema(
    curve: &dyn CurveView,
    first: f64,
    last: f64,
    p: P3,
    tolerance: f64,
    minima_only: bool,
    endpoints: bool,
) -> Option<Vec<Extremum>> {
    let good_tolerance = tolerance > 0.0 && tolerance.is_finite();
    let good_domain = first <= last && first < INFINITE && last > -INFINITE;
    let good_point = p.iter().all(|c| c.abs() < INFINITE);
    if !(good_tolerance && good_domain && good_point) {
        return None;
    }

    if last - first < PARAMETRIC {
        let mut found = Vec::new();
        if endpoints {
            let r = sub(curve.d2(first).0, p);
            let square_distance = dot(r, r);
            if !square_distance.is_finite() {
                return None;
            }
            found.push(Extremum { parameter: first, square_distance, is_minimum: true });
        }
        return Some(found);
    }

    let form = match curve.form() {
        // The formula says nothing for f = 0; the curve itself knows what it then is.
        Form::Parabola { focal, .. } if focal.is_nan() || focal <= 0.0 => Form::Other,
        form => form,
    };
    let period = match form {
        Form::Circle { .. } | Form::Ellipse { .. } => Some(TAU),
        Form::Other => curve.period().filter(|t| *t > 0.0 && t.is_finite()),
        _ => None,
    };
    let mut window = Window::new(first, last, period);

    if form == Form::Other {
        let range = sampled::Range {
            lo: window.lo,
            hi: window.hi,
            open_lo: window.open_lo,
            open_hi: window.open_hi,
            period: window.period,
            cyclic: window.cyclic,
        };
        let outcome = sampled::search(curve, p, &range).ok()?;
        window.lo = outcome.lo;
        window.hi = outcome.hi;
        report(outcome.roots, &window, &|t| curve.d2(t).0, p, tolerance, minima_only, endpoints)
    } else {
        let roots = conic_roots(&form, p);
        report(roots, &window, &|t| point_of(&form, t), p, tolerance, minima_only, endpoints)
    }
}

fn report(
    roots: Option<Vec<Root>>,
    window: &Window,
    at: &dyn Fn(f64) -> P3,
    p: P3,
    tolerance: f64,
    minima_only: bool,
    endpoints: bool,
) -> Option<Vec<Extremum>> {
    let Some(roots) = roots else { return Some(Vec::new()) };
    if roots.iter().any(|r| !r.0.is_finite()) {
        return None;
    }
    let mut events: Vec<Root> = roots.iter().filter_map(|r| window.settle(r.0).map(|t| (t, r.1))).collect();
    events.sort_by(|a, b| a.0.total_cmp(&b.0));
    if endpoints {
        add_ends(&mut events, window, at, p);
    }

    // Choosing the kind comes before merging, so that a minimum close to a maximum is not
    // lost to a caller who looks for minima only.
    let mut items: Vec<Item> = events
        .into_iter()
        .filter(|e| e.1 || !minima_only)
        .map(|(t, is_minimum)| {
            let point = at(t);
            let r = sub(point, p);
            let square = dot(r, r);
            // Only an overflow can give NaN here.
            let square = if square.is_nan() { f64::INFINITY } else { square };
            let rounding = 16.0 * f64::EPSILON * (largest(point) + largest(p));
            Item { t, is_minimum, point, square, rounding }
        })
        .collect();
    loop {
        let count = items.len();
        items = merge(&items, tolerance);
        if items.len() == count {
            break;
        }
    }
    let found = items
        .iter()
        .map(|i| Extremum {
            parameter: i.t,
            square_distance: i.square,
            is_minimum: i.is_minimum,
        })
        .collect();
    Some(found)
}

/// Adds the ends of the domain. Extrema alternate, so the nearest one inside tells which
/// way the distance goes from an end; without any, the distance is monotone.
fn add_ends(events: &mut Vec<Root>, window: &Window, at: &dyn Fn(f64) -> P3, p: P3) {
    let rises = || -> Option<bool> {
        if window.cyclic {
            return None;
        }
        if window.lo.is_infinite() || window.hi.is_infinite() {
            // Lines, parabolas and hyperbolas go away to infinity.
            return Some(window.hi.is_infinite());
        }
        let (a, b) = (sub(at(window.lo), p), sub(at(window.hi), p));
        let mut change = dot(sub(b, a), add(a, b));
        if change.is_nan() {
            change = window.hi.abs() - window.lo.abs();
        }
        (change != 0.0).then_some(change > 0.0)
    };

    let mut start = None;
    if let Some(end) = window.end_lo {
        if events.iter().all(|e| (e.0 - end).abs() > PARAMETRIC) {
            let rising = events.first().map(|e| !e.1).or_else(&rises);
            start = rising.map(|up| (end, up));
        }
    }
    let mut stop = None;
    if let Some(end) = window.end_hi {
        // In a domain of more than a period, the end's place in the period searched.
        let (place, turn) = match window.period {
            Some(period) if window.cyclic => (window.lo + (end - window.lo).rem_euclid(period), period),
            _ => (end, f64::INFINITY),
        };
        let apart = |t: f64| {
            let gap = (t - place).abs();
            gap > PARAMETRIC && (gap - turn).abs() > PARAMETRIC
        };
        if events.iter().all(|e| apart(e.0)) {
            let before = events.iter().rev().find(|e| e.0 < place);
            let before = before.or(if window.cyclic { events.last() } else { None });
            let rising = before.map(|e| e.1).or_else(&rises);
            stop = rising.map(|up| (end, !up));
        }
    }
    if let Some(event) = start {
        events.insert(0, event);
    }
    if let Some(event) = stop {
        events.push(event);
    }
}

#[derive(Clone, Copy)]
struct Item {
    t: f64,
    is_minimum: bool,
    point: P3,
    square: f64,
    /// What rounding may have done to the distance (not squared).
    rounding: f64,
}

/// Puts extrema whose points are closer than the tolerance into one. The one kept is of the
/// kind there is more of (what the distance does seen from afar: a maximum between two
/// minima is a minimum), a minimum if there are as many of each; the most extreme of that
/// kind, the first of equals.
fn merge(items: &[Item], tolerance: f64) -> Vec<Item> {
    struct Group {
        point: P3,
        balance: i64,
        least: Option<Item>,
        greatest: Option<Item>,
    }
    let mut groups: Vec<Group> = Vec::with_capacity(items.len());
    for item in items {
        let home = groups.iter().position(|g| norm(sub(g.point, item.point)) < tolerance);
        let index = home.unwrap_or_else(|| {
            groups.push(Group { point: item.point, balance: 0, least: None, greatest: None });
            groups.len() - 1
        });
        let group = &mut groups[index];
        // Distances, not their squares, are compared: where the point is on the curve, a
        // point passed twice may have squares such as 0 and 1e-32, and the first must stay.
        let distance = item.square.sqrt();
        if item.is_minimum {
            group.balance += 1;
            if group.least.is_none_or(|b| distance < b.square.sqrt() - item.rounding) {
                group.least = Some(*item);
            }
        } else {
            group.balance -= 1;
            if group.greatest.is_none_or(|b| distance > b.square.sqrt() + item.rounding) {
                group.greatest = Some(*item);
            }
        }
    }
    let mut kept: Vec<Item> = groups
        .iter()
        .filter_map(|g| if g.balance >= 0 { g.least.or(g.greatest) } else { g.greatest })
        .collect();
    kept.sort_by(|a, b| a.t.total_cmp(&b.t));
    kept
}
