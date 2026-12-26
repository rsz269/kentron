//! Card c1: curves through points.

use super::P3;
use std::array::from_fn;

/// A non-rational B-spline curve.
///
/// Not periodic: the end multiplicities are `degree + 1`. Periodic: `knots` span one period, both end multiplicities are equal, and the
/// poles are used cyclically, the first `degree + 1` of them acting on the first knot interval (a curve may have fewer poles than that).
#[derive(Debug, Clone, PartialEq)]
pub struct Spline {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub multiplicities: Vec<usize>,
    pub poles: Vec<P3>,
    pub periodic: bool,
}

/// A smooth cubic curve through `points`, running as `tangents` say where they say anything.
///
/// Point `i` lies at `params[i]`, or without `params` at the length of the polygon up to it. A periodic curve returns to the first point,
/// at one further parameter. With `directions_only` the given tangents count by direction, not length. The curve has a continuous second
/// derivative except at inner points with a given tangent, where the first is continuous. An open end without a tangent has constant
/// second derivative up to the neighbouring point. Two points of an open curve without tangents give a line of degree 1.
pub fn curve_with_tangents(
    points: &[P3],
    params: Option<&[f64]>,
    tangents: &[Option<P3>],
    periodic: bool,
    directions_only: bool,
    tolerance: f64,
) -> Result<Spline, String> {
    let count = points.len();
    if count < 2 {
        return Err("at least two points are needed".into());
    }
    if !tangents.is_empty() && tangents.len() != count {
        return Err(format!("{} tangent entries given for {count} points", tangents.len()));
    }
    if !tolerance.is_finite() || !all_finite(points) || !tangents.iter().flatten().flatten().all(|x| x.is_finite()) {
        return Err("points, tangents and tolerance must be finite numbers".into());
    }
    if tangents.iter().flatten().any(|tangent| length(*tangent) == 0.0) {
        return Err("a given tangent has no length".into());
    }

    let segments = if periodic { count } else { count - 1 };
    let mut chords = Vec::with_capacity(segments);
    for i in 0..segments {
        let next = (i + 1) % count;
        let chord = combine(1.0, points[next], -1.0, points[i]);
        let distance = length(chord);
        if distance < tolerance || distance == 0.0 {
            return Err(format!("points {i} and {next} are nearer to each other than the tolerance"));
        }
        chords.push(chord);
    }
    let knots = match params {
        Some(given) if given.len() != segments + 1 => {
            return Err(format!("{} parameters given where {} are needed", given.len(), segments + 1));
        }
        Some(given) => given.to_vec(),
        None => {
            let mut travelled = vec![0.0; segments + 1];
            for (i, chord) in chords.iter().enumerate() {
                travelled[i + 1] = travelled[i] + length(*chord);
            }
            travelled
        }
    };
    check_params(&knots)?;
    if count == 2 && !periodic && tangents.iter().all(Option::is_none) {
        return Ok(Spline { degree: 1, knots, multiplicities: vec![2, 2], poles: points.to_vec(), periodic });
    }

    let sites = sites(&knots, &chords, count, periodic);
    let conditions: Vec<Condition> = (0..count)
        .map(|i| {
            let site = &sites[i];
            match tangents.get(i).copied().flatten() {
                Some(tangent) if directions_only => Condition::fixed(unforced(tangent, site.slope_before, site.slope_after)),
                Some(tangent) => Condition::fixed(tangent),
                None => site.smooth_condition(),
            }
        })
        .collect();
    let derivatives = solve_ring(&conditions);

    let mut poles = Vec::with_capacity(2 * count);
    let mut multiplicities = Vec::with_capacity(knots.len());
    for (i, site) in sites.iter().enumerate() {
        let (point, derivative) = (points[i], derivatives[i]);
        let open_end = site.before == 0.0 || site.after == 0.0;
        let has_tangent = tangents.get(i).is_some_and(Option::is_some);
        if open_end || has_tangent {
            poles.push(combine(1.0, point, -site.before / 3.0, derivative));
            poles.push(combine(1.0, point, site.after / 3.0, derivative));
            multiplicities.push(if open_end { 4 } else { 2 });
        } else {
            let change = combine(1.0, derivatives[(i + 1) % count], -1.0, derivatives[(i + count - 1) % count]);
            let bend = combine(3.0, combine(1.0, site.slope_after, -1.0, site.slope_before), -1.0, change);
            let shifted = combine(1.0, point, (site.after - site.before) / 3.0, derivative);
            let reach = site.before * (site.after / (site.before + site.after)) / 3.0;
            poles.push(combine(1.0, shifted, -reach, bend));
            multiplicities.push(1);
        }
    }
    if periodic {
        let seam = multiplicities[0];
        multiplicities.push(seam);
        if seam == 1 {
            // The first interval then begins under the influence of the pole that belongs to the last point.
            poles.rotate_right(1);
        }
    }
    finished(Spline { degree: 3, knots, multiplicities, poles, periodic })
}

/// The open not-a-knot cubic B-spline through `points[i]` at `params[i]`, with a continuous second derivative.
///
/// For four or more points the interior knots are `params[2..count - 2]`, omitting the second and second-to-last parameters so the third
/// derivative is continuous across them (not-a-knot end conditions), reproducing cubic polynomials exactly. Three points give the parabola
/// through them, of degree 2 with one span; two points the straight line, of degree 1. Equal points are allowed.
pub fn curve_through(points: &[P3], params: &[f64]) -> Result<Spline, String> {
    let count = points.len();
    if count < 4 {
        return curves_through(&[points], params, 2).map(|mut splines| splines.remove(0));
    }
    if params.len() != count {
        return Err(format!("{} parameters given for {count} points", params.len()));
    }
    if !all_finite(points) {
        return Err("points must be finite numbers".into());
    }
    check_params(params)?;

    let mut knots = Vec::with_capacity(count - 2);
    knots.push(params[0]);
    knots.extend_from_slice(&params[2..count - 2]);
    knots.push(params[count - 1]);
    let mut multiplicities = vec![1; knots.len()];
    multiplicities[0] = 4;
    multiplicities[knots.len() - 1] = 4;

    let system = Interpolation::new(&knots, params, 3);
    let mut poles = points.to_vec();
    system.points_to_poles(&mut poles);
    finished(Spline { degree: 3, knots, multiplicities, poles, periodic: false })
}

/// The surroundings of one point: parameter steps to its neighbours (zero beyond an open end) and mean derivatives over those steps
/// (at an open end both are that of the only step).
struct Site {
    before: f64,
    after: f64,
    slope_before: P3,
    slope_after: P3,
}

fn sites(knots: &[f64], chords: &[P3], count: usize, periodic: bool) -> Vec<Site> {
    let step = |segment: usize| knots[segment + 1] - knots[segment];
    let slope = |segment: usize| chords[segment].map(|x| x / step(segment));
    (0..count)
        .map(|i| {
            let starts = !periodic && i == 0;
            let ends = !periodic && i == count - 1;
            let left = if starts { 0 } else { (i + count - 1) % count };
            let right = if ends { left } else { i };
            Site {
                before: if starts { 0.0 } else { step(left) },
                after: if ends { 0.0 } else { step(right) },
                slope_before: slope(left),
                slope_after: slope(right),
            }
        })
        .collect()
}

impl Site {
    /// What the derivatives here and at the neighbours satisfy where no tangent is given.
    fn smooth_condition(&self) -> Condition {
        if self.before == 0.0 {
            return Condition { previous: 0.0, own: 1.0, next: 1.0, total: self.slope_after.map(|x| 2.0 * x) };
        }
        if self.after == 0.0 {
            return Condition { previous: 1.0, own: 1.0, next: 0.0, total: self.slope_before.map(|x| 2.0 * x) };
        }
        let previous = self.after / (self.before + self.after);
        let next = self.before / (self.before + self.after);
        Condition { previous, own: 2.0, next, total: combine(3.0 * previous, self.slope_before, 3.0 * next, self.slope_after) }
    }
}

/// `previous * d[i-1] + own * d[i] + next * d[i+1] = total` for the derivatives `d` at the points.
struct Condition {
    previous: f64,
    own: f64,
    next: f64,
    total: P3,
}

impl Condition {
    fn fixed(derivative: P3) -> Self {
        Condition { previous: 0.0, own: 1.0, next: 0.0, total: derivative }
    }
}

/// The derivative along `direction` whose length suits the straight ways to the neighbours.
fn unforced(direction: P3, slope_before: P3, slope_after: P3) -> P3 {
    let size = length(direction);
    let unit = direction.map(|x| x / size);
    let suited = |slope: P3| {
        let speed = length(slope);
        let along: f64 = (0..3).map(|k| unit[k] * (slope[k] / speed)).sum();
        2.0 * speed / (1.0 + along.max(0.0))
    };
    let speed = 2.0 / (1.0 / suited(slope_before) + 1.0 / suited(slope_after));
    unit.map(|x| x * speed)
}

/// Solves the conditions of at least two points, the first and last being neighbours as well.
fn solve_ring(conditions: &[Condition]) -> Vec<P3> {
    let last = conditions.len() - 1;
    // Going forward: d[i] = constant - to_next * d[i+1] - to_last * d[last].
    let mut forward: Vec<(P3, f64, f64)> = Vec::with_capacity(last);
    for condition in &conditions[..last] {
        // Before the first point comes the last one, which is itself: 0 - 0 + 1 * d[last].
        let (constant, to_next, to_last) = forward.last().copied().unwrap_or(([0.0; 3], 0.0, -1.0));
        let pivot = condition.own - condition.previous * to_next;
        let remaining = combine(1.0, condition.total, -condition.previous, constant);
        forward.push((remaining.map(|x| x / pivot), condition.next / pivot, -condition.previous * to_last / pivot));
    }
    // Coming back: d[i] = constant + share * d[last].
    let mut in_last = vec![([0.0; 3], 1.0); last + 1];
    for i in (0..last).rev() {
        let (constant, to_next, to_last) = forward[i];
        let (next_constant, next_share) = in_last[i + 1];
        in_last[i] = (combine(1.0, constant, -to_next, next_constant), -to_next * next_share - to_last);
    }
    let closing = &conditions[last];
    let (before, after) = (in_last[last - 1], in_last[0]);
    let weight = closing.own + closing.previous * before.1 + closing.next * after.1;
    let known = combine(closing.previous, before.0, closing.next, after.0);
    let final_derivative: P3 = from_fn(|k| (closing.total[k] - known[k]) / weight);
    in_last.into_iter().map(|(constant, share)| combine(1.0, constant, share, final_derivative)).collect()
}

/// One spline for each of `rows`, passing through `rows[k][i]` at `params[i]`, all with the same knots and degree.
///
/// The degree is `degree`, or one less than the number of points if that is smaller; all derivatives below it are continuous. The knots
/// depend on `params` and `degree` alone: each inner knot is the mean of `degree` consecutive parameters, the first and the last parameter
/// left out (L. Piegl and W. Tiller, The NURBS Book, eq. 9.8). Polynomials of the degree are reproduced.
pub fn curves_through(rows: &[&[P3]], params: &[f64], degree: usize) -> Result<Vec<Spline>, String> {
    if !(1..=7).contains(&degree) {
        return Err(format!("degree {degree} is outside 1 to 7"));
    }
    let count = params.len();
    if count < 2 {
        return Err("at least two parameters are needed".into());
    }
    check_params(params)?;
    for (k, row) in rows.iter().enumerate() {
        if row.len() != count {
            return Err(format!("row {k} has {} points for {count} parameters", row.len()));
        }
        if !all_finite(row) {
            return Err(format!("row {k} has a point that is not finite"));
        }
    }
    if rows.is_empty() {
        return Ok(Vec::new());
    }

    let degree = degree.min(count - 1);
    let knots = shared_knots(params, degree);
    if knots.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err("parameters are too close together to place knots between them".into());
    }
    let mut multiplicities = vec![1; knots.len()];
    multiplicities[0] = degree + 1;
    multiplicities[knots.len() - 1] = degree + 1;

    let system = Interpolation::new(&knots, params, degree);
    rows.iter()
        .map(|row| {
            let mut poles = row.to_vec();
            system.points_to_poles(&mut poles);
            finished(Spline { degree, knots: knots.clone(), multiplicities: multiplicities.clone(), poles, periodic: false })
        })
        .collect()
}

/// Both end parameters, and between them the mean of every `degree` consecutive inner parameters (Piegl and Tiller, The NURBS Book,
/// eq. 9.8). A mean that differs from the middle one of its parameters by rounding only is that parameter exactly.
fn shared_knots(params: &[f64], degree: usize) -> Vec<f64> {
    let (start, end) = (params[0], params[params.len() - 1]);
    let rounding = 4.0 * f64::EPSILON * start.abs().max(end.abs());
    let mean = |group: &[f64]| {
        let middle = group[degree / 2];
        let offset: f64 = group.iter().map(|t| (t - middle) / degree as f64).sum();
        if offset.abs() <= rounding {
            middle
        } else {
            // Even after rounding a mean stays within its group; the elimination relies on that.
            (middle + offset).clamp(group[0], group[degree - 1])
        }
    };
    let mut knots = Vec::with_capacity(params.len() + 1 - degree);
    knots.push(start);
    knots.extend(params[1..params.len() - 1].windows(degree).map(mean));
    knots.push(end);
    knots
}

/// The equations "the curve is at point i at parameter i", in triangular factors.
///
/// Equation `i` involves the `width` poles from `first[i]` on. Its entries before pole `i` hold elimination factors, the others the
/// upper triangle.
struct Interpolation {
    width: usize,
    first: Vec<usize>,
    entries: Vec<f64>,
}

impl Interpolation {
    fn new(knots: &[f64], params: &[f64], degree: usize) -> Self {
        let width = degree + 1;
        let mut first = Vec::with_capacity(params.len());
        let mut entries = vec![0.0; width * params.len()];
        let mut interval = 0;
        for (i, &t) in params.iter().enumerate() {
            while interval + 2 < knots.len() && t >= knots[interval + 1] {
                interval += 1;
            }
            let (earlier, rest) = entries.split_at_mut(i * width);
            let equation = &mut rest[..width];
            pole_weights(knots, interval, t, equation);
            // The matrix is totally positive, so elimination in the given order is stable and stays inside the entries.
            for pole in interval..i {
                let pivot = &earlier[pole * width + pole - first[pole]..(pole + 1) * width];
                let own = &mut equation[pole - interval..];
                let factor = own[0] / pivot[0];
                own[0] = factor;
                for (entry, above) in own[1..].iter_mut().zip(&pivot[1..]) {
                    *entry -= factor * above;
                }
            }
            first.push(interval);
        }
        Interpolation { width, first, entries }
    }

    fn points_to_poles(&self, values: &mut [P3]) {
        for i in 0..values.len() {
            let first = self.first[i];
            let factors = &self.entries[i * self.width..i * self.width + i - first];
            let mut value = values[i];
            for (factor, known) in factors.iter().zip(&values[first..i]) {
                value = combine(1.0, value, -factor, *known);
            }
            values[i] = value;
        }
        for i in (0..values.len()).rev() {
            let upper = &self.entries[i * self.width + i - self.first[i]..(i + 1) * self.width];
            let mut value = values[i];
            for (entry, known) in upper[1..].iter().zip(&values[i + 1..]) {
                value = combine(1.0, value, -entry, *known);
            }
            values[i] = value.map(|x| x / upper[0]);
        }
    }
}

/// The weights at `t` of the poles acting on knot interval `interval`, for simple inner knots and full end knots. The degree is one less
/// than the length of `weights`, which must come in as zeros.
fn pole_weights(knots: &[f64], interval: usize, t: f64, weights: &mut [f64]) {
    let degree = weights.len() - 1;
    weights[degree] = 1.0;
    // Raising the degree by one, every weight is shared out between two poles, by where `t` lies in the range that the weight covers.
    for raised in 1..=degree {
        for k in 1..=raised {
            let from = knots[(interval + k).saturating_sub(raised)];
            let to = knots[(interval + k).min(knots.len() - 1)];
            let slot = degree - raised + k;
            let portion = weights[slot] / (to - from);
            weights[slot - 1] += portion * (to - t);
            weights[slot] = portion * (t - from);
        }
    }
}

fn check_params(params: &[f64]) -> Result<(), String> {
    if !params.iter().all(|t| t.is_finite()) || !(params[params.len() - 1] - params[0]).is_finite() {
        return Err("the parameters or their range are not finite".into());
    }
    match params.windows(2).position(|pair| pair[0] >= pair[1]) {
        Some(i) => Err(format!("parameters must increase, but {} is not above {}", i + 1, i)),
        None => Ok(()),
    }
}

/// The spline, unless numbers of extreme size have spoilt it.
fn finished(spline: Spline) -> Result<Spline, String> {
    if all_finite(&spline.poles) {
        Ok(spline)
    } else {
        Err("the numbers are too large or too small to compute with".into())
    }
}

fn all_finite(points: &[P3]) -> bool {
    points.iter().flatten().all(|x| x.is_finite())
}

/// `a * u + b * v`
fn combine(a: f64, u: P3, b: f64, v: P3) -> P3 {
    from_fn(|k| a * u[k] + b * v[k])
}

fn length(v: P3) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}
