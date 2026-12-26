use crate::pieces::set40::{LINEAR, P3};
use std::f64::consts::{PI, TAU};

/// One part of a wire: it climbs `height`, `pitch` a turn, and ends `end_diameter / 2` from the axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelixPart {
    pub height: f64,
    pub pitch: f64,
    pub end_diameter: f64,
}

/// How near the edges are to be, and what they may use for it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelixOptions {
    /// The largest distance of an edge from the exact curve.
    pub tolerance: f64,
    /// At least 3.
    pub max_degree: usize,
    /// The most spans of one edge.
    pub max_segments: usize,
    pub left_handed: bool,
}

impl Default for HelixOptions {
    /// For models in millimetres: a tenth of a micrometre, finer than any workshop measures and well above the
    /// kernel's 1e-7; degree 8, which most programs can read; ten spans a turn for a thousand turns.
    fn default() -> Self {
        HelixOptions { tolerance: 1e-4, max_degree: 8, max_segments: 10_000, left_handed: false }
    }
}

/// A B-spline curve, neither periodic nor rational.
#[derive(Debug, Clone, PartialEq)]
pub struct Spline {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub multiplicities: Vec<usize>,
    pub poles: Vec<P3>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct HelixEdges {
    /// One for each part, from the bottom up.
    pub edges: Vec<Spline>,
    /// No edge is farther than this from the exact curve.
    pub tolerance_reached: f64,
}

/// The degree used when the options allow it. Higher ones only serve where this one does not reach the tolerance.
const USUAL_DEGREE: usize = 8;
/// Beyond this degree rounding in the poles outweighs what the degree gains.
const HIGHEST_DEGREE: usize = 16;
/// Up to so many spans the ends of an edge matter so much that every pole is fitted by itself.
const FEW_SPANS: usize = 12;
/// Below this share of the radius the deviation surely falls with every further span.
const FOLLOWS: f64 = 0.1;

/// A wire wound about the z axis from `(start_diameter / 2, 0, 0)` upwards, one edge with continuous curvature for
/// each part. `Err` says what is wrong with the input.
pub fn helix(start_diameter: f64, parts: &[HelixPart], options: &HelixOptions) -> Result<HelixEdges, String> {
    check(start_diameter, parts, options)?;
    let mut edges = Vec::with_capacity(parts.len());
    let mut tolerance_reached: f64 = 0.0;
    let (mut radius, mut turn, mut z, mut turns_below) = (start_diameter / 2.0, 0.0, 0.0, 0.0);
    let mut start = on_wire(radius, turn, z, options.left_handed);
    for part in parts {
        let turns = part.height / part.pitch;
        turns_below += turns;
        let winding =
            Winding { turns, start_turn: turn, radii: [radius, part.end_diameter / 2.0], z, height: part.height, turns_below };
        let fit = winding.fit(options);
        if !fit.deviation.is_finite() {
            return Err("The helix is too large to be computed.".to_string());
        }
        radius = part.end_diameter / 2.0;
        turn = (turn + turns).fract();
        z += part.height;
        let end = on_wire(radius, turn, z, options.left_handed);
        tolerance_reached = tolerance_reached.max(fit.deviation);
        edges.push(winding.edge(&fit, start, end, options.left_handed));
        start = end;
    }
    Ok(HelixEdges { edges, tolerance_reached })
}

fn check(start_diameter: f64, parts: &[HelixPart], options: &HelixOptions) -> Result<(), String> {
    let long_enough = |name: &str, value: f64| {
        if !value.is_finite() {
            Err(format!("The {name} is not a finite number."))
        } else if value <= LINEAR {
            Err(format!("The {name} is {value}, but must be greater than {LINEAR}."))
        } else {
            Ok(())
        }
    };
    if parts.is_empty() {
        return Err("A helix needs at least one part.".to_string());
    }
    long_enough("start diameter", start_diameter)?;
    for (i, part) in parts.iter().enumerate() {
        long_enough(&format!("height of part {}", i + 1), part.height)?;
        long_enough(&format!("pitch of part {}", i + 1), part.pitch)?;
        long_enough(&format!("end diameter of part {}", i + 1), part.end_diameter)?;
    }
    if !(options.tolerance.is_finite() && options.tolerance > 0.0) {
        return Err("The tolerance must be a finite number greater than 0.".to_string());
    }
    if options.max_degree < 3 {
        return Err(format!("The maximum degree is {}, but a smooth helix needs at least 3.", options.max_degree));
    }
    if options.max_segments == 0 {
        return Err("The maximum number of segments must be at least 1.".to_string());
    }
    if parts.iter().map(|part| part.height / part.pitch).sum::<f64>() > 1e6 {
        return Err("The helix has more than a million turns.".to_string());
    }
    if !parts.iter().map(|part| part.height).sum::<f64>().is_finite() {
        return Err("The helix is too high to be computed.".to_string());
    }
    Ok(())
}

fn on_wire(radius: f64, turn: f64, z: f64, left_handed: bool) -> P3 {
    let (sin, cos) = (TAU * turn).sin_cos();
    placed([radius, 0.0], sin, cos, z, left_handed)
}

/// The plane vector turned by an angle, mirrored for a left-handed wire, at the height `z`.
fn placed(v: [f64; 2], sin: f64, cos: f64, z: f64, left_handed: bool) -> P3 {
    let y = sin * v[0] + cos * v[1];
    [cos * v[0] - sin * v[1], if left_handed { 0.0 - y } else { y }, z]
}

/// One part of the exact curve.
struct Winding {
    turns: f64,
    /// The angle at the bottom, in turns.
    start_turn: f64,
    /// At the bottom and at the top.
    radii: [f64; 2],
    z: f64,
    height: f64,
    /// From the start of the wire to the top of this part.
    turns_below: f64,
}

/// Spans of equal angle that approximate a winding.
struct Fit {
    degree: usize,
    spans: usize,
    curve: Curve,
    deviation: f64,
}

enum Curve {
    /// Every span is made from one shape, turned to its place.
    Turned(Shape),
    /// The spline's poles, seen along the axis, with the start of the winding at the angle 0.
    Free(Vec<[f64; 2]>),
}

/// Bézier poles, over a span whose middle is at the angle 0, of two plane curves. With τ from -1 to 1 along the span
/// and `a` half its angle, `round` stands for (cos aτ, sin aτ) and `widening` for τ (cos aτ, sin aτ).
struct Shape {
    round: Vec<[f64; 2]>,
    widening: Vec<[f64; 2]>,
}

impl Shape {
    fn pole(&self, k: usize, middle_radius: f64, growth: f64) -> [f64; 2] {
        [0, 1].map(|i| middle_radius * self.round[k][i] + growth * self.widening[k][i])
    }
}

impl Winding {
    fn largest_radius(&self) -> f64 {
        self.radii[0].max(self.radii[1])
    }

    /// The fewest spans of the lowest suitable degree that keep the tolerance, or else the nearest curve the limits allow.
    fn fit(&self, options: &HelixOptions) -> Fit {
        // More spans than this only add rounding.
        let useful_spans = (self.turns * 1e4).ceil() as usize + 1;
        let most = options.max_segments.min(useful_spans);
        let lowest = options.max_degree.min(USUAL_DEGREE);
        let highest = options.max_degree.min(HIGHEST_DEGREE);
        let goal = options.tolerance.max(4.0 * self.rounding(lowest));
        for degree in lowest..=highest {
            let Some(mut enough) = self.try_fit(degree, most).filter(|fit| fit.deviation <= goal) else { continue };
            let mut too_few = 0;
            while enough.spans - too_few > 1 {
                let spans = too_few + (enough.spans - too_few) / 2;
                match self.try_fit(degree, spans) {
                    Some(fit) if fit.deviation <= goal => enough = fit,
                    _ => too_few = spans,
                }
            }
            return enough;
        }
        self.nearest(most, highest)
    }

    /// The nearest curve found within the limits. What is tried for some limits is also tried for any wider ones, or
    /// something surely nearer, so that wider limits never give a worse curve.
    fn nearest(&self, most: usize, highest: usize) -> Fit {
        let follows = FOLLOWS * self.largest_radius();
        // A curve up the axis, whose ends alone reach the wire, serves where everything else is worse.
        let axis = Shape { round: vec![[0.0; 2]; 4], widening: vec![[0.0; 2]; 4] };
        let deviation = 2.0 * self.largest_radius() + self.rounding(3);
        let mut best = Fit { degree: 3, spans: 1, curve: Curve::Turned(axis), deviation };
        let mut consider = |fit: Fit| {
            let done = fit.deviation < follows;
            if fit.deviation < best.deviation {
                best = fit;
            }
            done
        };
        for degree in 3..=highest {
            for spans in (1..=most.min(FEW_SPANS)).rev() {
                if self.free_fit(degree, spans).map_or(true, &mut consider) {
                    break;
                }
            }
            if most <= FEW_SPANS {
                continue;
            }
            if let Some(fit) = self.try_fit(degree, most).filter(|fit| fit.deviation < follows) {
                consider(fit);
                continue;
            }
            // Where a span turns far, more spans can be worse. A series of numbers that does not depend on the limits
            // is tried instead of the largest number allowed.
            let mut spans = FEW_SPANS + 1;
            while spans <= most {
                if self.half_angle(spans) <= hopeless_angle(degree) && self.try_fit(degree, spans).map_or(false, &mut consider) {
                    break;
                }
                spans += (spans / 20).max(1);
            }
        }
        best
    }

    /// Half the angle that one of so many spans turns.
    fn half_angle(&self, spans: usize) -> f64 {
        PI * self.turns / spans as f64
    }

    /// The spline with its ends on the wire whose largest deviation is about the least possible with equal spans.
    /// `None` if the spans turn too far for this degree.
    fn free_fit(&self, degree: usize, spans: usize) -> Option<Fit> {
        let half_angle = self.half_angle(spans);
        if half_angle > hopeless_angle(degree) {
            return None;
        }
        let flat = flat_knots(degree, spans);
        let exact = |place: f64| {
            let radius = self.radii[0] + (self.radii[1] - self.radii[0]) * (place / spans as f64);
            let (sin, cos) = (2.0 * half_angle * place).sin_cos();
            [radius * cos, radius * sin]
        };
        // From the exact curve's point to the spline's one, at a place counted in spans.
        let gap = |poles: &[[f64; 2]], first: usize, shares: &[f64], point: [f64; 2]| {
            [0, 1].map(|c| shares.iter().zip(&poles[first..]).map(|(share, pole)| share * pole[c]).sum::<f64>() - point[c])
        };
        let nodes = 2 * degree + 10;
        let mut samples = Vec::with_capacity(spans * nodes);
        for span in 0..spans {
            for j in 0..nodes {
                let place = span as f64 + (1.0 + (PI * (j as f64 + 0.5) / nodes as f64).cos()) / 2.0;
                samples.push((span * (degree - 2), pole_shares(&flat, degree, span, place), exact(place)));
            }
        }
        let count = spans * (degree - 2) + 3;
        let mut poles = vec![[0.0; 2]; count];
        poles[0] = exact(0.0);
        poles[count - 1] = exact(spans as f64);
        let mut best = (f64::INFINITY, poles.clone());
        let mut weights = vec![1.0f64; samples.len()];
        // Least squares, in which places count more and more as long as they are far off, approach the least maximum.
        for round in 0..=20 {
            let gaps: Vec<[f64; 2]> = samples.iter().map(|(first, shares, point)| gap(&poles, *first, shares, *point)).collect();
            let largest = gaps.iter().fold(0.0, |m: f64, g| m.max(g[0].hypot(g[1])));
            if largest < best.0 {
                best = (largest, poles.clone());
            }
            if largest == 0.0 {
                break;
            }
            if round > 0 {
                for (weight, g) in weights.iter_mut().zip(&gaps) {
                    *weight *= g[0].hypot(g[1]) / largest;
                }
                let heaviest = weights.iter().copied().fold(0.0, f64::max);
                weights.iter_mut().for_each(|weight| *weight = (*weight / heaviest).max(1e-6));
            }
            // Equations for the change of the inner poles; row i holds the entries from the diagonal rightwards.
            let mut matrix = vec![vec![0.0; degree + 1]; count - 2];
            let mut change = vec![[0.0; 2]; count - 2];
            for (((first, shares, _), g), weight) in samples.iter().zip(&gaps).zip(&weights) {
                for (i, share) in shares.iter().enumerate() {
                    let pole = first + i;
                    if pole == 0 || pole == count - 1 {
                        continue;
                    }
                    for (k, other) in shares[i..].iter().enumerate() {
                        matrix[pole - 1][k] += weight * share * other;
                    }
                    for c in 0..2 {
                        change[pole - 1][c] -= weight * share * g[c];
                    }
                }
            }
            solve_band(&mut matrix, &mut change);
            if !change.iter().flatten().all(|x| x.is_finite()) {
                break;
            }
            for (pole, by) in poles[1..].iter_mut().zip(&change) {
                *pole = [pole[0] + by[0], pole[1] + by[1]];
            }
        }
        let poles = best.1;
        let deviation = self.bound(degree, half_angle, |tau| {
            let at_span = |span: usize| {
                let place = span as f64 + (1.0 + tau) / 2.0;
                let g = gap(&poles, span * (degree - 2), &pole_shares(&flat, degree, span, place), exact(place));
                g[0].hypot(g[1])
            };
            (0..spans).map(at_span).fold(0.0, f64::max)
        });
        Some(Fit { degree, spans, curve: Curve::Free(poles), deviation })
    }

    /// `None` if the spans turn too far for a polynomial of this degree to follow at all.
    fn try_fit(&self, degree: usize, spans: usize) -> Option<Fit> {
        let half_angle = self.half_angle(spans);
        if half_angle > (2 * degree + 10) as f64 {
            return None;
        }
        let shape = span_shape(half_angle, degree, spans > 1);
        let deviation = self.deviation(&shape, half_angle, degree, spans);
        Some(Fit { degree, spans, curve: Curve::Turned(shape), deviation })
    }

    /// An upper bound of the distance between points of the fit and of the exact curve at the same height.
    fn deviation(&self, shape: &Shape, half_angle: f64, degree: usize, spans: usize) -> f64 {
        let growth = (self.radii[1] - self.radii[0]) / (2.0 * spans as f64);
        let exact = |middle: f64, tau: f64| {
            let (sin, cos) = (half_angle * tau).sin_cos();
            [(middle + growth * tau) * cos, (middle + growth * tau) * sin]
        };
        // In a span the difference is linear in the radius at its middle, so its length is largest in the first or the
        // last span. These are looked at as they are, for the spans between, and with their ends put on the wire.
        let mut cases = Vec::new();
        for (middle, is_first) in [(self.radii[0] + growth, true), (self.radii[1] - growth, false)] {
            let plain: Vec<[f64; 2]> = (0..=degree).map(|k| shape.pole(k, middle, growth)).collect();
            let mut ended = plain.clone();
            if is_first || spans == 1 {
                ended[0] = exact(middle, -1.0);
            }
            if !is_first || spans == 1 {
                ended[degree] = exact(middle, 1.0);
            }
            cases.push((middle, ended));
            if spans > 1 {
                cases.push((middle, plain));
            }
        }
        if !cases.iter().all(|(_, poles)| poles.iter().flatten().all(|x| x.is_finite())) {
            return f64::INFINITY;
        }
        self.bound(degree, half_angle, |tau| {
            let off = |(middle, poles): &(f64, Vec<[f64; 2]>)| {
                let (p, q) = (bezier_point(poles, (1.0 + tau) / 2.0), exact(*middle, tau));
                (p[0] - q[0]).hypot(p[1] - q[1])
            };
            cases.iter().map(off).fold(0.0, f64::max)
        })
    }

    /// An upper bound for the whole of the spans, from the largest distance `off(τ)` that any of them has at τ.
    fn bound(&self, degree: usize, half_angle: f64, off: impl Fn(f64) -> f64) -> f64 {
        // The exact curve is a polynomial of degree `m` up to `tail` times the radius (interpolation at Chebyshev
        // nodes: every derivative of the circle in τ gains one factor `half_angle`).
        let (mut m, mut tail) = (1, half_angle);
        while m < degree || tail > 1e-17 {
            m += 1;
            tail *= half_angle / 2.0 / m as f64;
        }
        // A polynomial of degree m is nowhere larger than its largest value at N > m Chebyshev nodes over
        // cos(π m / 2N) (Ehlich and Zeller).
        let nodes = 8 * m;
        let mut largest: f64 = 0.0;
        for j in 0..nodes {
            largest = largest.max(off((PI * (j as f64 + 0.5) / nodes as f64).cos()));
        }
        let tail = tail * self.largest_radius();
        (largest + tail) / (PI / 16.0).cos() + tail + self.rounding(degree)
    }

    /// What rounding can move a point of an edge.
    fn rounding(&self, degree: usize) -> f64 {
        let of_radius = 32.0 + 20.0 * self.turns_below + 2f64.powi(degree as i32 + 1);
        f64::EPSILON * (of_radius * self.largest_radius() + 16.0 * (self.z + self.height))
    }

    /// The spline of a fit. Inner knots have the multiplicity degree - 2, which makes the curvature continuous.
    fn edge(&self, fit: &Fit, start: P3, end: P3, left_handed: bool) -> Spline {
        let (degree, spans, count) = (fit.degree, fit.spans, fit.spans as f64);
        let growth = (self.radii[1] - self.radii[0]) / (2.0 * count);
        let mut poles = Vec::with_capacity(spans * (degree - 2) + 3);
        poles.push(start);
        for span in 0..spans {
            let share = (span as f64 + 0.5) / count;
            let turned = match fit.curve {
                Curve::Turned(_) => self.turns * share,
                Curve::Free(_) => 0.0,
            };
            let (sin, cos) = (TAU * (self.start_turn + turned).fract()).sin_cos();
            let middle = self.radii[0] + (self.radii[1] - self.radii[0]) * share;
            let last_own = if span + 1 == spans { degree - 1 } else { degree - 2 };
            for k in 1..=last_own {
                // The first pole of a later span belongs to one knot of the span before, `degree - 2` at the joint and one
                // behind it. As the spans are equal, the first of them is twice the joint less the last.
                let over_joint = k == 1 && span > 0;
                let along = if over_joint { 0.0 } else { k as f64 / degree as f64 };
                let pole = match &fit.curve {
                    Curve::Free(poles) => poles[span * (degree - 2) + k],
                    Curve::Turned(shape) if over_joint => {
                        let (own, beyond) = (shape.pole(1, middle, growth), shape.pole(2, middle, growth));
                        [0, 1].map(|i| 2.0 * own[i] - beyond[i])
                    }
                    Curve::Turned(shape) => shape.pole(k, middle, growth),
                };
                let z = self.z + self.height * ((span as f64 + along) / count);
                poles.push(placed(pole, sin, cos, z, left_handed));
            }
        }
        poles.push(end);
        let mut multiplicities = vec![degree - 2; spans + 1];
        multiplicities[0] = degree + 1;
        multiplicities[spans] = degree + 1;
        Spline { degree, knots: (0..=spans).map(|i| i as f64).collect(), multiplicities, poles }
    }
}

/// The half angle of a span beyond which no polynomial of this degree gets clearly nearer to the wire than its axis is.
fn hopeless_angle(degree: usize) -> f64 {
    (degree + 4) as f64
}

/// The knots 0, 1, 2, … of an edge, each repeated as often as it counts.
fn flat_knots(degree: usize, spans: usize) -> Vec<f64> {
    let mut flat = vec![0.0; degree + 1];
    for knot in 1..spans {
        flat.resize(flat.len() + degree - 2, knot as f64);
    }
    flat.resize(flat.len() + degree + 1, spans as f64);
    flat
}

/// How much each of the `degree + 1` poles that act on a span counts at the parameter `u`.
fn pole_shares(flat: &[f64], degree: usize, span: usize, u: f64) -> Vec<f64> {
    // The polar form gives the point by mixing neighbours until one is left. Read backwards, from the point to the
    // poles, each mixed value hands its share down to the two it came from.
    let begin = degree + span * (degree - 2);
    let mut shares = vec![0.0; degree + 1];
    shares[0] = 1.0;
    for mixed in 1..=degree {
        for i in (0..mixed).rev() {
            let (low, high) = (flat[begin + 1 + i - mixed], flat[begin + 1 + i]);
            let upper = (u - low) / (high - low);
            shares[i + 1] += upper * shares[i];
            shares[i] *= 1.0 - upper;
        }
    }
    shares
}

/// Replaces `right` by the solution of equations with a symmetric positive matrix. Row `i` of `matrix` holds the
/// entries `(i, i)`, `(i, i + 1)`, … as far as they are not zero; it is used up.
fn solve_band(matrix: &mut [Vec<f64>], right: &mut [[f64; 2]]) {
    let count = right.len();
    for i in 0..count {
        let (upper, lower) = matrix.split_at_mut(i + 1);
        let row = &upper[i];
        for k in 1..row.len().min(count - i) {
            let factor = row[k] / row[0];
            for (entry, above) in lower[k - 1].iter_mut().zip(&row[k..]) {
                *entry -= factor * above;
            }
            right[i + k] = [0, 1].map(|c| right[i + k][c] - factor * right[i][c]);
        }
    }
    for i in (0..count).rev() {
        for k in 1..matrix[i].len().min(count - i) {
            right[i] = [0, 1].map(|c| right[i][c] - matrix[i][k] * right[i + k][c]);
        }
        right[i] = right[i].map(|x| x / matrix[i][0]);
    }
}

/// The shape nearest to the exact one in the mean square, with the weight that belongs to Chebyshev polynomials.
/// If `joined`, spans of this shape, each turned on by the span's angle, follow each other with continuous second
/// derivatives, for any radius growing evenly from span to span.
fn span_shape(half_angle: f64, degree: usize, joined: bool) -> Shape {
    // Chebyshev coefficients. By symmetry one coordinate has the even ones only, the other one the odd ones:
    // round is (even, odd) and widening is (odd, even), so one list holds both coordinates.
    let mut round = vec![0.0; degree + 1];
    let mut widening = vec![0.0; degree + 1];
    let nodes = degree + 2 * half_angle as usize + 40;
    for j in 0..nodes {
        let angle = PI * (j as f64 + 0.5) / nodes as f64;
        let tau = angle.cos();
        let (sin, cos) = (half_angle * tau).sin_cos();
        for k in 0..=degree {
            let weight = (k as f64 * angle).cos() * if k == 0 { 1.0 } else { 2.0 } / nodes as f64;
            round[k] += weight * if k % 2 == 0 { cos } else { sin };
            widening[k] += weight * tau * if k % 2 == 0 { sin } else { cos };
        }
    }
    if joined {
        // Seen from the direction of the joint, value and second derivative of `round` must point along it and the
        // first derivative across it; those of `widening` must have the same such parts as `round` has.
        let (sin, cos) = half_angle.sin_cos();
        let row = |order: usize, parity: usize, other: f64| -> Vec<f64> {
            let entry = |k: usize| end_derivative(k, order) / end_derivative(degree, order) * if k % 2 == parity { cos } else { other };
            (0..=degree).map(entry).collect()
        };
        meet(&mut round, &[row(0, 1, -sin), row(1, 0, sin), row(2, 1, -sin)], [0.0; 3]);
        let wanted = [row(0, 0, sin), row(1, 1, -sin), row(2, 0, sin)].map(|r| product(&r, &round));
        meet(&mut widening, &[row(0, 1, sin), row(1, 0, -sin), row(2, 1, sin)], wanted);
    }
    let part = |coefficients: &[f64], parity: usize| -> Vec<f64> {
        let only: Vec<f64> = coefficients.iter().enumerate().map(|(k, &c)| if k % 2 == parity { c } else { 0.0 }).collect();
        bezier_poles(&only)
    };
    let pairs = |x: Vec<f64>, y: Vec<f64>| x.into_iter().zip(y).map(|(x, y)| [x, y]).collect();
    Shape { round: pairs(part(&round, 0), part(&round, 1)), widening: pairs(part(&widening, 1), part(&widening, 0)) }
}

/// The derivative of order 0, 1 or 2 of the Chebyshev polynomial of degree `k` at 1.
fn end_derivative(k: usize, order: usize) -> f64 {
    let square = (k * k) as f64;
    match order {
        0 => 1.0,
        1 => square,
        _ => square * (square - 1.0) / 3.0,
    }
}

fn product(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Changes Chebyshev coefficients as little as possible, in the weighted mean square, so that each row times them
/// gives the wanted number.
fn meet(coefficients: &mut [f64], rows: &[Vec<f64>; 3], wanted: [f64; 3]) {
    // The constant polynomial counts twice in the mean square.
    let eased: [Vec<f64>; 3] = [0, 1, 2].map(|i| {
        let mut row = rows[i].clone();
        row[0] /= 2.0;
        row
    });
    let matrix: [P3; 3] = [0, 1, 2].map(|i| [0, 1, 2].map(|j| product(&rows[i], &eased[j])));
    // Repeating it removes the rounding of the time before.
    for _ in 0..3 {
        let missing = [0, 1, 2].map(|i| wanted[i] - product(&rows[i], coefficients));
        let amounts = solve(matrix, missing);
        for (k, c) in coefficients.iter_mut().enumerate() {
            *c += (0..3).map(|i| amounts[i] * eased[i][k]).sum::<f64>();
        }
    }
}

/// The solution of three equations with a symmetric matrix.
fn solve(matrix: [P3; 3], right: P3) -> P3 {
    let sides = [crate::pieces::set40::cross(matrix[1], matrix[2]), crate::pieces::set40::cross(matrix[2], matrix[0]), crate::pieces::set40::cross(matrix[0], matrix[1])];
    let volume = crate::pieces::set40::dot(matrix[0], sides[0]);
    [0, 1, 2].map(|i| (right[0] * sides[0][i] + right[1] * sides[1][i] + right[2] * sides[2][i]) / volume)
}

/// The Bézier poles over [-1, 1] of a sum of Chebyshev polynomials.
fn bezier_poles(coefficients: &[f64]) -> Vec<f64> {
    let mut poles: Vec<f64> = Vec::with_capacity(coefficients.len());
    for (k, &coefficient) in coefficients.iter().enumerate() {
        // The same polynomial written with one degree more.
        let lower = poles.clone();
        poles.push(0.0);
        for j in 0..=k {
            let left = if j > 0 { j as f64 * lower[j - 1] } else { 0.0 };
            let right = if j < k { (k - j) as f64 * lower[j] } else { 0.0 };
            poles[j] = if k > 0 { (left + right) / k as f64 } else { 0.0 };
        }
        // cos kφ is the real part of (cos φ/2 + i sin φ/2)^2k; with (1 + τ) / 2 = cos² φ/2 its terms are Bernstein
        // polynomials times C(2k, 2j) / C(k, j) with changing signs.
        let mut size = if k % 2 == 0 { 1.0 } else { -1.0 };
        for (j, pole) in poles.iter_mut().enumerate() {
            *pole += coefficient * size;
            size *= -(2.0 * (k as f64 - j as f64) - 1.0) / (2 * j + 1) as f64;
        }
    }
    poles
}

fn bezier_point(poles: &[[f64; 2]], u: f64) -> [f64; 2] {
    let mut points = poles.to_vec();
    for left in (1..points.len()).rev() {
        for i in 0..left {
            points[i] = [0, 1].map(|c| (1.0 - u) * points[i][c] + u * points[i + 1][c]);
        }
    }
    points[0]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The point of the spline and its first two derivatives at the share `t` of a span, by blossoming.
    fn at(spline: &Spline, span: usize, t: f64) -> [P3; 3] {
        let d = spline.degree;
        let mut flat = Vec::new();
        for (knot, &times) in spline.knots.iter().zip(&spline.multiplicities) {
            flat.extend(std::iter::repeat(*knot).take(times));
        }
        let begin = spline.multiplicities[..=span].iter().sum::<usize>() - 1;
        let (from, to) = (spline.knots[span], spline.knots[span + 1]);
        // The polar form of the span's polynomial, symmetric and affine in each of its d arguments.
        let polar = |arguments: &[f64]| -> P3 {
            let mut points = spline.poles[begin - d..=begin].to_vec();
            for (round, x) in arguments.iter().enumerate() {
                for i in 0..d - round {
                    let (low, high) = (flat[begin - d + 1 + round + i], flat[begin + 1 + i]);
                    let w = (x - low) / (high - low);
                    points[i] = [0, 1, 2].map(|c| (1.0 - w) * points[i][c] + w * points[i + 1][c]);
                }
            }
            points[0]
        };
        let u = from + t * (to - from);
        let with = |a: f64, b: f64| {
            let mut arguments = vec![u; d];
            arguments[0] = a;
            arguments[1] = b;
            polar(&arguments)
        };
        let (n, p, q, r) = (d as f64, with(u, u), with(u, u + 1.0), with(u + 1.0, u + 1.0));
        [p, [0, 1, 2].map(|c| n * (q[c] - p[c])), [0, 1, 2].map(|c| n * (n - 1.0) * (r[c] - 2.0 * q[c] + p[c]))]
    }

    fn distance(a: P3, b: P3) -> f64 {
        (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
    }

    /// The largest distance between edges and exact curve at equal heights, after checks that hold for every wire.
    fn examined(start_diameter: f64, parts: &[HelixPart], options: &HelixOptions) -> (HelixEdges, f64) {
        let wire = helix(start_diameter, parts, options).unwrap();
        assert_eq!(wire.edges.len(), parts.len());
        assert_eq!(wire.edges[0].poles[0], [start_diameter / 2.0, 0.0, 0.0]);
        let (mut z, mut turns, mut radius, mut farthest) = (0.0f64, 0.0f64, start_diameter / 2.0, 0.0f64);
        for (i, (edge, part)) in wire.edges.iter().zip(parts).enumerate() {
            let (d, spans) = (edge.degree, edge.knots.len() - 1);
            assert!(d >= 3 && d <= options.max_degree && spans >= 1 && spans <= options.max_segments);
            assert!(edge.knots.windows(2).all(|w| w[0] < w[1]));
            assert_eq!(edge.multiplicities.len(), edge.knots.len());
            assert_eq!((edge.multiplicities[0], edge.multiplicities[spans]), (d + 1, d + 1));
            assert!(edge.multiplicities[1..spans].iter().all(|&m| m <= d - 2));
            assert_eq!(edge.poles.len(), edge.multiplicities.iter().sum::<usize>() - d - 1);
            if i > 0 {
                let before = wire.edges[i - 1].poles.last().unwrap();
                assert!((0..3).all(|c| before[c].to_bits() == edge.poles[0][c].to_bits()));
            }
            let every = 1 + spans / 300;
            let steps = if spans < 20 { 200 } else { 16 };
            for span in (0..spans).step_by(every).chain([spans - 1]) {
                for step in 0..=steps {
                    let point = at(edge, span, step as f64 / steps as f64)[0];
                    let share = (point[2] - z) / part.height;
                    let r = radius + (part.end_diameter / 2.0 - radius) * share;
                    let angle = TAU * (turns + share * part.height / part.pitch).fract();
                    let side = if options.left_handed { -1.0 } else { 1.0 };
                    farthest = farthest.max(distance(point, [r * angle.cos(), side * r * angle.sin(), point[2]]));
                }
            }
            z += part.height;
            turns += part.height / part.pitch;
            radius = part.end_diameter / 2.0;
        }
        assert!(farthest <= wire.tolerance_reached, "{farthest} is more than {}", wire.tolerance_reached);
        (wire, farthest)
    }

    fn part(height: f64, pitch: f64, end_diameter: f64) -> HelixPart {
        HelixPart { height, pitch, end_diameter }
    }

    #[test]
    fn defaults_reach_their_tolerance() {
        let options = HelixOptions::default();
        for (start, p) in [
            (100.0, part(1000.0, 1.0, 100.0)),
            (100.0, part(2000.0, 2.0, 1.0)),
            (0.5, part(500.0, 0.5, 100.0)),
            (10.0, part(3.0, 2.0, 10.0)),
            (10.0, part(0.001, 2.0, 20.0)),
            (10.0, part(50.0, 1e6, 60.0)),
        ] {
            let (wire, _) = examined(start, &[p], &options);
            assert!(wire.tolerance_reached <= options.tolerance, "{}", wire.tolerance_reached);
        }
    }

    #[test]
    fn several_parts_both_hands() {
        for left_handed in [false, true] {
            let options = HelixOptions { left_handed, tolerance: 1e-6, ..Default::default() };
            let parts = [part(10.0, 3.0, 20.0), part(4.0, 1.7, 8.0), part(1.0, 40.0, 8.0), part(30.0, 2.0, 9.0)];
            let (wire, _) = examined(20.0, &parts, &options);
            assert!(wire.tolerance_reached <= 1e-6);
            // A quarter turn after the start: y is positive counterclockwise.
            let first = &wire.edges[0];
            let begin = at(first, 0, 0.0)[1];
            assert!(if left_handed { begin[1] < 0.0 } else { begin[1] > 0.0 });
        }
    }

    #[test]
    fn every_degree_and_curvature_at_the_joints() {
        for max_degree in 3..=8 {
            let options = HelixOptions { max_degree, tolerance: 1e-5, ..Default::default() };
            let (wire, _) = examined(10.0, &[part(5.0, 1.0, 4.0)], &options);
            assert!(wire.tolerance_reached <= 1e-5, "degree {max_degree}: {}", wire.tolerance_reached);
            let edge = &wire.edges[0];
            for span in 1..edge.knots.len() - 1 {
                let (before, after) = (at(edge, span - 1, 1.0), at(edge, span, 0.0));
                for order in 0..3 {
                    assert!(distance(before[order], after[order]) < 1e-8, "degree {max_degree}, derivative {order}");
                }
            }
        }
    }

    #[test]
    fn limits_that_do_not_allow_the_tolerance() {
        let strict = HelixOptions { tolerance: 1e-12, ..Default::default() };
        let turns = 10.0;
        for (max_degree, max_segments) in [(3, 80), (3, 200), (4, 80), (5, 60), (8, 20), (3, 1), (5, 3), (30, 2), (12, 4)] {
            let options = HelixOptions { max_degree, max_segments, ..strict };
            for end in [2.0, 1.0] {
                let (wire, farthest) = examined(2.0, &[part(turns, 1.0, end)], &options);
                assert!(wire.tolerance_reached > 1e-12);
                assert!(wire.tolerance_reached <= 2.001, "{}", wire.tolerance_reached);
                assert!(wire.tolerance_reached <= 1.5 * farthest + 1e-9, "{} for {farthest}", wire.tolerance_reached);
                if max_degree == 3 && max_segments >= 80 {
                    // Cubic splines miss a circle by about h⁴ / 384 of the radius.
                    let span = TAU * turns / max_segments as f64;
                    assert!(wire.tolerance_reached < span.powi(4) / 100.0, "{}", wire.tolerance_reached);
                }
            }
        }
        // More freedom, nearer curve.
        let reached = |max_degree, max_segments| {
            helix(2.0, &[part(turns, 1.0, 2.0)], &HelixOptions { max_degree, max_segments, ..strict }).unwrap().tolerance_reached
        };
        assert!(reached(3, 160) < reached(3, 80) / 8.0);
        assert!(reached(5, 80) < reached(3, 80) / 8.0);
        assert!(reached(12, 10) < reached(8, 10) / 8.0);
    }

    /// Limits that count alone: the tolerance is out of reach.
    fn limited(max_degree: usize, max_segments: usize) -> HelixOptions {
        HelixOptions { tolerance: 1e-13, max_degree, max_segments, left_handed: false }
    }

    #[test]
    fn one_turn_with_one_or_two_cubic_spans_is_near_the_optimum() {
        // With s from -1 to 1 along the turn the exact curve is (-cos πs, -sin πs). By symmetry the best cubic with its
        // ends on the wire is x = a + (1 - a) s², y = -e (s - s³). A second span leaves the form of y as it is.
        let off = |a: f64, e: f64, s: f64| {
            let (sin, cos) = (PI * s).sin_cos();
            (a + (1.0 - a) * s * s + cos, e * (s - s * s * s) - sin)
        };
        let places: Vec<f64> = (0..=100).map(|i| i as f64 / 100.0).collect();
        let (mut one_span, mut only_y) = (f64::INFINITY, f64::INFINITY);
        for e in (0..=100).map(|i| 2.0 + i as f64 * 0.01) {
            only_y = only_y.min(places.iter().map(|&s| off(0.0, e, s).1.abs()).fold(0.0, f64::max));
            for a in (0..=100).map(|i| -1.0 + i as f64 * 0.01) {
                let largest = places.iter().map(|&s| off(a, e, s)).map(|(x, y)| x.hypot(y)).fold(0.0, f64::max);
                one_span = one_span.min(largest);
            }
        }
        let (one, _) = examined(2.0, &[part(1.0, 1.0, 2.0)], &limited(3, 1));
        let (two, _) = examined(2.0, &[part(1.0, 1.0, 2.0)], &limited(3, 2));
        assert!(one.tolerance_reached <= 1.25 * one_span, "{} for {one_span}", one.tolerance_reached);
        assert!(two.tolerance_reached <= 1.5 * only_y, "{} for {only_y}", two.tolerance_reached);
    }

    #[test]
    fn more_room_is_never_worse() {
        for (turns, end) in [(0.6, 2.0), (1.0, 2.0), (1.0, 0.5), (6.0, 2.0)] {
            let reached = |max_degree, max_segments| {
                examined(2.0, &[part(turns, 1.0, end)], &limited(max_degree, max_segments)).0.tolerance_reached
            };
            for degree in [3, 4, 5] {
                let all: Vec<f64> = (1..=18).map(|segments| reached(degree, segments)).collect();
                assert!(all.windows(2).all(|w| w[1] <= w[0]), "{turns} turns, end {end}, degree {degree}: {all:?}");
            }
            for segments in [1, 2, 5] {
                let all: Vec<f64> = (3..=8).map(|degree| reached(degree, segments)).collect();
                assert!(all.windows(2).all(|w| w[1] <= w[0]), "{turns} turns, end {end}, {segments} spans: {all:?}");
            }
        }
        // Many turns with less than one to a few spans each.
        let reached = |max_segments| helix(2.0, &[part(100.0, 1.0, 2.0)], &limited(5, max_segments)).unwrap().tolerance_reached;
        let all: Vec<f64> = (1..=40).map(|i| reached(i * 13)).collect();
        assert!(all.windows(2).all(|w| w[1] <= w[0]), "{all:?}");
    }

    #[test]
    fn turned_copies_lose_little_against_free_poles() {
        // Beyond FEW_SPANS only turned copies are used; at that number both can be compared.
        for degree in 3..=8 {
            for span_angle in [1.0, 2.0, 3.0, 4.0, 6.0, 8.0] {
                let turns = span_angle * FEW_SPANS as f64 / TAU;
                let winding = Winding { turns, start_turn: 0.0, radii: [1.0, 1.0], z: 0.0, height: turns, turns_below: turns };
                let Some(free) = winding.free_fit(degree, FEW_SPANS) else { continue };
                let turned = winding.try_fit(degree, FEW_SPANS).unwrap();
                let (turned, free) = (turned.deviation.min(2.0), free.deviation);
                assert!(turned <= 2.5 * free, "degree {degree}, {span_angle} a span: {turned} against {free}");
            }
        }
    }

    #[test]
    #[cfg_attr(debug_assertions, ignore = "measures time, which means something in an optimised build only")]
    fn a_thousand_turns_take_well_under_a_second() {
        let wide = HelixOptions::default();
        let cubic = HelixOptions { max_degree: 3, max_segments: 1_000_000, ..wide };
        for options in [wide, cubic, limited(8, 10_000), limited(8, 700), limited(16, 400), limited(3, 2000), limited(16, 5)] {
            for end in [100.0, 10.0] {
                let begin = std::time::Instant::now();
                let wire = helix(100.0, &[part(1000.0, 1.0, end)], &options).unwrap();
                let taken = begin.elapsed().as_secs_f64();
                assert!(wire.edges.len() == 1 && taken < 0.5, "{taken} s with {options:?}");
            }
        }
    }

    #[test]
    fn hopeless_limits_and_unreachable_tolerance() {
        let few = HelixOptions { max_degree: 3, max_segments: 2, ..Default::default() };
        let (wire, _) = examined(10.0, &[part(1000.0, 1.0, 6.0)], &few);
        assert!(wire.tolerance_reached <= 10.0 + 1e-6);
        let greedy = HelixOptions { tolerance: 1e-300, max_segments: usize::MAX, max_degree: usize::MAX, left_handed: false };
        let (wire, _) = examined(10.0, &[part(3.0, 1.0, 6.0)], &greedy);
        assert!(wire.tolerance_reached < 1e-10 && wire.edges[0].poles.len() < 10_000);
    }

    #[test]
    fn errors() {
        let good = part(1.0, 1.0, 1.0);
        let options = HelixOptions::default();
        assert!(helix(1.0, &[], &options).is_err());
        for bad in [0.0, -1.0, 1e-7, f64::NAN, f64::INFINITY] {
            assert!(helix(bad, &[good], &options).is_err());
            assert!(helix(1.0, &[good, HelixPart { height: bad, ..good }], &options).is_err());
            assert!(helix(1.0, &[HelixPart { pitch: bad, ..good }], &options).is_err());
            assert!(helix(1.0, &[HelixPart { end_diameter: bad, ..good }], &options).is_err());
        }
        for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(helix(1.0, &[good], &HelixOptions { tolerance, ..options }).is_err());
        }
        assert!(helix(1.0, &[good], &HelixOptions { max_degree: 2, ..options }).is_err());
        assert!(helix(1.0, &[good], &HelixOptions { max_segments: 0, ..options }).is_err());
        assert!(helix(1.0, &[part(1_000_001.0, 1.0, 1.0)], &options).is_err());
        assert!(helix(1.0, &[part(1e308, 1e307, 1.0), part(1e308, 1e307, 1.0)], &options).is_err());
        // Enormous but finite: no panic, and never an unusable number in a result.
        if let Ok(wire) = helix(1.0, &[part(1.0, 1.0, 1.7e308)], &options) {
            assert!(wire.tolerance_reached.is_finite());
            assert!(wire.edges[0].poles.iter().flatten().all(|x| x.is_finite()));
        }
    }
}
