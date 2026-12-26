//! Card c5: B-spline basis functions, relative mesh deviations, smoothness of offsets, extension of a patch.

use super::{Rows, LINEAR, P3};

fn norm(v: P3) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}

/// Values and derivatives, up to `orders`, of the `degree + 1` B-spline basis functions that are not zero on
/// `[knots[span], knots[span + 1]]`, at `u`. Outside that interval the same polynomials are evaluated.
///
/// The derivative of order r of the function of pole `span - degree + j` goes to `table[r * (degree + 1) + j]`.
/// `table` must hold zeros; `orders <= degree <= span`, `knots.len() > span + degree`, and the interval is not empty.
#[inline]
pub fn basis(knots: &[f64], degree: usize, span: usize, u: f64, orders: usize, table: &mut [f64]) {
    let width = degree + 1;
    let near = &knots[span + 1 - degree..span + 1 + degree];
    let table = &mut table[..(orders + 1) * width];
    table[0] = 1.0;
    // After each pass, row r holds the derivatives of order r of the functions of degree `level`,
    // for just those r that the requested orders still need.
    for level in 1..=degree {
        let needed = (orders + level).saturating_sub(degree);
        // Each function of the degree below hands its share to two functions of this degree. Going down through
        // the columns and the rows, every number is used before its place is taken.
        for column in (0..level).rev() {
            let low = near[degree - level + column];
            let high = near[degree + column];
            let inverse = 1.0 / (high - low);
            let slope = level as f64 * inverse;
            for row in (0..needed).rev() {
                let share = slope * table[row * width + column];
                let below = (row + 1) * width + column;
                table[below + 1] += share;
                table[below] = -share;
            }
            let share = inverse * table[column];
            table[column + 1] += (u - low) * share;
            table[column] = (high - u) * share;
        }
    }
}

/// Edges smaller than this part of the whole shape are meshed as if they had this size.
const SMALLEST_EDGE: f64 = 1e-3;
/// Faces smaller than this part of the whole shape are meshed as if they had this size.
const SMALLEST_FACE: f64 = 1e-6;
/// The limit for small features never allows a face a deviation above this part of its own size.
const COARSEST_FACE: f64 = 0.1;
/// Stands in for a requested fraction that is not a positive finite number.
const USUAL_FRACTION: f64 = 1e-3;

/// The largest deviation allowed for each edge and for each face, when the mesh may deviate by the fraction `relative`
/// of the size of what is meshed. `whole`, `edges` and `faces` are box sides; size is the diagonal of the box.
///
/// All results are positive and finite. A size that is not finite counts as that of the whole; if the whole has no
/// usable size, the largest usable one among edges and faces takes its place, and 1 if there is none.
pub fn relative_deflections(relative: f64, whole: P3, edges: &[P3], faces: &[P3]) -> (Vec<f64>, Vec<f64>) {
    let usable = |value: f64| value.is_finite() && value > 0.0;
    let relative = if usable(relative) { relative } else { USUAL_FRACTION };
    let mut whole_size = norm(whole);
    if !usable(whole_size) {
        whole_size = edges.iter().chain(faces).map(|&sides| norm(sides)).filter(|&size| usable(size)).fold(0.0, f64::max);
    }
    if whole_size == 0.0 {
        whole_size = 1.0;
    }
    let size_of = |sides: P3, smallest: f64| {
        let size = norm(sides);
        if size.is_finite() { size.max(smallest * whole_size).min(whole_size) } else { whole_size }
    };
    let representable = |deviation: f64| deviation.max(f64::MIN_POSITIVE).min(f64::MAX);
    let finest_edge = relative * SMALLEST_EDGE * whole_size;

    let for_edges = edges.iter().map(|&sides| representable(relative * size_of(sides, SMALLEST_EDGE))).collect();
    let for_faces = faces
        .iter()
        .map(|&sides| {
            let size = size_of(sides, SMALLEST_FACE);
            representable((relative * size).max(finest_edge.min(COARSEST_FACE * size)))
        })
        .collect();
    (for_edges, for_faces)
}

/// How smooth a curve is known to be.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Smoothness {
    /// The curve is connected.
    Position,
    /// The unit tangent is continuous.
    Direction,
    /// So many derivatives (at least 1) are continuous, and the speed is nowhere zero.
    Derivatives(u32),
    /// Every derivative is continuous, and the speed is nowhere zero.
    All,
}

/// What is certain about the smoothness of the curve at a constant distance, smaller than every radius of curvature,
/// from a curve known to be as smooth as `curve`. `joints` tells whether the unit tangent of the base curve is
/// continuous all along; it is asked only where the answer depends on it.
pub fn offset_smoothness(curve: Smoothness, joints: &dyn Fn() -> bool) -> Smoothness {
    match curve {
        Smoothness::All => Smoothness::All,
        // The normal has one continuous derivative less than the curve.
        Smoothness::Derivatives(count) if count >= 2 => Smoothness::Derivatives(count - 1),
        // The offset runs parallel to the base curve, so it shares the unit tangent, but its speed may jump.
        Smoothness::Derivatives(1) | Smoothness::Direction => Smoothness::Direction,
        Smoothness::Derivatives(_) | Smoothness::Position => {
            if joints() {
                Smoothness::Direction
            } else {
                Smoothness::Position
            }
        }
    }
}

/// `rows` with a part added at its end that goes on the way the old one leaves there and is about `length` long.
///
/// The old range keeps its shape and its knots. At least `continuity` (0 to 3) derivatives are continuous at the join, and
/// never less than one if the degree is above 1. The added part soon runs straight, with constant weights. The degree
/// goes up only where it does not exceed `continuity`. Where the points move at different speeds across the end, the
/// added lengths differ in the same proportion and `length` is their mean.
///
/// Input that is not a clamped B-spline with positive weights, or a length that is not positive and finite, gives `rows` back.
pub fn extended(rows: &Rows, length: f64, continuity: usize) -> Rows {
    if !is_usable(rows) || !length.is_finite() || length <= 0.0 {
        return rows.clone();
    }
    let kept = continuity.min(3).max(rows.degree.min(2) - 1);
    let mut result = rows.clone();
    while result.degree <= kept {
        result = elevated(&result);
    }
    let degree = result.degree;
    let last = result.poles.len() - 1;
    let end = result.knots[last + 1];
    let last_interval = end - result.knots[last];
    let range = end - result.knots[0];

    // Below this speed a point does not get anywhere, even over the whole range.
    let standstill = LINEAR / range;
    let to_speed = degree as f64 / last_interval;
    let leaving: Vec<P3> = legs(&result, last - 1).into_iter().map(|leg| leg.map(|x| x * to_speed)).collect();
    let mut heading = leaving.clone();
    let mut pace = mean_length(&heading, standstill);
    let mut reach = length / pace;
    if pace == 0.0 {
        // The surface stands still: go on in the direction in which it came.
        reach = last_interval;
        if let Some(moved) = (0..last).rev().map(|row| legs(&result, row)).find(|moved| mean_length(moved, LINEAR) > 0.0) {
            pace = mean_length(&moved, LINEAR);
            heading = moved;
        }
    }
    let reach = reach.max(1e-9 * end.abs().max(range));
    let far = end + reach;
    if !far.is_finite() {
        return rows.clone();
    }
    let scale = if pace > 0.0 { length / (pace * reach) } else { 0.0 };
    let onward: Vec<P3> = heading.into_iter().map(|v| v.map(|x| x * scale)).collect();

    // A quarter of its speed is how much a point may stray, on average, from its way while the bending fades out.
    let slack: Vec<f64> = leaving
        .iter()
        .map(|&v| if norm(v) > standstill { norm(v) } else { (length / reach).max(standstill) })
        .map(|speed| 0.25 * speed)
        .collect();
    let finest = (1e-9 * last_interval).max(1e-13 * end.abs());
    let mut step = reach.min(last_interval) / (kept + 1) as f64;
    let (near, tail) = loop {
        let near: Vec<f64> = (1..=kept).map(|count| end + step * count as f64).collect();
        let (tail, tame) = carried_over(&result, &near, &leaving, &slack);
        if tame || 0.5 * step < finest {
            break (near, tail);
        }
        step *= 0.5;
    };

    for (back, pole) in tail.iter().enumerate() {
        result.poles[last - back] = pole.clone();
    }
    result.knots.truncate(last + 1 + degree - kept);
    result.knots.extend(near);
    result.knots.extend(vec![far; degree + 1]);
    // The other poles lie on a line, spaced as for constant speed.
    let mut travel = 0.0;
    for passed in 0..degree {
        travel += (far - result.knots[last + 1 + passed]) / degree as f64;
        let mut pole = tail[0].clone();
        for (point, v) in pole.chunks_exact_mut(4).zip(&onward) {
            for axis in 0..3 {
                point[axis] += point[3] * v[axis] * travel;
            }
        }
        result.poles.push(pole);
    }
    result
}

fn is_usable(rows: &Rows) -> bool {
    let (degree, knots, poles) = (rows.degree, &rows.knots, &rows.poles);
    if degree == 0 || poles.len() <= degree || knots.len() != poles.len() + degree + 1 {
        return false;
    }
    let width = poles[0].len();
    knots.iter().all(|knot| knot.is_finite())
        && knots.windows(2).all(|pair| pair[0] <= pair[1])
        && knots[0] == knots[degree]
        && knots[poles.len() - 1] < knots[poles.len()]
        && knots[poles.len()] == knots[knots.len() - 1]
        && width > 0
        && width % 4 == 0
        && poles.iter().all(|pole| pole.len() == width && pole.iter().all(|x| x.is_finite()))
        && poles.iter().all(|pole| pole.chunks_exact(4).all(|point| point[3] > 0.0))
}

fn location(point: &[f64]) -> P3 {
    [point[0] / point[3], point[1] / point[3], point[2] / point[3]]
}

/// For each point, the way from its pole in row `from` to its last pole, times the ratio of the weights. For the last row
/// but one this is the derivative at the end, up to a factor common to all points.
fn legs(rows: &Rows, from: usize) -> Vec<P3> {
    let end = &rows.poles[rows.poles.len() - 1];
    let pairs = rows.poles[from].chunks_exact(4).zip(end.chunks_exact(4));
    pairs
        .map(|(start, stop)| {
            let (a, b) = (location(start), location(stop));
            let ratio = start[3] / stop[3];
            [ratio * (b[0] - a[0]), ratio * (b[1] - a[1]), ratio * (b[2] - a[2])]
        })
        .collect()
}

/// Mean length of the vectors longer than `least`, zero if there are none.
fn mean_length(vectors: &[P3], least: f64) -> f64 {
    let lengths: Vec<f64> = vectors.iter().map(|&v| norm(v)).filter(|&length| length > least).collect();
    if lengths.is_empty() {
        0.0
    } else {
        lengths.iter().sum::<f64>() / lengths.len() as f64
    }
}

/// The last `near.len() + 1` poles, last one first, when the end knots after the first few give way to the knots `near`
/// beyond the end, the last polynomial staying the same; and whether the poles past the end are tame: weights
/// close to the old ones, and every point on its way as it was leaving, but for `slack`.
fn carried_over(rows: &Rows, near: &[f64], leaving: &[P3], slack: &[f64]) -> (Vec<Vec<f64>>, bool) {
    let last = rows.poles.len() - 1;
    let end = rows.knots[last + 1];
    let kept = near.len();
    let mut tail: Vec<Vec<f64>> = (0..=kept).map(|back| rows.poles[last - back].clone()).collect();
    let mut tame = true;
    // A pole is the polar form of the polynomial at `degree` consecutive knots, and that is affine in each of them:
    // the value for a knot beyond the end follows from those for the end and for an older knot.
    for (done, &knot) in near.iter().enumerate() {
        let ahead = knot - end;
        let before = tail[0].clone();
        for back in 0..kept - done {
            let ratio = ahead / (end - rows.knots[last - back]);
            let (nearer, older) = tail.split_at_mut(back + 1);
            for (value, old) in nearer[back].iter_mut().zip(&older[0]) {
                *value += ratio * (*value - old);
            }
        }
        // The poles tail[0] passes through are those of the added part taken by itself.
        let travel = ahead / rows.degree as f64;
        let points = before.chunks_exact(4).zip(tail[0].chunks_exact(4));
        tame &= points.zip(leaving.iter().zip(slack)).all(|((from, to), (v, slack))| {
            let (a, b) = (location(from), location(to));
            let stray = [b[0] - a[0] - v[0] * travel, b[1] - a[1] - v[1] * travel, b[2] - a[2] - v[2] * travel];
            to[3] > 0.0 && norm(stray) <= slack * travel
        });
    }
    tame &= tail.iter().enumerate().all(|(back, pole)| {
        let old = rows.poles[last - back].chunks_exact(4);
        pole.chunks_exact(4).zip(old).all(|(new, old)| new[3] >= 0.5 * old[3] && new[3] <= 2.0 * old[3])
    });
    (tail, tame)
}

/// The same curve with the degree one higher.
fn elevated(rows: &Rows) -> Rows {
    let degree = rows.degree + 1;
    let mut knots = Vec::with_capacity(2 * rows.knots.len());
    for (index, &knot) in rows.knots.iter().enumerate() {
        knots.push(knot);
        if rows.knots.get(index + 1) != Some(&knot) {
            knots.push(knot);
        }
    }
    let poles = (0..knots.len() - degree - 1)
        .map(|index| {
            let (start, stop) = (knots[index], knots[index + degree + 1]);
            // Any interval the pole acts on would do; from the widest the others are not far.
            let interval = |span: usize| rows.knots[span + 1] - rows.knots[span];
            let span = (rows.degree..rows.poles.len())
                .filter(|&span| rows.knots[span] >= start && rows.knots[span + 1] <= stop)
                .max_by(|&a, &b| interval(a).total_cmp(&interval(b)))
                .unwrap_or(rows.degree);
            // The polar form of the higher degree is the mean of the lower one with each argument left out in turn.
            let arguments = &knots[index + 1..=index + degree];
            let mut pole = vec![0.0; rows.poles[0].len()];
            for left_out in 0..degree {
                let mut others = arguments.to_vec();
                others.remove(left_out);
                for (sum, value) in pole.iter_mut().zip(polar(rows, span, &others)) {
                    *sum += value / degree as f64;
                }
            }
            pole
        })
        .collect();
    Rows { degree, knots, poles }
}

/// Polar form, at as many arguments as the degree, of the polynomial on the interval that starts at knot `span`.
fn polar(rows: &Rows, span: usize, arguments: &[f64]) -> Vec<f64> {
    let first = span - rows.degree;
    let mut values = rows.poles[first..=span].to_vec();
    for (done, &argument) in arguments.iter().enumerate() {
        for index in 0..rows.degree - done {
            let low = rows.knots[first + index + done + 1];
            let high = rows.knots[span + index + 1];
            let part = (argument - low) / (high - low);
            let (head, rest) = values.split_at_mut(index + 1);
            for (value, next) in head[index].iter_mut().zip(&rest[0]) {
                *value = (1.0 - part) * *value + part * next;
            }
        }
    }
    values.swap_remove(0)
}
