use crate::pieces::set44::{basis, extended, offset_smoothness, relative_deflections, Rows, Smoothness, P3};
use std::cell::Cell;

fn table(knots: &[f64], degree: usize, span: usize, u: f64, orders: usize) -> Vec<f64> {
    let mut table = vec![0.0; (orders + 1) * (degree + 1)];
    basis(knots, degree, span, u, orders, &mut table);
    table
}

/// n (n - 1) ... with `count` factors.
fn falling(n: usize, count: usize) -> f64 {
    (0..count).map(|i| (n - i) as f64).product()
}

// ---------------------------------------------------------------- A

/// The definition: degree 0 is the indicator of an interval, higher degrees are blends of two neighbours.
fn by_definition(knots: &[f64], degree: usize, index: usize, u: f64) -> f64 {
    if degree == 0 {
        return if knots[index] <= u && u < knots[index + 1] { 1.0 } else { 0.0 };
    }
    let mut sum = 0.0;
    let rise = knots[index + degree] - knots[index];
    if rise > 0.0 {
        sum += (u - knots[index]) / rise * by_definition(knots, degree - 1, index, u);
    }
    let fall = knots[index + degree + 1] - knots[index + 1];
    if fall > 0.0 {
        sum += (knots[index + degree + 1] - u) / fall * by_definition(knots, degree - 1, index + 1, u);
    }
    sum
}

const UNEVEN: [f64; 20] =
    [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 2.5, 2.5, 2.5, 2.500000001, 4.0, 4.1, 5.0, 7.0, 7.0, 8.0, 9.0, 9.0, 9.0];

#[test]
fn basis_values_agree_with_the_definition() {
    for degree in 0..=6 {
        for span in degree..UNEVEN.len() - degree - 1 {
            let (low, high) = (UNEVEN[span], UNEVEN[span + 1]);
            if low == high {
                continue;
            }
            for part in [0.0, 0.1, 0.5, 0.9] {
                let u = low + part * (high - low);
                let values = table(&UNEVEN, degree, span, u, 0);
                for (j, value) in values.iter().enumerate() {
                    let expected = by_definition(&UNEVEN, degree, span - degree + j, u);
                    assert!((value - expected).abs() < 1e-14, "degree {degree} span {span} u {u} j {j}: {value} {expected}");
                }
            }
        }
    }
}

/// (y - u)^degree is the sum of the basis functions times the products of y - knot over the inner knots of each
/// (Marsden). It holds for the polynomials, so also outside the interval, and may be differentiated.
#[test]
fn basis_reproduces_powers_in_all_orders_inside_and_outside() {
    for degree in 1..=6 {
        for span in degree..UNEVEN.len() - degree {
            let (low, high) = (UNEVEN[span], UNEVEN[span + 1]);
            if low == high {
                continue;
            }
            for part in [-0.7, 0.0, 0.3, 1.0, 1.7] {
                let u = low + part * (high - low);
                let values = table(&UNEVEN, degree, span, u, degree);
                for y in [-1.1f64, 3.3, 10.7] {
                    for order in 0..=degree {
                        let (mut sum, mut size) = (0.0, 0.0);
                        for j in 0..=degree {
                            let first = span + j + 1 - degree;
                            let product: f64 = UNEVEN[first..first + degree].iter().map(|knot| y - knot).product();
                            let term = product * values[order * (degree + 1) + j];
                            sum += term;
                            size += term.abs();
                        }
                        let sign = if order % 2 == 0 { 1.0 } else { -1.0 };
                        let expected = sign * falling(degree, order) * (y - u).powi((degree - order) as i32);
                        assert!((sum - expected).abs() <= 1e-12 * size, "degree {degree} span {span} u {u} order {order}: {sum} {expected}");
                    }
                }
            }
        }
    }
}

#[test]
fn basis_on_one_interval_is_bernstein_up_to_degree_25() {
    for degree in [0, 1, 3, 11, 25] {
        let mut knots = vec![0.0; degree + 1];
        knots.extend(vec![1.0; degree + 1]);
        for u in [0.0f64, 0.3, 0.77, 1.0] {
            let values = table(&knots, degree, degree, u, 0);
            for j in 0..=degree {
                let binomial = (0..j).fold(1.0, |b, i| b * (degree - i) as f64 / (i + 1) as f64);
                let expected = binomial * u.powi(j as i32) * (1.0 - u).powi((degree - j) as i32);
                assert!((values[j] - expected).abs() <= 1e-13 * expected, "degree {degree} j {j}: {} {expected}", values[j]);
            }
        }
    }
}

// ---------------------------------------------------------------- B

#[test]
fn deflections_follow_size_and_have_a_limit() {
    let cube = |side: f64| [side, side, side];
    let sides = [cube(10.0), cube(1.0), cube(0.1), cube(1e-4), cube(1e-9), cube(0.0)];
    let (edges, faces) = relative_deflections(0.01, cube(10.0), &sides, &sides);
    let whole = 10.0 * 3f64.sqrt();
    assert!((edges[0] - 0.01 * whole).abs() < 1e-14 && (faces[0] - 0.01 * whole).abs() < 1e-14);
    for list in [&edges, &faces] {
        assert!(list[0] > list[1] && list[1] > list[2] && list[2] > list[3]);
        assert!(list.windows(2).all(|pair| pair[0] >= pair[1]));
        assert!(list.iter().all(|d| d.is_finite() && *d > 0.0));
    }
    assert!(edges.iter().all(|&d| d >= 0.999e-3 * 0.01 * whole));
    // A face well below the limit still gets less than its own size.
    assert!(faces[3] <= 0.1 * 3f64.sqrt() * 1.001e-4);
}

#[test]
fn deflections_scale_with_the_shape() {
    let sides = [[1.0, 2.0, 0.0], [0.0, 0.0, 1e-5], [0.0; 3], [3.0, 1.0, 0.2]];
    let double = sides.map(|s| s.map(|x| 2.0 * x));
    let one = relative_deflections(0.02, [3.0, 2.0, 1.0], &sides, &sides);
    let two = relative_deflections(0.02, [6.0, 4.0, 2.0], &double, &double);
    for (a, b) in one.0.iter().chain(&one.1).zip(two.0.iter().chain(&two.1)) {
        assert!((b / a - 2.0).abs() < 1e-14, "{a} {b}");
    }
}

#[test]
fn deflections_are_positive_and_finite_for_any_numbers() {
    let odd = [0.0, 1.0, -1.0, 1e-320, 1e308, f64::INFINITY, f64::NAN];
    let sides: Vec<P3> = odd.iter().flat_map(|&x| odd.iter().map(move |&y| [x, y, 0.0])).collect();
    for relative in [0.01, 5.0, 0.0, -1.0, f64::NAN, f64::INFINITY] {
        for &whole in &sides {
            let (edges, faces) = relative_deflections(relative, whole, &sides, &sides);
            assert_eq!((edges.len(), faces.len()), (sides.len(), sides.len()));
            assert!(edges.iter().chain(&faces).all(|d| d.is_finite() && *d > 0.0), "{relative} {whole:?}");
        }
    }
    let (edges, faces) = relative_deflections(0.01, [0.0; 3], &[[0.0; 3]], &[]);
    assert!(edges[0] > 0.0 && edges[0].is_finite() && faces.is_empty());
}

// ---------------------------------------------------------------- C

#[test]
fn offset_loses_one_derivative_and_asks_only_when_needed() {
    use Smoothness::*;
    let cases = [
        (All, true, All, 0),
        (Derivatives(5), true, Derivatives(4), 0),
        (Derivatives(2), true, Derivatives(1), 0),
        (Derivatives(1), true, Direction, 0),
        (Direction, true, Direction, 0),
        (Position, true, Direction, 1),
        (Position, false, Position, 1),
        (Derivatives(0), false, Position, 1),
    ];
    for (curve, answer, expected, asked) in cases {
        let count = Cell::new(0);
        let joints = || {
            count.set(count.get() + 1);
            answer
        };
        assert_eq!(offset_smoothness(curve, &joints), expected, "{curve:?}");
        assert_eq!(count.get(), asked, "{curve:?}");
    }
}

/// A line that runs into a circle at unit speed has one continuous derivative and not two. Its offset must show
/// just what is promised: a continuous unit tangent, and a jump in speed.
#[test]
fn offset_of_line_and_circle_keeps_direction_only() {
    let (radius, distance, h) = (2.0f64, 0.5, 1e-6);
    let offset = |t: f64| {
        if t < 0.0 {
            [t, distance]
        } else {
            let angle = t / radius;
            [(radius - distance) * angle.sin(), radius - (radius - distance) * angle.cos()]
        }
    };
    let slope = |a: f64, b: f64| {
        let (p, q) = (offset(a), offset(b));
        [(q[0] - p[0]) / (b - a), (q[1] - p[1]) / (b - a)]
    };
    let (before, after) = (slope(-h, -h / 2.0), slope(0.0, h));
    let (speed_before, speed_after) = (before[0].hypot(before[1]), after[0].hypot(after[1]));
    assert!((before[0] * after[1] - before[1] * after[0]).abs() < 1e-5);
    assert!((speed_before - 1.0).abs() < 1e-5 && (speed_after - 0.75).abs() < 1e-5);
    assert_eq!(offset_smoothness(Smoothness::Derivatives(1), &|| true), Smoothness::Direction);
}

// ---------------------------------------------------------------- D

/// Derivatives 0..=3 of the homogeneous row at `u`, from the interval that starts at knot `span`.
fn jet(rows: &Rows, span: usize, u: f64) -> Vec<Vec<f64>> {
    let orders = rows.degree.min(3);
    let values = table(&rows.knots, rows.degree, span, u, orders);
    let mut result = vec![vec![0.0; rows.poles[0].len()]; 4];
    for order in 0..=orders {
        for j in 0..=rows.degree {
            for (sum, x) in result[order].iter_mut().zip(&rows.poles[span - rows.degree + j]) {
                *sum += values[order * (rows.degree + 1) + j] * x;
            }
        }
    }
    result
}

/// The last interval that is not empty and starts at or before `u`.
fn span_at(rows: &Rows, u: f64) -> usize {
    (rows.degree..rows.poles.len()).rev().find(|&s| rows.knots[s] <= u && rows.knots[s] < rows.knots[s + 1]).unwrap()
}

fn row_at(rows: &Rows, u: f64) -> Vec<f64> {
    jet(rows, span_at(rows, u), u).swap_remove(0)
}

fn place(h: &[f64]) -> P3 {
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

fn minus(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn size(a: P3) -> f64 {
    dot(a, a).sqrt()
}

/// One point per row, given as (x, y, z, weight).
fn curve(degree: usize, knots: &[f64], points: &[[f64; 4]]) -> Rows {
    let poles = points.iter().map(|p| vec![p[0] * p[3], p[1] * p[3], p[2] * p[3], p[3]]).collect();
    Rows { degree, knots: knots.to_vec(), poles }
}

fn samples() -> Vec<Rows> {
    let half = 0.5f64.sqrt();
    vec![
        curve(1, &[0.0, 0.0, 1.0, 3.0, 3.0], &[[0.0, 0.0, 0.0, 1.0], [1.0, 1.0, 0.0, 1.0], [3.0, 1.0, 1.0, 1.0]]),
        curve(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &[[1.0, 0.0, 0.0, 1.0], [1.0, 1.0, 0.0, half], [0.0, 1.0, 0.0, 1.0]]),
        curve(
            3,
            &[-1.0, -1.0, -1.0, -1.0, 0.0, 0.5, 0.5, 2.0, 2.0, 2.0, 2.0],
            &[
                [0.0, 0.0, 0.0, 1.0],
                [1.0, 2.0, 0.0, 1.0],
                [2.0, -2.0, 1.0, 1.0],
                [3.0, 2.0, 0.0, 1.0],
                [4.0, 0.0, 2.0, 1.0],
                [3.5, 1.0, 0.0, 1.0],
                [3.0, 0.0, 0.0, 1.0],
            ],
        ),
        curve(
            5,
            &[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
            &[
                [0.0, 0.0, 0.0, 1.0],
                [1.0, 1.0, 0.0, 3.0],
                [2.0, 0.0, 1.0, 0.5],
                [3.0, 2.0, 0.0, 2.0],
                [4.0, 0.0, 0.0, 0.5],
                [5.0, 1.0, 1.0, 2.5],
            ],
        ),
    ]
}

fn check_form(rows: &Rows) {
    assert_eq!(rows.knots.len(), rows.poles.len() + rows.degree + 1);
    assert!(rows.knots.windows(2).all(|pair| pair[0] <= pair[1]));
    assert!(rows.poles.iter().flatten().all(|x| x.is_finite()));
    assert!(rows.poles.iter().all(|pole| pole.chunks(4).all(|p| p[3] > 0.0)));
}

fn check_old_range(old: &Rows, new: &Rows, tolerance: f64) {
    let (start, end) = (old.knots[0], old.knots[old.knots.len() - 1]);
    for i in 0..=100 {
        let u = start + (end - start) * i as f64 / 100.0;
        for (a, b) in row_at(old, u).iter().zip(row_at(new, u)) {
            assert!((a - b).abs() <= tolerance, "u {u}: {a} {b}");
        }
    }
    let mut distinct = old.knots.clone();
    distinct.dedup();
    assert!(distinct.iter().all(|knot| new.knots.contains(knot)));
}

#[test]
fn extension_keeps_the_old_range_and_joins_smoothly() {
    for old in samples() {
        let end = old.knots[old.knots.len() - 1];
        for continuity in 0..=3 {
            for length in [0.01, 1.0, 50.0] {
                let new = extended(&old, length, continuity);
                check_form(&new);
                check_old_range(&old, &new, 1e-11);
                let before = jet(&old, old.poles.len() - 1, end);
                let span = span_at(&new, end);
                let after = jet(&new, span, end);
                // Rounding in the poles grows with every division by the width of the new interval.
                let interval = new.knots[span + 1] - end;
                for order in 0..=continuity {
                    let rounding = 1e-12 / interval.powi(order as i32);
                    for (a, b) in before[order].iter().zip(&after[order]) {
                        assert!((a - b).abs() <= 1e-7 * (1.0 + a.abs()) + rounding, "degree {} order {order}: {a} {b}", old.degree);
                    }
                }
            }
        }
    }
}

#[test]
fn extension_goes_ahead_for_the_length_without_folding_or_swinging() {
    for old in samples() {
        let end = old.knots[old.knots.len() - 1];
        let at_end = jet(&old, old.poles.len() - 1, end);
        let from = place(&at_end[0]);
        let (h, d) = (&at_end[0], &at_end[1]);
        let velocity = [0usize, 1, 2].map(|axis| (d[axis] - d[3] * from[axis]) / h[3]);
        let ahead = velocity.map(|x| x / size(velocity));
        for continuity in 0..=3 {
            for length in [0.01, 1.0, 50.0] {
                let new = extended(&old, length, continuity);
                let far = new.knots[new.knots.len() - 1];
                let (mut last, mut travelled) = (from, 0.0);
                for i in 1..=500 {
                    let now = place(&row_at(&new, end + (far - end) * i as f64 / 500.0));
                    let step = minus(now, last);
                    assert!(dot(step, ahead) > 0.0, "degree {} continuity {continuity} length {length}: folds", old.degree);
                    travelled += size(step);
                    let way = minus(now, from);
                    let aside = minus(way, ahead.map(|x| x * dot(way, ahead)));
                    assert!(size(aside) <= 0.1 * length, "degree {} continuity {continuity} length {length}: swings", old.degree);
                    last = now;
                }
                assert!((travelled / length - 1.0).abs() < 0.101, "degree {} length {length}: {travelled}", old.degree);
            }
        }
    }
}

#[test]
fn a_straight_line_goes_on_straight_at_the_same_speed() {
    let old = curve(1, &[2.0, 2.0, 4.0, 4.0], &[[1.0, 0.0, 0.0, 1.0], [4.0, 4.0, 0.0, 1.0]]);
    for continuity in 0..=3 {
        let new = extended(&old, 10.0, continuity);
        assert!((new.knots[new.knots.len() - 1] - 8.0).abs() < 1e-12);
        for i in 0..=60 {
            let u = 2.0 + 0.1 * i as f64;
            let expected = [1.0 + 1.5 * (u - 2.0), 2.0 * (u - 2.0), 0.0];
            assert!(size(minus(place(&row_at(&new, u)), expected)) < 1e-12, "continuity {continuity} u {u}");
        }
    }
}

/// A quarter of a zone of the unit sphere: its extension must still be a surface of revolution.
#[test]
fn extension_of_a_sphere_zone_is_a_surface_of_revolution() {
    let (half, c, s) = (0.5f64.sqrt(), 0.5 * 3f64.sqrt(), 0.5);
    let meridian = [[1.0, 0.0, 1.0], [1.0, s / c, c], [s, c, 1.0]];
    let circle = [[1.0, 0.0, 1.0], [1.0, 1.0, half], [0.0, 1.0, 1.0]];
    let poles = meridian
        .iter()
        .map(|m| circle.iter().flat_map(|q| {
            let w = m[2] * q[2];
            [m[0] * q[0] * w, m[0] * q[1] * w, m[1] * w, w]
        }).collect())
        .collect();
    let old = Rows { degree: 2, knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], poles };
    for continuity in 0..=3 {
        let new = extended(&old, 0.4, continuity);
        check_form(&new);
        let far = new.knots[new.knots.len() - 1];
        for i in 0..=20 {
            let row = row_at(&new, far * i as f64 / 20.0);
            let (radius, height) = (row[0] / row[3], row[2] / row[3]);
            for v in [0.2f64, 0.5, 0.9] {
                let b = [(1.0 - v) * (1.0 - v), 2.0 * v * (1.0 - v), v * v];
                let mut point = [0.0; 4];
                for (k, x) in point.iter_mut().enumerate() {
                    *x = b[0] * row[k] + b[1] * row[4 + k] + b[2] * row[8 + k];
                }
                let p = place(&point);
                assert!((p[0].hypot(p[1]) - radius).abs() < 1e-12 && (p[2] - height).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn a_standing_end_goes_on_in_the_direction_it_came() {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let old = curve(3, &knots, &[[0.0, 0.0, 0.0, 1.0], [1.0, 0.0, 0.0, 1.0], [2.0, 0.0, 0.0, 1.0], [2.0, 0.0, 0.0, 1.0]]);
    for continuity in 0..=3 {
        let new = extended(&old, 3.0, continuity);
        check_form(&new);
        check_old_range(&old, &new, 1e-12);
        let end = place(new.poles.last().unwrap());
        assert!(end[0] > 3.2 && end[0] < 6.0 && end[1] == 0.0 && end[2] == 0.0, "{end:?}");
    }
    let point = curve(3, &knots, &[[1.0, 2.0, 3.0, 1.0]; 4]);
    for continuity in 0..=3 {
        let new = extended(&point, 1.0, continuity);
        check_form(&new);
        assert!(size(minus(place(new.poles.last().unwrap()), [1.0, 2.0, 3.0])) < 1e-7);
    }
}

#[test]
fn very_uneven_knots_do_not_disturb_the_old_range() {
    let points = [[0.0, 0.0, 0.0, 1.0], [1.0, 1.0, 0.0, 2.0], [2.0, 0.0, 1.0, 1.0], [3.0, 1.0, 0.0, 1.0], [4.0, 0.0, 0.0, 1.5]];
    let cubic = curve(3, &[0.0, 0.0, 0.0, 0.0, 0.99999, 1.0, 1.0, 1.0, 1.0], &points);
    let parabolic = curve(2, &[0.0, 0.0, 0.0, 0.5, 0.50001, 1.0, 1.0, 1.0], &points);
    for old in [cubic, parabolic] {
        for continuity in 0..=3 {
            let new = extended(&old, 1.0, continuity);
            check_form(&new);
            check_old_range(&old, &new, 1e-11);
        }
    }
}

#[test]
fn input_that_cannot_be_extended_comes_back() {
    let good = samples().swap_remove(1);
    for length in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(extended(&good, length, 2), good);
    }
    let mut weightless = good.clone();
    weightless.poles[2][3] = 0.0;
    assert_eq!(extended(&weightless, 1.0, 2), weightless);
    let empty = Rows { degree: 3, knots: vec![], poles: vec![] };
    assert_eq!(extended(&empty, 1.0, 2), empty);
}
