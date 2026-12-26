//! Card c1. Curves are read here straight from the recursive definition of B-splines, independently of the code under test.

use crate::pieces::set44::{curve_through, curve_with_tangents, curves_through, Spline, LINEAR, P3};
use std::f64::consts::PI;

// ---------- reading a spline ----------

struct Reader<'a> {
    spline: &'a Spline,
    flat: Vec<f64>,
    /// For each knot interval, the index in `flat` of the knot that begins it.
    begins: Vec<usize>,
}

impl<'a> Reader<'a> {
    fn new(spline: &'a Spline) -> Self {
        let last = spline.knots.len() - 1;
        assert_eq!(spline.multiplicities.len(), last + 1);
        let in_period: usize = spline.multiplicities[..last].iter().sum();
        let mut flat = Vec::new();
        let mut lead = 0;
        if spline.periodic {
            assert_eq!(spline.multiplicities[0], spline.multiplicities[last]);
            assert!(spline.multiplicities.iter().all(|m| *m <= spline.degree));
            assert_eq!(spline.poles.len(), in_period);
            let period = spline.knots[last] - spline.knots[0];
            for cycle in -8i32..=8 {
                for i in 0..last {
                    flat.extend(vec![spline.knots[i] + cycle as f64 * period; spline.multiplicities[i]]);
                }
            }
            lead = 8 * in_period;
        } else {
            assert_eq!(spline.multiplicities[0], spline.degree + 1);
            assert_eq!(spline.multiplicities[last], spline.degree + 1);
            assert_eq!(spline.poles.len(), in_period);
            for i in 0..=last {
                flat.extend(vec![spline.knots[i]; spline.multiplicities[i]]);
            }
        }
        let mut begins = Vec::new();
        let mut passed = lead;
        for i in 0..last {
            passed += spline.multiplicities[i];
            begins.push(passed - 1);
        }
        Reader { spline, flat, begins }
    }

    /// The derivative of the given order at `t` of the polynomial on one knot interval.
    fn piece(&self, interval: usize, t: f64, order: usize) -> P3 {
        let begin = self.begins[interval];
        let mut degree = self.spline.degree;
        let count = self.spline.poles.len();
        let mut poles: Vec<P3> = (0..=degree).map(|r| self.spline.poles[(begin - self.begins[0] + r) % count]).collect();
        for _ in 0..order {
            if degree == 0 {
                return [0.0; 3];
            }
            poles = (0..degree)
                .map(|r| {
                    let j = begin - degree + r;
                    let factor = degree as f64 / (self.flat[j + degree + 1] - self.flat[j + 1]);
                    [0, 1, 2].map(|k| factor * (poles[r + 1][k] - poles[r][k]))
                })
                .collect();
            degree -= 1;
        }
        let mut sum = [0.0; 3];
        for (r, pole) in poles.iter().enumerate() {
            let weight = basis(&self.flat, begin - degree + r, degree, begin, t);
            for k in 0..3 {
                sum[k] += weight * pole[k];
            }
        }
        sum
    }

    fn at(&self, t: f64, order: usize) -> P3 {
        let last = self.spline.knots.len() - 1;
        let interval = self.spline.knots.partition_point(|knot| *knot <= t).clamp(1, last) - 1;
        self.piece(interval, t, order)
    }

    /// Largest jump of a derivative at the knot between intervals `interval - 1` and `interval`.
    fn jump(&self, interval: usize, order: usize) -> f64 {
        let t = self.spline.knots[interval];
        distance(self.piece(interval - 1, t, order), self.piece(interval, t, order))
    }

    fn closing_jump(&self, order: usize) -> f64 {
        let last = self.spline.knots.len() - 1;
        distance(self.piece(0, self.spline.knots[0], order), self.piece(last - 1, self.spline.knots[last], order))
    }
}

fn basis(flat: &[f64], j: usize, degree: usize, begin: usize, t: f64) -> f64 {
    if degree == 0 {
        return if j == begin { 1.0 } else { 0.0 };
    }
    let mut sum = 0.0;
    if flat[j + degree] > flat[j] {
        sum += (t - flat[j]) / (flat[j + degree] - flat[j]) * basis(flat, j, degree - 1, begin, t);
    }
    if flat[j + degree + 1] > flat[j + 1] {
        sum += (flat[j + degree + 1] - t) / (flat[j + degree + 1] - flat[j + 1]) * basis(flat, j + 1, degree - 1, begin, t);
    }
    sum
}

fn distance(a: P3, b: P3) -> f64 {
    norm([a[0] - b[0], a[1] - b[1], a[2] - b[2]])
}

fn norm(v: P3) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

#[track_caller]
fn assert_near(a: P3, b: P3, tolerance: f64) {
    assert!(distance(a, b) <= tolerance, "{a:?} and {b:?} differ by {:e}, allowed {tolerance:e}", distance(a, b));
}

/// Parameters spread over the range of a spline, ends included.
fn spread(spline: &Spline, steps: usize) -> Vec<f64> {
    let (start, end) = (spline.knots[0], spline.knots[spline.knots.len() - 1]);
    (0..=steps).map(|i| start + (end - start) * i as f64 / steps as f64).collect()
}

// ---------- input ----------

/// Irregular but repeatable numbers in -1..1.
fn noise(k: usize) -> f64 {
    (0.7 * (k * k) as f64 + k as f64).sin()
}

fn wavy_points(count: usize) -> Vec<P3> {
    (0..count).map(|i| [i as f64, noise(i), noise(i + 50)]).collect()
}

fn uneven_params(count: usize) -> Vec<f64> {
    let mut t = -1.0;
    (0..count)
        .map(|i| {
            t += 1.0 + 0.7 * noise(i + 20);
            t
        })
        .collect()
}

fn some_tangents(count: usize) -> Vec<Option<P3>> {
    (0..count).map(|i| if i % 3 == 1 { Some([1.0, noise(i + 7), noise(i + 9)]) } else { None }).collect()
}

fn circle(angle: f64) -> P3 {
    [angle.cos(), angle.sin(), 0.0]
}

// ---------- A ----------

#[test]
fn passes_points_with_the_promised_smoothness() {
    let points = wavy_points(11);
    let params = uneven_params(12);
    for tangents in [vec![], some_tangents(11)] {
        for periodic in [false, true] {
            for directions_only in [false, true] {
                let given = &params[..if periodic { 12 } else { 11 }];
                let spline = curve_with_tangents(&points, Some(given), &tangents, periodic, directions_only, LINEAR).unwrap();
                assert_eq!(spline.degree, 3);
                assert_eq!(spline.knots, given);
                let reader = Reader::new(&spline);
                for i in 0..11 {
                    assert_near(reader.at(params[i], 0), points[i], 1e-12);
                    let tangent = tangents.get(i).copied().flatten();
                    if let Some(tangent) = tangent {
                        let derivative = reader.at(params[i], 1);
                        if directions_only {
                            let (a, b) = (norm(tangent), norm(derivative));
                            assert_near(tangent.map(|x| x / a), derivative.map(|x| x / b), 1e-11);
                        } else {
                            assert_near(tangent, derivative, 1e-11);
                        }
                    }
                    let smooth = if tangent.is_some() { 1 } else { 2 };
                    for order in 0..=smooth {
                        if i > 0 && i < given.len() - 1 {
                            assert!(reader.jump(i, order) < 1e-10, "point {i}, derivative {order}");
                        } else if periodic {
                            assert!(reader.closing_jump(order) < 1e-10, "closing, derivative {order}");
                        }
                    }
                }
                if periodic {
                    assert_near(reader.at(params[11], 0), points[0], 1e-12);
                }
            }
        }
    }
}

#[test]
fn a_tangent_at_the_seam_is_kept() {
    let points = wavy_points(5);
    let tangent = [0.3, -1.0, 0.2];
    let spline = curve_with_tangents(&points, None, &[Some(tangent), None, None, None, None], true, false, LINEAR).unwrap();
    let reader = Reader::new(&spline);
    let end = *spline.knots.last().unwrap();
    assert_near(reader.at(0.0, 1), tangent, 1e-12);
    assert_near(reader.at(end, 1), tangent, 1e-12);
    assert_near(reader.at(end, 0), points[0], 1e-12);
}

#[test]
fn default_parameters_are_the_added_distances() {
    let points = [[0.0, 0.0, 0.0], [3.0, 4.0, 0.0], [3.0, 4.0, 2.0]];
    let open = curve_with_tangents(&points, None, &[], false, false, LINEAR).unwrap();
    assert_eq!(open.knots, [0.0, 5.0, 7.0]);
    let closed = curve_with_tangents(&points, None, &[], true, false, LINEAR).unwrap();
    assert!((closed.knots[3] - (7.0 + 29f64.sqrt())).abs() < 1e-14);
}

#[test]
fn cubics_with_end_derivatives_and_parabolas_without_come_back() {
    let cubic = |t: f64| [t * t * t - 2.0 * t, 1.0 - t * t, 0.5 * t * t * t + t];
    let cubic_derivative = |t: f64| [3.0 * t * t - 2.0, -2.0 * t, 1.5 * t * t + 1.0];
    let parabola = |t: f64| [t, t * t - t, 2.0 - 0.5 * t * t];
    for count in [2, 3, 8] {
        let params: Vec<f64> = uneven_params(count).iter().map(|t| 0.3 * t).collect();
        let points: Vec<P3> = params.iter().map(|t| cubic(*t)).collect();
        let mut tangents = vec![None; count];
        tangents[0] = Some(cubic_derivative(params[0]));
        tangents[count - 1] = Some(cubic_derivative(params[count - 1]));
        let spline = curve_with_tangents(&points, Some(&params), &tangents, false, false, LINEAR).unwrap();
        let reader = Reader::new(&spline);
        for t in spread(&spline, 100) {
            assert_near(reader.at(t, 0), cubic(t), 1e-11);
        }
        if count > 2 {
            let points: Vec<P3> = params.iter().map(|t| parabola(*t)).collect();
            let spline = curve_with_tangents(&points, Some(&params), &[], false, false, LINEAR).unwrap();
            let reader = Reader::new(&spline);
            for t in spread(&spline, 100) {
                assert_near(reader.at(t, 0), parabola(t), 1e-11);
            }
        }
    }
}

#[test]
fn backwards_input_gives_the_curve_backwards() {
    let points = wavy_points(9);
    let tangents = some_tangents(9);
    let mut back_points = points.clone();
    back_points.reverse();
    let back_tangents: Vec<Option<P3>> = tangents.iter().rev().map(|t| t.map(|v| v.map(|x| -x))).collect();
    for periodic in [false, true] {
        for directions_only in [false, true] {
            let there = curve_with_tangents(&points, None, &tangents, periodic, directions_only, LINEAR).unwrap();
            let back = curve_with_tangents(&back_points, None, &back_tangents, periodic, directions_only, LINEAR).unwrap();
            let (there_reader, back_reader) = (Reader::new(&there), Reader::new(&back));
            let end = *there.knots.last().unwrap();
            // A closed curve run backwards starts at the last point instead of the first.
            let begin = if periodic { there.knots[8] } else { end };
            for t in spread(&there, 200) {
                let mapped = if begin - t < 0.0 { begin - t + end } else { begin - t };
                assert_near(there_reader.at(t, 0), back_reader.at(mapped, 0), 1e-10);
            }
        }
    }
}

#[test]
fn moves_turns_mirrors_and_scales_with_the_points() {
    let turn = |v: P3| [0.6 * v[0] - 0.8 * v[1], 0.8 * v[0] + 0.6 * v[1], -v[2]];
    let place = |v: P3| {
        let w = turn(v);
        [3.0 * w[0] + 10.0, 3.0 * w[1] - 20.0, 3.0 * w[2] + 5.0]
    };
    let points = wavy_points(8);
    let placed: Vec<P3> = points.iter().map(|p| place(*p)).collect();
    let tangents = some_tangents(8);
    let turned: Vec<Option<P3>> = tangents.iter().map(|t| t.map(turn)).collect();
    let scaled: Vec<Option<P3>> = turned.iter().map(|t| t.map(|v| v.map(|x| 3.0 * x))).collect();
    let params = uneven_params(9);
    for periodic in [false, true] {
        let given = &params[..if periodic { 9 } else { 8 }];
        for directions_only in [false, true] {
            // Without parameters they grow with the points, so derivatives stay the same.
            let small = curve_with_tangents(&points, None, &tangents, periodic, directions_only, LINEAR).unwrap();
            let large = curve_with_tangents(&placed, None, &turned, periodic, directions_only, LINEAR).unwrap();
            for (a, b) in small.poles.iter().zip(&large.poles) {
                assert_near(place(*a), *b, 1e-10);
            }
            let small = curve_with_tangents(&points, Some(given), &tangents, periodic, directions_only, LINEAR).unwrap();
            let large = curve_with_tangents(&placed, Some(given), &scaled, periodic, directions_only, LINEAR).unwrap();
            for (a, b) in small.poles.iter().zip(&large.poles) {
                assert_near(place(*a), *b, 1e-10);
            }
        }
    }
}

#[test]
fn a_closed_curve_may_start_at_any_point() {
    for count in [2, 3, 7] {
        let points = wavy_points(count);
        for tangents in [vec![None; count], some_tangents(count)] {
            for directions_only in [false, true] {
                let base = curve_with_tangents(&points, None, &tangents, true, directions_only, LINEAR).unwrap();
                let base_reader = Reader::new(&base);
                let period = *base.knots.last().unwrap();
                for start in 1..count {
                    let mut moved_points = points.clone();
                    moved_points.rotate_left(start);
                    let mut moved_tangents = tangents.clone();
                    moved_tangents.rotate_left(start);
                    let moved = curve_with_tangents(&moved_points, None, &moved_tangents, true, directions_only, LINEAR).unwrap();
                    let moved_reader = Reader::new(&moved);
                    for t in spread(&moved, 100) {
                        let mut mapped = t + base.knots[start];
                        if mapped > period {
                            mapped -= period;
                        }
                        assert_near(moved_reader.at(t, 0), base_reader.at(mapped, 0), 1e-10);
                    }
                }
            }
        }
    }
}

#[test]
fn even_points_on_a_line_give_the_line() {
    let along = |s: f64| [1.0 + 2.0 * s, 2.0 * s - 3.0, -s];
    let points: Vec<P3> = (0..6).map(|i| along(i as f64)).collect();
    let params: Vec<f64> = (0..6).map(|i| 0.5 * i as f64).collect();
    let directions = vec![Some([20.0, 20.0, -10.0]); 6];
    for tangents in [vec![], directions] {
        let spline = curve_with_tangents(&points, Some(&params), &tangents, false, true, LINEAR).unwrap();
        let reader = Reader::new(&spline);
        for t in spread(&spline, 60) {
            assert_near(reader.at(t, 0), along(2.0 * t), 1e-12);
            assert_near(reader.at(t, 1), [4.0, 4.0, -2.0], 1e-11);
        }
    }
    let two = curve_with_tangents(&points[..2], None, &[None, None], false, false, LINEAR).unwrap();
    assert_eq!((two.degree, &two.multiplicities, &two.poles), (1, &vec![2, 2], &points[..2].to_vec()));
    assert_near(Reader::new(&two).at(1.5, 0), along(0.5), 1e-12);
}

#[test]
fn directions_alone_give_round_curves() {
    // Up at one point and down at the other: a half circle over the unit chord has height one half.
    let points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let tangents = [Some([0.0, 1e-3, 0.0]), Some([0.0, -500.0, 0.0])];
    let arch = curve_with_tangents(&points, None, &tangents, false, true, LINEAR).unwrap();
    assert_near(Reader::new(&arch).at(0.5, 0), [0.5, 0.5, 0.0], 1e-12);

    // Eight points of a circle, with directions of any length.
    let points: Vec<P3> = (0..8).map(|i| circle(PI * i as f64 / 4.0)).collect();
    let tangents: Vec<Option<P3>> = (0..8)
        .map(|i| Some(circle(PI * i as f64 / 4.0 + PI / 2.0).map(|x| x * 10f64.powi(i as i32 - 4))))
        .collect();
    let round = curve_with_tangents(&points, None, &tangents, true, true, LINEAR).unwrap();
    let reader = Reader::new(&round);
    for t in spread(&round, 400) {
        assert!((norm(reader.at(t, 0)) - 1.0).abs() < 1e-5);
        let speed = norm(reader.at(t, 1));
        assert!(speed > 0.9 && speed < 1.1, "speed {speed}");
    }
}

#[test]
fn directions_that_agree_with_the_points_make_no_loop_or_stop() {
    // Very uneven steps along a gently waving line; the curve must keep running to the right.
    let mut x: f64 = 0.0;
    let mut points = Vec::new();
    let mut tangents = Vec::new();
    for i in 0..20 {
        points.push([x, 0.3 * x.sin(), 0.0]);
        tangents.push(if i % 4 == 3 { None } else { Some([1.0, 0.3 * x.cos(), 0.0]) });
        x += if i % 2 == 0 { 0.02 } else { 0.6 };
    }
    let spline = curve_with_tangents(&points, None, &tangents, false, true, LINEAR).unwrap();
    let reader = Reader::new(&spline);
    for t in spread(&spline, 2000) {
        assert!(reader.at(t, 1)[0] > 0.3, "at {t}: {:?}", reader.at(t, 1));
    }
}

#[test]
fn a_closed_curve_through_circle_points_is_nearly_the_circle() {
    let points: Vec<P3> = (0..16).map(|i| circle(PI * i as f64 / 8.0)).collect();
    let spline = curve_with_tangents(&points, None, &[], true, false, LINEAR).unwrap();
    assert_eq!(spline.poles.len(), 16);
    let reader = Reader::new(&spline);
    for t in spread(&spline, 300) {
        assert!((norm(reader.at(t, 0)) - 1.0).abs() < 1e-3);
    }
}

#[test]
fn unusable_input_for_a_curve_is_refused() {
    let good = wavy_points(4);
    let run = |points: &[P3], params: Option<&[f64]>, tangents: &[Option<P3>], periodic: bool, tolerance: f64| {
        curve_with_tangents(points, params, tangents, periodic, true, tolerance)
    };
    let steps = [0.0, 1.0, 2.0, 3.0, 4.0];
    assert!(run(&good, Some(&steps[..4]), &[], false, LINEAR).is_ok());
    assert!(run(&good, Some(&steps), &[], true, LINEAR).is_ok());

    assert!(run(&[], None, &[], false, LINEAR).is_err());
    assert!(run(&good[..1], None, &[], true, LINEAR).is_err());
    assert!(run(&good, Some(&steps), &[], false, LINEAR).is_err());
    assert!(run(&good, Some(&steps[..4]), &[], true, LINEAR).is_err());
    assert!(run(&good, None, &[None; 3], false, LINEAR).is_err());
    assert!(run(&good, None, &[None, Some([0.0; 3]), None, None], false, LINEAR).is_err());
    assert!(run(&good, None, &[None, Some([f64::NAN, 1.0, 0.0]), None, None], false, LINEAR).is_err());
    assert!(run(&good, None, &[], false, f64::NAN).is_err());
    assert!(run(&good, Some(&[0.0, 1.0, 1.0, 2.0]), &[], false, LINEAR).is_err());
    assert!(run(&good, Some(&[0.0, 1.0, f64::INFINITY, 2.0]), &[], false, LINEAR).is_err());
    assert!(run(&good, None, &[], false, 100.0).is_err());

    let mut bad = good.clone();
    bad[2][1] = f64::NAN;
    assert!(run(&bad, None, &[], false, LINEAR).is_err());
    let mut repeated = good.clone();
    repeated[2] = repeated[1];
    assert!(run(&repeated, None, &[], false, 0.0).is_err());
    let mut closing = good.clone();
    closing[3] = closing[0];
    assert!(run(&closing, None, &[], false, LINEAR).is_ok());
    assert!(run(&closing, None, &[], true, LINEAR).is_err());

    // Whatever comes out for extreme numbers, it is not a panic and not a curve with broken poles.
    let extreme = [[-1e308, 0.0, 0.0], [1e308, 1e308, 0.0], [0.0, 1e-308, 1e308]];
    for periodic in [false, true] {
        if let Ok(spline) = run(&extreme, None, &[], periodic, LINEAR) {
            assert!(spline.poles.iter().flatten().all(|x| x.is_finite()));
        }
    }
}

// ---------- curve_through ----------

#[test]
fn default_ends_use_not_a_knot_c2_cubic_interpolation() {
    for count in [4, 5, 6, 7, 30] {
        let points = wavy_points(count);
        let params = uneven_params(count);
        let spline = curve_through(&points, &params).unwrap();
        assert_eq!((spline.degree, spline.periodic), (3, false));
        assert_eq!(spline.poles.len(), count);
        let mut expected_knots = vec![params[0]];
        expected_knots.extend_from_slice(&params[2..count - 2]);
        expected_knots.push(params[count - 1]);
        assert_eq!(spline.knots, expected_knots);
        assert_eq!(spline.multiplicities[0], 4);
        assert_eq!(*spline.multiplicities.last().unwrap(), 4);
        assert!(spline.multiplicities[1..spline.knots.len() - 1].iter().all(|m| *m == 1));
        let reader = Reader::new(&spline);
        for i in 0..count {
            assert_near(reader.at(params[i], 0), points[i], 1e-12);
        }
        for interval in 1..spline.knots.len() - 1 {
            for order in 0..=2 {
                assert!(reader.jump(interval, order) < 1e-10, "knot {interval}, derivative {order}");
            }
        }
    }
}

#[test]
fn default_ends_reproduce_cubics_parabolas_and_lines() {
    for count in [2, 3, 4, 5, 25] {
        let raw = uneven_params(count);
        let range = raw[count - 1] - raw[0];
        let params: Vec<f64> = raw.iter().map(|t| 2.0 * (t - raw[0]) / range - 1.0).collect();
        let degree = 3usize.min(count - 1);
        let points: Vec<P3> = params.iter().map(|t| polynomial(degree, *t)).collect();
        let spline = curve_through(&points, &params).unwrap();
        assert_eq!(spline.degree, degree);
        if count < 4 {
            assert_eq!(spline.knots, [params[0], params[count - 1]]);
            assert_eq!(spline.multiplicities, vec![degree + 1; 2]);
        }
        let reader = Reader::new(&spline);
        for t in spread(&spline, 100) {
            assert_near(reader.at(t, 0), polynomial(degree, t), 1e-11);
        }
    }
}

#[test]
fn default_ends_allow_equal_points_and_level_ends() {
    let params = uneven_params(6);
    let still = curve_through(&[[1.0, 2.0, 3.0]; 6], &params).unwrap();
    assert!(still.poles.iter().all(|pole| distance(*pole, [1.0, 2.0, 3.0]) < 1e-12));

    // The slope of this cubic is zero at both ends.
    let level = |t: f64| [t * t * (3.0 - 2.0 * t), 0.0, 0.0];
    let params = [0.0, 0.25, 0.5, 0.75, 1.0];
    let spline = curve_through(&params.map(level), &params).unwrap();
    let reader = Reader::new(&spline);
    for t in spread(&spline, 50) {
        assert_near(reader.at(t, 0), level(t), 1e-13);
    }
    let points = [[0.0; 3], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 1.0, 0.0], [3.0, 0.0, 0.0]];
    let spline = curve_through(&points, &params).unwrap();
    let reader = Reader::new(&spline);
    for (t, point) in params.iter().zip(points) {
        assert_near(reader.at(*t, 0), point, 1e-13);
    }
}

#[test]
fn unusable_input_for_default_ends_is_refused() {
    let points = wavy_points(5);
    let params = [0.0, 1.0, 2.0, 3.0, 4.0];
    assert!(curve_through(&points, &params).is_ok());
    assert!(curve_through(&[], &[]).is_err());
    assert!(curve_through(&points[..1], &params[..1]).is_err());
    for count in 2..=5 {
        assert!(curve_through(&points[..count], &params[..count - 1]).is_err());
        assert!(curve_through(&points[..count - 1], &params[..count]).is_err());
        let mut repeated = params;
        repeated[1] = repeated[0];
        assert!(curve_through(&points[..count], &repeated[..count]).is_err());
        let mut endless = params;
        endless[count - 1] = f64::INFINITY;
        assert!(curve_through(&points[..count], &endless[..count]).is_err());
        let mut bad = points.clone();
        bad[count - 1][1] = f64::NAN;
        assert!(curve_through(&bad[..count], &params[..count]).is_err());
    }
}

// ---------- B ----------

fn polynomial(degree: usize, t: f64) -> P3 {
    let mut value = [0.0; 3];
    for power in 0..=degree {
        for k in 0..3 {
            value[k] += noise(10 * k + power) * t.powi(power as i32);
        }
    }
    value
}

#[test]
fn polynomials_come_back() {
    for degree in 1..=7 {
        for count in [2, degree + 1, degree + 2, 40] {
            // Steps between 1 and 100, brought to the range -1..1.
            let mut t = 0.0;
            let raw: Vec<f64> = (0..count)
                .map(|i| {
                    t += 10f64.powf(1.0 + noise(i + 3));
                    t
                })
                .collect();
            let (start, end) = (raw[0], raw[count - 1]);
            let params: Vec<f64> = raw.iter().map(|t| 2.0 * (t - start) / (end - start) - 1.0).collect();
            let used = degree.min(count - 1);
            let points: Vec<P3> = params.iter().map(|t| polynomial(used, *t)).collect();
            let splines = curves_through(&[&points], &params, degree).unwrap();
            assert_eq!(splines[0].degree, used);
            let reader = Reader::new(&splines[0]);
            let allowed = if degree <= 3 { 1e-10 } else { 1e-7 };
            for t in spread(&splines[0], 200) {
                assert_near(reader.at(t, 0), polynomial(used, t), allowed);
            }
        }
    }
}

#[test]
fn derivatives_below_the_degree_are_continuous() {
    let points = wavy_points(14);
    let params = uneven_params(14);
    for degree in 1..=7 {
        let spline = &curves_through(&[&points], &params, degree).unwrap()[0];
        assert!(!spline.periodic);
        let reader = Reader::new(spline);
        for (t, point) in params.iter().zip(&points) {
            assert_near(reader.at(*t, 0), *point, 1e-10);
        }
        let last = spline.knots.len() - 1;
        for interval in 1..last {
            assert_eq!(spline.multiplicities[interval], 1);
            for order in 0..degree {
                let size = 1.0 + norm(reader.piece(interval, spline.knots[interval], order));
                assert!(reader.jump(interval, order) < 1e-7 * size, "degree {degree}, derivative {order}");
            }
        }
    }
}

#[test]
fn the_error_falls_with_the_power_degree_plus_one() {
    let error = |degree: usize, steps: usize| {
        let params: Vec<f64> = (0..=steps).map(|i| 3.0 * i as f64 / steps as f64).collect();
        let points: Vec<P3> = params.iter().map(|t| circle(*t)).collect();
        let spline = &curves_through(&[&points], &params, degree).unwrap()[0];
        let reader = Reader::new(spline);
        spread(spline, 1000).iter().map(|t| distance(reader.at(*t, 0), circle(*t))).fold(0.0, f64::max)
    };
    for degree in 1..=7 {
        let order = (error(degree, 16) / error(degree, 32)).log2();
        assert!(order > degree as f64 + 0.6, "degree {degree}: order {order}");
    }
}

#[test]
fn inner_knots_are_means_of_consecutive_parameters() {
    // Worked by hand: the inner parameters are 1, 3, 8, 12, 24.
    let params = [0.0, 1.0, 3.0, 8.0, 12.0, 24.0, 30.0];
    let points = wavy_points(7);
    let expected: [&[f64]; 7] = [
        &[0.0, 1.0, 3.0, 8.0, 12.0, 24.0, 30.0],
        &[0.0, 2.0, 5.5, 10.0, 18.0, 30.0],
        &[0.0, 4.0, 23.0 / 3.0, 44.0 / 3.0, 30.0],
        &[0.0, 6.0, 11.75, 30.0],
        &[0.0, 9.6, 30.0],
        &[0.0, 30.0],
        &[0.0, 30.0],
    ];
    for degree in 1..=7 {
        let knots = curves_through(&[&points], &params, degree).unwrap().remove(0).knots;
        let wanted = expected[degree - 1];
        assert_eq!(knots.len(), wanted.len(), "degree {degree}");
        for (knot, value) in knots.iter().zip(wanted) {
            assert!((knot - value).abs() < 1e-13, "degree {degree}: {knot} instead of {value}");
        }
    }
}

#[test]
fn knots_of_n_steps_are_among_those_of_2n_steps() {
    // Exactly among them, although means are rounded.
    for (start, range) in [(0.0, 7.0), (-0.3, 1.1), (100.1, 0.7)] {
        for steps in [3, 4, 5, 10, 33, 200] {
            let knots = |parts: usize| {
                let params: Vec<f64> = (0..=parts).map(|i| start + range * (i as f64 / parts as f64)).collect();
                let points = vec![[0.0; 3]; parts + 1];
                curves_through(&[&points], &params, 3).unwrap().remove(0).knots
            };
            let fine = knots(2 * steps);
            assert!(knots(steps).iter().all(|knot| fine.contains(knot)), "{steps} steps from {start}");
        }
    }
}

#[test]
fn parameters_a_rounding_apart_do_not_panic() {
    let mut params = vec![1.0f64];
    for i in 0..11 {
        params.push(f64::from_bits(params[i].to_bits() + 1 + (i as u64 % 3)));
    }
    let points = wavy_points(12);
    for degree in 1..=7 {
        if let Ok(splines) = curves_through(&[&points], &params, degree) {
            assert!(splines[0].poles.iter().flatten().all(|x| x.is_finite()));
        }
    }
}

#[test]
fn rows_together_and_apart_agree() {
    let params = uneven_params(12);
    let a = wavy_points(12);
    let b: Vec<P3> = params.iter().map(|t| circle(*t)).collect();
    // Equal points are fine.
    let c = vec![[1.0, 2.0, 3.0]; 12];
    for degree in 1..=7 {
        let together = curves_through(&[&a, &b, &c], &params, degree).unwrap();
        assert_eq!(together.len(), 3);
        for (row, spline) in [&a, &b, &c].into_iter().zip(&together) {
            assert_eq!(&curves_through(&[row], &params, degree).unwrap()[0], spline);
            assert_eq!(spline.knots, together[0].knots);
        }
        for pole in &together[2].poles {
            assert_near(*pole, [1.0, 2.0, 3.0], 1e-10);
        }
    }
    assert_eq!(curves_through(&[], &params, 3).unwrap(), vec![]);
}

#[test]
fn thousands_of_points_with_very_uneven_steps_stay_stable() {
    let count = 5000;
    for uneven in [false, true] {
        let mut t = 0.0;
        let params: Vec<f64> = (0..count)
            .map(|i| {
                t += if uneven && i % 2 == 0 { 1.0 } else { 100.0 };
                t
            })
            .collect();
        // At most 0.32 radians a step.
        let points: Vec<P3> = params.iter().map(|t| circle(t / 318.0)).collect();
        for degree in 1..=7 {
            let spline = &curves_through(&[&points], &params, degree).unwrap()[0];
            assert!(spline.poles.iter().all(|pole| norm(*pole) < 2.0), "degree {degree}");
            let reader = Reader::new(spline);
            for (i, t) in params.iter().enumerate() {
                assert_near(reader.at(*t, 0), points[i], 1e-9);
                if i + 1 < count {
                    let middle = 0.5 * (t + params[i + 1]);
                    assert_near(reader.at(middle, 0), circle(middle / 318.0), 0.02);
                }
            }
        }
    }
}

#[test]
fn unusable_input_for_curves_is_refused() {
    let points = wavy_points(4);
    let params = [0.0, 1.0, 2.0, 3.0];
    assert!(curves_through(&[&points], &params, 3).is_ok());
    assert!(curves_through(&[&points], &params, 0).is_err());
    assert!(curves_through(&[&points], &params, 8).is_err());
    assert!(curves_through(&[&points[..3]], &params, 3).is_err());
    assert!(curves_through(&[&points, &points[..3]], &params, 3).is_err());
    assert!(curves_through(&[&points[..1]], &params[..1], 3).is_err());
    assert!(curves_through(&[], &[], 3).is_err());
    assert!(curves_through(&[&points], &[0.0, 2.0, 1.0, 3.0], 3).is_err());
    assert!(curves_through(&[&points], &[0.0, 1.0, 1.0, 3.0], 3).is_err());
    assert!(curves_through(&[&points], &[0.0, 1.0, f64::NAN, 3.0], 3).is_err());
    let mut bad = points.clone();
    bad[0][2] = f64::INFINITY;
    assert!(curves_through(&[&bad], &params, 3).is_err());
}
