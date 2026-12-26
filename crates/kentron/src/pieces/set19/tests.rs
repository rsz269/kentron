use super::*;
use std::f64::consts::PI;

// --- N1 --------------------------------------------------------------------------------

fn settings() -> Settings {
    Settings { tolerance: 1e-10, acceptable: 1e-10, acceptable_change: 0.0, max_iterations: 100 }
}

fn one(objective: f64, gradient: f64, hessian: f64) -> Evaluation {
    Evaluation { objective, gradient: vec![gradient], hessian: vec![hessian] }
}

#[track_caller]
fn near(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance, "{a} is not within {tolerance} of {b}");
}

#[test]
fn newton_quadratic_takes_one_step() {
    let mut f = |v: &[f64]| {
        let (x, y) = (v[0], v[1]);
        Evaluation {
            objective: x * x + x * y + 2.0 * y * y - x,
            gradient: vec![2.0 * x + y - 1.0, x + 4.0 * y],
            hessian: vec![2.0, 1.0, 1.0, 4.0],
        }
    };
    let out = minimize(&[3.0, -5.0], &mut f, settings());
    assert_eq!((out.stop, out.iterations, out.evaluations), (Stop::Optimal, 1, 2));
    assert_eq!(out.regularizations, vec![0.0]);
    near(out.variables[0], 4.0 / 7.0, 1e-13);
    near(out.variables[1], -1.0 / 7.0, 1e-13);
}

#[test]
fn newton_three_variables() {
    // H (x − (1, 2, 3)) = 0 with a full positive definite H.
    let h = [4.0, 1.0, -1.0, 1.0, 3.0, 0.5, -1.0, 0.5, 5.0];
    let mut f = |v: &[f64]| {
        let e = [v[0] - 1.0, v[1] - 2.0, v[2] - 3.0];
        let g: Vec<f64> = (0..3).map(|r| (0..3).map(|c| h[3 * r + c] * e[c]).sum()).collect();
        let objective = 0.5 * (0..3).map(|r| g[r] * e[r]).sum::<f64>();
        Evaluation { objective, gradient: g, hessian: h.to_vec() }
    };
    let out = minimize(&[0.0; 3], &mut f, settings());
    assert_eq!((out.stop, out.iterations), (Stop::Optimal, 1));
    for (got, want) in out.variables.iter().zip([1.0, 2.0, 3.0]) {
        near(*got, want, 1e-12);
    }
}

#[test]
fn newton_rosenbrock() {
    let mut calls = 0;
    let mut f = |v: &[f64]| {
        calls += 1;
        let (x, y) = (v[0], v[1]);
        let r = y - x * x;
        Evaluation {
            objective: 100.0 * r * r + (1.0 - x) * (1.0 - x),
            gradient: vec![-400.0 * x * r - 2.0 * (1.0 - x), 200.0 * r],
            hessian: vec![1200.0 * x * x - 400.0 * y + 2.0, -400.0 * x, -400.0 * x, 200.0],
        }
    };
    let out = minimize(&[-1.2, 1.0], &mut f, settings());
    assert_eq!(out.stop, Stop::Optimal);
    assert!(out.iterations < 50, "{} iterations", out.iterations);
    assert_eq!(out.regularizations.len(), out.iterations);
    assert_eq!(out.evaluations, calls);
    near(out.variables[0], 1.0, 1e-8);
    near(out.variables[1], 1.0, 1e-8);
}

#[test]
fn newton_shifts_an_indefinite_hessian() {
    let mut f = |v: &[f64]| {
        let (x, y) = (v[0], v[1]);
        Evaluation {
            objective: x.powi(4) / 4.0 - x * x / 2.0 + y * y / 2.0,
            gradient: vec![x * x * x - x, y],
            hessian: vec![3.0 * x * x - 1.0, 0.0, 0.0, 1.0],
        }
    };
    let out = minimize(&[0.1, 1.0], &mut f, settings());
    assert_eq!(out.stop, Stop::Optimal);
    // 1e-4 and 1e-2 do not lift −0.97 above 0; 1 does. After it the Hessian is definite.
    near(out.regularizations[0], 1.0, 1e-12);
    assert!(out.regularizations[1..].iter().all(|d| *d == 0.0));
    near(out.variables[0], 1.0, 1e-9);
    near(out.variables[1], 0.0, 1e-9);
}

#[test]
fn newton_later_shifts_follow_the_last_one() {
    // −x²/4: curvature −1/2 everywhere, so each iteration needs a shift above 1/2.
    let mut f = |v: &[f64]| one(-v[0] * v[0] / 4.0, -v[0] / 2.0, -0.5);
    let out = minimize(&[1.0], &mut f, Settings { max_iterations: 4, ..settings() });
    assert_eq!((out.stop, out.iterations), (Stop::Iterations, 4));
    let expected = [1.0, 8.0 / 3.0, 8.0 / 9.0, 64.0 / 27.0];
    assert_eq!(out.regularizations.len(), 4);
    for (got, want) in out.regularizations.iter().zip(expected) {
        near(*got, want, 1e-12);
    }
}

#[test]
fn newton_singular_hessian() {
    // (x + y − 1)² is free along x − y.
    let mut f = |v: &[f64]| {
        let r = v[0] + v[1] - 1.0;
        Evaluation { objective: r * r, gradient: vec![2.0 * r; 2], hessian: vec![2.0; 4] }
    };
    let out = minimize(&[3.0, 0.0], &mut f, settings());
    assert_eq!(out.stop, Stop::Optimal);
    near(out.regularizations[0], 1e-4, 1e-18);
    near(out.variables[0] + out.variables[1], 1.0, 1e-9);
    // The free direction is not wandered along.
    near(out.variables[0] - out.variables[1], 3.0, 1e-6);
}

#[test]
fn newton_stops_acceptable() {
    // On x⁴ each step takes x to 2x/3; 4x³ first is below 1e-3 after seven.
    let mut f = |v: &[f64]| one(v[0].powi(4), 4.0 * v[0].powi(3), 12.0 * v[0] * v[0]);
    let loose = Settings { tolerance: 1e-30, acceptable: 1e-3, acceptable_change: 1e-3, max_iterations: 100 };
    let out = minimize(&[1.0], &mut f, loose);
    assert_eq!((out.stop, out.iterations), (Stop::Acceptable, 7));
    // Not before an iteration was taken.
    let out = minimize(&[0.01], &mut f, Settings { max_iterations: 0, ..loose });
    assert_eq!((out.stop, out.iterations, out.evaluations), (Stop::Iterations, 0, 1));
    let out = minimize(&[0.01], &mut f, loose);
    assert_eq!((out.stop, out.iterations), (Stop::Acceptable, 1));
    // Both tests met: Optimal.
    let out = minimize(&[1.0], &mut f, Settings { tolerance: 1e-3, ..loose });
    assert_eq!((out.stop, out.iterations), (Stop::Optimal, 7));
}

#[test]
fn newton_stalls_where_nothing_falls() {
    // The gradient points the wrong way.
    let mut f = |v: &[f64]| one(v[0], -1.0, 1.0);
    let out = minimize(&[2.0], &mut f, settings());
    assert_eq!((out.stop, out.iterations, out.evaluations), (Stop::Stalled, 0, 52));
    assert_eq!((out.variables, out.objective), (vec![2.0], 2.0));
    assert_eq!(out.regularizations, vec![0.0]);
    // Derivatives that are no numbers.
    let mut f = |v: &[f64]| one(v[0], f64::NAN, 1.0);
    assert_eq!(minimize(&[2.0], &mut f, settings()).stop, Stop::Stalled);
}

#[test]
fn newton_steps_back_from_non_finite_values() {
    // x − ln x from 3: the full step lands at −3 (NaN), half of it at about 0.
    let mut f = |v: &[f64]| one(v[0] - v[0].ln(), 1.0 - 1.0 / v[0], 1.0 / (v[0] * v[0]));
    // The last step, from 1 − 2.3e-10, lowers the objective by 3e-20 only, which f64 cannot
    // show beside 1; it is taken all the same.
    let out = minimize(&[3.0], &mut f, settings());
    assert_eq!(out.stop, Stop::Optimal);
    near(out.variables[0], 1.0, 1e-10);
}

#[test]
fn newton_takes_a_step_whose_fall_is_lost_to_rounding() {
    // 1 + x²/2 is 1 in f64 both at 1e-9 and at 0.
    let mut f = |v: &[f64]| one(1.0 + 0.5 * v[0] * v[0], v[0], 1.0);
    let out = minimize(&[1e-9], &mut f, settings());
    assert_eq!((out.stop, out.iterations, out.evaluations), (Stop::Optimal, 1, 2));
    assert_eq!((out.variables, out.objective), (vec![0.0], 1.0));
}

#[test]
fn newton_reports_the_shift_of_a_stalled_iteration() {
    // The gradient points the wrong way, and the curvature −1/2 asks for the shift 1.
    let mut f = |v: &[f64]| one(v[0], -1.0, -0.5);
    let out = minimize(&[2.0], &mut f, settings());
    assert_eq!((out.stop, out.iterations), (Stop::Stalled, 0));
    assert_eq!(out.regularizations.len(), 1);
    near(out.regularizations[0], 1.0, 1e-12);
}

#[test]
fn newton_without_variables() {
    let mut f = |_: &[f64]| Evaluation { objective: 7.0, gradient: vec![], hessian: vec![] };
    let out = minimize(&[], &mut f, Settings { max_iterations: 0, ..settings() });
    assert_eq!((out.stop, out.iterations, out.objective), (Stop::Optimal, 0, 7.0));
}

// --- J1 --------------------------------------------------------------------------------

fn spline(degree: usize, knots: &[f64], multiplicities: &[usize], poles: &[P3], weights: Option<&[f64]>) -> Spline {
    Spline {
        degree,
        knots: knots.to_vec(),
        multiplicities: multiplicities.to_vec(),
        poles: poles.to_vec(),
        weights: weights.map(|w| w.to_vec()),
    }
}

/// A basis function by its recursive definition, the last knot counting to the last span.
fn basis(flat: &[f64], i: usize, degree: usize, u: f64) -> f64 {
    if degree == 0 {
        let last = flat[flat.len() - 1];
        let within = flat[i] <= u && u < flat[i + 1];
        let closing = u == last && flat[i + 1] == last && flat[i] < last;
        return if within || closing { 1.0 } else { 0.0 };
    }
    let mut sum = 0.0;
    let rise = flat[i + degree] - flat[i];
    if rise > 0.0 {
        sum += (u - flat[i]) / rise * basis(flat, i, degree - 1, u);
    }
    let fall = flat[i + degree + 1] - flat[i + 1];
    if fall > 0.0 {
        sum += (flat[i + degree + 1] - u) / fall * basis(flat, i + 1, degree - 1, u);
    }
    sum
}

fn point(s: &Spline, u: f64) -> P3 {
    let mut flat = Vec::new();
    for (knot, m) in s.knots.iter().zip(&s.multiplicities) {
        flat.extend(vec![*knot; *m]);
    }
    let u = u.clamp(flat[0], flat[flat.len() - 1]);
    let mut sum = [0.0; 4];
    for (i, pole) in s.poles.iter().enumerate() {
        let b = basis(&flat, i, s.degree, u) * s.weights.as_ref().map_or(1.0, |w| w[i]);
        for c in 0..3 {
            sum[c] += b * pole[c];
        }
        sum[3] += b;
    }
    [sum[0] / sum[3], sum[1] / sum[3], sum[2] / sum[3]]
}

fn quadratic() -> Spline {
    let poles = [[0.0, 0.0, 0.0], [1.0, 2.0, 0.5], [3.0, 2.0, -1.0], [5.0, 1.0, 0.0]];
    spline(2, &[0.0, 1.0, 2.5], &[3, 1, 3], &poles, None)
}

fn cubic() -> Spline {
    let poles =
        [[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 2.0, 1.0], [1.0, 3.0, 0.0], [2.0, 5.0, 1.0], [3.0, 4.0, 2.0]];
    spline(3, &[5.0, 6.0, 8.0], &[4, 2, 4], &poles, None)
}

fn polyline() -> Spline {
    let poles = [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 3.0], [4.0, 4.0, 4.0]];
    spline(1, &[-1.0, 0.0, 0.25, 3.0], &[2, 1, 1, 2], &poles, None)
}

fn rational_quadratic() -> Spline {
    Spline { weights: Some(vec![2.0, 0.7, 1.5, 3.0]), ..quadratic() }
}

fn rational_cubic() -> Spline {
    Spline { weights: Some(vec![0.5, 1.0, 2.0, 0.3, 1.0, 4.0]), ..cubic() }
}

/// `s` moved so that its first (or last) pole is `to`.
fn moved(s: &Spline, first: bool, to: P3) -> Spline {
    let from = if first { s.poles[0] } else { s.poles[s.poles.len() - 1] };
    let mut out = s.clone();
    for pole in &mut out.poles {
        for c in 0..3 {
            pole[c] += to[c] - from[c];
        }
    }
    let at = if first { 0 } else { out.poles.len() - 1 };
    out.poles[at] = to;
    out
}

fn ends(knots: &[f64]) -> (f64, f64) {
    (knots[0], knots[knots.len() - 1])
}

#[track_caller]
fn same_point(a: P3, b: P3, tolerance: f64) {
    assert!(distance(a, b) <= tolerance, "{a:?} against {b:?}");
}

/// Checks a joined curve's form, and its points against the pieces'.
#[track_caller]
fn check_joined(joined: &Spline, chain: &Spline, curve: &Spline, after: bool, reversed: bool) {
    assert!(well_formed(joined), "{joined:?}");
    let degree = chain.degree.max(curve.degree);
    assert_eq!(joined.degree, degree);
    assert_eq!(joined.weights.is_some(), chain.weights.is_some() || curve.weights.is_some());

    let (first, last) = ends(&chain.knots);
    let joint = if after { last } else { first };
    let site = joined.knots.iter().position(|k| *k == joint).expect("the joint is a knot");
    assert_eq!(joined.multiplicities[site], degree);
    let pole = joined.multiplicities[..site].iter().sum::<usize>() - 1;
    let chain_pole = if after { chain.poles[chain.poles.len() - 1] } else { chain.poles[0] };
    assert_eq!(joined.poles[pole], chain_pole);
    assert!(chain.knots.iter().all(|k| joined.knots.contains(k)));

    let (begin, end) = ends(&curve.knots);
    let met = if after != reversed { begin } else { end };
    for i in 0..=97 {
        let part = i as f64 / 97.0;
        let u = first + part * (last - first);
        same_point(point(joined, u), point(chain, u), 1e-11);
        let v = begin + part * (end - begin);
        let away = (v - met).abs();
        let u = if after { last + away } else { first - away };
        same_point(point(joined, u), point(curve, v), 1e-11);
    }
}

#[test]
fn join_every_way_and_kind() {
    let kinds = [quadratic(), cubic(), polyline(), rational_quadratic(), rational_cubic()];
    for chain in &kinds {
        for shape in &kinds {
            // Smaller, so that a curve of the chain's own shape touches it at one end only.
            let mut shape = shape.clone();
            shape.poles.iter_mut().flatten().for_each(|c| *c *= 0.75);
            for after in [true, false] {
                for reversed in [true, false] {
                    let to = if after { chain.poles[chain.poles.len() - 1] } else { chain.poles[0] };
                    let curve = moved(&shape, after != reversed, to);
                    let joined = join(chain, &curve, 1e-6).expect("they touch");
                    check_joined(&joined, chain, &curve, after, reversed);
                }
            }
        }
    }
}

#[test]
fn join_same_degree_is_exact() {
    let a = spline(1, &[0.0, 1.0], &[2, 2], &[[0.0; 3], [1.0, 0.0, 0.0]], None);
    let b = spline(1, &[4.0, 6.0], &[2, 2], &[[1.0, 0.0, 0.0], [1.0, 2.0, 0.0]], None);
    let poles = [[0.0; 3], [1.0, 0.0, 0.0], [1.0, 2.0, 0.0]];
    assert_eq!(join(&a, &b, 1e-9), Some(spline(1, &[0.0, 1.0, 3.0], &[2, 1, 2], &poles, None)));
    // The other way round b leads, and a goes before it.
    assert_eq!(join(&b, &a, 1e-9), Some(spline(1, &[3.0, 4.0, 6.0], &[2, 1, 2], &poles, None)));
}

#[test]
fn join_raises_a_line_evenly() {
    let line = spline(1, &[0.0, 1.0], &[2, 2], &[[0.0; 3], [3.0, 0.0, 0.0]], None);
    let up = raised(&line, 3);
    assert_eq!(up.multiplicities, vec![4, 4]);
    for (i, pole) in up.poles.iter().enumerate() {
        same_point(*pole, [i as f64, 0.0, 0.0], 1e-14);
    }
}

#[test]
fn join_raises_over_uneven_knots() {
    let poles: Vec<P3> = (0..10).map(|i| [i as f64, ((i * i) % 7) as f64, (i % 3) as f64]).collect();
    let weights: Vec<f64> = (0..10).map(|i| 1.0 + (i % 4) as f64).collect();
    let knots = [0.0, 1e-6, 1.0, 1.0 + 1e-5, 2.0, 50.0];
    for weights in [None, Some(&weights[..])] {
        let s = spline(3, &knots, &[4, 1, 2, 1, 2, 4], &poles, weights);
        let up = raised(&s, 6);
        assert!(well_formed(&up));
        assert_eq!(up.multiplicities, vec![7, 4, 5, 4, 5, 7]);
        for pair in knots.windows(2) {
            for i in 0..=20 {
                let u = pair[0] + (pair[1] - pair[0]) * i as f64 / 20.0;
                same_point(point(&up, u), point(&s, u), 1e-10);
            }
        }
    }
}

#[test]
fn join_scales_the_added_weights() {
    let chain = rational_quadratic();
    let curve = moved(&rational_cubic(), true, chain.poles[3]);
    let joined = join(&Spline { degree: 2, ..chain.clone() }, &curve, 1e-6).unwrap();
    let weights = joined.weights.unwrap();
    // The chain's end weight 3 against the curve's 0.5: its last, 4, becomes 24.
    near(weights[weights.len() - 1], 24.0, 1e-12);
    assert_eq!(weights[0], 2.0);
    // Onto a polynomial chain the meeting weight is 1.
    let chain = quadratic();
    let joined = join(&chain, &curve, 1e-6).unwrap();
    let weights = joined.weights.unwrap();
    near(weights[weights.len() - 1], 8.0, 1e-12);
    assert_eq!(weights[0], 1.0);
}

#[test]
fn join_within_tolerance_only() {
    let chain = quadratic();
    let curve = moved(&cubic(), true, [5.0, 1.0, 1e-3]);
    assert_eq!(join(&chain, &curve, 0.9e-3), None);
    let joined = join(&chain, &curve, 1.1e-3).unwrap();
    assert!(joined.poles.contains(&[5.0, 1.0, 0.0]));
    assert!(!joined.poles.contains(&[5.0, 1.0, 1e-3]));
    assert_eq!(join(&chain, &moved(&cubic(), true, [50.0, 0.0, 0.0]), 1e-3), None);
}

#[test]
fn join_takes_the_nearer_end() {
    let segment = |a: P3, b: P3| spline(1, &[0.0, 1.0], &[2, 2], &[a, b], None);
    let chain = segment([0.0; 3], [10.0, 0.0, 0.0]);
    // 0.2 from the chain's end, 0.1 from its start.
    let curve = segment([10.0, 0.2, 0.0], [0.0, 0.1, 0.0]);
    let joined = join(&chain, &curve, 0.5).unwrap();
    assert_eq!(joined.knots, vec![-1.0, 0.0, 1.0]);
    assert_eq!(joined.poles, vec![[10.0, 0.2, 0.0], [0.0; 3], [10.0, 0.0, 0.0]]);
    // Equally near: after the end.
    let curve = segment([10.0, 0.25, 0.0], [0.0, 0.25, 0.0]);
    let joined = join(&chain, &curve, 0.5).unwrap();
    assert_eq!(joined.knots, vec![0.0, 1.0, 2.0]);
    assert_eq!(joined.poles, vec![[0.0; 3], [10.0, 0.0, 0.0], [0.0, 0.25, 0.0]]);
}

#[test]
fn join_gives_none_rather_than_broken_curves() {
    let far = spline(1, &[0.0, 1e17], &[2, 2], &[[0.0; 3], [1.0, 0.0, 0.0]], None);
    let short = spline(1, &[0.0, 1.0], &[2, 2], &[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]], None);
    assert_eq!(join(&far, &short, 1e-6), None);
    let malformed = Spline { poles: vec![], ..short.clone() };
    assert_eq!(join(&short, &malformed, 1e-6), None);
}

// --- S1–S3 -----------------------------------------------------------------------------

#[test]
fn arc_steps_at_its_limits() {
    let turn = 2.0 * PI;
    let eighth = 1.0 - (PI / 8.0).cos();
    assert_eq!(arc_steps(1.0, turn, eighth), 8);
    assert_eq!(arc_steps(1.0, turn, eighth * 1.001), 8);
    assert_eq!(arc_steps(1.0, turn, eighth * 0.999), 9);
    for deflection in [1.0, 1.5, 1e9] {
        assert_eq!(arc_steps(1.0, turn, deflection), 2);
        assert_eq!(arc_steps(1.0, PI, deflection), 1);
        assert_eq!(arc_steps(1.0, turn + 0.01, deflection), 3);
        assert_eq!(arc_steps(1.0, 1e-3, deflection), 1);
    }
    assert_eq!(arc_steps(1.0, 1e-9, 1e-3), 1);
}

#[test]
fn arc_steps_is_the_fewest() {
    for radius in [0.01, 1.0, 250.0] {
        for angle in [0.1, 1.0, PI, 5.0, 2.0 * PI, 15.0] {
            for relative in [1e-6, 1e-3, 0.02, 0.3, 0.999, 1.0, 3.0] {
                let deflection = relative * radius;
                let fits = |n: usize, slack: f64| {
                    let step = angle / n as f64;
                    let depth = 2.0 * radius * (step / 4.0).sin().powi(2);
                    step <= PI * (1.0 + slack) && depth <= deflection * (1.0 + slack)
                };
                let n = arc_steps(radius, angle, deflection);
                assert!(fits(n, 1e-9), "{n} too few: {radius} {angle} {relative}");
                assert!(n == 1 || !fits(n - 1, -1e-9), "{n} too many: {radius} {angle} {relative}");
            }
        }
    }
}

#[test]
fn corner_knots_strictly_inside() {
    let knots = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
    let multiplicities = [4, 3, 2, 3, 4, 4];
    let run = |first, last| corner_knots(&knots, &multiplicities, 3, first, last);
    assert_eq!(run(0.0, 5.0), vec![1.0, 3.0, 4.0]);
    assert_eq!(run(1.0, 4.0), vec![3.0]);
    assert_eq!(run(0.999, 4.001), vec![1.0, 3.0, 4.0]);
    assert!(run(3.0, 3.0).is_empty());
    // The curve's own ends are no inner knots.
    assert_eq!(run(-1.0, 6.0), vec![1.0, 3.0, 4.0]);
    assert!(corner_knots(&[], &[], 3, 0.0, 1.0).is_empty());
}
