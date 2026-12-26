use crate::pieces::set14::*;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

type Eval = Box<dyn Fn(f64) -> (P3, P3, P3)>;

struct Curve {
    form: Form,
    eval: Eval,
    domain: (f64, f64),
    period: Option<f64>,
    breaks: Vec<f64>,
}

impl CurveView for Curve {
    fn form(&self) -> Form {
        self.form
    }
    fn d2(&self, t: f64) -> (P3, P3, P3) {
        (self.eval)(t)
    }
    fn domain(&self) -> (f64, f64) {
        self.domain
    }
    fn period(&self) -> Option<f64> {
        self.period
    }
    fn breaks(&self) -> Vec<f64> {
        self.breaks.clone()
    }
}

fn mix(c: P3, a: f64, x: P3, b: f64, y: P3) -> P3 {
    [0, 1, 2].map(|i| c[i] + a * x[i] + b * y[i])
}
fn sub(a: P3, b: P3) -> P3 {
    [0, 1, 2].map(|i| a[i] - b[i])
}
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

const O: P3 = [0.0; 3];
// A tilted orthonormal pair.
const X: P3 = [0.6, 0.8, 0.0];
const Y: P3 = [-0.48, 0.36, 0.8];
const N: P3 = [0.64, -0.48, 0.6];
const CENTRE: P3 = [1.0, -2.0, 0.5];
const LINE: (f64, f64) = (-INFINITE, INFINITE);

/// The point of the conic's space with coordinates `u`, `v` in its plane, `n` off it.
fn local(u: f64, v: f64, n: f64) -> P3 {
    mix(mix(CENTRE, u, X, v, Y), n, N, 0.0, O)
}

fn conic(form: Form) -> Curve {
    let (domain, period) = match form {
        Form::Circle { .. } | Form::Ellipse { .. } => ((0.0, TAU), Some(TAU)),
        _ => (LINE, None),
    };
    let eval: Eval = Box::new(move |t: f64| match form {
        Form::Line { origin, direction } => (mix(origin, t, direction, 0.0, O), direction, O),
        Form::Circle { centre, x, y, radius } => round(centre, x, y, radius, radius, t),
        Form::Ellipse { centre, x, y, major, minor } => round(centre, x, y, major, minor, t),
        Form::Hyperbola { centre, x, y, major, minor } => {
            let (s, c) = (t.sinh(), t.cosh());
            let a = mix(O, major * c, x, minor * s, y);
            (mix(centre, 1.0, a, 0.0, O), mix(O, major * s, x, minor * c, y), a)
        }
        Form::Parabola { vertex, x, y, focal } => (
            mix(vertex, t * t / (4.0 * focal), x, t, y),
            mix(O, t / (2.0 * focal), x, 1.0, y),
            mix(O, 1.0 / (2.0 * focal), x, 0.0, y),
        ),
        Form::Other => unreachable!(),
    });
    Curve { form, eval, domain, period, breaks: vec![] }
}

fn round(centre: P3, x: P3, y: P3, a: f64, b: f64, t: f64) -> (P3, P3, P3) {
    let (s, c) = t.sin_cos();
    (mix(centre, a * c, x, b * s, y), mix(O, -a * s, x, b * c, y), mix(O, -a * c, x, -b * s, y))
}

/// The same curve, its form hidden.
fn hidden(mut c: Curve) -> Curve {
    c.form = Form::Other;
    c
}

fn line() -> Curve {
    conic(Form::Line { origin: CENTRE, direction: X })
}
fn circle(radius: f64) -> Curve {
    conic(Form::Circle { centre: CENTRE, x: X, y: Y, radius })
}
fn ellipse(major: f64, minor: f64) -> Curve {
    conic(Form::Ellipse { centre: CENTRE, x: X, y: Y, major, minor })
}
fn hyperbola(major: f64, minor: f64) -> Curve {
    conic(Form::Hyperbola { centre: CENTRE, x: X, y: Y, major, minor })
}
fn parabola(focal: f64) -> Curve {
    conic(Form::Parabola { vertex: CENTRE, x: X, y: Y, focal })
}

fn helix(turns: f64) -> Curve {
    Curve {
        form: Form::Other,
        eval: Box::new(|t| {
            let (s, c) = t.sin_cos();
            ([2.0 * c, 2.0 * s, 0.1 * t], [-2.0 * s, 2.0 * c, 0.1], [-2.0 * c, -2.0 * s, 0.0])
        }),
        domain: (0.0, turns * TAU),
        period: None,
        breaks: vec![],
    }
}

/// Cubic pieces through a wavy row of points, each with a slope of its own: continuous
/// slope and jumping curvature at the integers. `corner`: the slope jumps there instead.
fn pieces(count: usize, corner: bool) -> Curve {
    let place = |i: f64| [i, (1.7 * i).sin(), (0.9 * i).cos()];
    let slope = |i: f64| [1.0, 1.7 * (1.7 * i).cos(), -(0.9 * i).sin()];
    Curve {
        form: Form::Other,
        eval: Box::new(move |t| {
            let i = t.floor().clamp(0.0, count as f64 - 1.0);
            let x = t - i;
            let (p, q) = (place(i), place(i + 1.0));
            let (mut a, b) = (slope(i), slope(i + 1.0));
            if corner {
                a = [a[0], a[1] + 1.5, a[2] - 1.0];
            }
            let mut out = (O, O, O);
            for k in 0..3 {
                let d = q[k] - p[k];
                let (c2, c3) = (3.0 * d - 2.0 * a[k] - b[k], a[k] + b[k] - 2.0 * d);
                out.0[k] = p[k] + x * (a[k] + x * (c2 + x * c3));
                out.1[k] = a[k] + x * (2.0 * c2 + 3.0 * c3 * x);
                out.2[k] = 2.0 * c2 + 6.0 * c3 * x;
            }
            out
        }),
        domain: (0.0, count as f64),
        period: None,
        breaks: (1..count).map(|i| i as f64).collect(),
    }
}

/// A closed curve with three lobes, period 3, starting at −1.
fn lobes() -> Curve {
    let w = TAU / 3.0;
    Curve {
        form: Form::Other,
        eval: Box::new(move |t| {
            let (s, c) = (w * t).sin_cos();
            let (s3, c3) = (3.0 * w * t).sin_cos();
            (
                [3.0 * c + c3, 3.0 * s - s3, 0.5 * s3],
                [w * (-3.0 * s - 3.0 * s3), w * (3.0 * c - 3.0 * c3), 1.5 * w * c3],
                [w * w * (-3.0 * c - 9.0 * c3), w * w * (-3.0 * s + 9.0 * s3), -4.5 * w * w * s3],
            )
        }),
        domain: (-1.0, 2.0),
        period: Some(3.0),
        breaks: vec![],
    }
}

struct Numbers(u64);

impl Numbers {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
}

#[track_caller]
fn found(c: &Curve, first: f64, last: f64, p: P3, minima_only: bool, endpoints: bool) -> Vec<Extremum> {
    extrema(c, first, last, p, 1e-9, minima_only, endpoints).expect("a finished search")
}

#[track_caller]
fn all(c: &Curve, first: f64, last: f64, p: P3) -> Vec<Extremum> {
    found(c, first, last, p, false, false)
}

/// Checks parameters and kinds ('n' for a minimum, 'x' for a maximum).
#[track_caller]
fn expect(list: &[Extremum], kinds: &str, parameters: &[f64], tolerance: f64) {
    let got: String = list.iter().map(|e| if e.is_minimum { 'n' } else { 'x' }).collect();
    assert_eq!(got, kinds, "{list:?}");
    for (e, t) in list.iter().zip(parameters) {
        assert!((e.parameter - t).abs() <= tolerance, "{} is not {t}: {list:?}", e.parameter);
    }
}

fn slope(c: &Curve, t: f64, p: P3) -> f64 {
    let (q, v, _) = c.d2(t);
    dot(sub(q, p), v)
}

/// Compares with the sign changes of the distance's derivative on a fine grid.
#[track_caller]
fn against_grid(c: &Curve, first: f64, last: f64, p: P3) {
    let list = all(c, first, last, p);
    let count = 20_000;
    // From end to end, but off the breaks in between, so that their one-sided slopes do not
    // matter.
    let at = |i: usize| match i {
        0 => first,
        i if i == count => last,
        i => first + (last - first) * ((i as f64 + 0.3712) / (count as f64 + 0.7)),
    };
    let mut grid = Vec::new();
    let mut before = slope(c, at(0), p);
    for i in 1..=count {
        let now = slope(c, at(i), p);
        if (before < 0.0) != (now < 0.0) {
            grid.push((at(i - 1), at(i), now > 0.0));
        }
        before = now;
    }
    assert_eq!(list.len(), grid.len(), "p = {p:?}: {list:?} against {grid:?}");
    for (e, g) in list.iter().zip(&grid) {
        assert!(e.parameter >= g.0 - 1e-9 && e.parameter <= g.1 + 1e-9, "p = {p:?}: {e:?} against {g:?}");
        assert_eq!(e.is_minimum, g.2);
        let r = sub(c.d2(e.parameter).0, p);
        assert!((dot(r, r) - e.square_distance).abs() <= 1e-12 * (1.0 + e.square_distance));
    }
}

// ---- lines and circles ----

#[test]
fn lines() {
    for c in [line(), hidden(line())] {
        let p = local(3.0, 4.0, 0.0);
        let list = all(&c, -INFINITE, INFINITE, p);
        expect(&list, "n", &[3.0], 1e-12);
        assert!((list[0].square_distance - 16.0).abs() < 1e-12);
        // On the line.
        expect(&all(&c, -INFINITE, INFINITE, local(3.0, 0.0, 0.0)), "n", &[3.0], 1e-12);
        // Bounded, the foot inside, outside, and at an end.
        expect(&found(&c, 0.0, 10.0, p, false, true), "xnx", &[0.0, 3.0, 10.0], 1e-12);
        expect(&found(&c, 4.0, 10.0, p, false, true), "nx", &[4.0, 10.0], 0.0);
        expect(&found(&c, 4.0, 10.0, p, true, true), "n", &[4.0], 0.0);
        expect(&all(&c, 4.0, 10.0, p), "", &[], 0.0);
        expect(&all(&c, 3.0, 10.0, p), "n", &[3.0], 0.0);
        expect(&all(&c, 3.0 + 5e-10, 10.0, p), "n", &[3.0 + 5e-10], 0.0);
        expect(&all(&c, 0.0, 3.0 - 5e-10, p), "n", &[3.0 - 5e-10], 0.0);
        // Half bounded.
        expect(&found(&c, 5.0, INFINITE, p, false, true), "n", &[5.0], 0.0);
        expect(&found(&c, f64::NEG_INFINITY, 5.0, p, false, true), "nx", &[3.0, 5.0], 1e-12);
    }
}

#[test]
fn circles() {
    for c in [circle(2.0), hidden(circle(2.0))] {
        let p = local(3.0, 3.0, 1.0);
        let q = PI / 4.0;
        expect(&all(&c, 0.0, TAU, p), "nx", &[q, q + PI], 1e-13);
        expect(&all(&c, 1.0, 1.0 + TAU, p), "xn", &[q + PI, q + TAU], 1e-13);
        // Whole periods have no ends, parts do.
        expect(&found(&c, 0.0, TAU, p, false, true), "nx", &[q, q + PI], 1e-13);
        expect(&found(&c, 0.0, 2.0, p, false, true), "xnx", &[0.0, q, 2.0], 1e-13);
        expect(&found(&c, 1.0, 2.0, p, false, true), "nx", &[1.0, 2.0], 0.0);
        // Several periods: each point once.
        expect(&found(&c, 0.0, 2.0 * TAU, p, false, true), "nx", &[q, q + PI], 1e-13);
        expect(&found(&c, 0.0, 1.5 * TAU, p, false, true), "xnxx", &[0.0, q, q + PI, 1.5 * TAU], 1e-13);
        // An extremum at the seam.
        let list = all(&c, 0.0, TAU, local(5.0, 0.0, 0.0));
        expect(&list, "nx", &[0.0, PI], 1e-13);
        assert_eq!(list[0].parameter, 0.0);
        expect(&all(&c, -INFINITE, INFINITE, p), "nx", &[q, q + PI], 1e-13);
        // On the axis.
        assert!(found(&c, 0.0, TAU, local(0.0, 0.0, 3.0), true, true).is_empty());
        assert!(found(&c, 0.5, 1.0, CENTRE, false, true).is_empty());
        // Just off it.
        expect(&all(&c, 0.0, TAU, local(1e-6, 1e-6, 3.0)), "nx", &[q, q + PI], 1e-8);
    }
}

// ---- the other conics ----

#[test]
fn conics_against_a_grid() {
    let mut n = Numbers(1);
    for _ in 0..60 {
        let p = local(3.0 * n.next(), 3.0 * n.next(), n.next());
        for hide in [false, true] {
            let show = |c: Curve| if hide { hidden(c) } else { c };
            against_grid(&show(ellipse(2.0, 1.0)), 0.0, TAU, p);
            against_grid(&show(ellipse(2.0, 1.0)), 1.0, 4.0, p);
            against_grid(&show(ellipse(2.0, 0.1)), -3.0, 3.0, p);
            against_grid(&show(hyperbola(1.0, 0.5)), -4.0, 4.0, p);
            against_grid(&show(parabola(0.3)), -8.0, 8.0, p);
        }
    }
}

#[test]
fn unbounded_conics_hidden_or_not() {
    let mut n = Numbers(2);
    for _ in 0..40 {
        let p = local(6.0 * n.next(), 6.0 * n.next(), n.next());
        for make in [|| hyperbola(1.0, 0.5), || parabola(0.3)] {
            let open = all(&make(), -INFINITE, INFINITE, p);
            let other = all(&hidden(make()), -INFINITE, INFINITE, p);
            assert_eq!(open.len(), other.len(), "{p:?}: {open:?} {other:?}");
            for (a, b) in open.iter().zip(&other) {
                assert!((a.parameter - b.parameter).abs() < 1e-8);
                assert_eq!(a.is_minimum, b.is_minimum);
            }
        }
    }
}

#[test]
fn conics_on_their_axes() {
    for hide in [false, true] {
        let show = |c: Curve| if hide { hidden(c) } else { c };
        let e = show(ellipse(2.0, 1.0));
        expect(&all(&e, -1.0, TAU - 1.0, CENTRE), "xnxn", &[0.0, FRAC_PI_2, PI, 1.5 * PI], 1e-13);
        // Centre of curvature at the end of the major axis: 1.5 from the centre.
        let t = (1.4f64 * 2.0 / 3.0).acos();
        expect(&all(&e, -1.0, TAU - 1.0, local(1.4, 0.0, 0.0)), "nxnx", &[-t, 0.0, t, PI], 1e-12);
        expect(&all(&e, -1.0, TAU - 1.0, local(1.6, 0.0, 0.0)), "nx", &[0.0, PI], 1e-12);
        // Beyond the centre of curvature at the end of the minor axis, 3 past the centre.
        expect(&all(&e, 0.0, TAU, local(0.0, 3.5, 0.0)), "nx", &[FRAC_PI_2, 1.5 * PI], 1e-12);

        let h = show(hyperbola(1.0, 0.5));
        expect(&all(&h, -5.0, 5.0, CENTRE), "n", &[0.0], 1e-13);
        // Centre of curvature of the vertex: 1.25.
        let t = (2.0f64 / 1.25).acosh();
        expect(&all(&h, -5.0, 5.0, local(2.0, 0.0, 0.0)), "nxn", &[-t, 0.0, t], 1e-12);

        let q = show(parabola(0.5));
        // Centre of curvature of the vertex: 1. For u = 3, t² = 4f(u − 2f) = 4.
        expect(&all(&q, -5.0, 5.0, local(3.0, 0.0, 0.0)), "nxn", &[-2.0, 0.0, 2.0], 1e-12);
        expect(&all(&q, -5.0, 5.0, local(-3.0, 0.0, 0.0)), "n", &[0.0], 1e-13);
    }
}

/// Curves along the coordinate axes and points with exact coordinates, so that zeros are
/// zeros and not rounding: closed form and numerical search must agree.
#[test]
fn aligned_conics_at_exact_points() {
    let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let forms = [
        (Form::Circle { centre: O, x, y, radius: 1.5 }, -1.0, TAU - 1.0),
        (Form::Ellipse { centre: O, x, y, major: 2.0, minor: 1.0 }, -1.0, TAU - 1.0),
        (Form::Ellipse { centre: O, x, y, major: 2.0, minor: 0.0 }, -1.0, TAU - 1.0),
        (Form::Hyperbola { centre: O, x, y, major: 1.0, minor: 0.5 }, -5.0, 5.0),
        (Form::Parabola { vertex: O, x, y, focal: 0.5 }, -9.0, 9.0),
    ];
    for (form, first, last) in forms {
        for i in -8..=8 {
            for j in -8..=8 {
                let p = [0.5 * f64::from(i), 0.5 * f64::from(j), 0.0];
                let closed = extrema(&conic(form), first, last, p, 1e-9, false, false);
                let other = extrema(&hidden(conic(form)), first, last, p, 1e-9, false, false);
                match (&closed, &other) {
                    (Some(a), Some(b)) => {
                        assert_eq!(a.len(), b.len(), "{form:?} {p:?}: {a:?} against {b:?}");
                        for (e, f) in a.iter().zip(b) {
                            // At a centre of curvature the parameter is uncertain by some 1e-5.
                            let same = e.is_minimum == f.is_minimum
                                && (e.parameter - f.parameter).abs() < 1e-4
                                && (e.square_distance - f.square_distance).abs() < 1e-9;
                            assert!(same, "{form:?} {p:?}: {a:?} against {b:?}");
                        }
                    }
                    _ => panic!("{form:?} {p:?}: {closed:?} against {other:?}"),
                }
            }
        }
    }
    // On the major axis inside the evolute: cos t = a·u/(a² − b²).
    let e = conic(forms[1].0);
    let t = (2.0f64 / 3.0).acos();
    expect(&all(&e, -1.0, TAU - 1.0, x), "nxnx", &[-t, 0.0, t, PI], 1e-13);
}

/// Centres of curvature: at one, the distance has a point of inflection; a little further
/// on it has two more extrema close together, a little nearer none.
#[test]
fn near_centres_of_curvature() {
    for hide in [false, true] {
        let show = |c: Curve| if hide { hidden(c) } else { c };
        let cases = [
            (show(ellipse(2.0, 1.0)), 0.0, TAU, 2),
            (show(hyperbola(1.0, 0.5)), -4.0, 4.0, 1),
            (show(parabola(0.5)), -8.0, 8.0, 1),
        ];
        for (c, first, last, simple) in &cases {
            for t in [0.4, 0.7, 1.1] {
                let (q, v, a) = c.d2(t);
                // The centre is q + n·v²/(n·a) for n the part of a square to v.
                let normal = mix(a, -dot(a, v) / dot(v, v), v, 0.0, O);
                let centre = mix(q, dot(v, v) / dot(normal, normal), normal, 0.0, O);
                let list = all(c, *first, *last, centre);
                assert_eq!(list.len(), *simple, "at {t}: {list:?}");
                // Off the evolute, along its normal (the curve's tangent), one way or the other.
                let mut counts = Vec::new();
                for step in [1e-9, -1e-9, 1e-6, -1e-6, 1e-3, -1e-3] {
                    let p = mix(centre, step, v, 0.0, O);
                    let list = all(c, *first, *last, p);
                    counts.push(list.len());
                    if list.len() > *simple {
                        let close: Vec<f64> =
                            list.iter().map(|e| (e.parameter - t).abs()).filter(|d| *d < 0.2).collect();
                        assert_eq!(close.len(), 2, "{list:?}");
                    }
                }
                counts.sort();
                let (few, many) = (*simple, *simple + 2);
                assert_eq!(counts, [few, few, few, many, many, many], "at {t}");
            }
        }
    }
}

// ---- other curves ----

#[test]
fn piecewise_cubics_against_a_grid() {
    let mut n = Numbers(4);
    for corner in [false, true] {
        let c = pieces(20, corner);
        for _ in 0..60 {
            let p = [10.0 + 12.0 * n.next(), 3.0 * n.next(), 3.0 * n.next()];
            against_grid(&c, 0.0, 20.0, p);
            against_grid(&c, 3.3, 7.9, p);
        }
    }
}

#[test]
fn smooth_pieces_without_their_breaks() {
    // Jumps of the second derivative the curve does not tell of: still found.
    let mut c = pieces(20, false);
    c.breaks.clear();
    let mut n = Numbers(6);
    for _ in 0..60 {
        let p = [10.0 + 12.0 * n.next(), 3.0 * n.next(), 3.0 * n.next()];
        against_grid(&c, 0.0, 20.0, p);
    }
}

/// Two straight legs meeting square at 0: along −Y coming in, along X going out.
fn elbow() -> Curve {
    Curve {
        form: Form::Other,
        eval: Box::new(|t| {
            if t < 0.0 {
                ([0.0, -t, 0.0], [0.0, -1.0, 0.0], O)
            } else {
                ([t, 0.0, 0.0], [1.0, 0.0, 0.0], O)
            }
        }),
        domain: (-1.0, 1.0),
        period: None,
        breaks: vec![0.0],
    }
}

#[test]
fn corners() {
    let c = elbow();
    // Nearest at the corner, exactly there.
    expect(&all(&c, -1.0, 1.0, [-1.0, -1.0, 0.0]), "n", &[0.0], 0.0);
    // Inside the angle the corner is farthest, between two feet.
    expect(&all(&c, -1.0, 1.0, [0.5, 0.5, 0.0]), "nxn", &[-0.5, 0.0, 0.5], 1e-13);
    // Passed without turning back.
    expect(&all(&c, -1.0, 1.0, [0.5, -0.5, 0.0]), "n", &[0.5], 1e-13);
}

#[test]
fn helices() {
    let mut n = Numbers(8);
    let c = helix(8.0);
    for _ in 0..30 {
        against_grid(&c, 0.0, 8.0 * TAU, [3.0 * n.next(), 3.0 * n.next(), 5.0 * n.next()]);
    }
    // Whole turns: first samples in step with the helix must not hide them.
    for turns in [64.0, 128.0, 200.0] {
        let list = all(&helix(turns), 0.0, turns * TAU, [30.0, 0.0, 0.0]);
        assert!(list.len() as f64 >= 2.0 * turns - 2.0, "{turns}: {}", list.len());
    }
    // On its axis there is just one.
    let list = all(&c, 0.0, 8.0 * TAU, [0.0, 0.0, 2.0]);
    expect(&list, "n", &[20.0], 1e-12);
}

#[test]
fn closed_periodic_curve() {
    let mut n = Numbers(9);
    let c = lobes();
    for _ in 0..60 {
        let p = [4.0 * n.next(), 4.0 * n.next(), n.next()];
        against_grid(&c, -1.0, 2.0, p);
        against_grid(&c, 0.37, 3.37, p);
        against_grid(&c, 1.0, 2.7, p);
        let one = found(&c, 0.37, 3.37, p, false, true);
        let three = found(&c, 0.37, 9.37, p, false, true);
        assert_eq!(one, three);
    }
}

#[test]
fn minima_alone() {
    let mut n = Numbers(10);
    for c in [ellipse(2.0, 0.5), pieces(6, true)] {
        let (first, last) = c.domain;
        for _ in 0..40 {
            let p = [3.0 + 4.0 * n.next(), 3.0 * n.next(), n.next()];
            for ends in [false, true] {
                let mut both = found(&c, first, last, p, false, ends);
                both.retain(|e| e.is_minimum);
                assert_eq!(found(&c, first, last, p, true, ends), both);
            }
        }
    }
}

#[test]
fn a_domain_of_one_parameter() {
    for c in [circle(1.0), pieces(5, false), line()] {
        let p = [3.0, 1.0, 0.0];
        let r = sub(c.d2(1.5).0, p);
        assert_eq!(found(&c, 1.5, 1.5, p, true, true), [Extremum { parameter: 1.5, square_distance: dot(r, r), is_minimum: true }]);
        assert!(found(&c, 1.5, 1.5, p, true, false).is_empty());
    }
}

#[test]
fn no_answer_to_bad_input() {
    let c = circle(1.0);
    let bad = |first: f64, last: f64, p: P3, tolerance: f64| assert_eq!(extrema(&c, first, last, p, tolerance, false, true), None);
    let p = [3.0, 0.0, 0.0];
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        bad(0.0, 1.0, p, tolerance);
    }
    bad(1.0, 0.0, p, 1e-7);
    bad(f64::NAN, 1.0, p, 1e-7);
    bad(0.0, f64::NAN, p, 1e-7);
    for x in [f64::NAN, INFINITE, -INFINITE, f64::INFINITY] {
        bad(0.0, 1.0, [0.0, x, 0.0], 1e-7);
    }
}

#[test]
fn domains() {
    assert_eq!(search_domain(-1.0, 5.0, 0.0, 3.0, false), (0.0, 3.0));
    assert_eq!(search_domain(1.0, 2.0, 0.0, 3.0, false), (1.0, 2.0));
    assert_eq!(search_domain(-1.0, 50.0, 0.0, 3.0, true), (-1.0, 50.0));
}

// ---- merging, ends ----

#[test]
fn merging() {
    // Near the centre of curvature at a vertex: minimum, maximum, minimum close together.
    let c = parabola(0.5);
    let p = local(1.0 + 1e-6, 0.0, 0.0);
    expect(&all(&c, -5.0, 5.0, p), "nxn", &[-0.0014142, 0.0, 0.0014142], 1e-6);
    let merged = extrema(&c, -5.0, 5.0, p, 0.01, false, false);
    let Some(list) = merged else { panic!("{merged:?}") };
    expect(&list, "n", &[0.0], 0.0015);
    // A circle smaller than the tolerance.
    let tiny = extrema(&circle(1e-4), 0.0, TAU, local(1.0, 0.0, 0.0), 1e-3, false, false);
    let Some(list) = tiny else { panic!("{tiny:?}") };
    expect(&list, "n", &[0.0], 1e-12);
}

#[test]
fn degenerate_conics() {
    let p = local(1.0, 0.5, 0.0);
    assert!(extrema(&circle(0.0), 0.0, TAU, p, 1e-7, false, true).is_some_and(|l| l.is_empty()));
    // A flat ellipse is a segment run to and fro: the nearest point, passed at −t and at t,
    // is reported once, at −t; also when it is the point itself.
    for u in [1.0, 0.3, -0.7, 1.1, 0.123] {
        let t = (0.5f64 * u).acos();
        for off in [0.5, 0.0] {
            for c in [ellipse(2.0, 0.0), hidden(ellipse(2.0, 0.0))] {
                let list = all(&c, -3.0, TAU - 3.0, local(u, 0.0, off));
                expect(&list, "nxx", &[-t, 0.0, PI], 1e-12);
            }
        }
    }
    // An ellipse of equal radii is a circle.
    assert!(extrema(&ellipse(2.0, 2.0), 0.0, TAU, CENTRE, 1e-7, false, true).is_some_and(|l| l.is_empty()));
    // A parabola of no focal length is whatever its curve is.
    let mut c = line();
    c.form = Form::Parabola { vertex: CENTRE, x: X, y: Y, focal: 0.0 };
    expect(&all(&c, -INFINITE, INFINITE, p), "n", &[1.0], 1e-12);
}

#[test]
fn far_and_near_points() {
    for scale in [1e-12, 1e-6, 1e6, 1e12, 1e50, 1e99] {
        for c in [ellipse(2.0, 1.0), hyperbola(1.0, 0.5), parabola(0.3), circle(1.0)] {
            let p = local(0.6 * scale, 0.7 * scale, 0.0);
            let list = found(&c, -3.0, 3.0, p, false, true);
            assert!(list.iter().any(|e| e.is_minimum));
            assert!(list.iter().all(|e| e.parameter.is_finite() && e.square_distance.is_finite()));
        }
    }
}

/// `cargo test --release -- --ignored --nocapture speed`
#[test]
#[ignore]
fn speed() {
    let cases = [
        ("line", line(), -10.0, 10.0),
        ("circle", circle(2.0), 0.0, TAU),
        ("ellipse", ellipse(2.0, 1.0), 0.0, TAU),
        ("hyperbola", hyperbola(1.0, 0.5), -4.0, 4.0),
        ("parabola", parabola(0.3), -8.0, 8.0),
        ("20 cubics", pieces(20, false), 0.0, 20.0),
        ("20 cubics, corners", pieces(20, true), 0.0, 20.0),
        ("closed curve", lobes(), -1.0, 2.0),
    ];
    for (name, c, first, last) in &cases {
        let mut n = Numbers(12);
        let rounds = 20_000;
        let points: Vec<P3> = (0..rounds).map(|_| [3.0 * n.next(), 3.0 * n.next(), n.next()]).collect();
        let start = std::time::Instant::now();
        let mut total = 0;
        for p in &points {
            total += found(c, *first, *last, *p, false, true).len();
        }
        let each = start.elapsed().as_secs_f64() / rounds as f64 * 1e6;
        println!("{name}: {each:.3} µs each ({total} extrema)");
    }
}
