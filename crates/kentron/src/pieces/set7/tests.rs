use super::*;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};

// ---- helpers --------------------------------------------------------------------------

fn gap(a: P3, b: P3) -> f64 {
    length(minus(a, b))
}

fn size(c: &BSpline) -> f64 {
    c.poles.iter().flatten().fold(1.0_f64, |m, x| m.max(x.abs()))
}

fn assert_valid(c: &BSpline) {
    let last = c.knots.len() - 1;
    assert_eq!(c.knots.len(), c.multiplicities.len());
    assert!(c.knots.windows(2).all(|k| k[0] < k[1]), "{:?}", c.knots);
    assert_eq!(c.multiplicities[0], c.degree + 1);
    assert_eq!(c.multiplicities[last], c.degree + 1);
    assert!(c.multiplicities[1..last].iter().all(|&m| 1 <= m && m <= c.degree));
    assert_eq!(c.poles.len(), c.multiplicities.iter().sum::<usize>() - c.degree - 1);
    assert!(c.poles.iter().flatten().all(|x| x.is_finite()));
    if let Some(w) = &c.weights {
        assert_eq!(w.len(), c.poles.len());
        assert!(w.iter().all(|&w| w > 0.0 && w.is_finite()));
    }
}

/// `made` over [0, 1] is `curve` from `first` to `last`.
fn assert_same(made: &BSpline, curve: &BSpline, first: f64, last: f64) {
    assert_valid(made);
    assert_eq!((made.knots[0], *made.knots.last().unwrap()), (0.0, 1.0));
    for j in 0..=97 {
        let s = j as f64 / 97.0;
        let d = gap(made.point(s), curve.point(first + (last - first) * s));
        assert!(d <= 1e-12 * size(curve), "off by {d} at {s} of {first}..{last}");
    }
}

fn check_stretch(curve: &BSpline, first: f64, last: f64) -> BSpline {
    let made = stretch(curve, first, last).expect("a stretch");
    assert_eq!(made.degree, curve.degree);
    assert_eq!(made.weights.is_some(), curve.weights.is_some());
    assert_same(&made, curve, first, last);
    made
}

/// A cubic over [-1, 5] with interior knots of multiplicity 1, 2, 3 and 1.
fn cubic() -> BSpline {
    let poles = (0..11).map(|i| { let x = i as f64; [x, (1.7 * x).sin() * 3.0, (0.9 * x).cos() * 2.0 + 0.1 * x] }).collect();
    BSpline { degree: 3, poles, weights: None, knots: vec![-1.0, 0.0, 1.5, 2.0, 4.25, 5.0], multiplicities: vec![4, 1, 2, 3, 1, 4] }
}

fn rational_cubic() -> BSpline {
    let mut c = cubic();
    c.weights = Some((0..11).map(|i| 1.0 + 0.6 * (2.3 * i as f64).sin()).collect());
    c
}

/// Half a circle of radius `r` at height `z` as two rational quadratic arcs.
fn half_circle(r: f64, z: f64) -> BSpline {
    BSpline {
        degree: 2,
        poles: vec![[r, 0.0, z], [r, r, z], [0.0, r, z], [-r, r, z], [-r, 0.0, z]],
        weights: Some(vec![1.0, FRAC_1_SQRT_2, 1.0, FRAC_1_SQRT_2, 1.0]),
        knots: vec![0.0, 0.5, 1.0],
        multiplicities: vec![3, 2, 3],
    }
}

fn line(a: P3, b: P3) -> BSpline {
    BSpline { degree: 1, poles: vec![a, b], weights: None, knots: vec![0.0, 1.0], multiplicities: vec![2, 2] }
}

fn follow(c: &BSpline, first: f64, last: f64) -> impl Fn(f64) -> P3 + '_ {
    move |s| c.point(first + (last - first) * s)
}

fn piece<'a>(form: Option<(&BSpline, f64, f64)>, at: &'a dyn Fn(f64) -> P3, spline_kind: bool, straight: bool) -> Piece<'a> {
    Piece { spline_kind, form: form.map(|(c, a, b)| (c.clone(), a, b)), at, straight }
}

fn assert_alike(a: &BSpline, b: &BSpline) {
    assert_eq!(a.degree, b.degree);
    assert_eq!(a.knots, b.knots);
    assert_eq!(a.multiplicities, b.multiplicities);
    assert_eq!(a.weights.is_some(), b.weights.is_some());
}

// ---- V1 -------------------------------------------------------------------------------

#[test]
fn stretches_everywhere_both_ways() {
    // Inside spans, on knots of every multiplicity, and at the ends.
    let stops = [-1.0, -0.4, 0.0, 0.3, 1.1, 1.5, 1.8, 2.0, 3.0, 4.25, 4.9, 5.0];
    for curve in [cubic(), rational_cubic()] {
        for &a in &stops {
            for &b in &stops {
                if a != b {
                    check_stretch(&curve, a, b);
                }
            }
        }
    }
}

#[test]
fn stretch_inside_one_span_is_one_span() {
    let made = check_stretch(&cubic(), 2.5, 3.5);
    assert_eq!((made.knots, made.multiplicities), (vec![0.0, 1.0], vec![4, 4]));
}

#[test]
fn stretch_keeps_inner_knots() {
    let made = check_stretch(&cubic(), 0.0, 4.0);
    assert_eq!((made.knots, made.multiplicities), (vec![0.0, 0.375, 0.5, 1.0], vec![4, 2, 3, 4]));
    let back = check_stretch(&cubic(), 4.0, 0.0);
    assert_eq!((back.knots, back.multiplicities), (vec![0.0, 0.5, 0.625, 1.0], vec![4, 3, 2, 4]));
}

#[test]
fn whole_curve_keeps_its_poles() {
    let curve = cubic();
    let made = check_stretch(&curve, -1.0, 5.0);
    assert_eq!(made.poles, curve.poles);
    assert_eq!(made.multiplicities, curve.multiplicities);
    let mut turned = check_stretch(&curve, 5.0, -1.0).poles;
    turned.reverse();
    assert_eq!(turned, curve.poles);
}

#[test]
fn stretch_of_a_circle_stays_on_it() {
    let circle = half_circle(3.0, 1.0);
    for (a, b) in [(0.1, 0.4), (0.2, 0.9), (0.5, 0.8), (0.9, 0.0), (0.5, 0.0), (0.0, 1.0)] {
        let made = check_stretch(&circle, a, b);
        for j in 0..=50 {
            let p = made.point(j as f64 / 50.0);
            assert!((p[0].hypot(p[1]) - 3.0).abs() < 1e-13 * 30.0);
        }
    }
}

#[test]
fn stretch_refusals() {
    let c = cubic();
    for (a, b) in [(1.0, 1.0), (-1.1, 2.0), (2.0, 5.1), (6.0, 7.0), (f64::NAN, 1.0), (1.0, f64::NAN), (0.0, f64::INFINITY)] {
        assert!(stretch(&c, a, b).is_none(), "{a} {b}");
    }
}

#[test]
fn knots_that_meet_in_rounding_stay_apart() {
    let c = BSpline {
        degree: 2,
        poles: (0..6).map(|i| [i as f64, (i * i) as f64, 0.0]).collect(),
        weights: None,
        knots: vec![-1e6, 1e-17, 2e-17, 3e-17, 1e6],
        multiplicities: vec![3, 1, 1, 1, 3],
    };
    for (a, b) in [(-1e6, 1e6), (1e6, -1e6)] {
        assert_valid(&stretch(&c, a, b).unwrap());
    }
}

// ---- degree raising -------------------------------------------------------------------

#[test]
fn raising_keeps_the_curve() {
    for curve in [cubic(), rational_cubic(), half_circle(2.0, 0.0)] {
        let (lo, hi) = (curve.knots[0], *curve.knots.last().unwrap());
        let mut strand = Strand::of(&stretch(&curve, lo, hi).unwrap());
        for _ in 0..4 {
            strand = strand.raised();
            assert_same(&strand.curve(curve.weights.is_some()), &curve, lo, hi);
        }
    }
}

#[test]
fn raising_a_polyline() {
    let c = BSpline {
        degree: 1,
        poles: vec![[0.0; 3], [1.0, 2.0, 0.0], [4.0, 2.0, 0.0]],
        weights: None,
        knots: vec![0.0, 0.25, 1.0],
        multiplicities: vec![2, 1, 2],
    };
    let raised = Strand::of(&c).raised().curve(false);
    assert_eq!(raised.multiplicities, vec![3, 2, 3]);
    assert_eq!(raised.poles[1], [0.5, 1.0, 0.0]);
    assert_same(&raised, &c, 0.0, 1.0);
}

// ---- V2 -------------------------------------------------------------------------------

#[test]
fn one_edge_three_sections_and_a_point() {
    let (a, b, c) = (rational_cubic(), half_circle(2.0, 3.0), line([0.0, 0.0, 6.0], [5.0, 1.0, 6.0]));
    let (fa, fb, fc) = (follow(&a, 4.5, 0.5), follow(&b, 0.0, 0.75), follow(&c, 0.0, 1.0));
    let sections = [
        Section::Point([1.0, 2.0, -3.0]),
        Section::Wire(vec![piece(Some((&a, 4.5, 0.5)), &fa, true, false)]),
        Section::Wire(vec![piece(Some((&b, 0.0, 0.75)), &fb, false, false)]),
        Section::Wire(vec![piece(Some((&c, 0.0, 1.0)), &fc, false, true)]),
    ];
    let made = made_alike(&sections, 1).unwrap();
    assert_eq!(made.len(), 4);
    assert!(made[0].is_none());
    let [ma, mb, mc] = [1, 2, 3].map(|i| made[i].as_ref().unwrap()[0].clone());
    assert_same(&ma, &a, 4.5, 0.5);
    assert_same(&mb, &b, 0.0, 0.75);
    assert_same(&mc, &c, 0.0, 1.0);
    assert_alike(&ma, &mb);
    assert_alike(&ma, &mc);
    assert_eq!(ma.degree, 3);
    assert_eq!(mc.weights, Some(vec![1.0; mc.poles.len()]));
    // a: 4.25 (1), 2 (3), 1.5 (2) reversed over [4.5, 0.5]; b: 0.5 of multiplicity 2,
    // raised once to 3, at 2/3.
    assert_eq!(ma.multiplicities, vec![4, 1, 3, 3, 2, 4]);
    for (k, want) in ma.knots.iter().zip([0.0, 0.0625, 0.625, 2.0 / 3.0, 0.75, 1.0]) {
        assert!((k - want).abs() < 1e-15);
    }
}

#[test]
fn closed_wires_edge_by_edge() {
    // A D-shape (half circle and diameter) lofted to one with a spline for the arc.
    let (arc, base) = (half_circle(1.0, 0.0), line([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]));
    let bow = BSpline {
        degree: 4,
        poles: vec![[2.0, 0.0, 5.0], [2.0, 1.0, 5.0], [1.0, 3.0, 5.0], [-1.0, 3.0, 5.0], [-2.0, 1.0, 5.0], [-2.0, 0.0, 5.0]],
        weights: None,
        knots: vec![0.0, 0.3, 1.0],
        multiplicities: vec![5, 1, 5],
    };
    let floor = line([-2.0, 0.0, 5.0], [2.0, 0.0, 5.0]);
    let (f0, f1, f2, f3) = (follow(&arc, 0.0, 1.0), follow(&base, 0.0, 1.0), follow(&bow, 0.0, 1.0), follow(&floor, 0.0, 1.0));
    let sections = [
        Section::Wire(vec![piece(Some((&arc, 0.0, 1.0)), &f0, false, false), piece(Some((&base, 0.0, 1.0)), &f1, false, true)]),
        Section::Wire(vec![piece(Some((&bow, 0.0, 1.0)), &f2, true, false), piece(Some((&floor, 0.0, 1.0)), &f3, false, true)]),
    ];
    let made = made_alike(&sections, 2).unwrap();
    let (one, two) = (made[0].as_ref().unwrap(), made[1].as_ref().unwrap());
    assert_eq!((one.len(), two.len()), (2, 2));
    for (m, c) in [(&one[0], &arc), (&one[1], &base), (&two[0], &bow), (&two[1], &floor)] {
        assert_same(m, c, 0.0, 1.0);
    }
    assert_alike(&one[0], &two[0]);
    assert_eq!((one[0].degree, one[0].multiplicities.clone()), (4, vec![5, 1, 4, 5]));
    // The second pair is lines only: it stays of degree 1 and polynomial.
    assert_alike(&one[1], &two[1]);
    assert_eq!((one[1].degree, one[1].weights.is_none()), (1, true));
    for wire in [one, two] {
        assert!(gap(wire[0].point(1.0), wire[1].point(0.0)) < 1e-13);
        assert!(gap(wire[1].point(1.0), wire[0].point(0.0)) < 1e-13);
    }
}

#[test]
fn knots_equal_to_rounding_are_one() {
    let with = |k: f64| BSpline {
        degree: 2,
        poles: vec![[0.0; 3], [1.0, 1.0, 0.0], [2.0, -1.0, 0.0], [3.0, 0.0, 0.0]],
        weights: None,
        knots: vec![0.0, k, 1.0],
        multiplicities: vec![3, 1, 3],
    };
    let (a, b) = (with(1.0 / 3.0), with(1.0 / 3.0 + 1e-15));
    let (fa, fb) = (follow(&a, 0.0, 1.0), follow(&b, 0.0, 1.0));
    let sections = [
        Section::Wire(vec![piece(Some((&a, 0.0, 1.0)), &fa, true, false)]),
        Section::Wire(vec![piece(Some((&b, 0.0, 1.0)), &fb, true, false)]),
    ];
    let made = made_alike(&sections, 1).unwrap();
    let (ma, mb) = (&made[0].as_ref().unwrap()[0], &made[1].as_ref().unwrap()[0]);
    assert_alike(ma, mb);
    assert_eq!(ma.knots.len(), 3);
    assert_same(mb, &b, 0.0, 1.0);
}

#[test]
fn no_splines_without_forms_or_a_spline_edge() {
    let c = cubic();
    let f = follow(&c, 0.0, 1.0);
    let wire = |form, spline_kind| [Section::Wire(vec![piece(form, &f, spline_kind, false)])];
    assert!(made_alike(&wire(Some((&c, 0.0, 1.0)), true), 1).is_some());
    // An edge without a form, none a spline itself, or a form not covering the edge.
    assert!(made_alike(&wire(None, true), 1).is_none());
    assert!(made_alike(&wire(Some((&c, 0.0, 1.0)), false), 1).is_none());
    assert!(made_alike(&wire(Some((&c, 0.0, 9.0)), true), 1).is_none());
    // Out of range by rounding only: still a spline.
    assert!(made_alike(&wire(Some((&c, 0.0, 5.0 + 1e-15 * 4.0)), true), 1).is_some());
    assert!(made_alike(&[Section::Point([1.0; 3]), Section::Point([2.0; 3])], 1).is_none());
}

// ---- W1 -------------------------------------------------------------------------------

#[test]
fn context_entities_refer_to_the_application() {
    let mut stored: Vec<String> = Vec::new();
    let mut add = |text: String| {
        stored.push(text);
        40 + 10 * stored.len()
    };
    assert_eq!(contexts(&mut add), (50, 70, 80));
    assert_eq!(
        stored,
        [
            "APPLICATION_CONTEXT('core data for automotive mechanical design processes')",
            "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2001,#50)",
            "PRODUCT_CONTEXT('',#50,'mechanical')",
            "PRODUCT_DEFINITION_CONTEXT('part definition',#50,'design')",
        ]
    );
}

// ---- W2 -------------------------------------------------------------------------------

/// A cone about z with its apex at the origin (v along the axis).
struct Cone;
impl SurfaceAt for Cone {
    fn point(&self, [u, v]: P2) -> P3 {
        [v * u.cos(), v * u.sin(), v]
    }
    fn derivatives(&self, [u, v]: P2) -> (P3, P3) {
        ([-v * u.sin(), v * u.cos(), 0.0], [u.cos(), u.sin(), 1.0])
    }
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (Some(TAU), None)
    }
}

/// A sphere of radius 10 (v the latitude).
struct Sphere;
impl SurfaceAt for Sphere {
    fn point(&self, [u, v]: P2) -> P3 {
        [10.0 * v.cos() * u.cos(), 10.0 * v.cos() * u.sin(), 10.0 * v.sin()]
    }
    fn derivatives(&self, [u, v]: P2) -> (P3, P3) {
        (
            [-10.0 * v.cos() * u.sin(), 10.0 * v.cos() * u.cos(), 0.0],
            [-10.0 * v.sin() * u.cos(), -10.0 * v.sin() * u.sin(), 10.0 * v.cos()],
        )
    }
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (Some(TAU), None)
    }
}

/// A unit cylinder that does not say it is periodic.
struct Tube;
impl SurfaceAt for Tube {
    fn point(&self, [u, v]: P2) -> P3 {
        [u.cos(), u.sin(), v]
    }
    fn derivatives(&self, [u, _]: P2) -> (P3, P3) {
        ([-u.sin(), u.cos(), 0.0], [0.0, 0.0, 1.0])
    }
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (None, None)
    }
}

/// Both derivatives of full length, but parallel.
struct Flattened;
impl SurfaceAt for Flattened {
    fn point(&self, [u, v]: P2) -> P3 {
        [u + v, 0.0, 0.0]
    }
    fn derivatives(&self, _: P2) -> (P3, P3) {
        ([1.0, 0.0, 0.0], [1.0, 0.0, 0.0])
    }
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (None, None)
    }
}

const TOL: f64 = 1e-7;
const PTOL: f64 = 1e-9;

#[test]
fn cone_apex() {
    let uses = [([0.0, 2.0], [1.0, 2.0]), ([1.0, 2.0], [1.0, 0.0]), ([0.0, 0.0], [0.0, 2.0])];
    assert_eq!(pole_gaps(&uses, &Cone, TOL, PTOL), vec![(1, [1.0, 0.0], [0.0, 0.0])]);
}

#[test]
fn both_poles_of_a_sphere_wrapping_round() {
    // A lune: up one meridian and down another; the south gap is from last use to first.
    let uses = [([0.5, -FRAC_PI_2], [0.5, FRAC_PI_2]), ([1.5, FRAC_PI_2], [1.5, -FRAC_PI_2])];
    assert_eq!(
        pole_gaps(&uses, &Sphere, TOL, PTOL),
        vec![(0, [0.5, FRAC_PI_2], [1.5, FRAC_PI_2]), (1, [1.5, -FRAC_PI_2], [0.5, -FRAC_PI_2])]
    );
}

#[test]
fn the_next_start_is_moved_nearest() {
    let uses = [([6.0, 0.0], [6.0, FRAC_PI_2]), ([0.5, FRAC_PI_2], [0.5, 0.0]), ([0.5, 0.0], [6.0, 0.0])];
    let gaps = pole_gaps(&uses, &Sphere, TOL, PTOL);
    assert_eq!(gaps.len(), 1);
    assert_eq!((gaps[0].0, gaps[0].1), (0, [6.0, FRAC_PI_2]));
    assert!((gaps[0].2[0] - (0.5 + TAU)).abs() < 1e-14 && gaps[0].2[1] == FRAC_PI_2);
}

#[test]
fn whole_periods_are_no_gap() {
    // Across the seam at a regular point, and at the pole itself.
    let uses = [([0.0, 0.0], [TAU, 0.0]), ([0.0, 0.0], [0.0, FRAC_PI_2]), ([TAU, FRAC_PI_2], [0.0, 0.0])];
    assert!(pole_gaps(&uses, &Sphere, TOL, PTOL).is_empty());
}

#[test]
fn regular_points_are_no_gap() {
    // Uses that fail to meet in space.
    let uses = [([0.0, 0.0], [1.0, 0.0]), ([1.2, 0.0], [0.0, 0.0])];
    assert!(pole_gaps(&uses, &Sphere, TOL, PTOL).is_empty());
    // The same point in space from different parameters, but a regular one.
    let uses = [([0.0, 0.0], [TAU, 0.0]), ([0.0, 0.0], [0.0, 0.0])];
    assert!(pole_gaps(&uses, &Tube, TOL, PTOL).is_empty());
}

#[test]
fn parallel_derivatives_are_singular() {
    let uses = [([0.0, 0.0], [0.0, 1.0]), ([1.0, 0.0], [0.0, 0.0])];
    assert_eq!(pole_gaps(&uses, &Flattened, TOL, PTOL), vec![(0, [0.0, 1.0], [1.0, 0.0])]);
}

#[test]
fn no_uses_no_gaps() {
    assert!(pole_gaps(&[], &Cone, TOL, PTOL).is_empty());
}
