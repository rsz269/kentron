use super::{opening, GuideError, GuideLaw, Matching, Opening, Path, P3};

struct Made<F: Fn(f64) -> (P3, P3, P3)> {
    range: (f64, f64),
    closed: bool,
    corners: Vec<f64>,
    at: F,
}

impl<F: Fn(f64) -> (P3, P3, P3)> Path for Made<F> {
    fn range(&self) -> (f64, f64) {
        self.range
    }
    fn d2(&self, t: f64) -> (P3, P3, P3) {
        assert!(t >= self.range.0 && t <= self.range.1, "evaluated outside the range: {t}");
        (self.at)(t)
    }
    fn corners(&self) -> Vec<f64> {
        self.corners.clone()
    }
    fn closed(&self) -> bool {
        self.closed
    }
}

fn smooth<F: Fn(f64) -> (P3, P3, P3)>(a: f64, b: f64, at: F) -> Made<F> {
    Made { range: (a, b), closed: false, corners: vec![], at }
}

/// Straight pieces through the points, one unit of parameter each. At a corner the
/// derivative is that of the segment before if `early`, else of the one after.
struct Polyline {
    points: Vec<P3>,
    early: bool,
}

impl Path for Polyline {
    fn range(&self) -> (f64, f64) {
        (0.0, (self.points.len() - 1) as f64)
    }
    fn d2(&self, t: f64) -> (P3, P3, P3) {
        let n = self.points.len() - 1;
        let i = if self.early { (t.ceil() as usize).max(1) - 1 } else { (t.floor() as usize).min(n - 1) };
        let (a, b) = (self.points[i], self.points[i + 1]);
        let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let x = t - i as f64;
        ([a[0] + x * d[0], a[1] + x * d[1], a[2] + x * d[2]], d, [0.0; 3])
    }
    fn corners(&self) -> Vec<f64> {
        (1..self.points.len() - 1).map(|i| i as f64).collect()
    }
    fn closed(&self) -> bool {
        self.points[0] == self.points[self.points.len() - 1]
    }
}

fn line(a: P3, b: P3) -> Polyline {
    Polyline { points: vec![a, b], early: false }
}

fn circle(radius: f64, from: f64) -> Made<impl Fn(f64) -> (P3, P3, P3)> {
    let turn = 2.0 * std::f64::consts::PI;
    Made {
        range: (0.0, turn),
        closed: true,
        corners: vec![],
        at: move |t: f64| {
            let (s, c) = (t + from).sin_cos();
            (
                [radius * c, radius * s, 0.0],
                [-radius * s, radius * c, 0.0],
                [-radius * c, -radius * s, 0.0],
            )
        },
    }
}

const TURNS: f64 = 9.0; // radians over the whole helix

/// A helix about z of radius 2 rising to `height` while turning by `angle`, unevenly
/// parametrised over [0, 1].
fn helix(height: f64, angle: f64) -> Made<impl Fn(f64) -> (P3, P3, P3)> {
    smooth(0.0, 1.0, move |t: f64| {
        let (x, dx, ddx) = (0.5 * (t + t * t), 0.5 + t, 1.0);
        let (s, c) = (angle * x).sin_cos();
        let (w, dw) = (angle * dx, angle * ddx);
        (
            [2.0 * c, 2.0 * s, height * x],
            [-2.0 * s * w, 2.0 * c * w, height * dx],
            [-2.0 * (c * w * w + s * dw), 2.0 * (c * dw - s * w * w), height * ddx],
        )
    })
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn check(frame: Result<(P3, P3), GuideError>, tangent: P3, normal: P3) {
    let (t, n) = frame.expect("a frame");
    assert!((dot(t, t) - 1.0).abs() < 1e-14 && (dot(n, n) - 1.0).abs() < 1e-14 && dot(t, n).abs() < 1e-14);
    for i in 0..3 {
        assert!((t[i] - tangent[i]).abs() < 1e-9, "tangent {t:?}, expected {tangent:?}");
        assert!((n[i] - normal[i]).abs() < 1e-9, "normal {n:?}, expected {normal:?}");
    }
}

#[test]
fn helix_about_a_straight_spine() {
    let spine = line([0.0; 3], [0.0, 0.0, 10.0]);
    let guide = helix(12.0, TURNS);
    let pieces: [&dyn Path; 1] = [&spine];
    let by_length = GuideLaw::new(&pieces, &guide, Matching::Curvilinear);
    let by_plane = GuideLaw::new(&pieces, &guide, Matching::Plane);
    assert!(!by_length.missed() && !by_plane.missed());
    for i in 0..=100 {
        let s = i as f64 / 100.0;
        // The helix has constant slope: the same fraction of length is that of its angle.
        let (y, x) = (TURNS * s).sin_cos();
        check(by_length.frame(&pieces, &guide, 0, s), [0.0, 0.0, 1.0], [x, y, 0.0]);
        let (y, x) = (TURNS * s * 10.0 / 12.0).sin_cos();
        check(by_plane.frame(&pieces, &guide, 0, s), [0.0, 0.0, 1.0], [x, y, 0.0]);
    }
}

#[test]
fn guide_ending_with_the_spine_is_not_missed() {
    let spine = line([0.0, 0.0, 0.1], [0.0, 0.0, 0.7]);
    let guide = line([1.0, 0.0, 0.1], [2.0, 0.0, 0.7]);
    let pieces: [&dyn Path; 1] = [&spine];
    let law = GuideLaw::new(&pieces, &guide, Matching::Plane);
    assert!(!law.missed());
    for s in [0.0, 0.3, 1.0] {
        check(law.frame(&pieces, &guide, 0, s), [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    }
}

#[test]
fn length_of_a_parabola() {
    let spine = line([0.0; 3], [1.0, 0.0, 0.0]);
    let guide = smooth(0.0, 2.0, |t| ([t, 0.5 * t * t, 3.0], [1.0, t, 0.0], [0.0, 1.0, 0.0]));
    let pieces: [&dyn Path; 1] = [&spine];
    let law = GuideLaw::new(&pieces, &guide, Matching::Curvilinear);
    let length = |t: f64| 0.5 * (t * (1.0 + t * t).sqrt() + t.asinh());
    for t in [0.0, 0.3, 1.0, 1.7, 2.0] {
        let y = 0.5 * t * t;
        let r = (y * y + 9.0f64).sqrt();
        let s = length(t) / length(2.0);
        check(law.frame(&pieces, &guide, 0, s), [1.0, 0.0, 0.0], [0.0, y / r, 3.0 / r]);
    }
}

#[test]
fn two_pieces_meeting_at_a_corner() {
    let a = line([0.0; 3], [10.0, 0.0, 0.0]);
    let b = line([10.0, 0.0, 0.0], [10.0, 10.0, 0.0]);
    let guide = Polyline { points: vec![[0.0, -1.0, 0.0], [11.0, -1.0, 0.0], [11.0, 10.0, 0.0]], early: false };
    let pieces: [&dyn Path; 2] = [&a, &b];
    for matching in [Matching::Plane, Matching::Curvilinear] {
        let law = GuideLaw::new(&pieces, &guide, matching);
        assert!(!law.missed());
        for s in [0.0, 0.25, 0.5, 1.0] {
            check(law.frame(&pieces, &guide, 0, s), [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
            check(law.frame(&pieces, &guide, 1, s), [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        }
    }
}

#[test]
fn corner_inside_a_piece() {
    // The same spine as one piece, whose derivative at the corner is either side's.
    let guide = Polyline { points: vec![[0.0, -1.0, 0.0], [11.0, -1.0, 0.0], [11.0, 10.0, 0.0]], early: true };
    for early in [false, true] {
        let spine = Polyline { points: vec![[0.0; 3], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]], early };
        let pieces: [&dyn Path; 1] = [&spine];
        for matching in [Matching::Plane, Matching::Curvilinear] {
            let law = GuideLaw::new(&pieces, &guide, matching);
            assert!(!law.missed());
            check(law.frame(&pieces, &guide, 0, 0.25), [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
            check(law.frame(&pieces, &guide, 0, 0.5), [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
            check(law.frame(&pieces, &guide, 0, 1.0), [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        }
    }
}

#[test]
fn closed_guide_followed_past_its_end() {
    let spine = circle(1.0, 0.0);
    // The guide's seam is a quarter turn on from the spine's start.
    let guide = circle(2.0, 0.5 * std::f64::consts::PI);
    let pieces: [&dyn Path; 1] = [&spine];
    let law = GuideLaw::new(&pieces, &guide, Matching::Plane);
    assert!(!law.missed());
    for i in 0..=97 {
        let s = i as f64 / 97.0;
        let (y, x) = (2.0 * std::f64::consts::PI * s).sin_cos();
        check(law.frame(&pieces, &guide, 0, s), [-y, x, 0.0], [x, y, 0.0]);
    }
}

#[test]
fn plane_leaving_the_end_of_the_guide() {
    let spine = line([0.0; 3], [0.0, 0.0, 10.0]);
    let guide = line([1.0, 0.0, 0.0], [1.0, 0.0, 6.0]);
    let pieces: [&dyn Path; 1] = [&spine];
    let law = GuideLaw::new(&pieces, &guide, Matching::Plane);
    assert!(law.missed());
    check(law.frame(&pieces, &guide, 0, 0.599), [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    assert_eq!(law.frame(&pieces, &guide, 0, 0.601), Err(GuideError::Missed));
    assert_eq!(law.frame(&pieces, &guide, 0, 1.0), Err(GuideError::Missed));
    assert!(!GuideLaw::new(&pieces, &guide, Matching::Curvilinear).missed());
}

#[test]
fn plane_leaving_the_top_of_the_guide() {
    let spine = line([0.0; 3], [0.0, 0.0, 10.0]);
    let guide = smooth(0.0, std::f64::consts::PI, |t: f64| {
        let (s, c) = t.sin_cos();
        ([5.0 - 4.0 * c, 0.0, 4.0 * s], [4.0 * s, 0.0, 4.0 * c], [4.0 * c, 0.0, -4.0 * s])
    });
    let pieces: [&dyn Path; 1] = [&spine];
    let law = GuideLaw::new(&pieces, &guide, Matching::Plane);
    assert!(law.missed());
    for s in [0.0, 0.2, 0.39, 0.3999] {
        check(law.frame(&pieces, &guide, 0, s), [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    }
    for s in [0.4001, 0.5, 1.0] {
        assert_eq!(law.frame(&pieces, &guide, 0, s), Err(GuideError::Missed));
    }
}

#[test]
fn guide_met_only_along_the_middle() {
    let spine = line([0.0; 3], [0.0, 0.0, 10.0]);
    let guide = line([0.0, 1.0, 2.0], [0.0, 1.0, 8.0]);
    let pieces: [&dyn Path; 1] = [&spine];
    let law = GuideLaw::new(&pieces, &guide, Matching::Plane);
    assert!(law.missed());
    assert_eq!(law.frame(&pieces, &guide, 0, 0.0), Err(GuideError::Missed));
    assert_eq!(law.frame(&pieces, &guide, 0, 0.199), Err(GuideError::Missed));
    for s in [0.201, 0.5, 0.799] {
        check(law.frame(&pieces, &guide, 0, s), [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    }
    assert_eq!(law.frame(&pieces, &guide, 0, 0.801), Err(GuideError::Missed));
}

#[test]
fn guide_on_the_tangent_line() {
    let spine = line([0.0; 3], [0.0, 0.0, 10.0]);
    let guide = line([0.0; 3], [0.0, 0.0, 12.0]);
    let pieces: [&dyn Path; 1] = [&spine];
    for matching in [Matching::Plane, Matching::Curvilinear] {
        let law = GuideLaw::new(&pieces, &guide, matching);
        assert!(!law.missed());
        for s in [0.0, 0.37, 1.0] {
            assert_eq!(law.frame(&pieces, &guide, 0, s), Err(GuideError::Degenerate));
        }
    }
}

#[test]
fn spine_of_no_length() {
    let spine = line([1.0, 2.0, 3.0], [1.0, 2.0, 3.0]);
    let guide = line([0.0; 3], [0.0, 0.0, 12.0]);
    let pieces: [&dyn Path; 1] = [&spine];
    for matching in [Matching::Plane, Matching::Curvilinear] {
        let law = GuideLaw::new(&pieces, &guide, matching);
        assert_eq!(law.frame(&pieces, &guide, 0, 0.5), Err(GuideError::Degenerate));
    }
}

#[test]
fn vanishing_derivatives() {
    let guide = line([-5.0, 0.0, 1.0], [5.0, 0.0, 1.0]);
    // Simple zero at the start, double zero at the start, simple zero at the end; all with
    // tangent x there.
    let simple = smooth(0.0, 1.0, |t| ([t * t, t * t * t, 0.0], [2.0 * t, 3.0 * t * t, 0.0], [2.0, 6.0 * t, 0.0]));
    let double = smooth(0.0, 1.0, |t: f64| {
        ([t.powi(3), t.powi(4), 0.0], [3.0 * t * t, 4.0 * t.powi(3), 0.0], [6.0 * t, 12.0 * t * t, 0.0])
    });
    let ending = smooth(0.0, 1.0, |t: f64| {
        let r = 1.0 - t;
        ([-r * r, r * r * r, 0.0], [2.0 * r, -3.0 * r * r, 0.0], [-2.0, 6.0 * r, 0.0])
    });
    let cases: [(&dyn Path, f64); 3] = [(&simple, 0.0), (&double, 0.0), (&ending, 1.0)];
    for (spine, s) in cases {
        let pieces = [spine];
        for matching in [Matching::Plane, Matching::Curvilinear] {
            let law = GuideLaw::new(&pieces, &guide, matching);
            check(law.frame(&pieces, &guide, 0, s), [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        }
    }
}

/// Prints times; run with `--release -- --ignored --nocapture`.
#[test]
#[ignore = "timing only"]
fn time_per_frame() {
    use std::hint::black_box;
    use std::time::Instant;

    // Up the axis, a gentle S to the side, and up again, smoothly joined.
    let low = line([0.0; 3], [0.0, 0.0, 3.0]);
    let middle = smooth(0.0, 1.0, |t| {
        (
            [0.2 * t * t * (3.0 - 2.0 * t), 0.0, 3.0 + 4.0 * t],
            [1.2 * t * (1.0 - t), 0.0, 4.0],
            [1.2 * (1.0 - 2.0 * t), 0.0, 0.0],
        )
    });
    let high = line([0.2, 0.0, 7.0], [0.2, 0.0, 10.0]);
    let pieces: [&dyn Path; 3] = [&low, &middle, &high];
    let guide = helix(12.0, 5.0 * 2.0 * std::f64::consts::PI);

    const PER_PIECE: usize = 100;
    let calls = PER_PIECE * pieces.len();
    for matching in [Matching::Plane, Matching::Curvilinear] {
        let clock = Instant::now();
        let law = black_box(GuideLaw::new(&pieces, &guide, matching));
        let making = clock.elapsed();
        assert!(!law.missed());

        let mut good = 0;
        let clock = Instant::now();
        for k in 0..pieces.len() {
            for i in 0..PER_PIECE {
                let s = i as f64 / (PER_PIECE - 1) as f64;
                if black_box(law.frame(&pieces, &guide, k, black_box(s))).is_ok() {
                    good += 1;
                }
            }
        }
        let framing = clock.elapsed();
        assert_eq!(good, calls);
        println!(
            "{matching:?}: law made in {:.3} ms; {calls} frames, {:.3} µs per call",
            making.as_secs_f64() * 1e3,
            framing.as_secs_f64() * 1e6 / calls as f64
        );
    }
}

#[test]
fn openings() {
    let (o, x) = ([0.0; 3], [1.0, 0.0, 0.0]);
    let (near, far) = ([0.0, 1.0, 0.0], [5.0, 1.0, 0.0]);
    assert_eq!(opening(false, o, x, false, near, far), Opening::Keep);
    assert_eq!(opening(false, o, x, false, far, near), Opening::Reverse);
    assert_eq!(opening(false, o, x, false, [1.0, 2.0, 3.0], [-3.0, 1.0, 2.0]), Opening::Keep);
    assert_eq!(opening(true, o, x, false, far, near), Opening::Keep);
    for spine_closed in [false, true] {
        assert_eq!(opening(spine_closed, o, x, true, far, far), Opening::OpenAt { at: o, direction: x });
    }
}
