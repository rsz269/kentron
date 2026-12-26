use crate::pieces::set15::*;

fn close(a: f64, b: f64, within: f64) {
    assert!((a - b).abs() <= within, "{a} is not within {within} of {b}");
}

fn close3(a: Option<P3>, b: P3, within: f64) {
    let a = a.expect("a point");
    for k in 0..3 {
        close(a[k], b[k], within);
    }
}

// --- S3, S4 ----------------------------------------------------------------------------

const A: P3 = [0.0, 0.0, 0.0];
const B: P3 = [4.0, 0.0, 0.0];

#[test]
fn s3_crossing_and_skew() {
    close3(segments_cross(A, B, [1.0, -1.0, 0.0], [1.0, 3.0, 0.0], 1e-7), [1.0, 0.0, 0.0], 1e-14);
    let (c, d) = ([1.0, -1.0, 0.001], [1.0, 3.0, 0.001]);
    // Skew but near: the point is the one on the first segment.
    close3(segments_cross(A, B, c, d, 0.01), [1.0, 0.0, 0.0], 1e-14);
    close3(segments_cross(c, d, A, B, 0.01), [1.0, 0.0, 0.001], 1e-14);
    assert_eq!(segments_cross(A, B, c, d, 1e-4), None);
    assert_eq!(segments_cross(A, B, [1.0, -1.0, 9.0], [1.0, 3.0, 9.0], 0.01), None);
}

#[test]
fn s3_ends_do_not_count() {
    let up = |x: f64, from: f64| segments_cross(A, B, [x, from, 0.0], [x, 3.0, 0.0], 0.01);
    assert_eq!(up(1.0, 0.0), None); // the second starts on the first
    assert_eq!(up(1.0, -0.005), None); // or crosses it within tolerance of its start
    assert!(up(1.0, -0.02).is_some());
    assert_eq!(up(4.0, -1.0), None); // the first ends on the second
    assert_eq!(up(0.005, -1.0), None);
    assert!(up(0.02, -1.0).is_some());
    assert_eq!(up(5.0, -1.0), None); // the lines meet beyond both
    assert_eq!(up(1.0, 1.0), None);
}

#[test]
fn s3_parallel_and_degenerate() {
    assert_eq!(segments_cross(A, B, [0.0, 1e-9, 0.0], [4.0, 1e-9, 0.0], 0.01), None);
    assert_eq!(segments_cross(A, B, [1.0, 0.0, 0.0], [3.0, 0.0, 0.0], 0.01), None);
    assert_eq!(segments_cross(A, A, [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], 0.01), None);
    // Either side of the parallel limit (sine 1e-6).
    let at_angle = |rise: f64| {
        segments_cross([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, -rise, 0.0], [1.0, rise, 0.0], 1e-7)
    };
    assert_eq!(at_angle(1e-7), None);
    close3(at_angle(1e-5), [0.0; 3], 1e-9);
}

#[test]
fn s4_meeting_and_apart() {
    let x_axis = (A, [7.0, 0.0, 0.0]);
    let meet = |o2, d2, tol| lines_meet(x_axis.0, x_axis.1, o2, d2, tol);
    close3(meet([3.0, 5.0, 0.0], [0.0, -2.0, 0.0], 1e-7), [3.0, 0.0, 0.0], 1e-14);
    // Meeting at the point one of them is given by.
    close3(meet([3.0, 0.0, 0.0], [0.0, 1.0, 1.0], 1e-7), [3.0, 0.0, 0.0], 1e-14);
    // Skew but near: halfway.
    close3(meet([3.0, 5.0, 0.002], [0.0, 1.0, 0.0], 0.01), [3.0, 0.0, 0.001], 1e-14);
    assert_eq!(meet([3.0, 5.0, 0.002], [0.0, 1.0, 0.0], 0.001), None);
    assert_eq!(meet([3.0, 5.0, 9.0], [0.0, 1.0, 0.0], 0.01), None);
    // The length of a direction does not matter, even where its square would vanish.
    close3(meet([3.0, 5.0, 0.0], [0.0, 1e-200, 0.0], 1e-7), [3.0, 0.0, 0.0], 1e-14);
}

#[test]
fn s4_parallel_and_degenerate() {
    let x = [1.0, 0.0, 0.0];
    assert_eq!(lines_meet(A, x, A, [-3.0, 0.0, 0.0], 0.01), None);
    assert_eq!(lines_meet(A, x, A, [1.0, 1e-7, 0.0], 0.01), None);
    assert!(lines_meet(A, x, A, [1.0, 1e-5, 0.0], 0.01).is_some());
    assert_eq!(lines_meet(A, x, A, [0.0; 3], 0.01), None);
}
