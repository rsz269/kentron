//! The knee filling a pipe's corner and the corner's turn, written in a clean room from
//! behavioural requirements (2026-12-22).

pub type P3 = [f64; 3];

/// A corner of the spine at `p`, the piece before arriving along unit tangent `t1`, the piece
/// after leaving along unit tangent `t2` (not parallel, not opposite).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Corner {
    pub p: P3,
    pub t1: P3,
    pub t2: P3,
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: P3, b: P3) -> P3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn length(a: P3) -> f64 {
    dot(a, a).sqrt()
}

/// `a` at length 1; a zero vector (only from a corner that breaks its conditions) stays zero.
fn unit(a: P3) -> P3 {
    let l = length(a);
    if l > 0.0 {
        a.map(|x| x / l)
    } else {
        a
    }
}

/// `t1 × t2`, formed so that it keeps its direction when the tangents are close to parallel
/// or to opposite: adding a multiple of `t1` to `t2` leaves the product as it is, and the
/// multiple -1 or +1 takes out most of what the two share before anything is rounded.
fn normal(c: Corner) -> P3 {
    let s = if dot(c.t1, c.t2) >= 0.0 { -1.0 } else { 1.0 };
    let rest = [
        c.t2[0] + s * c.t1[0],
        c.t2[1] + s * c.t1[1],
        c.t2[2] + s * c.t1[2],
    ];
    cross(c.t1, rest)
}

/// C1. The corner's turn: the rotation taking `t1` to `t2` about the axis square to both
/// through `p`: its unit axis direction (along `t1 × t2`) and its angle (in (0, π)).
pub(crate) fn turn(c: Corner) -> (P3, f64) {
    let n = normal(c);
    // The product's length is the angle's sine, the tangents' dot its cosine.
    (unit(n), length(n).atan2(dot(c.t1, c.t2)))
}

/// C2. The direction into the corner's inside as seen from the piece after: the unit vector
/// square to `t1`, in the plane of `t1` and `t2`, pointing towards where `t2` leads (the
/// inside of the corner at the end of the piece before), turned by the corner's turn (C1).
pub(crate) fn inside_after(c: Corner) -> P3 {
    // The turn R keeps the axis a and takes t1 to t2, so R(a × t1) = Ra × Rt1 = a × t2.
    unit(cross(unit(normal(c)), c.t2))
}

/// C3. The direction into the corner's inside at the end of the piece before: the unit
/// vector square to `t1`, in the plane of `t1` and `t2`, pointing towards where `t2` leads.
pub(crate) fn inside_before(c: Corner) -> P3 {
    // (t1 × t2) × t1 = t2 - (t1·t2) t1 for a unit t1: the part of t2 square to t1.
    unit(cross(unit(normal(c)), c.t1))
}

/// What [`knee`] needs of the kernel.
pub trait KneeOps {
    type S: Copy;
    /// The pipe's section at the corner (the profile as it stands at the end of the piece
    /// before): a wire.
    fn section(&mut self) -> Result<Self::S, String>;
    /// What of `section` lies on the outside of the plane through `p` square to `inside`
    /// (the part the side `inside` points to cut away).
    fn outside_part(&mut self, section: Self::S, p: P3, inside: P3) -> Result<Self::S, String>;
    /// A shape's edges.
    fn edges(&self, s: Self::S) -> Vec<Self::S>;
    /// A shape's vertices' points.
    fn vertex_points(&self, s: Self::S) -> Vec<P3>;
    /// The faces `part` sweeps turning about the axis through `point` along unit `axis` by
    /// `angle`.
    fn revolve(&mut self, part: Self::S, point: P3, axis: P3, angle: f64) -> Result<Vec<Self::S>, String>;
}

/// The point the knee's axis passes through: the first of the `vertices` nearest the line
/// through `p` along unit `axis`, among those off it by more than 0 and at most `gap`; `p`
/// where there is none.
fn axis_point(p: P3, axis: P3, vertices: &[P3], gap: f64) -> P3 {
    let mut chosen: Option<(f64, P3)> = None;
    for &v in vertices {
        let off = length(cross(axis, sub(v, p)));
        let in_gap = off > 0.0 && off <= gap;
        if in_gap && chosen.is_none_or(|(best, _)| off < best) {
            chosen = Some((off, v));
        }
    }
    chosen.map_or(p, |(_, v)| v)
}

/// K1. The knee at a corner: the section turned about the corner's axis (C1) through its
/// angle, filling the corner's outside between the two pieces' sweeps. Where `trimmed`, only
/// the section's part outside the corner (cut by the plane through the corner square to
/// C3) turns, and it turns edge by edge: the part may meet the axis, where one swept shape
/// would fold onto itself (a cone either side of the axis); otherwise the whole section turns
/// as one. The axis passes through the corner `p`; but where a vertex of the turning section
/// lies off the axis line by more than 0 and at most `gap` (the spine's pieces meeting only
/// within such gaps), through the nearest such vertex instead (the first of equals),
/// so that the section's point on the axis sweeps nothing.
pub(crate) fn knee<O: KneeOps>(ops: &mut O, corner: Corner, trimmed: bool, gap: f64) -> Result<Vec<O::S>, String> {
    let (axis, angle) = turn(corner);
    let section = ops.section()?;
    let turning = if trimmed {
        ops.outside_part(section, corner.p, inside_before(corner))?
    } else {
        section
    };
    // One axis for the whole turning section, so that neighbouring edges' faces still meet.
    let point = axis_point(corner.p, axis, &ops.vertex_points(turning), gap);
    if !trimmed {
        return ops.revolve(turning, point, axis, angle);
    }
    let mut faces = Vec::new();
    for edge in ops.edges(turning) {
        faces.extend(ops.revolve(edge, point, axis, angle)?);
    }
    Ok(faces)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI};

    const X: P3 = [1.0, 0.0, 0.0];
    const Y: P3 = [0.0, 1.0, 0.0];
    const Z: P3 = [0.0, 0.0, 1.0];
    const P: P3 = [1.0, 2.0, 3.0];

    fn right() -> Corner {
        Corner { p: P, t1: X, t2: Y }
    }

    /// Corners leaving `t1` at each of several angles, in a few skew planes.
    fn corners() -> Vec<(Corner, P3, P3, f64)> {
        let mut all = Vec::new();
        for (a, b) in [(X, Y), (Z, X), ([1.0, 2.0, -0.5], [0.3, -1.0, 4.0]), ([-3.0, 0.1, 1.0], Y)] {
            let t1 = unit(a);
            let k = dot(b, t1);
            let side = unit([b[0] - k * t1[0], b[1] - k * t1[1], b[2] - k * t1[2]]);
            for angle in [1e-6, 0.3, 1.0, FRAC_PI_2, 2.5, PI - 1e-6] {
                let (s, c) = f64::sin_cos(angle);
                let t2 = [0, 1, 2].map(|i| c * t1[i] + s * side[i]);
                all.push((Corner { p: P, t1, t2 }, t1, side, angle));
            }
        }
        all
    }

    fn close(a: P3, b: P3, tol: f64) {
        assert!(length(sub(a, b)) <= tol, "{a:?} is not {b:?}");
    }

    /// `v` turned about unit `k`: its part along `k` kept, the rest turned in its plane.
    fn turned(v: P3, k: P3, angle: f64) -> P3 {
        let h = dot(v, k);
        let across = cross(k, v);
        [0, 1, 2].map(|i| h * k[i] + angle.cos() * (v[i] - h * k[i]) + angle.sin() * across[i])
    }

    #[test]
    fn right_angle_is_exact() {
        let c = right();
        assert_eq!(turn(c), (Z, FRAC_PI_2));
        assert_eq!(inside_before(c), Y);
        assert_eq!(inside_after(c), [-1.0, 0.0, 0.0]);
    }

    #[test]
    fn turn_takes_t1_to_t2() {
        for (c, t1, side, angle) in corners() {
            let (axis, got) = turn(c);
            assert!((got - angle).abs() < 1e-14, "{got} is not {angle}");
            assert!(got > 0.0 && got < PI);
            close(axis, cross(t1, side), 1e-9);
            close(turned(c.t1, axis, got), c.t2, 1e-14);
        }
    }

    #[test]
    fn inside_directions() {
        for (c, _, side, _) in corners() {
            let before = inside_before(c);
            close(before, side, 1e-9);
            assert!(dot(before, c.t1).abs() < 1e-14);
            assert!(dot(before, c.t2) > 0.0);
            let (axis, angle) = turn(c);
            let after = inside_after(c);
            close(after, turned(before, axis, angle), 1e-14);
            assert!(dot(after, c.t2).abs() < 1e-14);
            assert!((length(after) - 1.0).abs() < 1e-14);
        }
    }

    /// What was asked of the mock, in order.
    #[derive(Clone, Debug, PartialEq)]
    enum Call {
        Section,
        Outside(P3, P3),
        Revolve(Vec<[P3; 2]>, P3, P3, f64),
    }

    /// Shapes are lists of straight edges, named by their place in `shapes`; the first is
    /// the section.
    struct Mock {
        shapes: Vec<Vec<[P3; 2]>>,
        edges_of: Vec<Vec<usize>>,
        calls: Vec<Call>,
        /// The number of the call that fails.
        fail_at: Option<usize>,
    }

    impl Mock {
        fn new(section: Vec<[P3; 2]>) -> Mock {
            let mut m = Mock { shapes: vec![], edges_of: vec![], calls: vec![], fail_at: None };
            m.add(section);
            m
        }

        fn add(&mut self, segments: Vec<[P3; 2]>) -> usize {
            let mut edges = Vec::new();
            for s in &segments {
                edges.push(self.shapes.len());
                self.edges_of.push(vec![self.shapes.len()]);
                self.shapes.push(vec![*s]);
            }
            self.shapes.push(segments);
            self.edges_of.push(edges);
            self.shapes.len() - 1
        }

        fn log(&mut self, call: Call) -> Result<(), String> {
            let n = self.calls.len();
            self.calls.push(call);
            if self.fail_at == Some(n) {
                Err(format!("call {n} failed"))
            } else {
                Ok(())
            }
        }

        fn revolves(&self) -> Vec<(Vec<[P3; 2]>, P3)> {
            let mut all = Vec::new();
            for c in &self.calls {
                if let Call::Revolve(part, point, _, _) = c {
                    all.push((part.clone(), *point));
                }
            }
            all
        }
    }

    impl KneeOps for Mock {
        type S = usize;

        fn section(&mut self) -> Result<usize, String> {
            self.log(Call::Section)?;
            // `new` adds the section last, after its edges.
            Ok(self.shapes.len() - 1)
        }

        fn outside_part(&mut self, section: usize, p: P3, inside: P3) -> Result<usize, String> {
            self.log(Call::Outside(p, inside))?;
            let mut kept = Vec::new();
            for [a, b] in self.shapes[section].clone() {
                let (ha, hb) = (dot(sub(a, p), inside), dot(sub(b, p), inside));
                let cut = [0, 1, 2].map(|i| a[i] + (b[i] - a[i]) * (ha / (ha - hb)));
                match (ha <= 0.0, hb <= 0.0) {
                    (true, true) => kept.push([a, b]),
                    (true, false) if ha < 0.0 => kept.push([a, cut]),
                    (false, true) if hb < 0.0 => kept.push([cut, b]),
                    _ => {}
                }
            }
            Ok(self.add(kept))
        }

        fn edges(&self, s: usize) -> Vec<usize> {
            self.edges_of[s].clone()
        }

        fn vertex_points(&self, s: usize) -> Vec<P3> {
            let mut points: Vec<P3> = Vec::new();
            for q in self.shapes[s].iter().flatten() {
                if !points.contains(q) {
                    points.push(*q);
                }
            }
            points
        }

        fn revolve(&mut self, part: usize, point: P3, axis: P3, angle: f64) -> Result<Vec<usize>, String> {
            let segments = self.shapes[part].clone();
            self.log(Call::Revolve(segments.clone(), point, axis, angle))?;
            // One face an edge, named after the call and the edge.
            let call = self.calls.len() - 1;
            Ok((0..segments.len()).map(|i| 1000 * call + i).collect())
        }
    }

    /// A point of the section plane of `right()`: `y` towards the inside, `z` along the axis.
    fn at(y: f64, z: f64) -> P3 {
        [P[0], P[1] + y, P[2] + z]
    }

    fn closed(points: &[P3]) -> Vec<[P3; 2]> {
        (0..points.len()).map(|i| [points[i], points[(i + 1) % points.len()]]).collect()
    }

    fn square() -> Vec<[P3; 2]> {
        closed(&[at(-1.0, -1.0), at(1.0, -1.0), at(1.0, 1.0), at(-1.0, 1.0)])
    }

    /// The axis point used for an untrimmed knee whose section has these corners.
    fn point_for(points: &[P3], gap: f64) -> P3 {
        let mut m = Mock::new(closed(points));
        knee(&mut m, right(), false, gap).unwrap();
        m.revolves()[0].1
    }

    #[test]
    fn untrimmed_turns_the_section_as_one() {
        let mut m = Mock::new(square());
        let faces = knee(&mut m, right(), false, 1e-3).unwrap();
        assert_eq!(m.calls, vec![Call::Section, Call::Revolve(square(), P, Z, FRAC_PI_2)]);
        assert_eq!(faces, vec![1000, 1001, 1002, 1003]);
    }

    #[test]
    fn trimmed_turns_the_outside_edge_by_edge() {
        let mut m = Mock::new(square());
        let faces = knee(&mut m, right(), true, 1e-3).unwrap();
        let turn_of = |a, b| Call::Revolve(vec![[a, b]], P, Z, FRAC_PI_2);
        assert_eq!(
            m.calls,
            vec![
                Call::Section,
                Call::Outside(P, Y),
                turn_of(at(-1.0, -1.0), at(0.0, -1.0)),
                turn_of(at(0.0, 1.0), at(-1.0, 1.0)),
                turn_of(at(-1.0, 1.0), at(-1.0, -1.0)),
            ]
        );
        assert_eq!(faces, vec![2000, 3000, 4000]);
    }

    #[test]
    fn other_corners_use_their_own_turn() {
        for (c, ..) in corners() {
            for trimmed in [false, true] {
                // One edge, wholly outside.
                let n = inside_before(c);
                let seg = [1.0, 2.0].map(|k| [0, 1, 2].map(|i| c.p[i] - k * n[i]));
                let mut m = Mock::new(vec![seg]);
                assert_eq!(knee(&mut m, c, trimmed, 1e-3).unwrap().len(), 1);
                let (axis, angle) = turn(c);
                assert_eq!(m.calls.last(), Some(&Call::Revolve(vec![seg], c.p, axis, angle)));
                if trimmed {
                    assert_eq!(m.calls[1], Call::Outside(c.p, n));
                }
            }
        }
    }

    #[test]
    fn axis_goes_through_the_nearest_vertex_in_the_gap() {
        let far = at(-2.0, 0.0);
        let (a, b) = (at(-0.25, 5.0), at(-0.125, -4.0));
        assert_eq!(point_for(&[far, a, b], 0.5), b);
        assert_eq!(point_for(&[far, b, a], 0.5), b);
        // At most the gap, the gap itself included.
        assert_eq!(point_for(&[far, a], 0.25), a);
        assert_eq!(point_for(&[far, a], 0.2), P);
        // Of equals the first, whichever side of the axis.
        let e = at(0.25, 1.0);
        assert_eq!(point_for(&[far, a, e], 0.5), a);
        assert_eq!(point_for(&[far, e, a], 0.5), e);
    }

    #[test]
    fn a_vertex_on_the_axis_moves_nothing() {
        let on = at(0.0, 7.0);
        assert_eq!(point_for(&[at(-2.0, 0.0), on, at(-2.0, 1.0)], 0.5), P);
        // Nor does it keep another, off the axis within the gap, from being taken.
        let near = at(-0.25, 0.0);
        assert_eq!(point_for(&[at(-2.0, 0.0), on, near], 0.5), near);
    }

    #[test]
    fn gap_of_zero_keeps_the_corner() {
        assert_eq!(point_for(&[at(-2.0, 0.0), at(-1e-9, 0.0), at(0.0, 1.0)], 0.0), P);
    }

    #[test]
    fn trimmed_edges_share_the_moved_axis() {
        let near = at(-0.125, 0.0);
        let mut m = Mock::new(closed(&[near, at(-1.0, 1.0), at(-1.0, -1.0)]));
        knee(&mut m, right(), true, 0.25).unwrap();
        let points: Vec<P3> = m.revolves().into_iter().map(|r| r.1).collect();
        assert_eq!(points, vec![near; 3]);
    }

    #[test]
    fn only_the_turning_part_moves_the_axis() {
        // The vertex within the gap lies inside the corner, where trimming cuts it away.
        let near = at(0.125, 0.0);
        let section = vec![[near, at(-0.125, 0.0)], [at(-0.125, 0.0), at(-1.0, 0.0)]];
        let mut whole = Mock::new(section.clone());
        knee(&mut whole, right(), false, 0.125).unwrap();
        assert_eq!(whole.revolves()[0].1, near);
        let mut part = Mock::new(section);
        knee(&mut part, right(), true, 0.125).unwrap();
        assert_eq!(part.revolves()[0], (vec![[P, at(-0.125, 0.0)]], at(-0.125, 0.0)));
    }

    #[test]
    fn nothing_outside_gives_no_faces() {
        let mut m = Mock::new(vec![[at(1.0, 0.0), at(2.0, 0.0)]]);
        assert_eq!(knee(&mut m, right(), true, 0.1), Ok(vec![]));
        assert!(m.revolves().is_empty());
    }

    #[test]
    fn errors_are_passed_on() {
        // Trimmed: the section, the cut, then three edges; untrimmed: the section, one turn.
        for (trimmed, calls) in [(true, 5), (false, 2)] {
            for n in 0..calls {
                let mut m = Mock::new(square());
                m.fail_at = Some(n);
                assert_eq!(knee(&mut m, right(), trimmed, 0.1), Err(format!("call {n} failed")));
                assert_eq!(m.calls.len(), n + 1);
            }
        }
    }
}
