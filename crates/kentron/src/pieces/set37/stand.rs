//! Card 4: the place of a path at which a profile stands.

use crate::pieces::set37::outline::{Outline, Profile, Shape};
use crate::pieces::set37::search::{lowest, sign_change};
use crate::pieces::set37::vector::{cross, distance, dot, finite, length, sub, unit};
use crate::pieces::set37::{LINEAR, P3};

pub trait PathPiece {
    /// The point at fraction s of the piece, 0 ≤ s ≤ 1. Each piece starts where the one before ends, but for a small
    /// gap in imported models; the path may turn a corner there.
    fn point(&self, s: f64) -> P3;
    /// The derivative by s; None where it cannot be had. It may be zero.
    fn tangent(&self, s: f64) -> Option<P3>;
}

/// A miss by less than this is an error of the drawing.
const DRAWN: f64 = 30.0 * LINEAR;
/// A place is clearly nearer than one that is more than this many times as far.
const CLEARLY: f64 = 1.1;

/// A place that may be the profile's.
struct Place {
    piece: usize,
    s: f64,
    /// From the profile's centre.
    distance: f64,
    /// Whether the profile lies in the plane square to the path here.
    square: bool,
}

/// The piece of the path, and the fraction of it, at which the profile stands: the path's start or end if the profile
/// touches it; else, for a flat profile, the place where its plane meets the path nearest to its centre (the start, the
/// end or a place square to it if none is clearly nearer); else the place nearest to its centre.
pub fn stand(path: &[&dyn PathPiece], profile: &Profile) -> (usize, f64) {
    let (Some(first), Some(final_piece), Some(outline)) = (path.first(), path.last(), Outline::new(profile)) else {
        return (0, 0.0);
    };
    let last = path.len() - 1;
    let (start, end) = (first.point(0.0), final_piece.point(1.0));
    let closed = distance(start, end) <= DRAWN;
    if outline.nearest(profile, start, DRAWN).is_some() {
        return (0, 0.0);
    }
    if !closed && outline.nearest(profile, end, DRAWN).is_some() {
        return (last, 1.0);
    }

    let courses: Vec<Course> = path.iter().map(|&piece| Course::along(piece)).collect();
    let shape = outline.shape();
    let place = |piece: usize, s: f64| {
        let s = courses[piece].end_if_there(s);
        let offset = sub(outline.centre, courses[piece].piece.point(s));
        let distance = length(offset);
        let slack = 1e-5 + 10.0 * LINEAR / outline.radius.max(LINEAR);
        let square = courses[piece].heading(s).is_some_and(|heading| {
            let level = dot(offset, heading).abs() <= DRAWN + 1e-5 * distance;
            match shape {
                Shape::Dot => level,
                Shape::Straight(along) => level && dot(along, heading).abs() <= slack,
                Shape::Flat(normal) => length(cross(normal, heading)) <= slack,
                Shape::Spatial => false,
            }
        });
        Place { piece, s, distance, square }
    };

    let nearest = |piece: usize| courses[piece].nearest_places(outline.centre);
    let mut chosen = None;
    if let Shape::Flat(normal) = shape {
        let height = |p: P3| dot(sub(p, outline.centre), normal);
        // The plane's own error grows with the distance from what defines it.
        let in_plane = |place: &Place| {
            let allowed = DRAWN * (place.distance / outline.radius).clamp(1.0, 100.0);
            height(courses[place.piece].piece.point(place.s)).abs() <= allowed
        };
        let mut meetings = Vec::new();
        for piece in 0..path.len() {
            meetings.extend(courses[piece].meetings(&height).into_iter().map(|s| place(piece, s)));
            let on_it = nearest(piece).into_iter().chain([0.0, 1.0]).map(|s| place(piece, s));
            meetings.extend(on_it.filter(|p| in_plane(p)));
            if piece < last && height(path[piece].point(1.0)) * height(path[piece + 1].point(0.0)) < 0.0 {
                meetings.extend([place(piece, 1.0), place(piece + 1, 0.0)]);
            }
        }
        let ends = [Some((0, 0.0)), (!closed).then_some((last, 1.0))];
        chosen = choose(meetings, &ends);
    }
    if chosen.is_none() {
        let mut places = Vec::new();
        for piece in 0..path.len() {
            places.extend(nearest(piece).into_iter().map(|s| place(piece, s)));
        }
        chosen = choose(places, &[]);
    }
    let Some((piece, s)) = chosen else {
        return (0, 0.0);
    };

    let point = path[piece].point(s);
    let begins = piece == 0 && s < 0.5;
    let finishes = piece == last && s > 0.5;
    if (begins || (closed && finishes)) && distance(point, start) <= DRAWN {
        (0, 0.0)
    } else if finishes && distance(point, end) <= DRAWN {
        (last, 1.0)
    } else {
        (piece, s)
    }
}

/// Among the places not clearly farther than the nearest: the first of `preferred` that is one of them, else the nearest
/// of the square ones, else the nearest; the first along the path of equally near ones.
fn choose(mut places: Vec<Place>, preferred: &[Option<(usize, f64)>]) -> Option<(usize, f64)> {
    places.retain(|p| p.distance.is_finite());
    let least = |places: &[Place]| places.iter().map(|p| p.distance).fold(f64::INFINITY, f64::min);
    let limit = CLEARLY * least(&places) + DRAWN;
    places.retain(|p| p.distance <= limit);
    for &wanted in preferred.iter().flatten() {
        if places.iter().any(|p| (p.piece, p.s) == wanted) {
            return Some(wanted);
        }
    }
    if places.iter().any(|p| p.square) {
        places.retain(|p| p.square);
    }
    let limit = least(&places) + 10.0 * LINEAR;
    let equal = places.iter().filter(|p| p.distance <= limit);
    equal.min_by(|a, b| a.piece.cmp(&b.piece).then(a.s.total_cmp(&b.s))).map(|p| (p.piece, p.s))
}

/// A piece with points close enough together that it turns little from one to the next.
struct Course<'a> {
    piece: &'a dyn PathPiece,
    points: Vec<(f64, P3)>,
    length: f64,
}

impl<'a> Course<'a> {
    fn along(piece: &'a dyn PathPiece) -> Course<'a> {
        const PARTS: usize = 12;
        const MOST_POINTS: usize = 20_000;
        // Uneven steps, and a look at the speed, so that a coil is not taken for its axis.
        let mut stops: Vec<(f64, P3)> = (0..=PARTS)
            .map(|i| {
                let shift = if i == PARTS { 0.0 } else { 0.25 * ((i * i) as f64 * 0.618).fract() };
                let s = (i as f64 + shift) / PARTS as f64;
                (s, piece.point(s))
            })
            .collect();
        stops.retain(|&(_, p)| finite(p));
        let mut open: Vec<_> = stops.windows(2).map(|w| (w[0], w[1], 0)).rev().collect();
        let mut points = Vec::new();
        while let Some((a, b, depth)) = open.pop() {
            let s = a.0 + 0.382 * (b.0 - a.0);
            let inner = (s, piece.point(s));
            points.push(a);
            if !finite(inner.1) {
                continue;
            }
            let run = distance(a.1, inner.1) + distance(inner.1, b.1);
            let straight = run <= 1.005 * distance(a.1, b.1) || run <= LINEAR;
            let speed = piece.tangent(s).map_or(0.0, length);
            let steady = speed.is_nan() || speed * (b.0 - a.0) <= 3.0 * run + LINEAR;
            if (straight && steady) || depth >= 30 || points.len() > MOST_POINTS {
                points.push(inner);
            } else {
                points.pop();
                open.push((inner, b, depth + 1));
                open.push((a, inner, depth + 1));
            }
        }
        points.extend(stops.last());
        let length = points.windows(2).map(|w| distance(w[0].1, w[1].1)).sum();
        Course { piece, points, length }
    }

    /// Unit direction of the piece at s.
    fn heading(&self, s: f64) -> Option<P3> {
        match self.piece.tangent(s) {
            Some(t) if length(t) > 1e-6 * self.length => unit(t),
            _ => unit(sub(self.piece.point((s + 1e-5).min(1.0)), self.piece.point((s - 1e-5).max(0.0)))),
        }
    }

    /// The end of the piece on the side of s if the point at s is the same as that end's, else s.
    fn end_if_there(&self, s: f64) -> f64 {
        let end = if s < 0.5 { 0.0 } else { 1.0 };
        if distance(self.piece.point(s), self.piece.point(end)) <= LINEAR {
            end
        } else {
            s
        }
    }

    /// The points before and after the i-th, or the i-th itself at an end.
    fn around(&self, i: usize) -> ((f64, P3), (f64, P3)) {
        (self.points[i.max(1) - 1], self.points[(i + 1).min(self.points.len() - 1)])
    }

    /// The places where the distance to `from` is least among those around them.
    fn nearest_places(&self, from: P3) -> Vec<f64> {
        let away = |s: f64| distance(self.piece.point(s), from);
        let growth = |s: f64| self.piece.tangent(s).map_or(f64::NAN, |t| dot(sub(self.piece.point(s), from), t));
        let mut places = Vec::new();
        for (i, &(s, p)) in self.points.iter().enumerate() {
            let (before, after) = self.around(i);
            let here = distance(p, from);
            if here > distance(before.1, from) || here > distance(after.1, from) {
                continue;
            }
            let leaves_at_once = i == 0 && growth(s) > 0.0;
            let still_nearing = i + 1 == self.points.len() && growth(s) < 0.0;
            if leaves_at_once || still_nearing {
                places.push(s);
            } else if growth(before.0) < 0.0 && growth(after.0) > 0.0 {
                places.push(sign_change(&growth, before.0, after.0));
            } else {
                let (found, least) = lowest(&away, before.0, after.0);
                // Distances are flat about the lowest: one that is less by rounding only does not count.
                let rounding = 8.0 * f64::EPSILON * (length(p) + here);
                places.push(if least + rounding < here { found } else { s });
            }
        }
        places
    }

    /// The places where `height` is zero, also those where it only comes down to zero (to the errors of drawings), but
    /// for stretches along which it stays zero.
    fn meetings(&self, height: &dyn Fn(P3) -> f64) -> Vec<f64> {
        let at = |s: f64| height(self.piece.point(s));
        let mut places = Vec::new();
        for pair in self.points.windows(2) {
            let ((a, p), (b, q)) = (pair[0], pair[1]);
            let (h, k) = (height(p), height(q));
            if h.abs() <= DRAWN && k.abs() <= DRAWN {
                if distance(p, q) <= 4.0 * DRAWN {
                    places.push(a);
                }
            } else if h == 0.0 {
                places.push(a);
            } else if h * k < 0.0 {
                places.push(sign_change(&at, a, b));
            }
        }
        for (i, &(_, p)) in self.points.iter().enumerate() {
            let (before, after) = self.around(i);
            let side = height(p).signum();
            let (h, k) = (side * height(before.1), side * height(after.1));
            let here = side * height(p);
            let gap = distance(before.1, p).max(distance(p, after.1));
            // Between points where the path turns little, it dips by a fraction of their distance.
            if here > h || here > k || here > 0.5 * gap || h.max(k) <= DRAWN {
                continue;
            }
            let (s, least) = lowest(&|s| side * at(s), before.0, after.0);
            if least < 0.0 && h > 0.0 && k > 0.0 {
                places.push(sign_change(&at, before.0, s));
                places.push(sign_change(&at, s, after.0));
            } else if least >= 0.0 && least <= DRAWN {
                places.push(s);
            }
        }
        places
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pieces::set37::vector::{add, scale};
    use std::f64::consts::{PI, TAU};

    /// A piece by its point and derivative.
    struct Piece<'a>(Box<dyn Fn(f64) -> P3 + 'a>, Box<dyn Fn(f64) -> P3 + 'a>);

    impl PathPiece for Piece<'_> {
        fn point(&self, s: f64) -> P3 {
            (self.0)(s)
        }
        fn tangent(&self, s: f64) -> Option<P3> {
            Some((self.1)(s))
        }
    }

    fn line(a: P3, b: P3) -> Piece<'static> {
        Piece(Box::new(move |s| add(a, scale(sub(b, a), s))), Box::new(move |_| sub(b, a)))
    }

    /// Down 5, round a half circle of radius 2, and up 5: both ends in the plane z = 0.
    fn u_shape() -> [Piece<'static>; 3] {
        let bend = Piece(
            Box::new(|s| [2.0 - 2.0 * (PI * s).cos(), 0.0, -5.0 - 2.0 * (PI * s).sin()]),
            Box::new(|s| [2.0 * PI * (PI * s).sin(), 0.0, -2.0 * PI * (PI * s).cos()]),
        );
        [line([0.0; 3], [0.0, 0.0, -5.0]), bend, line([4.0, 0.0, -5.0], [4.0, 0.0, 0.0])]
    }

    const TURNS: f64 = 36.0;

    fn helix() -> Piece<'static> {
        let (radius, pitch) = (10.0, 3.0);
        Piece(
            Box::new(move |s| {
                let a = TAU * TURNS * s;
                [radius * a.cos(), radius * a.sin(), pitch * TURNS * s]
            }),
            Box::new(move |s| {
                let a = TAU * TURNS * s;
                [-radius * TAU * TURNS * a.sin(), radius * TAU * TURNS * a.cos(), pitch * TURNS]
            }),
        )
    }

    fn stand_on(path: &[Piece], profile: &Profile) -> (usize, f64) {
        let pieces: Vec<&dyn PathPiece> = path.iter().map(|p| p as &dyn PathPiece).collect();
        stand(&pieces, profile)
    }

    /// Two unit directions square to `normal` and to each other.
    fn axes(normal: P3) -> (P3, P3) {
        let helper = if normal[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let a = unit(cross(normal, helper)).unwrap();
        (a, unit(cross(normal, a)).unwrap())
    }

    /// The place of a circle, drawn as one edge and as three in another order.
    fn stand_circle(path: &[Piece], centre: P3, normal: P3, radius: f64) -> (usize, f64) {
        let (a, b) = axes(unit(normal).unwrap());
        let circle = |t: f64| add(centre, add(scale(a, radius * t.cos()), scale(b, radius * t.sin())));
        let whole = stand_on(path, &Profile { edges: &[(&circle, (0.0, TAU))], vertices: &[circle(0.0)] });
        let parts: [(&dyn Fn(f64) -> P3, (f64, f64)); 3] = [(&circle, (3.0, 5.5)), (&circle, (0.0, 3.0)), (&circle, (5.5, TAU))];
        let divided = stand_on(path, &Profile { edges: &parts, vertices: &[] });
        assert!(whole.0 == divided.0 && (whole.1 - divided.1).abs() < 1e-8, "{whole:?} {divided:?}");
        whole
    }

    const Z: P3 = [0.0, 0.0, 1.0];

    #[test]
    fn starts_and_ends_are_exact() {
        let path = [line([0.0; 3], [0.0, 0.0, 10.0]), line([0.0, 0.0, 10.0], [8.0, 0.0, 10.0])];
        for height in [0.0, 1e-6, -1e-6] {
            assert_eq!(stand_circle(&path, [0.0, 0.0, height], Z, 1.0), (0, 0.0));
            assert_eq!(stand_circle(&path, [30.0, 5.0, height], Z, 1.0), (0, 0.0));
            assert_eq!(stand_circle(&path, [8.0 + height, 3.0, 12.0], [1.0, 0.0, 0.0], 1.0), (1, 1.0));
        }
        // Touching the start, in a slanting plane.
        assert_eq!(stand_circle(&path, [1.0, 0.0, 0.0], [0.0, 0.3, 1.0], 1.0), (0, 0.0));
    }

    #[test]
    fn a_u_takes_the_profile_at_the_end_it_is_drawn_at() {
        let path = u_shape();
        assert_eq!(stand_circle(&path, [0.0; 3], Z, 1.0), (0, 0.0));
        assert_eq!(stand_circle(&path, [4.0, 0.0, 0.0], Z, 1.0), (2, 1.0));
        assert_eq!(stand_circle(&path, [4.5, 1.0, 0.0], Z, 0.5), (2, 1.0));
        assert_eq!(stand_circle(&path, [2.0, 0.0, 0.0], Z, 0.5), (0, 0.0));
        // Wide enough to go round both legs.
        assert_eq!(stand_circle(&path, [4.0, 0.0, 0.0], Z, 9.0), (2, 1.0));
        // Half way round the bend.
        let (piece, s) = stand_circle(&path, [2.0, 0.0, -7.0], [1.0, 0.0, 0.0], 0.4);
        assert!(piece == 1 && (s - 0.5).abs() < 1e-9);
    }

    #[test]
    fn square_profiles_stand_at_their_places_on_a_helix() {
        let path = [helix()];
        for wanted in [0.0, 0.0123, 0.25, 0.51234, 0.9, 1.0] {
            let heading = unit(path[0].1(wanted)).unwrap();
            let (a, b) = axes(heading);
            for (x, y) in [(0.0, 0.0), (0.7, 0.0), (-0.5, 0.6)] {
                let centre = add(path[0].0(wanted), add(scale(a, x), scale(b, y)));
                let close = |(piece, s): (usize, f64)| assert!(piece == 0 && (s - wanted).abs() < 1e-10, "{s} for {wanted}");
                close(stand_circle(&path, centre, heading, 0.4));
                close(stand_on(&path, &Profile { edges: &[], vertices: &[centre] }));
                let bar = |t: f64| add(centre, scale(a, t));
                close(stand_on(&path, &Profile { edges: &[(&bar, (-0.3, 0.3))], vertices: &[] }));
            }
        }
    }

    #[test]
    fn joints_are_the_ends_of_pieces_exactly() {
        // Seven arcs of one circle, so that the path runs smoothly through every joint.
        let (radius, sweep) = (10.0, 0.37);
        let arc = |i: usize| {
            let angle = move |s: f64| sweep * (i as f64 + s);
            Piece(
                Box::new(move |s| [100.3 + radius * angle(s).cos(), radius * angle(s).sin() - 7.1, 3.3]),
                Box::new(move |s| [-radius * sweep * angle(s).sin(), radius * sweep * angle(s).cos(), 0.0]),
            )
        };
        let path: Vec<Piece> = (0..7).map(arc).collect();
        for i in 0..6 {
            let angle = sweep * (i + 1) as f64;
            let (outwards, heading) = ([angle.cos(), angle.sin(), 0.0], [-angle.sin(), angle.cos(), 0.0]);
            for off in [-0.5, 0.0, 0.31, 0.5] {
                let centre = add(path[i].point(1.0), scale(outwards, off));
                assert_eq!(stand_circle(&path, centre, heading, 0.2), (i, 1.0));
                assert_eq!(stand_on(&path, &Profile { edges: &[], vertices: &[centre] }), (i, 1.0));
                let bar = |t: f64| add(centre, scale(outwards, t));
                assert_eq!(stand_on(&path, &Profile { edges: &[(&bar, (-0.1, 0.1))], vertices: &[] }), (i, 1.0));
            }
        }
        // At a corner, the piece to which the profile is square.
        let corner = [line([0.0; 3], [8.0, 0.0, 0.0]), line([8.0, 0.0, 0.0], [8.0, 9.0, 0.0])];
        assert_eq!(stand_circle(&corner, [8.0, -0.5, 0.0], [1.0, 0.0, 0.0], 0.2), (0, 1.0));
        assert_eq!(stand_circle(&corner, [8.5, 0.0, 0.0], [0.0, 1.0, 0.0], 0.2), (1, 0.0));
    }

    #[test]
    fn a_closed_path_begins_at_its_start() {
        let ring = [Piece(
            Box::new(|s| [5.0 * (TAU * s).cos(), 5.0 * (TAU * s).sin(), 0.0]),
            Box::new(|s| [-5.0 * TAU * (TAU * s).sin(), 5.0 * TAU * (TAU * s).cos(), 0.0]),
        )];
        assert_eq!(stand_circle(&ring, [5.0, 0.0, 0.0], [0.0, 1.0, 0.0], 0.5), (0, 0.0));
        let (_, s) = stand_circle(&ring, [-5.0, 0.0, 0.0], [0.0, 1.0, 0.0], 0.5);
        assert!((s - 0.5).abs() < 1e-10);
    }

    #[test]
    fn moving_turning_and_scaling_change_nothing() {
        let (c, d) = (0.7f64.cos(), 0.7f64.sin());
        let change = move |p: P3| {
            let q = [c * p[0] - d * p[1], d * p[0] + c * p[1], p[2]];
            let r = [q[0], c * q[1] - d * q[2], d * q[1] + c * q[2]];
            add(scale(r, 3.0), [100.0, -50.0, 20.0])
        };
        let turned = move |p: P3| sub(change(p), change([0.0; 3]));
        let plain = helix();
        let moved = Piece(Box::new(|s| change(plain.point(s))), Box::new(|s| turned(plain.1(s))));
        for (centre, normal) in [([10.0, 0.3, 30.2], [0.0, 1.0, 0.1]), ([2.0, 14.0, 50.0], [1.0, 0.3, 0.2]), ([3.0, 4.0, 200.0], Z)] {
            let before = stand_circle(&[helix()], centre, normal, 0.5);
            let after = stand_circle(std::slice::from_ref(&moved), change(centre), turned(normal), 1.5);
            assert!((before.1 - after.1).abs() < 1e-9, "{before:?} {after:?}");
        }
    }

    #[test]
    fn nothing_to_stand_or_to_stand_on() {
        let empty = Profile { edges: &[], vertices: &[] };
        assert_eq!(stand_on(&[], &Profile { edges: &[], vertices: &[[1.0; 3]] }), (0, 0.0));
        assert_eq!(stand_on(&u_shape(), &empty), (0, 0.0));
        let broken = Piece(Box::new(|_| [f64::NAN; 3]), Box::new(|_| [f64::NAN; 3]));
        assert_eq!(stand_on(&[broken], &Profile { edges: &[], vertices: &[[1.0; 3]] }), (0, 0.0));
    }
}
