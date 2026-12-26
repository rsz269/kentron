//! Opening a closed guide beside the point where a sweep starts.

use super::{Piece, Run, Stretch, LINEAR, P3};

/// Cosines closer than this are the same, so that rounding does not choose between two ways.
const SAME_COSINE: f64 = 1e-9;

/// How many steps a stretch is looked at in, to see whether it stays near a joint.
const STEPS: usize = 32;

/// Why a chain could not be opened.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Trouble {
    /// There are no pieces.
    EmptyChain,
    /// There are not as many runs as pieces.
    CountsDiffer,
    /// A number is not finite, the tolerance is below zero, or a run has not `first < last`.
    BadNumber,
    /// The heading is no longer than `LINEAR`.
    NoHeading,
    /// The end of this piece is away from the beginning of the next by more than the tolerance.
    NotClosed { piece: usize },
    /// The chain does not leave the place where it would be opened.
    NoDirection,
}

/// A place to open the chain: inside a piece, or at the joint where the chain comes to that piece.
#[derive(Clone, Copy)]
struct Place {
    piece: usize,
    inside: Option<f64>,
}

/// The closed chain as an open one that begins and ends at its place nearest to `start` and sets out along `heading`.
///
/// `runs[i]` is how the chain runs `pieces[i]`; the last piece comes back to the first. A cut that would leave a part of a
/// piece small enough to lie within `tolerance` of a point is made at the joint instead, at most two tolerances away.
/// Of places as near to within `LINEAR`, the one where the chain follows `heading` best is taken, then the first in the chain.
pub fn open_guide(pieces: &[&dyn Piece], runs: &[Run], start: P3, heading: P3, tolerance: f64) -> Result<Vec<Stretch>, Trouble> {
    if pieces.len() != runs.len() {
        return Err(Trouble::CountsDiffer);
    }
    if pieces.is_empty() {
        return Err(Trouble::EmptyChain);
    }
    let good_run = |run: &Run| run.first.is_finite() && run.last.is_finite() && run.first < run.last;
    if !finite(start) || !finite(heading) || !tolerance.is_finite() || tolerance < 0.0 || !runs.iter().all(good_run) {
        return Err(Trouble::BadNumber);
    }
    let heading = unit(heading).ok_or(Trouble::NoHeading)?;
    let tolerance = tolerance.max(LINEAR);

    let count = pieces.len();
    let whole: Vec<Stretch> =
        runs.iter().enumerate().map(|(piece, run)| Stretch { piece, lo: run.first, hi: run.last, reversed: run.reversed }).collect();
    let begins: Vec<P3> = whole.iter().map(|s| pieces[s.piece].point(beginning(s))).collect();
    let ends: Vec<P3> = whole.iter().map(|s| pieces[s.piece].point(ending(s))).collect();
    if !begins.iter().chain(&ends).all(|&p| finite(p)) {
        return Err(Trouble::BadNumber);
    }
    if let Some(piece) = (0..count).find(|&i| distance(ends[i], begins[(i + 1) % count]) > tolerance) {
        return Err(Trouble::NotClosed { piece });
    }

    // Every place where the distance can be least, in the order of the chain.
    let mut places: Vec<(f64, Place)> = Vec::new();
    for (i, stretch) in whole.iter().enumerate() {
        let to_joint = distance(start, begins[i]).min(distance(start, ends[(i + count - 1) % count]));
        places.push((to_joint, Place { piece: i, inside: None }));
        let mut inside: Vec<f64> = pieces[i].nearest(start).into_iter().map(|(t, _)| t).collect();
        inside.sort_by(f64::total_cmp);
        if stretch.reversed {
            inside.reverse();
        }
        for t in inside {
            let t = t.clamp(stretch.lo, stretch.hi);
            let away = distance(start, pieces[i].point(t));
            if !t.is_finite() || !away.is_finite() {
                return Err(Trouble::BadNumber);
            }
            places.push((away, clear_of_joints(pieces[i], stretch, count, t, 2.0 * tolerance)));
        }
    }

    let least = places.iter().map(|&(away, _)| away).fold(f64::INFINITY, f64::min);
    let mut ways: Vec<(f64, Vec<Stretch>)> = Vec::new();
    for &(_, place) in places.iter().filter(|&&(away, _)| away <= least + LINEAR) {
        for backwards in [false, true] {
            let way = opened(&whole, place, backwards);
            if let Some(direction) = way.iter().find_map(|s| setting_out(pieces[s.piece], s)) {
                ways.push((dot(direction, heading), way));
            }
        }
    }
    let best = ways.iter().map(|&(cosine, _)| cosine).fold(f64::NEG_INFINITY, f64::max);
    ways.into_iter().find(|&(cosine, _)| cosine >= best - SAME_COSINE).map(|(_, way)| way).ok_or(Trouble::NoDirection)
}

/// The place at `t`, or the joint at an end of the piece if the part between them stays within `reach` of that joint.
fn clear_of_joints(piece: &dyn Piece, whole: &Stretch, count: usize, t: f64, reach: f64) -> Place {
    let stays_near = |joint: f64| {
        let corner = piece.point(joint);
        (0..=STEPS).all(|k| distance(corner, piece.point(joint + (t - joint) * (k as f64 / STEPS as f64))) <= reach)
    };
    let gap = |joint: f64| distance(piece.point(joint), piece.point(t));
    let (from, to) = (beginning(whole), ending(whole));
    let (near_from, near_to) = (stays_near(from), stays_near(to));
    if near_to && (!near_from || gap(to) + LINEAR < gap(from)) {
        Place { piece: (whole.piece + 1) % count, inside: None }
    } else if near_from {
        Place { piece: whole.piece, inside: None }
    } else {
        Place { piece: whole.piece, inside: Some(t) }
    }
}

/// The chain once round from `place`, the way it runs or `backwards`.
fn opened(whole: &[Stretch], place: Place, backwards: bool) -> Vec<Stretch> {
    let mut way: Vec<Stretch> = whole[place.piece..].iter().chain(&whole[..place.piece]).copied().collect();
    if let Some(t) = place.inside {
        let cut = whole[place.piece];
        let (low, high) = (Stretch { hi: t, ..cut }, Stretch { lo: t, ..cut });
        let (before, after) = if cut.reversed { (high, low) } else { (low, high) };
        way[0] = after;
        way.push(before);
    }
    if backwards {
        way.reverse();
        for stretch in &mut way {
            stretch.reversed = !stretch.reversed;
        }
    }
    way
}

/// The unit direction in which a stretch leaves its beginning; none if it stays there. Where the derivative vanishes, a
/// short chord gives it.
fn setting_out(piece: &dyn Piece, stretch: &Stretch) -> Option<P3> {
    let from = beginning(stretch);
    let span = ending(stretch) - from;
    let chord = |halvings: i32| unit(minus(piece.point(from + span * 0.5f64.powi(halvings)), piece.point(from)));
    unit(piece.derivative(from).map(|x| x * span)).or_else(|| (0..=20).rev().find_map(chord))
}

fn beginning(stretch: &Stretch) -> f64 {
    if stretch.reversed { stretch.hi } else { stretch.lo }
}

fn ending(stretch: &Stretch) -> f64 {
    if stretch.reversed { stretch.lo } else { stretch.hi }
}

fn finite(p: P3) -> bool {
    p.iter().all(|x| x.is_finite())
}

fn minus(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn length(v: P3) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}

fn distance(a: P3, b: P3) -> f64 {
    length(minus(a, b))
}

/// `v` at length one; none if it is no longer than `LINEAR` or not finite.
fn unit(v: P3) -> Option<P3> {
    let size = length(v);
    (size.is_finite() && size > LINEAR).then(|| v.map(|x| x / size))
}
