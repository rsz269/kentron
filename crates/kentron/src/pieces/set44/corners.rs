//! Closing the solid where rounds end or meet at vertices.

use super::{Corners, End};
use std::collections::{BTreeMap, HashSet};
use std::fmt;

/// Up to so many open ends every group of them is tried; the number of groups doubles with each end more.
const EVERY_GROUP: usize = 5;

/// A way to settle ends, each a call of `Corners`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Way {
    Corner,
    Mitre,
    Patch,
    JoinSmoothly,
    CloseOnFace,
    CloseAtRim,
    ClosePoint,
}

/// A call that settled nothing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Attempt<E> {
    pub way: Way,
    pub ends: Vec<End>,
    /// What the kernel said; none if it only found that the way does not apply there.
    pub error: Option<E>,
}

/// A vertex that could not be closed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Failure<E> {
    pub vertex: usize,
    /// The ends there that are still open.
    pub open: Vec<End>,
    /// All that was tried at the vertex in vain, the most fitting first. Empty only if the input contradicts itself: `open`
    /// then holds two different accounts of one end, and the kernel was not called at all.
    pub attempts: Vec<Attempt<E>>,
}

impl<E> Failure<E> {
    /// The attempt that says most: the most fitting way in which the kernel met an error.
    pub fn cause(&self) -> Option<&Attempt<E>> {
        self.attempts.iter().find(|attempt| attempt.error.is_some())
    }
}

impl<E: fmt::Display> fmt::Display for Failure<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "the rounds cannot be closed at vertex {}; open:", self.vertex)?;
        for end in &self.open {
            write!(f, " round {} at its {},", end.round, if end.side == 0 { "start" } else { "end" })?;
        }
        match self.cause() {
            Some(Attempt { way, error: Some(error), .. }) => write!(f, " because {way:?} failed: {error}"),
            _ if self.attempts.is_empty() => write!(f, " because one end is given in two ways"),
            _ => write!(f, " because no way applies"),
        }
    }
}

/// Settles every end once, vertex by vertex in rising order, or says at which vertex that failed first.
///
/// An end given twice alike counts once. Vertices before the failed one stay closed; those after it are not touched.
/// A vertex of n > 5 ends takes at most 2n² + 3n calls of the kernel, a smaller one at most 56.
pub fn close_corners<K: Corners>(kernel: &mut K, ends: &[End]) -> Result<(), Failure<K::Error>> {
    let mut vertices: BTreeMap<usize, Vec<End>> = BTreeMap::new();
    let mut known: BTreeMap<(usize, usize), End> = BTreeMap::new();
    for &end in ends {
        match known.insert((end.round, end.side), end) {
            None => vertices.entry(end.vertex).or_default().push(end),
            Some(earlier) if earlier == end => {}
            Some(earlier) => return Err(Failure { vertex: end.vertex, open: vec![earlier, end], attempts: Vec::new() }),
        }
    }
    vertices.into_iter().try_for_each(|(vertex, open)| close_vertex(kernel, vertex, open))
}

fn close_vertex<K: Corners>(kernel: &mut K, vertex: usize, mut open: Vec<End>) -> Result<(), Failure<K::Error>> {
    let one_round = open.iter().all(|end| end.round == open[0].round);
    let mut attempts: Vec<Attempt<K::Error>> = Vec::new();
    let mut tried: HashSet<(Way, Vec<End>)> = HashSet::new();
    while !open.is_empty() {
        let settled = options(&open, one_round).find(|(way, ends)| {
            if !tried.insert((*way, ends.clone())) {
                return false;
            }
            let error = match call(kernel, *way, ends) {
                Ok(true) => return true,
                Ok(false) => None,
                Err(error) => Some(error),
            };
            attempts.push(Attempt { way: *way, ends: ends.clone(), error });
            false
        });
        match settled {
            Some((_, ends)) => open.retain(|end| !ends.contains(end)),
            None => return Err(Failure { vertex, open, attempts }),
        }
    }
    Ok(())
}

/// The calls to try on the `open` ends, the most fitting first. Of many ends, only some groups are tried.
fn options(open: &[End], one_round: bool) -> impl Iterator<Item = (Way, Vec<End>)> + '_ {
    let alone = move |way: Way| open.iter().map(move |&end| (way, vec![end]));
    let points = alone(Way::ClosePoint).filter(|(_, ends)| ends[0].vanishes);

    // All together; then groups that leave no single end over, the largest first (of many ends, only pairs); then those that do.
    let count = open.len();
    let but_one = count.saturating_sub(1);
    let between = if count <= EVERY_GROUP { 2..but_one } else { 2..3 };
    let sizes = std::iter::once(count).chain(between.rev()).chain(std::iter::once(but_one));
    let together = sizes.filter(|&size| size >= 2).flat_map(move |size| {
        let ways: &'static [Way] = if size == 2 { &[Way::JoinSmoothly, Way::Mitre, Way::Patch] } else { &[Way::Corner] };
        ways.iter().flat_map(move |&way| groups(open, size).into_iter().map(move |group| (way, group)))
    });

    let on_face = alone(Way::CloseOnFace).filter(move |_| one_round);
    points.chain(together).chain(alone(Way::CloseAtRim)).chain(on_face)
}

/// Every choice of `size` of the ends, each in the order given.
fn groups(ends: &[End], size: usize) -> Vec<Vec<End>> {
    if size == 0 {
        return vec![Vec::new()];
    }
    // Without this the search would walk through every subset, even to find the one group of all ends.
    if ends.len() < size {
        return Vec::new();
    }
    let mut all = Vec::new();
    for (i, &first) in ends.iter().enumerate() {
        for rest in groups(&ends[i + 1..], size - 1) {
            all.push(std::iter::once(first).chain(rest).collect());
        }
    }
    all
}

/// Whether the kernel settled the ends in this way.
fn call<K: Corners>(kernel: &mut K, way: Way, ends: &[End]) -> Result<bool, K::Error> {
    match (way, ends) {
        (Way::Corner, _) => kernel.corner(ends).map(|()| true),
        (Way::Mitre, &[a, b]) => kernel.mitre(a, b).map(|()| true),
        (Way::Patch, &[a, b]) => kernel.patch(a, b).map(|()| true),
        (Way::JoinSmoothly, &[a, b]) => kernel.join_smoothly(a, b),
        (Way::CloseOnFace, &[end]) => kernel.close_on_face(end).map(|()| true),
        (Way::CloseAtRim, &[end]) => kernel.close_at_rim(end),
        (Way::ClosePoint, &[end]) => kernel.close_point(end).map(|()| true),
        _ => Ok(false),
    }
}
