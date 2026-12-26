//! The regions curves part a plane into, written in a clean room from a requirement card
//! (2026-12-24).

mod regions;
#[cfg(test)]
mod tests;
pub use regions::cells;

pub type P2 = [f64; 2];

/// A piece of a curve in the plane, from its start to its end.
pub struct Arc<'a> {
    /// Points along it, first to last, two at least. Between them the curve strays from the straight line by up to `sag`.
    pub line: &'a [P2],
    /// How far the curve may stray from its `line` between the points: 0 for a straight line. Estimated on the safe side, seldom exceeded a little.
    pub sag: f64,
    /// The vertices at its start and its end, by number.
    pub ends: [usize; 2],
    /// From its start, and from its end, to a point a little way along it (about 1e-4 of `size`, or a quarter of the arc if that is less).
    /// Of any length; zero if not known.
    pub leave: [P2; 2],
    /// Arcs of the same number are pieces of one edge over the same stretch.
    pub edge: usize,
}

/// The point of arc `.0` at the fraction `.1` of its parameter range (0 its start, 1 its end), exact to rounding; `None` where not known.
pub type Exact<'a> = &'a dyn Fn(usize, f64) -> Option<P2>;

#[derive(Clone, Copy, Debug)]
pub struct Setting {
    /// What tolerances go by, 1 at least. Not the extent of the figure, which may be far smaller or larger, and much longer one way than the other.
    pub size: f64,
    /// Whether arcs that part nothing are wanted too.
    pub slits: bool,
}

/// A region of the plane.
#[derive(Clone, Debug, PartialEq)]
pub struct Cell {
    /// Its boundary: the outer loop, then the holes. Each loop lists arcs one after the other, `true` for an arc run from start to end.
    pub loops: Vec<Vec<(usize, bool)>>,
    /// Each loop's points, those of its arcs' `line`s unchanged and in order, one point where two arcs join, the first again at the end.
    pub outlines: Vec<Vec<P2>>,
}
