//! Curves through points, B-spline basis functions, mesh deviations relative to size, the
//! smoothness of offsets, carrying a patch on past its end, opening a closed guide and closing
//! the ends of rounds, written in a clean room from requirement cards (2026-12-24).

mod corners;
mod curves_through_points;
mod guide;
mod small_geometry;
#[cfg(test)]
mod tests;

pub use corners::close_corners;
#[cfg(test)]
pub use corners::Way;
pub use curves_through_points::{curve_through, curve_with_tangents, curves_through, Spline};
pub use guide::open_guide;
#[cfg(test)]
pub use guide::Trouble;
pub use small_geometry::{basis, extended, offset_smoothness, relative_deflections, Smoothness};

pub type P3 = [f64; 3];

/// Points closer than this are the same point.
pub const LINEAR: f64 = 1e-7;

/// A clamped B-spline in one parameter whose poles are rows of homogeneous points: `poles[i]` holds
/// (x w, y w, z w, w) for each point of row i. `knots` lists every knot as often as it counts.
#[derive(Clone, Debug, PartialEq)]
pub struct Rows {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub poles: Vec<Vec<f64>>,
}

/// A piece of a chain, a curve over the range of its `Run`.
pub trait Piece {
    fn point(&self, t: f64) -> P3;
    /// The derivative of the curve, whichever way the chain runs it.
    fn derivative(&self, t: f64) -> P3;
    /// The parameters strictly inside its range where the distance from `p` has a local minimum, with that distance.
    fn nearest(&self, p: P3) -> Vec<(f64, f64)>;
}

/// How the chain runs a piece: from `first` to `last`, or back if `reversed` (`first < last` always).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Run {
    pub first: f64,
    pub last: f64,
    pub reversed: bool,
}

/// A part of piece `piece`, over `lo < hi`, run from `hi` to `lo` if `reversed`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stretch {
    pub piece: usize,
    pub lo: f64,
    pub hi: f64,
    pub reversed: bool,
}

/// An end of a round.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct End {
    pub round: usize,
    /// 0 its start, 1 its end.
    pub side: usize,
    /// The vertex it comes to.
    pub vertex: usize,
    /// Whether the round has narrowed to a point by there.
    pub vanishes: bool,
}

/// What the kernel can do with the ends at one vertex. In no particular order. Each says what it needs; it fails where
/// that is not so. An `Err` leaves nothing behind.
pub trait Corners {
    type Error;
    /// One face between the ends given, three or more, every two neighbours of which share a face of the solid.
    fn corner(&mut self, ends: &[End]) -> Result<(), Self::Error>;
    /// The two rounds carried on until they meet. Needs a corner between their edges and a face they share.
    fn mitre(&mut self, a: End, b: End) -> Result<(), Self::Error>;
    /// A face filling a hole between two rounds that share a face. Less exact than the others.
    fn patch(&mut self, a: End, b: End) -> Result<(), Self::Error>;
    /// The two rounds joined, their edges running on into each other. `Ok(false)`: the edges have a corner.
    fn join_smoothly(&mut self, a: End, b: End) -> Result<bool, Self::Error>;
    /// The round runs out on the face that crosses its end. Needs a vertex to which no other round comes.
    fn close_on_face(&mut self, end: End) -> Result<(), Self::Error>;
    /// The round ends at the rim of an open sheet. `Ok(false)`: there is no rim there.
    fn close_at_rim(&mut self, end: End) -> Result<bool, Self::Error>;
    /// The round ends in the point to which it has narrowed. Needs `end.vanishes`.
    fn close_point(&mut self, end: End) -> Result<(), Self::Error>;
}
