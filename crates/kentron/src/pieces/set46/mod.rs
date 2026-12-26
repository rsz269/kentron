//! Which stretches of the curves two surfaces meet in are wanted as new edges, written in a clean
//! room from a requirement card (2026-12-24).

pub type P3 = [f64; 3];

/// A curve in space, over the parameters `range`.
pub trait Curve: Sync {
    fn range(&self) -> (f64, f64);
    /// Whether its end is its start; `point` then takes any parameter, going round.
    fn closed(&self) -> bool;
    fn point(&self, t: f64) -> P3;
    /// The parameter in `range` of its point nearest to `p`, and the distance. Dearer than `point` by ten to a hundred times.
    fn nearest(&self, p: P3) -> (f64, f64);
    /// A box sure to hold it: least and greatest coordinates.
    fn bounds(&self) -> (P3, P3);
    /// Points of it already computed, with their parameters, ascending, the range's two ends among them; empty for a curve that bends evenly (a line, a circle, an ellipse).
    /// Between neighbours it bends gently, but for noise; a corner is at one of them. Up to some thousands. Free to ask for; `point` at the same parameter may differ from them by the noise.
    fn laid(&self) -> &[(f64, P3)];
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Inside,
    /// Within `Setting::tolerance` of the face's boundary.
    Boundary,
    Outside,
}

/// The two faces, numbered 0 and 1.
pub trait Faces: Sync {
    /// Where the point `p` of meeting curve `curve`, at its parameter `t`, is in a face. About as dear as `Curve::nearest`, more for a face with many edges.
    fn side(&self, face: usize, curve: usize, t: f64, p: P3) -> Side;
    /// For a point `side` finds on the boundary: on which side it is, as finely as numbers allow. For a point on an edge itself either answer may come,
    /// by rounding. `None` where it cannot be told. Dear.
    fn fine_side(&self, face: usize, p: P3) -> Option<Side>;
    /// How far from the true meeting curve a point near `p` may be with both surfaces still within tolerance of it:
    /// some ten times the tolerance where they cross squarely (more with inaccurate edges), far more where they are nearly tangent,
    /// at most a thousandth of the faces' size.
    fn blur(&self, p: P3) -> f64;
}

/// A point already known: a vertex.
#[derive(Clone, Copy, Debug)]
pub struct Known {
    pub place: P3,
    /// A meeting curve this near `place` passes the vertex.
    pub sure: f64,
    /// A meeting curve farther than this from `place` does not. Not below `sure`.
    pub slack: f64,
    /// Round this vertex the two faces are within tolerance of each other up to this distance; 0 for most.
    pub merged: f64,
}

/// An edge already there.
pub struct Edge<'a> {
    pub curve: &'a dyn Curve,
    /// The known points on it, its ends among them, by number.
    pub on: &'a [usize],
    /// For each face, whether the edge bounds it.
    pub bounds: [bool; 2],
    /// For each face, whether the edge lies on its surface all along without bounding it (an edge inside the face too).
    pub lies: [bool; 2],
}

/// A curve the two surfaces meet in.
pub struct Meeting<'a> {
    pub curve: &'a dyn Curve,
    /// Known points already found on it, with the parameter there.
    pub met: &'a [(f64, usize)],
    /// Known points that are not on it, however near.
    pub not_on: &'a [usize],
    /// Known points where the two surfaces touch and cross, near which this curve is only roughly known: how far off it may be there.
    pub rough: &'a [(usize, f64)],
}

#[derive(Clone, Copy, Debug)]
pub struct Setting {
    /// Points nearer than this are the same.
    pub tolerance: f64,
    /// How near an edge through both its ends a stretch keeps if it is that edge over again; 0 where that does not arise.
    pub beside: f64,
}

/// A stretch of a meeting curve, `from.0 < to.0`; on a closed curve `to.0` may be past the range's end by up to a period.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stretch {
    pub curve: usize,
    /// Its ends: the parameter and the known point there. `None` at both ends: a closed curve taken whole.
    pub from: (f64, Option<usize>),
    pub to: (f64, Option<usize>),
}

#[cfg(test)]
mod tests;
mod boxes;
mod new_edges;
mod trace;

pub use new_edges::stretches;
