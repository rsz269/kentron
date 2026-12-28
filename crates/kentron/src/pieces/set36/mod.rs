//! The default X axis, derivatives of offset curves and of splines at their knots,
//! normals at singular points, the nearest item of a tree of boxes and the roots of
//! a quadratic, written in a clean room from requirement cards (2026-12-23).

mod default_axis;
mod offset_jet;
mod piecewise_jet;
mod quadratic;
mod surface_normal;
mod tree_search;
mod vector;

pub use default_axis::default_x;
pub use offset_jet::offset_curve_jet;
pub use piecewise_jet::{one_sided_jet, PiecewiseCurve};
pub use quadratic::quadratic_roots;
pub use surface_normal::{limit_normal, LocalSurface};
#[cfg(test)]
pub use tree_search::{nearest, Node, Tree};

pub type P3 = [f64; 3];

#[cfg(test)]
mod tests;
