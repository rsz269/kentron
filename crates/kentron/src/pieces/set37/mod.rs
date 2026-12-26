//! What a sweep needs of its path and its profile: the moving frame of a curve with its limits,
//! edges run end to end as one path, where on a path a profile stands and how it is turned
//! and moved there, and the corners of a planar spline. Written in a clean room from
//! requirement cards (2026-12-23).

mod guide_chain;
mod level_tangent;
mod local;
mod moving_frame;
mod outline;
mod placement;
mod search;
mod stand;
mod tangent_jumps;
mod vector;

pub use guide_chain::{guide_chain, GuideChain, PieceCurve, RunPiece};
pub use level_tangent::level_tangent;
pub use moving_frame::{frame_at, Jet, Moving};
pub use outline::Profile;
pub use placement::{place, profile_plane};
pub use stand::{stand, PathPiece};
pub use tangent_jumps::tangent_jumps;

pub type P3 = [f64; 3];

/// Points closer than this are the same point.
const LINEAR: f64 = 1e-7;

/// Directions closer than this (radians) are parallel.
const ANGULAR: f64 = 1e-12;
