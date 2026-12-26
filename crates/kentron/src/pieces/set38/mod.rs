//! Which edges of a loft's sections belong together, the Coons patch of four curves, and the
//! direction and rim samples a filling is made with, written in a clean room from requirement
//! cards (2026-12-23).

mod coons;
mod correspond;
mod facing;
mod rim_samples;
mod vector;

pub use coons::{coons, CoonsError, Spline};
pub use correspond::{correspond, Outline};
pub use facing::facing;
pub use rim_samples::rim_samples;

pub type P3 = [f64; 3];

/// Points closer than this are the same point.
const LINEAR: f64 = 1e-7;

/// How many times as long as alone a call timed in a test may take while the other tests keep
/// every core busy.
#[cfg(test)]
const BUSY: u128 = 10;
