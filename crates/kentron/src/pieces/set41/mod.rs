//! Small functions, written in a clean room from behavioural requirements (2026-12-23): a
//! real in a STEP file, an edge's range on a curve that closes.

mod forward_range;
mod write_real;

pub use forward_range::forward_range;
pub use write_real::write_real;
