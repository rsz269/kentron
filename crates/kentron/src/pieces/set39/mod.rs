//! How far a form feature is swept and which parts of the sweep are its body, and which parts
//! of a STEP assembly are kept in other files, written in a clean room from requirement cards
//! (2026-12-23).

mod external_references;
mod feature_extent;

pub use external_references::{external_files, StepFile, Value};
pub use feature_extent::{belongs, span, Extent, Mode, Surroundings};

/// Lengths closer than this are the same.
const LINEAR: f64 = 1e-7;
