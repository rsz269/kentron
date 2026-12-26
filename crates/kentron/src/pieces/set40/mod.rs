//! Small functions, written in a clean room from behavioural requirements (2026-12-23): a
//! repeated parameter, a trimmed range, directions where a surface bends alike all ways, a
//! loft's starts, what a boolean keeps, a sign change, IGES's normal, helices.

mod best_start;
mod helix;
mod kept;
mod level_directions;
mod revolved_normal;
mod trimmed_range;
mod wrap;
mod zero_between;

pub use best_start::best_start;
pub use helix::{helix, HelixOptions, HelixPart};
pub use kept::{kept, Part};
pub use level_directions::level_directions;
pub use revolved_normal::revolved_normal;
pub use trimmed_range::{trimmed_range};
pub use wrap::wrap;
pub use zero_between::zero_between;

pub type P3 = [f64; 3];

/// Points closer than this are the same point.
pub(crate) const LINEAR: f64 = 1e-7;

pub(crate) fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// The distance from `|x|` to the next larger floating-point number (to the next smaller one at the very largest).
pub(crate) fn spacing(x: f64) -> f64 {
    let size = x.abs();
    if size < f64::MAX {
        f64::from_bits(size.to_bits() + 1) - size
    } else {
        f64::MAX - f64::from_bits(f64::MAX.to_bits() - 1)
    }
}
