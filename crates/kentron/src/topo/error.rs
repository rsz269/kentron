//! The error type of every fallible operation.

use std::fmt;

use crate::topo::ids::{AnyId, Kind, TypedId};

/// Why an operation was refused. No operation panics on bad input; it returns one of these
/// and leaves the model unchanged (operations validate before they mutate).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    /// The id names no live entity: it was never issued by this model, or its entity has
    /// been reclaimed (its slot generation moved on).
    Stale(AnyId),
    /// The id was issued by another model.
    ForeignId(AnyId),
    /// An id of the wrong kind was given.
    WrongKind { expected: Kind, found: Kind },
    /// A loop or edge use already belongs to a face or loop; these have exactly one owner.
    AlreadyOwned(AnyId),
    /// The same exclusive child was listed twice.
    Duplicate(AnyId),
    /// A numeric value was out of range (tolerance, parameter range, point coordinates)
    /// or an edge's vertices contradict its curve.
    InvalidValue(&'static str),
    /// The operation does not apply to this kind of entity or reference.
    NotAllowed(&'static str),
    /// The edit would make a compound contain itself.
    WouldCreateCycle,
    /// A child position was outside the parent's child list.
    IndexOutOfRange { index: usize, len: usize },
    /// A placement or transform was not rigid (orthonormal rotation to
    /// `RIGID_TOLERANCE`, positive determinant, finite entries).
    NotRigid,
    /// The arena of this kind already holds 2^32 - 1 slots.
    CapacityExceeded(Kind),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Stale(id) => write!(f, "{} names no live entity", id),
            Error::ForeignId(id) => write!(f, "{} was issued by another model", id),
            Error::WrongKind { expected, found } => write!(f, "expected a {:?}, found a {:?}", expected, found),
            Error::AlreadyOwned(id) => write!(f, "{} already belongs to another owner", id),
            Error::Duplicate(id) => write!(f, "{} is listed twice", id),
            Error::InvalidValue(why) => write!(f, "invalid value: {}", why),
            Error::NotAllowed(why) => write!(f, "not allowed: {}", why),
            Error::WouldCreateCycle => write!(f, "a compound would contain itself"),
            Error::IndexOutOfRange { index, len } => write!(f, "index {} out of range for {} children", index, len),
            Error::NotRigid => write!(f, "transform is not rigid"),
            Error::CapacityExceeded(kind) => write!(f, "too many {:?} entities", kind),
        }
    }
}

impl std::error::Error for Error {}

/// Result alias used throughout the crate.
pub type Result<T> = std::result::Result<T, Error>;

/// Converts an untyped id to a typed one, or reports the kind mismatch.
pub(crate) fn typed<I: TypedId>(id: AnyId) -> Result<I> {
    I::from_any(id).ok_or(Error::WrongKind { expected: I::KIND, found: id.kind() })
}
