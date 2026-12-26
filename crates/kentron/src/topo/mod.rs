//! Boundary-representation topology for a CAD kernel.
//!
//! All topology of a model lives in one [`Model`]. Entities are stored in one arena per
//! kind and named by typed, generational ids ([`VertexId`], [`EdgeId`], ...). A reference
//! to an entity *as used by something* is a [`Ref`] (id + reversed flag + optional rigid
//! placement + embedded flag), or its typed form [`Child`] as stored by shells, solids and
//! solid groups. Ids carry the serial number of the model that issued them.
//!
//! See `DESIGN.md` next to this crate for the full design, invariants and the cost of
//! every operation; each public function also states its cost in its documentation.
//!
//! Module map:
//! * `ids`, `arena`        – typed generational ids and the per-kind arena.
//! * `entities`            – the entity records, `Ref`, `Child`, `Directed`.
//! * `model`               – storage, construction, queries.
//! * `local`               – local edits (setters, children, wires, reversal, meshes).
//! * `attrs`               – attributes of entities and of stored references.
//! * `traverse`            – listing below an entity, upward (ancestor) queries.
//! * `edit`                – copies (also from another model), replace/remove, transforms.
//! * `history`             – records of what came from what.
//! * `cache`               – per-entity derived-value cache with change detection.
//! * `gc`                  – reclamation of unreachable entities.
//! * `check`               – structural consistency check.

pub mod geometry;

mod arena;
mod attrs;
mod cache;
mod check;
mod edit;
mod entities;
mod error;
mod gc;
mod history;
mod ids;
mod local;
mod model;
mod traverse;
pub mod kernel;
pub use kernel::{child, fingerprint, memo, memo_any, Side};

#[cfg(test)]
mod tests;

pub use attrs::{AttrValue, Attributes, Rgba};
pub use cache::DerivedCache;
pub use check::Defect;
pub use edit::{Copied, CopiedFrom, Mode, Rewritten};
pub use entities::{
    is_rigid, Child, Compound, Directed, Edge, EdgeUse, Face, Loop, LoopRole, MeshPath, Ref, Shell, Solid,
    SolidGroup, Vertex, Wire, RIGID_TOLERANCE,
};
pub use error::{Error, Result};
pub use gc::Reclaimed;
pub use history::{History, Record, Relation, Step};
pub use ids::{
    AnyId, CompoundId, EdgeId, EdgeUseId, FaceId, Kind, LoopId, ShellId, SolidGroupId, SolidId, TypedId, VertexId,
    WireId,
};
pub use model::Model;
pub use traverse::AncestorIndex;
