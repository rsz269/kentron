//! kentron: a CAD kernel.
//!
//! Modules, from the bottom up:
//!
//! * [`math`]: points, vectors, directions, axes, frames, matrices, transformations.
//! * [`tolerance`]: default tolerances for geometric comparisons.
//! * [`geometry`]: curves and surfaces as plain values.
//! * [`mesh`]: polygonal approximations.
//! * [`topo`]: the boundary representation, stored in a [`topo::Model`] arena.
//! * Modeling, on a model: [`make`] (vertices, edges, wires, faces), [`primitives`]
//!   (boxes, cylinders, ...), [`sweep`] (extrusion, revolution), [`loft`] (shells and solids
//!   through sections), [`offset`] (offset wires and shapes, thick solids), [`boolean`] (union, difference,
//!   intersection), [`sew`] (joining faces into shells), [`blend`] (fillets), [`draft`] (draft
//!   angles), [`feature`] (bosses and pockets), [`convert`], [`modify`] (transforming shapes).
//! * Analysis: [`properties`] (length, area, volume, bounding box), [`validity`]; repair:
//!   [`heal`].
//! * [`meshing`]: triangulation; [`io`]: reading and writing shapes.
//!
//! # Conventions
//!
//! * Small value types (`Point`, `Direction`, `Frame`, `Line`, ...) are `Copy`.
//! * Constructors that can fail on input return `Option` (`Direction::try_new`), with a
//!   panicking variant for inputs known to be valid (`Direction::new`).
//! * Everything movable implements [`math::Transformable`] (or `Transformable2`).
//! * Operations that can fail return [`Result`] with the crate's [`Error`].
//! * No reference counting: shared data lives in a [`topo::Model`] and is referenced
//!   by typed ids. See [`topo`] for the rationale.

// Shim parameters and fields are unused until implemented.
#![allow(unused_variables, dead_code)]

pub mod blend;
pub mod boolean;
pub mod constraints;
pub mod convert;
pub mod distance;
pub mod defeature;
pub mod divide;
pub mod draft;
pub mod feature;
pub mod fill;
mod error;
pub mod geometry;
pub mod hashing;
pub mod heal;
pub mod helix;
pub mod hidden_lines;
pub mod io;
pub mod loft;
pub mod make;
pub mod offset;
pub mod math;
pub mod parallel;
pub mod mesh;
pub mod meshing;
pub mod modify;
pub mod primitives;
pub mod project;
pub mod properties;
pub mod raycast;
pub mod sew;
pub mod sweep;
#[cfg(feature = "text")]
pub mod text;
pub mod tolerance;
pub mod topo;
pub(crate) mod pieces;
pub mod unify;
pub mod validity;
pub mod voxels;

pub use error::{Error, Result};
