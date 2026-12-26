//! Geometric constraint solving: placements of assembly parts, and the lines and arcs of a
//! sketch, that best satisfy constraints between them (CadQuery's `Assembly.solve` and
//! `Sketch.solve`), as CadQuery's solvers solve them: Newton steps for assemblies; for
//! sketches SLSQP, translated to Rust from NLopt's (which CadQuery runs; see the crate's
//! `THIRD-PARTY.md`).

pub mod assembly;
pub mod sketch;
mod dual;
mod least_squares;
mod newton;
pub(crate) mod slsqp;
mod sketch_costs;
