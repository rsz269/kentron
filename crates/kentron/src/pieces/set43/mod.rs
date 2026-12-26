//! Ordering and pairing the edges of a loft's sections, setting lines of text, and pieces of a STEP
//! reader (elements of geometric sets, tessellated bodies, names), written in a clean room
//! from behavioural requirements (2026-12-24).

mod pairing;
mod section_path;
mod set_text;
mod step_reader;
#[cfg(test)]
mod step_reader_tests;

pub use super::set11::{Curve, Shape, Surface};
pub use pairing::{pairing, Joint, Outline, Pairing};
pub use section_path::section_path;
#[cfg(feature = "text")]
pub use set_text::{set_text, Across, Font, Metrics, Up};
pub use step_reader::{occurrence_name, plan, product_name, set_element, Body, Gathering, Item};

pub type P3 = [f64; 3];

/// What an instance is by its type in the schema.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Point,
    /// Any curve but a composite one.
    Curve,
    CompositeCurve,
    /// A surface with edges of its own given in the file (`CURVE_BOUNDED_SURFACE`).
    CurveBoundedSurface,
    /// Any other surface.
    Surface,
    Other,
}

/// Errors are messages without the instance's number.
pub trait SetOps {
    fn kind(&self, id: usize) -> Kind;
    /// Its type's name in the file.
    fn type_name(&self, id: usize) -> String;
    /// Whether the geometry is three-dimensional (not in a surface's parameter plane).
    fn three_d(&self, id: usize) -> bool;
    fn curve(&mut self, id: usize) -> Result<Curve, String>;
    /// The parameter range the file gives the curve or that it has by itself; `None` if it has no end.
    fn curve_range(&mut self, id: usize, curve: Curve) -> Result<Option<(f64, f64)>, String>;
    fn surface(&mut self, id: usize) -> Result<Surface, String>;
    /// Whether the surface has an end in every direction (a sphere, a spline patch, a trimmed plane).
    fn finite(&self, surface: Surface) -> bool;
    /// An edge that belongs to nothing else.
    fn free_edge(&mut self, curve: Curve, range: (f64, f64), id: usize) -> Result<Shape, String>;
    fn free_vertex(&mut self, id: usize) -> Result<Shape, String>;
    /// The whole of a finite surface as a face.
    fn whole_face(&mut self, surface: Surface, id: usize) -> Result<Shape, String>;
    /// The face of a `CURVE_BOUNDED_SURFACE`.
    fn bounded_face(&mut self, id: usize) -> Result<Shape, String>;
    /// A composite curve's segments in order, each an edge turned the way the composite runs.
    fn segments(&mut self, id: usize) -> Result<Vec<Shape>, String>;
    /// `Err` where the edges do not join up in this order.
    fn wire(&mut self, edges: &[Shape], id: usize) -> Result<Shape, String>;
    /// Anything that is no point, curve or surface; `None` if it is no shape at all.
    fn other(&mut self, id: usize) -> Result<Option<Shape>, String>;
}
