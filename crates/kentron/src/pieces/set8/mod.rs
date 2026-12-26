//! A cyclic tridiagonal solve, constant curve speeds, STEP products, contexts and validation
//! properties, written in a clean room from behavioural requirements (2026-12-21).

use std::collections::HashMap;

#[cfg(test)]
mod exchange;
mod numbers;
mod step_write;

pub type P3 = [f64; 3];

// ---------------------------------------------------------------------------------------
// X. Numbers
// ---------------------------------------------------------------------------------------

/// X1. Solves the cyclic tridiagonal system of size n = `diagonal.len()` (≥ 1) whose row
/// `i` is `below[i]·x[i−1] + diagonal[i]·x[i] + above[i]·x[i+1] = rhs[i]`, indices taken
/// modulo n (so row 0's `below` multiplies `x[n−1]`, row n−1's `above` multiplies `x[0]`;
/// for n = 1 and n = 2 the terms that fall on the same unknown add up). Three right-hand
/// sides at once (one per coordinate). In O(n). `None` where the system is singular (or so
/// nearly that the solution is not finite).
pub fn solve_cyclic_tridiagonal(below: &[f64], diagonal: &[f64], above: &[f64], rhs: Vec<P3>) -> Option<Vec<P3>> {
    numbers::solve_cyclic_tridiagonal(below, diagonal, above, rhs)
}

/// A curve, as far as X2 needs it.
pub enum SpeedCurve {
    /// `origin + t·direction`.
    Line { direction: P3 },
    /// A circle of the radius, parametrised by angle.
    Circle { radius: f64 },
    /// A B-spline or Bézier curve: degree, poles, weights (`None` if polynomial), and its
    /// parameter range.
    Spline { degree: usize, poles: Vec<P3>, weights: Option<Vec<f64>>, range: (f64, f64) },
    /// Any other curve.
    Other,
}

/// X2. The curve's speed `|C′(t)|` where it is the same at every parameter and known
/// without evaluating: a line's, a circle's, and a spline of exactly two poles that is
/// polynomial or whose two weights are equal (a straight segment run at constant speed
/// over its range). `None` otherwise (and for a zero-length range).
pub fn constant_speed(curve: &SpeedCurve) -> Option<f64> {
    numbers::constant_speed(curve)
}

// ---------------------------------------------------------------------------------------
// Y. STEP files (ISO 10303-21 instances, AP214)
// ---------------------------------------------------------------------------------------
//
// Writing: each entity instance is a string in exchange-file syntax (`NAME(args)`, a
// complex instance as `( A(..) B(..) )`, references `#n`, strings quoted with '', reals
// with a decimal point, unset `$`), added through `add`, which stores it and returns its
// number. Values as the CAx-IF recommended practices have them.

/// A length unit: SI (with its prefix, e.g. `Some(".MILLI.")`, `None` for plain metres) or
/// defined as a number of millimetres, with its name (e.g. "INCH", 25.4).
pub enum Unit {
    Si(Option<&'static str>),
    Converted { name: &'static str, millimetres: f64 },
}

/// What Y1 wrote.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Context {
    /// The geometric representation context.
    pub context: usize,
    /// Its length unit.
    pub length: usize,
}

/// Y1. The geometric representation context of the file's shapes: three-dimensional, with
/// global units (`unit` for length, radians for plane angles, steradians for solid
/// angles) and a global uncertainty of 1e-7 in that length unit (as distance accuracy).
pub fn geometric_context(add: &mut dyn FnMut(String) -> usize, unit: &Unit) -> Context {
    step_write::geometric_context(add, unit)
}

/// A product's (or occurrence's) geometric validation properties, in the file's units.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Validation {
    pub centroid: Option<P3>,
    pub volume: Option<f64>,
    pub area: Option<f64>,
}

/// Y2. The validation properties `v` of the product definition shape `of`, by the
/// recommended practice for geometric validation properties: nothing where `v` has none;
/// else, for each given value, a property definition whose name contains "validation"
/// (any case; e.g. 'geometric validation property'), with `of` its third argument, and a
/// property definition representation relating it (first argument) to a representation
/// (second) whose second argument is the list of its items (its third the `context`):
/// the centroid a `CARTESIAN_POINT` (its second argument the coordinates), the volume and
/// area a `MEASURE_REPRESENTATION_ITEM` whose second argument is the typed value
/// `VOLUME_MEASURE(x)` / `AREA_MEASURE(x)` and third its unit (cubic and square of the
/// `length` unit, as derived units).
pub fn validation(add: &mut dyn FnMut(String) -> usize, v: &Validation, of: usize, context: Context) {
    step_write::validation(add, v, of, context)
}

/// A placement: origin, z axis, x axis (unit, perpendicular).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub origin: P3,
    pub z: P3,
    pub x: P3,
}

/// A product to write (a node of an assembly tree).
pub struct ProductNode {
    /// The kernel's handle for the node (pass it back to `ProductOut`).
    pub id: usize,
    /// The product's name (also its occurrence's, in its parent).
    pub name: String,
    /// A key for the product the node was read as: nodes of the same key are one product,
    /// written once however often it occurs; `None`: written for this node alone.
    pub definition: Option<usize>,
    /// Whether the product has a shape of its own (beyond its children).
    pub has_shape: bool,
    /// The colour of all its bodies, and its opacity if not opaque.
    pub color: Option<P3>,
    pub alpha: Option<f64>,
    /// The layer all its bodies are on.
    pub layer: Option<String>,
    pub has_material: bool,
    pub validation: Validation,
    /// Where it sits in its parent.
    pub placement: Frame,
    /// The occurrence's own validation properties and colour (red, green, blue, opacity),
    /// in its parent.
    pub occurrence_validation: Validation,
    pub occurrence_color: Option<[f64; 4]>,
    pub children: Vec<ProductNode>,
}

/// The kernel's side of Y3.
pub trait ProductOut {
    fn add(&mut self, line: String) -> usize;
    /// A string's contents escaped for a STEP string (without the quotes).
    fn escape(&self, text: &str) -> String;
    /// The geometric context (Y1, written on the first call).
    fn context(&mut self) -> Context;
    /// An `AXIS2_PLACEMENT_3D` of the frame.
    fn axis(&mut self, frame: &Frame) -> usize;
    /// Writes node `id`'s own shape: its body items (manifold solid B-reps, shell-based
    /// surface models) in order, each with whether it is a shell model. Faces and edges
    /// with colours of their own get styled items as they are written: see `face_styles`.
    fn bodies(&mut self, id: usize) -> Vec<(usize, bool)>;
    /// The styled items written for the faces and edges since the last call.
    fn face_styles(&mut self) -> Vec<usize>;
    /// A `STYLED_ITEM` giving `item` the colour (with its opacity if not opaque).
    fn style(&mut self, item: usize, rgb: P3, alpha: Option<f64>) -> usize;
    /// A surface style usage of the colour (for `PRESENTATION_STYLE_BY_CONTEXT`).
    fn surface_usage(&mut self, rgb: P3, alpha: Option<f64>) -> usize;
    /// Puts the item on the layer.
    fn layer(&mut self, name: &str, item: usize);
    /// Writes node `id`'s material for its product definition shape.
    fn material(&mut self, id: usize, definition_shape: usize);
}

/// Y3. Writes `node`'s product and, recursively, its children's, by the recommended
/// practice for assembly structure, with the product context and product definition
/// context given. Returns the product definition and the product's shape representation.
///
/// - Product, with its category 'part', its definition formation, its product definition
///   ('design'), its product definition shape; material (`material`) and validation
///   properties (Y2) on that definition shape.
/// - Shape representation: items the world frame's axis, then the bodies (each styled with
///   `color` and put on `layer` where given), then one axis per child (its placement in
///   this product). An `ADVANCED_BREP_SHAPE_REPRESENTATION` where the product has its own
///   shape, no shell models and no children; else a `SHAPE_REPRESENTATION`. Related to the
///   definition shape by a shape definition representation. The styled items (bodies' and
///   `face_styles`) gathered in one `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION`
///   where there are any.
/// - Each child (in order): its product (recursively, or the one already written for its
///   `definition`); the transformation from the world axis to its axis; the relation of
///   its shape representation to this one with that transformation (a complex instance of
///   representation relationship, with transformation, and shape representation
///   relationship); a next assembly usage occurrence (id its position 1, 2, ..., name the
///   child's name) from this definition to the child's; the occurrence's product definition
///   shape; the context dependent shape representation tying the two; the occurrence's
///   validation properties on that definition shape. With an `occurrence_color`: the
///   child's bodies styled in the context of a shape representation of the occurrence (its
///   definition shape), an overriding colour per body, gathered in a presentation
///   representation (the CAx-IF practice "Assembly Instance Styling" 1.0, which later ones
///   replaced but readers know).
pub fn product(out: &mut dyn ProductOut, node: &ProductNode, product_context: usize, definition_context: usize) -> (usize, usize) {
    step_write::product(out, node, product_context, definition_context)
}

/// Y5. [`product`] for several root nodes, in order: products shared by `definition` key
/// written once across all of them, product ids unique across all of them. Returns each
/// root's product definition and shape representation.
pub fn products(out: &mut dyn ProductOut, roots: &[ProductNode], product_context: usize, definition_context: usize) -> Vec<(usize, usize)> {
    step_write::products(out, roots, product_context, definition_context)
}

/// What part of a product's shape a mark is on.
pub enum MarkTarget {
    /// A solid, shell or compound as a whole (its own key).
    Whole(u64),
    /// Faces or edges (keys): a face's or edge's own, a wire's edges, other shapes' faces.
    Parts(Vec<u64>),
}

/// A name, colour (red, green, blue, opacity) and layer given to part of a shape.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mark {
    pub name: Option<String>,
    pub color: Option<[f64; 4]>,
    pub layer: Option<String>,
}

/// Y4. Marks given in order, merged by key: the wholes', and the faces' and edges'. Where
/// several marks reach a key, each of name, colour and layer is the last one given.
pub fn merged_marks(marks: &[(MarkTarget, Mark)]) -> (HashMap<u64, Mark>, HashMap<u64, Mark>) {
    step_write::merged_marks(marks)
}
