//! Checked access to the attributes of a STEP instance, whichever way it is written.
//!
//! ISO 10303-21 writes an instance either as one record holding every attribute, inherited
//! ones first (internal mapping), or as one record per type, each holding only what that
//! type adds (external mapping). A `Slot` says where an attribute is in both.

use super::{ReaderOps, Record, Value};

/// Where an attribute is.
pub(crate) struct Slot {
    /// The type declaring it.
    part: &'static str,
    /// Its place among the attributes that type declares.
    own: usize,
    /// Its place in the single record of a simple instance.
    flat: usize,
    /// Its name in the schema.
    name: &'static str,
}

const fn slot(part: &'static str, own: usize, flat: usize, name: &'static str) -> Slot {
    Slot { part, own, flat, name }
}

pub(crate) const SOLID_OUTER: Slot = slot("MANIFOLD_SOLID_BREP", 0, 1, "outer");
pub(crate) const SOLID_VOIDS: Slot = slot("BREP_WITH_VOIDS", 0, 2, "voids");
pub(crate) const WIREFRAME_SETS: Slot =
    slot("EDGE_BASED_WIREFRAME_MODEL", 0, 1, "ebwm_boundary");
pub(crate) const EDGE_SET_EDGES: Slot = slot("CONNECTED_EDGE_SET", 0, 1, "ces_edges");
pub(crate) const MODEL_SHELLS: Slot = slot("SHELL_BASED_SURFACE_MODEL", 0, 1, "sbsm_boundary");
pub(crate) const SET_ELEMENTS: Slot = slot("GEOMETRIC_SET", 0, 1, "elements");

pub(crate) const SHELL_FACES: Slot = slot("CONNECTED_FACE_SET", 0, 1, "cfs_faces");
pub(crate) const ORIENTED_SHELL_ELEMENT: Slot =
    slot("ORIENTED_CLOSED_SHELL", 0, 2, "closed_shell_element");
pub(crate) const ORIENTED_SHELL_SENSE: Slot = slot("ORIENTED_CLOSED_SHELL", 1, 3, "orientation");

pub(crate) const FACE_BOUNDS: Slot = slot("FACE", 0, 1, "bounds");
pub(crate) const FACE_GEOMETRY: Slot = slot("FACE_SURFACE", 0, 2, "face_geometry");
pub(crate) const FACE_SENSE: Slot = slot("FACE_SURFACE", 1, 3, "same_sense");
pub(crate) const BOUND_LOOP: Slot = slot("FACE_BOUND", 0, 1, "bound");
pub(crate) const BOUND_SENSE: Slot = slot("FACE_BOUND", 1, 2, "orientation");
pub(crate) const LOOP_EDGES: Slot = slot("PATH", 0, 1, "edge_list");
pub(crate) const LOOP_VERTEX: Slot = slot("VERTEX_LOOP", 0, 1, "loop_vertex");

pub(crate) const ORIENTED_EDGE_ELEMENT: Slot = slot("ORIENTED_EDGE", 0, 3, "edge_element");
pub(crate) const ORIENTED_EDGE_SENSE: Slot = slot("ORIENTED_EDGE", 1, 4, "orientation");
pub(crate) const EDGE_START: Slot = slot("EDGE", 0, 1, "edge_start");
pub(crate) const EDGE_END: Slot = slot("EDGE", 1, 2, "edge_end");
pub(crate) const EDGE_GEOMETRY: Slot = slot("EDGE_CURVE", 0, 3, "edge_geometry");
pub(crate) const EDGE_SENSE: Slot = slot("EDGE_CURVE", 1, 4, "same_sense");

pub(crate) const COMPOSITE_SEGMENTS: Slot = slot("COMPOSITE_CURVE", 0, 1, "segments");
// A segment is a founded_item, not a representation_item: it has no name before these.
pub(crate) const SEGMENT_SENSE: Slot = slot("COMPOSITE_CURVE_SEGMENT", 1, 1, "same_sense");
pub(crate) const SEGMENT_PARENT: Slot = slot("COMPOSITE_CURVE_SEGMENT", 2, 2, "parent_curve");

pub(crate) const BOUNDED_BASIS: Slot = slot("CURVE_BOUNDED_SURFACE", 0, 1, "basis_surface");
pub(crate) const BOUNDED_BOUNDARIES: Slot = slot("CURVE_BOUNDED_SURFACE", 1, 2, "boundaries");

pub(crate) const TRIMMED_BASIS: Slot = slot("TRIMMED_CURVE", 0, 1, "basis_curve");
pub(crate) const SURFACE_CURVE_GEOMETRY: Slot =
    slot("SURFACE_CURVE", 1, 2, "associated_geometry");
pub(crate) const PCURVE_SURFACE: Slot = slot("PCURVE", 0, 1, "basis_surface");

/// An instance of the file, with its number for messages.
pub(crate) struct Instance {
    id: usize,
    records: Vec<Record>,
}

impl Instance {
    pub(crate) fn load(ops: &dyn ReaderOps, id: usize) -> Result<Self, String> {
        match ops.records(id) {
            None => Err(format!("#{id}: no such instance")),
            Some(records) if records.is_empty() => Err(format!("#{id}: instance has no type")),
            Some(records) => Ok(Instance { id, records }),
        }
    }

    /// The number and type(s), for messages.
    pub(crate) fn label(&self) -> String {
        format!("#{} {}", self.id, self.types())
    }

    /// Its type, or its types joined by `+`.
    pub(crate) fn types(&self) -> String {
        let types: Vec<&str> = self.records.iter().map(|(name, _)| name.as_str()).collect();
        types.join("+")
    }

    /// Whether one of its records is of one of these types.
    pub(crate) fn is_a(&self, types: &[&str]) -> bool {
        self.records
            .iter()
            .any(|(name, _)| types.contains(&name.as_str()))
    }

    pub(crate) fn expect(&self, types: &[&str]) -> Result<(), String> {
        if self.is_a(types) {
            Ok(())
        } else {
            Err(format!("{}: expected {}", self.label(), types.join(" or ")))
        }
    }

    pub(crate) fn reference(&self, slot: &Slot) -> Result<usize, String> {
        match self.value(slot)? {
            Value::Reference(id) => Ok(*id),
            other => Err(self.wrong(slot, "a reference", other)),
        }
    }

    pub(crate) fn boolean(&self, slot: &Slot) -> Result<bool, String> {
        let value = self.value(slot)?;
        match value {
            Value::Enumeration(name) if name == "T" => Ok(true),
            Value::Enumeration(name) if name == "F" => Ok(false),
            other => Err(self.wrong(slot, "a boolean", other)),
        }
    }

    /// A list of references, possibly empty.
    pub(crate) fn references(&self, slot: &Slot) -> Result<Vec<usize>, String> {
        let items = match self.value(slot)? {
            Value::List(items) => items,
            other => return Err(self.wrong(slot, "a list", other)),
        };
        items
            .iter()
            .map(|item| match item {
                Value::Reference(id) => Ok(*id),
                other => Err(self.wrong(slot, "a list of references", other)),
            })
            .collect()
    }

    /// A list of references the schema wants at least one of.
    pub(crate) fn some_references(&self, slot: &Slot) -> Result<Vec<usize>, String> {
        let ids = self.references(slot)?;
        if ids.is_empty() {
            return Err(format!("{}: {} is empty", self.label(), slot.name));
        }
        Ok(ids)
    }

    fn value(&self, slot: &Slot) -> Result<&Value, String> {
        let found = match self.records.as_slice() {
            [(_, all)] => all.get(slot.flat),
            parts => parts
                .iter()
                .find(|(name, _)| name == slot.part)
                .ok_or_else(|| format!("{}: no {} record", self.label(), slot.part))?
                .1
                .get(slot.own),
        };
        found.ok_or_else(|| format!("{}: attribute {} is missing", self.label(), slot.name))
    }

    fn wrong(&self, slot: &Slot, wanted: &str, found: &Value) -> String {
        let kind = match found {
            Value::Reference(id) => format!("#{id}"),
            Value::Str(_) => "a string".to_string(),
            Value::Integer(_) => "an integer".to_string(),
            Value::Real(_) => "a real".to_string(),
            Value::Enumeration(name) => format!(".{name}."),
            Value::List(_) => "a list".to_string(),
            Value::Typed(name, _) => format!("a typed value {name}"),
            Value::Unset => "$".to_string(),
            Value::Derived => "*".to_string(),
        };
        format!("{}: {} should be {wanted}, found {kind}", self.label(), slot.name)
    }
}
