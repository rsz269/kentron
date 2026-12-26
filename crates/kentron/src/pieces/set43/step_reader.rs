//! Card c4: pieces of a STEP reader.

use super::{Kind, SetOps, Shape};
use std::collections::{HashMap, HashSet};

/// The shapes that show one element of a `GEOMETRIC_SET` or `GEOMETRIC_CURVE_SET`.
///
/// Empty for a two-dimensional item, for a curve or surface without end, and for what is no shape at all (a placement, say).
/// An error starts with the element's instance number and type, as in `#12 (CIRCLE): ...`.
pub fn set_element(ops: &mut dyn SetOps, id: usize) -> Result<Vec<Shape>, String> {
    element_shapes(ops, id).map_err(|message| format!("#{id} ({}): {message}", ops.type_name(id)))
}

fn element_shapes(ops: &mut dyn SetOps, id: usize) -> Result<Vec<Shape>, String> {
    let kind = ops.kind(id);
    // Whether a solid or a set is "three-dimensional geometry" is not a question `three_d` answers.
    if kind != Kind::Other && !ops.three_d(id) {
        return Ok(Vec::new());
    }
    match kind {
        Kind::Point => Ok(vec![ops.free_vertex(id)?]),
        Kind::Curve => {
            let curve = ops.curve(id)?;
            match ops.curve_range(id, curve)? {
                Some((start, end)) if start.is_nan() || end.is_nan() => Err("its parameter range is not a number".to_string()),
                Some((start, end)) if start.is_finite() && end.is_finite() => Ok(vec![ops.free_edge(curve, (start, end), id)?]),
                _ => Ok(Vec::new()),
            }
        }
        Kind::CompositeCurve => {
            let edges = ops.segments(id)?;
            if edges.is_empty() {
                return Err("it has no segments".to_string());
            }
            Ok(ops.wire(&edges, id).map_or(edges, |wire| vec![wire]))
        }
        Kind::CurveBoundedSurface => Ok(vec![ops.bounded_face(id)?]),
        Kind::Surface => {
            let surface = ops.surface(id)?;
            if ops.finite(surface) {
                Ok(vec![ops.whole_face(surface, id)?])
            } else {
                Ok(Vec::new())
            }
        }
        Kind::Other => Ok(ops.other(id)?.into_iter().collect()),
    }
}

/// The triangles the file gives for one face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Item {
    /// The exact face's number if linked and read.
    pub exact_face: Option<usize>,
}

/// The exact solid or shell that a tessellated one is linked to, if it was read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Body {
    Exact(usize),
    None,
}

/// The display mesh of an exact face.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FaceMesh {
    pub exact_face: usize,
    /// Indices of the items that make up the mesh, ascending, never empty.
    pub items: Vec<usize>,
}

/// What the faces outside the exact body are put into.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Gathering {
    Solid,
    Shell,
    /// They stand by themselves, or there are none.
    Neither,
}

/// What a tessellated solid or shell becomes.
///
/// The result consists of `body`, `added_exact_faces` and `new_faces`; `gathering` is about the last two only.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Plan {
    /// The exact body to use as it is.
    pub body: Option<usize>,
    /// The display meshes, one entry for each exact face that has items, whether in `body` or not.
    pub meshes: Vec<FaceMesh>,
    /// Exact faces that have a mesh and are not in `body`.
    pub added_exact_faces: Vec<usize>,
    /// Indices of the items that each become a triangle face; none where there is a `body`.
    pub new_faces: Vec<usize>,
    /// Indices of the items that become nothing: they name no exact face, and `body` already shows what they picture.
    pub unused_items: Vec<usize>,
    pub gathering: Gathering,
}

/// Decides what becomes of the triangles of a tessellated solid (`solid`) or shell. `faces_of` gives the faces of an exact body.
pub fn plan(body: Body, solid: bool, items: &[Item], faces_of: &dyn Fn(usize) -> Vec<usize>) -> Plan {
    let (body, body_faces) = match body {
        Body::Exact(number) => (Some(number), faces_of(number).into_iter().collect()),
        Body::None => (None, HashSet::new()),
    };

    let mut meshes: Vec<FaceMesh> = Vec::new();
    let mut mesh_of_face: HashMap<usize, usize> = HashMap::new();
    let mut unlinked = Vec::new();
    for (index, item) in items.iter().enumerate() {
        let Some(exact_face) = item.exact_face else {
            unlinked.push(index);
            continue;
        };
        let position = *mesh_of_face.entry(exact_face).or_insert(meshes.len());
        if position == meshes.len() {
            meshes.push(FaceMesh { exact_face, items: Vec::new() });
        }
        meshes[position].items.push(index);
    }

    let (new_faces, unused_items) = if body.is_some() { (Vec::new(), unlinked) } else { (unlinked, Vec::new()) };
    let added_exact_faces: Vec<usize> = meshes.iter().map(|mesh| mesh.exact_face).filter(|face| !body_faces.contains(face)).collect();
    let gathering = if body.is_some() || (added_exact_faces.is_empty() && new_faces.is_empty()) {
        Gathering::Neither
    } else if solid {
        Gathering::Solid
    } else {
        Gathering::Shell
    };
    Plan { body, meshes, added_exact_faces, new_faces, unused_items, gathering }
}

/// The name to show for a use of a part in an assembly: its name, or else its identifier, or else its description.
pub fn occurrence_name(id: &str, name: Option<&str>, description: Option<&str>) -> String {
    first_that_says_something(&[name, Some(id), description])
}

/// The name to show for a part: its name, or else its identifier.
pub fn product_name(id: &str, name: Option<&str>) -> String {
    first_that_says_something(&[name, Some(id)])
}

/// The first text that is not blank, without the blanks around it; empty if there is none.
fn first_that_says_something(texts: &[Option<&str>]) -> String {
    texts.iter().flatten().map(|text| text.trim()).find(|text| !text.is_empty()).unwrap_or("").to_string()
}
