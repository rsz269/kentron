//! Reading the boundary-representation topology of STEP files (solids, shells, faces,
//! loops, edges, wireframes and geometric sets), written in a clean room from behavioural
//! requirements (2026-12-21).

use std::collections::{HashMap, HashSet};

mod instance;
#[cfg(test)]
mod tests;

use super::set43;
use crate::tolerance::UNBOUNDED;
use instance::*;

pub type P3 = [f64; 3];

/// A parameter of a STEP instance.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Reference(usize),
    Str(String),
    Integer(i64),
    Real(f64),
    /// `.NAME.` without the dots; booleans are `T` and `F`.
    Enumeration(String),
    List(Vec<Value>),
    /// A typed value, `NAME(params)`.
    Typed(String, Vec<Value>),
    /// `$`
    Unset,
    /// `*`
    Derived,
}

/// A record of an instance: its type name and parameters. A complex instance has several
/// (one per type, its parameters those that type adds).
pub type Record = (String, Vec<Value>);

/// Kernel handles (opaque, cheap to copy).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Vertex(pub usize);
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Edge(pub usize);
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Curve(pub usize);
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Surface(pub usize);
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Pcurve(pub usize);
/// A shape the kernel made (a vertex, edge, wire, face, shell, solid or compound), with the
/// sense it is used in.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Shape(pub usize);

/// An edge read from the file, as the kernel made it.
#[derive(Clone, Debug, PartialEq)]
pub struct EdgeMade {
    pub edge: Edge,
    /// True where the model's edge runs against the file's edge (from its second vertex to
    /// its first).
    pub flipped: bool,
    /// Its curve and the model's parameter range along it (increasing).
    pub curve: Curve,
    pub first: f64,
    pub last: f64,
    /// The 2D curves the file gives with the edge's curve: (surface instance, pcurve
    /// instance).
    pub pcurves: Vec<(usize, usize)>,
}

/// A use of an edge in a loop: the edge, whether it runs along the edge's direction, its
/// 2D curve on the face's surface, and the edge's range.
pub type Coedge = (Edge, bool, Pcurve, f64, f64);

/// The kernel's side of the reader. Errors are messages.
pub trait ReaderOps {
    /// The records of instance `id` (`None` if there is no such instance).
    fn records(&self, id: usize) -> Option<Vec<Record>>;

    // Geometry (each made once per instance by the kernel).
    /// The model vertex of a `VERTEX_POINT`.
    fn vertex(&mut self, id: usize) -> Result<Vertex, String>;
    /// A curve instance (line, conic, B-spline, trimmed, surface curve, ...) as the model's.
    fn curve(&mut self, id: usize) -> Result<Curve, String>;
    /// A surface instance as the model's.
    fn surface(&mut self, id: usize) -> Result<Surface, String>;
    /// Whether instance `id` is a curve (of any kind).
    fn is_curve(&self, id: usize) -> bool;
    /// Whether the geometric item `id` is three-dimensional (not a 2D item of a parameter
    /// space).
    fn three_d(&self, id: usize) -> bool;
    /// The model's increasing parameter range of a (possibly trimmed, possibly surface)
    /// curve instance `id` read as `c`; the whole curve where it is bounded and untrimmed;
    /// `Err` for an unbounded untrimmed curve. Values at or beyond ±1e100 mean unbounded.
    fn trim_range(&mut self, id: usize, c: Curve) -> Result<(f64, f64), String>;
    /// The model's range along `c` from the point `start` to `end` (`closed`: the same
    /// vertex at both ends, a whole period).
    fn range_between(&self, c: Curve, start: P3, end: P3, closed: bool) -> (f64, f64);
    fn curve_point(&self, c: Curve, t: f64) -> P3;
    fn point(&self, v: Vertex) -> P3;
    fn tolerance(&self, v: Vertex) -> f64;
    fn set_tolerance(&mut self, v: Vertex, tolerance: f64);
    /// The file's uncertainty (the largest gap a vertex may have from its curve's end).
    fn precision(&self) -> f64;
    /// The vertex at a point (made once for points within a small distance of each other).
    fn vertex_at(&mut self, p: P3) -> Vertex;

    // Topology.
    /// A model edge from `start` to `end` along `c` over `[first, last]`.
    fn add_edge(&mut self, start: Vertex, end: Vertex, c: Curve, first: f64, last: f64) -> Result<Edge, String>;
    /// Records that the model edge was read from instance `id` (for its styles).
    fn note_edge(&mut self, edge: Edge, id: usize);
    /// The 2D curve of an edge use on a face's surface (`surface_id` its instance): the
    /// file's `k`-th pcurve on that surface (a seam has two) where good, else made.
    fn pcurve(&mut self, edge: &EdgeMade, surface_id: usize, s: Surface, k: usize) -> Result<Pcurve, String>;
    /// A loop's coedges made ready for its face (split where they cross a pole, set into
    /// the surface's periods).
    fn prepare_loop(&mut self, coedges: Vec<Coedge>, s: Surface) -> Result<Vec<Coedge>, String>;
    /// A face on `s` bounded by `loops` (outer?, coedges), its normal the surface's or (not
    /// `same_sense`) the opposite; read from instance `id`.
    fn face(&mut self, s: Surface, loops: Vec<(bool, Vec<Coedge>)>, same_sense: bool, id: usize) -> Result<Shape, String>;
    /// A face over the whole of `s` (its natural bounds); read from instance `id`.
    fn whole_face(&mut self, s: Surface, id: usize) -> Result<Shape, String>;
    /// Whether `s` has an end in every direction.
    fn finite(&self, s: Surface) -> bool;
    fn reversed(&self, shape: Shape) -> Shape;
    /// An edge as a shape, used along it or against it.
    fn edge_shape(&self, edge: Edge, along: bool) -> Shape;
    /// A shell of the faces; read from instance `id`.
    fn shell(&mut self, faces: &[Shape], id: usize) -> Result<Shape, String>;
    /// A solid bounded by the shells (the outer one first, then voids).
    fn solid(&mut self, shells: &[Shape]) -> Result<Shape, String>;
    fn compound(&mut self, items: &[Shape]) -> Result<Shape, String>;
    /// A wire of the edges in order (`Err` where they do not join); read from instance `id`.
    fn wire(&mut self, edges: &[Shape], id: usize) -> Result<Shape, String>;
    /// A free edge along `c` over `[first, last]` with vertices of its own (`None` where the
    /// kernel cannot make one); read from instance `id`.
    fn free_edge(&mut self, c: Curve, first: f64, last: f64, id: usize) -> Option<Shape>;
    /// A free vertex at a `CARTESIAN_POINT`; read from instance `id`.
    fn point_vertex(&mut self, id: usize) -> Result<Shape, String>;
    /// A tessellated item's shape (AP242 triangulated faces and surface sets), `None` for
    /// other instances.
    fn tessellated(&mut self, id: usize) -> Result<Option<Shape>, String>;
}

const SOLIDS: &[&str] = &["MANIFOLD_SOLID_BREP", "FACETED_BREP", "BREP_WITH_VOIDS"];
const PLAIN_SHELLS: &[&str] = &["CLOSED_SHELL", "OPEN_SHELL"];
const ORIENTED_SHELL: &[&str] = &["ORIENTED_CLOSED_SHELL"];
const CLOSED_SHELLS: &[&str] = &["CLOSED_SHELL", "ORIENTED_CLOSED_SHELL"];
const COMPOSITES: &[&str] = &[
    "COMPOSITE_CURVE",
    "COMPOSITE_CURVE_ON_SURFACE",
    "BOUNDARY_CURVE",
    "OUTER_BOUNDARY_CURVE",
];
const SEGMENTS: &[&str] = &["COMPOSITE_CURVE_SEGMENT", "REPARAMETRISED_COMPOSITE_CURVE_SEGMENT"];
const SURFACE_CURVES: &[&str] =
    &["SURFACE_CURVE", "SEAM_CURVE", "INTERSECTION_CURVE", "BOUNDED_SURFACE_CURVE"];
/// The surfaces of ISO 10303-42 but `CURVE_BOUNDED_SURFACE`.
const SURFACES: &[&str] = &[
    "PLANE",
    "CYLINDRICAL_SURFACE",
    "CONICAL_SURFACE",
    "SPHERICAL_SURFACE",
    "TOROIDAL_SURFACE",
    "DEGENERATE_TOROIDAL_SURFACE",
    "SURFACE_OF_LINEAR_EXTRUSION",
    "SURFACE_OF_REVOLUTION",
    "OFFSET_SURFACE",
    "RECTANGULAR_TRIMMED_SURFACE",
    "B_SPLINE_SURFACE",
    "B_SPLINE_SURFACE_WITH_KNOTS",
    "RATIONAL_B_SPLINE_SURFACE",
    "UNIFORM_SURFACE",
    "QUASI_UNIFORM_SURFACE",
    "BEZIER_SURFACE",
];

/// A raised tolerance over the gap it covers.
const HAIR: f64 = 1.001;
/// Sets nested deeper than this are refused rather than risk the stack.
const DEEPEST: usize = 64;

/// The reader's state across a file: what has been read, each once.
#[derive(Default)]
pub struct Core {
    bodies: HashMap<usize, Option<Shape>>,
    /// Elements of geometric sets.
    elements: HashMap<usize, Vec<Shape>>,
    shells: HashMap<usize, Shape>,
    faces: HashMap<usize, Shape>,
    bounded_faces: HashMap<usize, Shape>,
    edges: HashMap<usize, EdgeMade>,
    segments: HashMap<usize, EdgeMade>,
    /// The bodies being read, outermost first.
    open: Vec<usize>,
}

/// A kernel result, its message preceded by the instance it is about.
fn about<T>(who: &str, result: Result<T, String>) -> Result<T, String> {
    result.map_err(|why| format!("{who}: {why}"))
}

fn bounded(range: (f64, f64)) -> bool {
    range.0.abs() < UNBOUNDED && range.1.abs() < UNBOUNDED
}

/// Raises the tolerance of `v` to reach `end`, where it does not and the gap is at most
/// `limit`.
fn cover_gap(ops: &mut dyn ReaderOps, v: Vertex, end: P3, limit: f64) {
    let at = ops.point(v);
    let gap = (at[0] - end[0]).hypot(at[1] - end[1]).hypot(at[2] - end[2]);
    if gap > ops.tolerance(v) && gap <= limit {
        ops.set_tolerance(v, gap * HAIR);
    }
}

/// The (surface, pcurve) instances the file gives with curve `id`, looking through trims to
/// a surface curve.
fn file_pcurves(ops: &dyn ReaderOps, id: usize) -> Result<Vec<(usize, usize)>, String> {
    let mut passed = HashSet::new();
    let mut at = id;
    let surface_curve = loop {
        let curve = Instance::load(ops, at)?;
        if curve.is_a(SURFACE_CURVES) {
            break curve;
        }
        if !curve.is_a(&["TRIMMED_CURVE"]) {
            return Ok(Vec::new());
        }
        if !passed.insert(at) {
            return Err(format!("{}: is trimmed from itself", curve.label()));
        }
        at = curve.reference(&TRIMMED_BASIS)?;
    };
    let mut pairs = Vec::new();
    for item in surface_curve.references(&SURFACE_CURVE_GEOMETRY)? {
        // The list may also name surfaces, which come without a 2D curve.
        let geometry = Instance::load(ops, item)?;
        if geometry.is_a(&["PCURVE", "BOUNDED_PCURVE"]) {
            pairs.push((geometry.reference(&PCURVE_SURFACE)?, item));
        }
    }
    Ok(pairs)
}

/// An edge (read from instance `edge_id`) as used in a loop of the face `face`.
#[allow(clippy::too_many_arguments)]
fn coedge(
    ops: &mut dyn ReaderOps,
    face: &str,
    edge_id: usize,
    made: &EdgeMade,
    along: bool,
    surface_id: usize,
    s: Surface,
    k: usize,
) -> Result<Coedge, String> {
    let pcurve = ops
        .pcurve(made, surface_id, s, k)
        .map_err(|why| format!("{face}: no 2D curve for edge #{edge_id}: {why}"))?;
    Ok((made.edge, along, pcurve, made.first, made.last))
}

impl Core {
    fn read_body(&mut self, ops: &mut dyn ReaderOps, id: usize) -> Result<Option<Shape>, String> {
        let item = Instance::load(&*ops, id)?;
        if item.is_a(SOLIDS) {
            self.solid(ops, &item).map(Some)
        } else if item.is_a(PLAIN_SHELLS) || item.is_a(ORIENTED_SHELL) {
            self.shell(ops, id).map(Some)
        } else if item.is_a(&["SHELL_BASED_SURFACE_MODEL"]) {
            self.surface_model(ops, &item).map(Some)
        } else if item.is_a(&["EDGE_BASED_WIREFRAME_MODEL"]) {
            self.wireframe(ops, &item).map(Some)
        } else if item.is_a(&["GEOMETRIC_SET", "GEOMETRIC_CURVE_SET"]) {
            self.geometric_set(ops, &item)
        } else {
            about(&item.label(), ops.tessellated(id))
        }
    }

    fn solid(&mut self, ops: &mut dyn ReaderOps, item: &Instance) -> Result<Shape, String> {
        let mut ids = vec![item.reference(&SOLID_OUTER)?];
        if item.is_a(&["BREP_WITH_VOIDS"]) {
            ids.extend(item.references(&SOLID_VOIDS)?);
        }
        let mut shells = Vec::with_capacity(ids.len());
        for id in ids {
            Instance::load(&*ops, id)?.expect(CLOSED_SHELLS)?;
            shells.push(self.shell(ops, id)?);
        }
        about(&item.label(), ops.solid(&shells))
    }

    fn surface_model(&mut self, ops: &mut dyn ReaderOps, item: &Instance) -> Result<Shape, String> {
        let mut shells = Vec::new();
        for id in item.some_references(&MODEL_SHELLS)? {
            shells.push(self.shell(ops, id)?);
        }
        match shells.as_slice() {
            [one] => Ok(*one),
            several => about(&item.label(), ops.compound(several)),
        }
    }

    fn wireframe(&mut self, ops: &mut dyn ReaderOps, item: &Instance) -> Result<Shape, String> {
        let mut taken = HashSet::new();
        let mut shapes = Vec::new();
        for set_id in item.some_references(&WIREFRAME_SETS)? {
            let set = Instance::load(&*ops, set_id)?;
            set.expect(&["CONNECTED_EDGE_SET"])?;
            for id in set.some_references(&EDGE_SET_EDGES)? {
                // An oriented edge is an edge too.
                let (edge_id, orientation) =
                    if Instance::load(&*ops, id)?.is_a(&["ORIENTED_EDGE"]) {
                        self.oriented_edge(&*ops, id)?
                    } else {
                        (id, true)
                    };
                let made = self.edge(ops, edge_id)?;
                if taken.insert(made.edge) {
                    shapes.push(ops.edge_shape(made.edge, orientation != made.flipped));
                }
            }
        }
        about(&item.label(), ops.compound(&shapes))
    }

    fn geometric_set(
        &mut self,
        ops: &mut dyn ReaderOps,
        item: &Instance,
    ) -> Result<Option<Shape>, String> {
        let mut shapes = Vec::new();
        for id in item.references(&SET_ELEMENTS)? {
            let element = match self.elements.get(&id) {
                Some(known) => known.clone(),
                None => {
                    let read = self.read_element(ops, id)?;
                    self.elements.insert(id, read.clone());
                    read
                }
            };
            shapes.extend(element);
        }
        if shapes.is_empty() {
            return Ok(None);
        }
        about(&item.label(), ops.compound(&shapes)).map(Some)
    }

    fn read_element(&mut self, ops: &mut dyn ReaderOps, id: usize) -> Result<Vec<Shape>, String> {
        let mut elements = Elements { core: self, ops, unmade: false };
        match set43::set_element(&mut elements, id) {
            Err(_) if elements.unmade => Ok(Vec::new()),
            read => read,
        }
    }

    /// The edges of a composite curve's segments in order: the curve instance, the edge, and
    /// whether the composite runs along the model's edge.
    fn composite_edges(
        &mut self,
        ops: &mut dyn ReaderOps,
        composite: &Instance,
    ) -> Result<Vec<(usize, EdgeMade, bool)>, String> {
        let mut edges = Vec::new();
        for id in composite.some_references(&COMPOSITE_SEGMENTS)? {
            let segment = Instance::load(&*ops, id)?;
            segment.expect(SEGMENTS)?;
            let same_sense = segment.boolean(&SEGMENT_SENSE)?;
            let curve_id = segment.reference(&SEGMENT_PARENT)?;
            let made = self.segment_edge(ops, curve_id)?;
            // The segment's sense alone decides, whatever the sense of a trimmed curve.
            edges.push((curve_id, made, same_sense));
        }
        Ok(edges)
    }

    /// The edge instance and orientation of an `ORIENTED_EDGE`.
    fn oriented_edge(&self, ops: &dyn ReaderOps, id: usize) -> Result<(usize, bool), String> {
        let usage = Instance::load(ops, id)?;
        usage.expect(&["ORIENTED_EDGE"])?;
        Ok((
            usage.reference(&ORIENTED_EDGE_ELEMENT)?,
            usage.boolean(&ORIENTED_EDGE_SENSE)?,
        ))
    }

    /// The coedges of an `EDGE_LOOP` in the file's order.
    fn loop_coedges(
        &mut self,
        ops: &mut dyn ReaderOps,
        face: &str,
        edge_loop: &Instance,
        surface_id: usize,
        s: Surface,
    ) -> Result<Vec<Coedge>, String> {
        let mut uses: HashMap<Edge, usize> = HashMap::new();
        let mut coedges = Vec::new();
        for id in edge_loop.some_references(&LOOP_EDGES)? {
            let (edge_id, orientation) = self.oriented_edge(&*ops, id)?;
            let made = self.edge(ops, edge_id)?;
            let along = orientation != made.flipped;
            let before = uses.entry(made.edge).or_insert(0);
            let k = *before;
            *before += 1;
            coedges.push(coedge(ops, face, edge_id, &made, along, surface_id, s, k)?);
        }
        Ok(coedges)
    }
}

/// A set's elements as [`set43::set_element`] reads them.
struct Elements<'a> {
    core: &'a mut Core,
    ops: &'a mut dyn ReaderOps,
    /// The kernel could not make an edge of the element's curve (one of no length, say): it
    /// is left out, and does not stop the rest of the file.
    unmade: bool,
}

impl set43::SetOps for Elements<'_> {
    fn kind(&self, id: usize) -> set43::Kind {
        use set43::Kind;
        if self.ops.is_curve(id) {
            return Kind::Curve;
        }
        let Ok(item) = Instance::load(&*self.ops, id) else { return Kind::Other };
        let kinds = [
            (COMPOSITES, Kind::CompositeCurve),
            (&["CARTESIAN_POINT"], Kind::Point),
            (&["CURVE_BOUNDED_SURFACE"], Kind::CurveBoundedSurface),
            (SURFACES, Kind::Surface),
        ];
        kinds.iter().find(|(types, _)| item.is_a(types)).map_or(Kind::Other, |&(_, kind)| kind)
    }
    fn type_name(&self, id: usize) -> String {
        Instance::load(&*self.ops, id).map_or_else(|_| "unknown".to_string(), |item| item.types())
    }
    fn three_d(&self, id: usize) -> bool {
        self.ops.three_d(id)
    }
    fn curve(&mut self, id: usize) -> Result<Curve, String> {
        self.ops.curve(id)
    }
    fn curve_range(&mut self, id: usize, curve: Curve) -> Result<Option<(f64, f64)>, String> {
        Ok(self.ops.trim_range(id, curve).ok().filter(|&range| bounded(range)))
    }
    fn surface(&mut self, id: usize) -> Result<Surface, String> {
        self.ops.surface(id)
    }
    fn finite(&self, surface: Surface) -> bool {
        self.ops.finite(surface)
    }
    fn free_edge(&mut self, curve: Curve, range: (f64, f64), id: usize) -> Result<Shape, String> {
        let made = self.ops.free_edge(curve, range.0, range.1, id);
        self.unmade |= made.is_none();
        made.ok_or_else(|| "no edge can be made of it".to_string())
    }
    fn free_vertex(&mut self, id: usize) -> Result<Shape, String> {
        self.ops.point_vertex(id)
    }
    fn whole_face(&mut self, surface: Surface, id: usize) -> Result<Shape, String> {
        self.ops.whole_face(surface, id)
    }
    fn bounded_face(&mut self, id: usize) -> Result<Shape, String> {
        self.core.curve_bounded_face(self.ops, id)
    }
    fn segments(&mut self, id: usize) -> Result<Vec<Shape>, String> {
        let composite = Instance::load(&*self.ops, id)?;
        let edges = self.core.composite_edges(self.ops, &composite)?;
        Ok(edges.into_iter().map(|(_, made, along)| self.ops.edge_shape(made.edge, along)).collect())
    }
    fn wire(&mut self, edges: &[Shape], id: usize) -> Result<Shape, String> {
        self.ops.wire(edges, id)
    }
    fn other(&mut self, id: usize) -> Result<Option<Shape>, String> {
        self.core.body(self.ops, id)
    }
}

impl Core {
    pub fn new() -> Self {
        Self::default()
    }

    /// R1. The shape of a representation item `id`: a solid, shell, surface model,
    /// wireframe or geometric set; `None` for items that are none of those (placements,
    /// styled items, ...). Each item read once (the same shape returned again).
    ///
    /// - Tessellated items: `ops.tessellated`.
    /// - `MANIFOLD_SOLID_BREP`, `FACETED_BREP`, `BREP_WITH_VOIDS` (simple, or as part of a
    ///   complex instance with `MANIFOLD_SOLID_BREP`): a solid of its outer shell and voids.
    /// - `EDGE_BASED_WIREFRAME_MODEL`: a compound of the edges of its connected edge sets.
    /// - `SHELL_BASED_SURFACE_MODEL`: its one shell, or a compound of its shells.
    /// - `GEOMETRIC_SET`, `GEOMETRIC_CURVE_SET`: a compound of what [`set43::set_element`]
    ///   gives for its elements; `None` if that is nothing.
    pub fn body(&mut self, ops: &mut dyn ReaderOps, id: usize) -> Result<Option<Shape>, String> {
        if let Some(known) = self.bodies.get(&id) {
            return Ok(*known);
        }
        // Only sets hold other bodies; a file may (wrongly) have one inside itself.
        if self.open.contains(&id) {
            return Err(format!("#{id}: contains itself"));
        }
        if self.open.len() >= DEEPEST {
            return Err(format!("#{id}: nested more than {DEEPEST} sets deep"));
        }
        self.open.push(id);
        let read = self.read_body(ops, id);
        self.open.pop();
        let shape = read?;
        self.bodies.insert(id, shape);
        Ok(shape)
    }

    /// R2. A shell: `CLOSED_SHELL` or `OPEN_SHELL` (its faces, R3), or an
    /// `ORIENTED_CLOSED_SHELL` (its shell, reversed where its orientation is false).
    pub fn shell(&mut self, ops: &mut dyn ReaderOps, id: usize) -> Result<Shape, String> {
        if let Some(known) = self.shells.get(&id) {
            return Ok(*known);
        }
        let item = Instance::load(&*ops, id)?;
        // First, since a complex oriented shell has a CLOSED_SHELL record as well.
        let shape = if item.is_a(ORIENTED_SHELL) {
            let element_id = item.reference(&ORIENTED_SHELL_ELEMENT)?;
            let orientation = item.boolean(&ORIENTED_SHELL_SENSE)?;
            let element = Instance::load(&*ops, element_id)?;
            element.expect(&["CLOSED_SHELL"])?;
            if element.is_a(ORIENTED_SHELL) {
                return Err(format!(
                    "{}: its shell {} is itself oriented",
                    item.label(),
                    element.label()
                ));
            }
            let shell = self.shell(ops, element_id)?;
            if orientation {
                shell
            } else {
                ops.reversed(shell)
            }
        } else {
            item.expect(&["CLOSED_SHELL", "OPEN_SHELL", "ORIENTED_CLOSED_SHELL"])?;
            let mut faces = Vec::new();
            for face_id in item.some_references(&SHELL_FACES)? {
                faces.push(self.face(ops, face_id)?);
            }
            about(&item.label(), ops.shell(&faces, id))?
        };
        self.shells.insert(id, shape);
        Ok(shape)
    }

    /// R3. A face (`ADVANCED_FACE` or `FACE_SURFACE`; others: an error naming the type):
    /// its surface, and each bound (`FACE_OUTER_BOUND` outer, `FACE_BOUND` not) whose loop is
    /// an `EDGE_LOOP` a loop of its oriented edges: each edge (R4b), used along it where the
    /// oriented edge's orientation agrees with the edge's (not flipped), its pcurve on the
    /// surface (the k-th use of the same edge in the loop takes pcurve k), the loop reversed
    /// (order and senses) where the bound's orientation is false, then `prepare_loop`.
    /// Vertex loops bound nothing: a face whose only bound is one is its whole surface
    /// (reversed where not `same_sense`), as ISO 10303-42 has it for closed surfaces. Errors from a pcurve name the face, the edge instance and say why.
    pub fn face(&mut self, ops: &mut dyn ReaderOps, id: usize) -> Result<Shape, String> {
        if let Some(known) = self.faces.get(&id) {
            return Ok(*known);
        }
        let item = Instance::load(&*ops, id)?;
        item.expect(&["ADVANCED_FACE", "FACE_SURFACE"])?;
        let who = item.label();
        let bounds = item.references(&FACE_BOUNDS)?;
        let surface_id = item.reference(&FACE_GEOMETRY)?;
        let same_sense = item.boolean(&FACE_SENSE)?;
        let s = about(&format!("{who}: surface #{surface_id}"), ops.surface(surface_id))?;

        let mut loops = Vec::new();
        let mut vertex_loops = 0;
        for bound_id in &bounds {
            let bound = Instance::load(&*ops, *bound_id)?;
            bound.expect(&["FACE_BOUND", "FACE_OUTER_BOUND"])?;
            let outer = bound.is_a(&["FACE_OUTER_BOUND"]);
            let loop_id = bound.reference(&BOUND_LOOP)?;
            let orientation = bound.boolean(&BOUND_SENSE)?;
            let path = Instance::load(&*ops, loop_id)?;
            path.expect(&["EDGE_LOOP", "VERTEX_LOOP"])?;
            if path.is_a(&["VERTEX_LOOP"]) {
                path.reference(&LOOP_VERTEX)?;
                vertex_loops += 1;
                continue;
            }
            let mut coedges = self.loop_coedges(ops, &who, &path, surface_id, s)?;
            if !orientation {
                coedges.reverse();
                for usage in &mut coedges {
                    usage.1 = !usage.1;
                }
            }
            let ready = about(
                &format!("{who}: loop #{loop_id}"),
                ops.prepare_loop(coedges, s),
            )?;
            loops.push((outer, ready));
        }

        // (A surface without end has no whole face with edges: it stays a face without any.)
        let whole = if bounds.len() == 1 && vertex_loops == 1 { ops.whole_face(s, id).ok() } else { None };
        let shape = match whole {
            Some(whole) if same_sense => whole,
            Some(whole) => ops.reversed(whole),
            None => about(&who, ops.face(s, loops, same_sense, id))?,
        };
        self.faces.insert(id, shape);
        Ok(shape)
    }

    /// R4. An edge along a composite curve segment's curve `id` (trimmed or not, possibly a
    /// surface curve with pcurves), over its trimmed range, between vertices at its end
    /// points (`vertex_at`, shared with the segments meeting there), each vertex's
    /// tolerance raised to cover the gap to the curve's end where it is larger (by a hair
    /// more than the gap). Read once per instance.
    pub fn segment_edge(&mut self, ops: &mut dyn ReaderOps, id: usize) -> Result<EdgeMade, String> {
        if let Some(known) = self.segments.get(&id) {
            return Ok(known.clone());
        }
        let who = Instance::load(&*ops, id)?.label();
        let pcurves = file_pcurves(&*ops, id)?;
        let curve = about(&who, ops.curve(id))?;
        let range = about(&who, ops.trim_range(id, curve))?;
        if !bounded(range) {
            return Err(format!("{who}: an unbounded curve cannot be a segment"));
        }
        let (first, last) = range;
        let from = ops.curve_point(curve, first);
        let to = ops.curve_point(curve, last);
        let start = ops.vertex_at(from);
        let end = ops.vertex_at(to);
        cover_gap(ops, start, from, f64::INFINITY);
        cover_gap(ops, end, to, f64::INFINITY);
        let edge = about(&who, ops.add_edge(start, end, curve, first, last))?;
        // Along the kernel's curve (the basis curve of a trimmed one), parameter increasing.
        let made = EdgeMade { edge, flipped: false, curve, first, last, pcurves };
        self.segments.insert(id, made.clone());
        Ok(made)
    }

    /// R4b. An `EDGE_CURVE`: its vertices, curve (and the pcurves the file gives with it),
    /// running from its first vertex to its second where `same_sense`, else the model edge
    /// runs from the second to the first (flipped); the range between their points
    /// (`range_between`, closed where they are the same vertex); a vertex off its curve's end
    /// by more than its tolerance but no more than the file's precision gets a tolerance a
    /// hair over the gap. `note_edge`. Read once per instance.
    pub fn edge(&mut self, ops: &mut dyn ReaderOps, id: usize) -> Result<EdgeMade, String> {
        if let Some(known) = self.edges.get(&id) {
            return Ok(known.clone());
        }
        let item = Instance::load(&*ops, id)?;
        item.expect(&["EDGE_CURVE"])?;
        let who = item.label();
        let start_id = item.reference(&EDGE_START)?;
        let end_id = item.reference(&EDGE_END)?;
        let curve_id = item.reference(&EDGE_GEOMETRY)?;
        let same_sense = item.boolean(&EDGE_SENSE)?;

        let file_start = about(&format!("{who}: vertex #{start_id}"), ops.vertex(start_id))?;
        let file_end = about(&format!("{who}: vertex #{end_id}"), ops.vertex(end_id))?;
        let pcurves = file_pcurves(&*ops, curve_id)?;
        let curve = about(&format!("{who}: curve #{curve_id}"), ops.curve(curve_id))?;

        // The model's edge always runs along its curve.
        let (start, end) = if same_sense {
            (file_start, file_end)
        } else {
            (file_end, file_start)
        };
        let (first, last) =
            ops.range_between(curve, ops.point(start), ops.point(end), start == end);
        let precision = ops.precision();
        for (v, t) in [(start, first), (end, last)] {
            let on_curve = ops.curve_point(curve, t);
            cover_gap(ops, v, on_curve, precision);
        }
        let edge = about(&who, ops.add_edge(start, end, curve, first, last))?;
        ops.note_edge(edge, id);
        let made = EdgeMade { edge, flipped: !same_sense, curve, first, last, pcurves };
        self.edges.insert(id, made.clone());
        Ok(made)
    }

    /// R5. A `CURVE_BOUNDED_SURFACE`: its surface (the whole of it where it has no
    /// boundaries), bounded by each boundary (`OUTER_BOUNDARY_CURVE` outer; `BOUNDARY_CURVE`,
    /// `COMPOSITE_CURVE_ON_SURFACE` or `COMPOSITE_CURVE` not; others an error) as a loop of
    /// its segments' edges (R4) each used the way the segment says with its first pcurve on
    /// the surface, `prepare_loop`; same sense.
    pub fn curve_bounded_face(&mut self, ops: &mut dyn ReaderOps, id: usize) -> Result<Shape, String> {
        if let Some(known) = self.bounded_faces.get(&id) {
            return Ok(*known);
        }
        let item = Instance::load(&*ops, id)?;
        item.expect(&["CURVE_BOUNDED_SURFACE"])?;
        let who = item.label();
        let surface_id = item.reference(&BOUNDED_BASIS)?;
        let boundaries = item.references(&BOUNDED_BOUNDARIES)?;
        let s = about(&format!("{who}: surface #{surface_id}"), ops.surface(surface_id))?;

        let shape = if boundaries.is_empty() {
            about(&who, ops.whole_face(s, id))?
        } else {
            let mut loops = Vec::new();
            for boundary_id in boundaries {
                let boundary = Instance::load(&*ops, boundary_id)?;
                boundary.expect(COMPOSITES)?;
                let outer = boundary.is_a(&["OUTER_BOUNDARY_CURVE"]);
                let mut coedges = Vec::new();
                for (curve_id, made, along) in self.composite_edges(ops, &boundary)? {
                    coedges.push(coedge(ops, &who, curve_id, &made, along, surface_id, s, 0)?);
                }
                let ready = about(
                    &format!("{who}: boundary #{boundary_id}"),
                    ops.prepare_loop(coedges, s),
                )?;
                loops.push((outer, ready));
            }
            about(&who, ops.face(s, loops, true, id))?
        };
        self.bounded_faces.insert(id, shape);
        Ok(shape)
    }
}
