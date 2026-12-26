//! The native part of `pykentron`: kentron's modeling operations on shape handles, for the
//! Python package (which provides the CadQuery-compatible API on top).
//!
//! Every shape lives in one model shared by the Python process (kentron's arena); a
//! [`Handle`] names a shape in it, with its orientation and placement. What no handle
//! reaches any more is collected from time to time ([`with_model`]). Points, vectors and
//! placements cross the boundary as tuples (placements as the three rows of a 3×4 matrix).
//! kentron's errors become `ValueError`s, and operations it does not implement yet (its
//! `todo!()`s) `NotImplementedError`s.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, MutexGuard, OnceLock};

use pyo3::exceptions::{PyNotImplementedError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;

use kentron::geometry::curve::{Circle, Curve};
use kentron::geometry::surface::Surface;
use kentron::geometry::{ParametricCurve, ParametricSurface};
use kentron::hashing::FastMap;
use kentron::math::{Axis, Direction, Frame, Point, Transform, Vector};
use kentron::topo::{AnyId, EdgeId, FaceId, Kind, LoopId, Model, Ref, ShellId, TypedId, WireId};
use kentron::{blend, boolean, loft, make, modify, offset, primitives, properties, sweep, validity};

mod cadquery;
mod constraints;
mod profile;

type Xyz = (f64, f64, f64);
type Rows = [[f64; 4]; 3];

fn model() -> &'static Mutex<Model> {
    static MODEL: OnceLock<Mutex<Model>> = OnceLock::new();
    MODEL.get_or_init(|| Mutex::new(Model::new()))
}

/// How many handles name each entity: what the model keeps when it reclaims storage.
fn handled() -> MutexGuard<'static, FastMap<AnyId, u32>> {
    static HANDLED: OnceLock<Mutex<FastMap<AnyId, u32>>> = OnceLock::new();
    HANDLED.get_or_init(Default::default).lock().unwrap_or_else(|poisoned| poisoned.into_inner())
}

/// Entities the model may hold before it first reclaims storage.
const FIRST_COLLECTION: usize = 50_000;

/// Reclaims what no handle reaches once the model has twice the entities it kept at the
/// last reclamation (so reclaiming costs a bounded share of the work that made them).
fn collect_if_grown(model: &mut Model) {
    static NEXT: AtomicUsize = AtomicUsize::new(FIRST_COLLECTION);
    let entities = |model: &Model| Kind::ALL.iter().map(|&k| model.count(k)).sum::<usize>();
    if entities(model) < NEXT.load(Ordering::Relaxed) {
        return;
    }
    let keep: Vec<AnyId> = handled().keys().copied().collect();
    model.reclaim(&keep);
    loop_wires().retain(|&l, &mut w| model.is_live(l) && model.is_live(w));
    NEXT.store((2 * entities(model)).max(FIRST_COLLECTION), Ordering::Relaxed);
}

/// Runs `f` on the shared model, turning kentron's errors and unimplemented operations into
/// Python exceptions.
///
/// Storage is reclaimed first, if it is time: every reference `f` is given comes from a
/// live handle, and so is kept. (A binding must not carry a reference, rather than a
/// handle, from one call to the next: after a reclamation its id may be stale.)
fn with_model<R>(f: impl FnOnce(&mut Model) -> kentron::Result<R>) -> PyResult<R> {
    let mut guard = model().lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        collect_if_grown(&mut guard);
        f(&mut guard)
    }));
    match outcome {
        Ok(Ok(r)) => Ok(r),
        Ok(Err(e)) => Err(PyValueError::new_err(e.to_string())),
        Err(panic) => {
            let message = panic
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| panic.downcast_ref::<&str>().map(|s| s.to_string()))
                .unwrap_or_else(|| "kentron panicked".into());
            if message.starts_with("not yet implemented") || message.starts_with("not implemented") {
                Err(PyNotImplementedError::new_err(message))
            } else {
                Err(PyRuntimeError::new_err(message))
            }
        }
    }
}

fn point(p: Xyz) -> Point {
    Point::new(p.0, p.1, p.2)
}

fn vector(v: Xyz) -> Vector {
    Vector::new(v.0, v.1, v.2)
}

fn xyz(p: Point) -> Xyz {
    (p.x, p.y, p.z)
}

fn direction(v: Xyz) -> PyResult<Direction> {
    Direction::try_from_vector(vector(v)).ok_or_else(|| PyValueError::new_err("a zero direction"))
}

/// The frame at `origin` with Z along `z` (and X along `x` if given, else the kernel's
/// default X, the one CadQuery's models expect).
fn frame(origin: Xyz, z: Xyz, x: Option<Xyz>) -> PyResult<Frame> {
    let z = direction(z)?;
    Ok(match x {
        Some(x) => Frame::new(point(origin), z, direction(x)?),
        None => Frame::from_z(point(origin), z),
    })
}

// --- references as handles present them ---------------------------------------------------

/// A reference to `id` used `reversed`, placed by `placement`, marked `embedded`.
fn reference(id: AnyId, reversed: bool, placement: Option<Transform>, embedded: bool) -> Ref {
    let mut r = Ref::oriented(id, reversed);
    if let Some(t) = placement {
        r = r.placed(&t);
    }
    if embedded { r.as_embedded() } else { r }
}

/// `r` with the placement `placement` instead of its own.
fn with_placement(r: &Ref, placement: Option<Transform>) -> Ref {
    reference(r.id, r.reversed, placement, r.embedded)
}

/// `r`'s entity forward, boundary, with `r`'s placement: what `is_same` compares.
fn bare(r: &Ref) -> Ref {
    reference(r.id, false, r.placement, false)
}

/// The face `r` names.
fn face_id(r: &Ref) -> kentron::Result<FaceId> {
    FaceId::from_any(r.id).ok_or_else(|| kentron::Error::InvalidInput("a face is needed".into()))
}

/// The surface of the face `r` refers to, where its placement puts it.
fn placed_surface(m: &Model, r: &Ref) -> kentron::Result<Surface> {
    face_id(r)?;
    Ok(m.placed_surface(r)?)
}

/// The curve of the edge `r` refers to (its orientation not applied) with its range, where
/// its placement puts it; `None` for a degenerate edge or anything but an edge.
fn edge_curve(m: &Model, r: &Ref) -> Option<(Curve, f64, f64)> {
    EdgeId::from_any(r.id)?;
    m.placed_curve(r).ok().flatten().map(|(c, (a, b))| (c, a, b))
}

/// The edges of the wire `wire` refers to, in its order of travel (backwards for a
/// reversed reference), each in the direction the wire runs it and placed as the wire is;
/// an edge is its own; of anything else, its edges.
fn wire_edges(m: &Model, wire: &Ref) -> kentron::Result<Vec<Ref>> {
    match WireId::from_any(wire.id) {
        Some(w) => {
            let mut edges: Vec<Ref> = m.wire(w)?.edges().iter().map(|d| reference(d.id.into(), d.reversed ^ wire.reversed, wire.placement, false)).collect();
            // (A reversed wire is run from its end; a closed one still starts with its first
            // stored edge, as main's ordered edges and CadQuery's wires do.)
            if wire.reversed {
                edges.reverse();
                if edges.len() > 1 && m.wire_is_closed(w)? {
                    edges.rotate_right(1);
                }
            }
            Ok(edges)
        }
        None if wire.kind() == Kind::Edge => Ok(vec![*wire]),
        None => Ok(m.occurrences(wire, Kind::Edge)?),
    }
}

/// The wire made for each face boundary loop a handle has been given (see [`loop_wire`]).
fn loop_wires() -> MutexGuard<'static, FastMap<LoopId, WireId>> {
    static LOOP_WIRES: OnceLock<Mutex<FastMap<LoopId, WireId>>> = OnceLock::new();
    LOOP_WIRES.get_or_init(Default::default).lock().unwrap_or_else(|poisoned| poisoned.into_inner())
}

/// The wire through the edges of a face's boundary loop `l` (same edges, order and
/// directions), as handles present a face's boundaries (CadQuery's `Face.Wires()`): made
/// once and given again while it still runs through the loop's edges, so that the same
/// boundary is the same wire from one call to the next.
fn loop_wire(m: &mut Model, l: LoopId) -> kentron::Result<WireId> {
    let edges = m.loop_edges(l)?;
    let mut made = loop_wires();
    if let Some(&w) = made.get(&l) {
        if m.wire(w).is_ok_and(|w| w.edges() == &edges[..]) {
            return Ok(w);
        }
    }
    let w = m.wire_from_loop(l)?;
    made.insert(l, w);
    Ok(w)
}

/// The boundaries of the face `face` refers to, as wires used and placed as it is.
fn face_wires(m: &mut Model, face: &Ref) -> kentron::Result<Vec<Ref>> {
    let loops = m.face(face_id(face)?)?.loops().to_vec();
    loops.into_iter().map(|l| Ok(reference(loop_wire(m, l)?.into(), face.reversed, face.placement, face.embedded))).collect()
}

/// A child `c` of the entity `parent` refers to, as a handle presents it: its orientation
/// and placement composed with `parent`'s, a face's loop as its wire, an embedded edge use
/// as its edge.
fn presented_child(m: &mut Model, parent: &Ref, c: Ref) -> kentron::Result<Ref> {
    let reversed = c.reversed ^ parent.reversed;
    let placement = c.placed(&parent.transform()).placement;
    Ok(match c.id {
        AnyId::Loop(l) => reference(loop_wire(m, l)?.into(), reversed, placement, c.embedded),
        AnyId::EdgeUse(u) => {
            let eu = m.edge_use(u)?;
            reference(eu.edge().into(), reversed ^ eu.reversed(), placement, c.embedded)
        }
        _ => reference(c.id, reversed, placement, c.embedded),
    })
}

fn kind_name(kind: Kind) -> &'static str {
    match kind {
        Kind::Vertex => "Vertex",
        Kind::Edge => "Edge",
        Kind::Wire => "Wire",
        Kind::Face => "Face",
        Kind::Shell => "Shell",
        Kind::Solid => "Solid",
        Kind::SolidGroup => "CompSolid",
        Kind::Compound => "Compound",
        _ => "Other",
    }
}

fn kind_of(name: &str) -> PyResult<Kind> {
    Ok(match name {
        "Vertex" => Kind::Vertex,
        "Edge" => Kind::Edge,
        "Wire" => Kind::Wire,
        "Face" => Kind::Face,
        "Shell" => Kind::Shell,
        "Solid" => Kind::Solid,
        "CompSolid" => Kind::SolidGroup,
        "Compound" => Kind::Compound,
        other => return Err(PyValueError::new_err(format!("unknown shape kind {other}"))),
    })
}

/// OCCT's orientations by number (Forward, Reversed, Internal, External): a reference's
/// orientation, an embedded part's Internal (External if reversed).
fn orientation_number(r: &Ref) -> u8 {
    u8::from(r.reversed) + if r.embedded { 2 } else { 0 }
}

/// `r` with the orientation numbered `orientation` (see [`orientation_number`]).
fn with_orientation_number(r: &Ref, orientation: u8) -> PyResult<Ref> {
    if orientation > 3 {
        return Err(PyValueError::new_err(format!("unknown orientation {orientation}")));
    }
    Ok(reference(r.id, orientation % 2 == 1, r.placement, orientation >= 2))
}

const ORIENTATIONS: [&str; 4] = ["Forward", "Reversed", "Internal", "External"];

/// A shape of the shared model: a reference to an entity, with its orientation and
/// placement. The entity, and what it is made of, stay in the model while a handle names
/// it.
///
/// (Not frozen: OCCT's `TopoDS_Shape::Location(loc)`, which code written for OCP calls on
/// `Shape.wrapped`, places the shape in place.)
#[pyclass(module = "pykentron._kentron")]
struct Handle {
    shape: Ref,
}

fn handle(shape: Ref) -> Handle {
    *handled().entry(shape.id).or_default() += 1;
    Handle { shape }
}

impl Clone for Handle {
    fn clone(&self) -> Self {
        handle(self.shape)
    }
}

impl Drop for Handle {
    fn drop(&mut self) {
        let mut handled = handled();
        if let Some(count) = handled.get_mut(&self.shape.id) {
            *count -= 1;
            if *count == 0 {
                handled.remove(&self.shape.id);
            }
        }
    }
}

#[pymethods]
impl Handle {
    /// The kind: "Vertex", "Edge", "Wire", "Face", "Shell", "Solid", "CompSolid" or
    /// "Compound".
    fn kind(&self) -> &'static str {
        kind_name(self.shape.kind())
    }

    /// "Forward", "Reversed", "Internal" or "External".
    fn orientation(&self) -> &'static str {
        ORIENTATIONS[orientation_number(&self.shape) as usize]
    }

    fn reversed(&self) -> Handle {
        handle(self.shape.flipped())
    }

    fn with_orientation(&self, orientation: &str) -> PyResult<Handle> {
        let number = ORIENTATIONS.iter().position(|&o| o == orientation).ok_or_else(|| PyValueError::new_err(format!("unknown orientation {orientation}")))?;
        Ok(handle(with_orientation_number(&self.shape, number as u8)?))
    }

    /// The placement, as the rows of a 3×4 matrix.
    fn placement(&self) -> Rows {
        self.shape.transform().rows()
    }

    /// The shape placed by `rows` (a rigid motion or uniform scale) after its own placement.
    fn moved(&self, rows: Rows) -> PyResult<Handle> {
        let t = Transform::from_rows(rows).ok_or_else(|| PyValueError::new_err("a singular placement"))?;
        Ok(handle(self.shape.placed(&t)))
    }

    /// The shape with the placement `rows` instead of its own.
    fn located(&self, rows: Rows) -> PyResult<Handle> {
        let t = Transform::from_rows(rows).ok_or_else(|| PyValueError::new_err("a singular placement"))?;
        Ok(handle(with_placement(&self.shape, Some(t))))
    }

    /// Same entity and placement (whatever the orientation).
    fn is_same(&self, other: &Handle) -> bool {
        bare(&self.shape) == bare(&other.shape)
    }

    /// Same entity, placement and orientation.
    fn is_equal(&self, other: &Handle) -> bool {
        self.shape == other.shape
    }

    /// A hash of the entity and its placement (equal for the same, whatever the
    /// orientation: as `is_same`).
    fn node_hash(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        // (An unplaced entity's slot and kind as they are: Python's sets and dicts of
        // shapes then list them about in the order they were made, not scattered.)
        let id = self.shape.id;
        let slot = (id.generation() as u64) << 36 | (id.index() as u64) << 4 | id.kind() as u64;
        if self.shape.placement.is_none() {
            return slot;
        }
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        self.shape.id.hash(&mut hasher);
        if let Some(t) = self.shape.placement {
            // (0.0 for -0.0, which compares equal.)
            for x in t.rows().iter().flatten() {
                (x + 0.0).to_bits().hash(&mut hasher);
            }
        }
        hasher.finish() >> 1
    }

    // --- OCCT's names (`TopoDS_Shape`), for code written for OCP that calls them on
    // `Shape.wrapped`. Placements are anything with `rows` (pykentron's `Location`, which is
    // its own `wrapped`, or `gp_Trsf`); kinds and orientations OCP's `TopAbs` numbers.

    #[pyo3(name = "ShapeType")]
    fn shape_type(&self) -> u8 {
        match self.shape.kind() {
            Kind::Compound => 0,
            Kind::SolidGroup => 1,
            Kind::Solid => 2,
            Kind::Shell => 3,
            Kind::Face => 4,
            Kind::Wire => 5,
            Kind::Edge => 6,
            Kind::Vertex => 7,
            // (Parts of faces, never a handle's.)
            Kind::Loop | Kind::EdgeUse => 8,
        }
    }

    #[pyo3(name = "Orientation")]
    fn orientation_occt(&self) -> u8 {
        orientation_number(&self.shape)
    }

    #[pyo3(name = "Oriented")]
    fn oriented(&self, orientation: u8) -> PyResult<Handle> {
        Ok(handle(with_orientation_number(&self.shape, orientation)?))
    }

    #[pyo3(name = "Reversed")]
    fn reversed_occt(&self) -> Handle {
        self.reversed()
    }

    #[pyo3(name = "IsNull")]
    fn is_null(&self) -> bool {
        false
    }

    #[pyo3(name = "IsSame")]
    fn is_same_occt(&self, other: &Handle) -> bool {
        self.is_same(other)
    }

    #[pyo3(name = "IsEqual")]
    fn is_equal_occt(&self, other: &Handle) -> bool {
        self.is_equal(other)
    }

    #[pyo3(name = "IsPartner")]
    fn is_partner(&self, other: &Handle) -> bool {
        self.shape.same_entity(&other.shape)
    }

    #[pyo3(name = "Moved")]
    fn moved_occt(&self, loc: &Bound<'_, PyAny>) -> PyResult<Handle> {
        self.moved(loc.getattr("rows")?.extract()?)
    }

    #[pyo3(name = "Located")]
    fn located_occt(&self, loc: &Bound<'_, PyAny>) -> PyResult<Handle> {
        self.located(loc.getattr("rows")?.extract()?)
    }

    /// The placement (as pykentron's `Location`); or, given one, the shape placed there in
    /// place.
    #[pyo3(name = "Location", signature = (loc=None))]
    fn location_occt(&mut self, py: Python<'_>, loc: Option<&Bound<'_, PyAny>>) -> PyResult<Py<PyAny>> {
        match loc {
            None => Ok(py.import("pykentron.geom")?.getattr("Location")?.call1((self.placement().to_vec(),))?.unbind()),
            Some(loc) => {
                let placed = self.located(loc.getattr("rows")?.extract()?)?;
                self.shape = placed.shape;
                Ok(py.None())
            }
        }
    }

    fn __copy__(&self) -> Handle {
        self.clone()
    }

    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Handle {
        self.clone()
    }
}

// --- construction --------------------------------------------------------------------------

/// A box of sizes `dx × dy × dz` with a corner at the origin of the frame.
#[pyfunction]
#[pyo3(signature = (dx, dy, dz, origin, z=(0.0, 0.0, 1.0), x=None))]
fn make_box(dx: f64, dy: f64, dz: f64, origin: Xyz, z: Xyz, x: Option<Xyz>) -> PyResult<Handle> {
    let f = frame(origin, z, x)?;
    with_model(|m| primitives::Cuboid::new(dx, dy, dz).with_frame(f).build(m)).map(handle)
}

/// A cylinder (a sector of `angle` degrees) on the frame's Z axis.
#[pyfunction]
#[pyo3(signature = (radius, height, origin, z, angle=360.0))]
fn make_cylinder(radius: f64, height: f64, origin: Xyz, z: Xyz, angle: f64) -> PyResult<Handle> {
    let f = frame(origin, z, None)?;
    with_model(|m| {
        let mut c = primitives::Cylinder::new(radius, height).with_frame(f);
        if angle < 360.0 {
            c = c.with_angle(angle.to_radians());
        }
        c.build(m)
    })
    .map(handle)
}

/// A cone (or frustum) on the frame's Z axis.
#[pyfunction]
#[pyo3(signature = (radius1, radius2, height, origin, z, angle=360.0))]
fn make_cone(radius1: f64, radius2: f64, height: f64, origin: Xyz, z: Xyz, angle: f64) -> PyResult<Handle> {
    let f = frame(origin, z, None)?;
    with_model(|m| {
        let mut c = primitives::Cone::new(radius1, radius2, height).with_frame(f);
        if angle < 360.0 {
            c = c.with_angle(angle.to_radians());
        }
        c.build(m)
    })
    .map(handle)
}

/// A sphere (between latitudes, a sector of `angle` degrees) centred on the frame's origin.
#[pyfunction]
#[pyo3(signature = (radius, origin, z, latitude1=-90.0, latitude2=90.0, angle=360.0))]
fn make_sphere(radius: f64, origin: Xyz, z: Xyz, latitude1: f64, latitude2: f64, angle: f64) -> PyResult<Handle> {
    let f = frame(origin, z, None)?;
    with_model(|m| {
        let mut s = primitives::Sphere::new(radius).with_frame(f);
        if latitude1 > -90.0 || latitude2 < 90.0 {
            s = s.with_latitudes(latitude1.to_radians(), latitude2.to_radians());
        }
        if angle < 360.0 {
            s = s.with_angle(angle.to_radians());
        }
        s.build(m)
    })
    .map(handle)
}

/// A torus around the frame's Z axis.
#[pyfunction]
#[pyo3(signature = (major, minor, origin, z))]
fn make_torus(major: f64, minor: f64, origin: Xyz, z: Xyz) -> PyResult<Handle> {
    let f = frame(origin, z, None)?;
    with_model(|m| primitives::Torus::new(major, minor).with_frame(f).build(m)).map(handle)
}

#[pyfunction]
fn make_vertex(p: Xyz) -> PyResult<Handle> {
    with_model(|m| Ok(make::vertex(m, point(p)))).map(handle)
}

/// A straight edge.
#[pyfunction]
fn make_line(a: Xyz, b: Xyz) -> PyResult<Handle> {
    with_model(|m| make::edge_between(m, point(a), point(b))).map(handle)
}

/// A straight edge between two existing vertices (unplaced ones: their own points).
#[pyfunction]
fn make_line_between(a: Handle, b: Handle) -> PyResult<Handle> {
    if a.shape.placement.is_some() || b.shape.placement.is_some() {
        return Err(PyValueError::new_err("an edge between placed vertices"));
    }
    with_model(|m| make::edge(m, a.shape, b.shape)).map(handle)
}

/// A circular edge (an arc from `angle1` to `angle2` degrees, measured from the frame's X).
#[pyfunction]
#[pyo3(signature = (radius, centre, normal, angle1=0.0, angle2=360.0, x=None))]
fn make_circle(radius: f64, centre: Xyz, normal: Xyz, angle1: f64, angle2: f64, x: Option<Xyz>) -> PyResult<Handle> {
    let f = frame(centre, normal, x)?;
    with_model(|m| {
        let curve = Curve::Circle(Circle::new(f, radius));
        if angle2 - angle1 >= 360.0 - 1e-9 {
            make::edge_from_curve(m, curve)
        } else {
            make::edge_from_curve_range(m, curve, angle1.to_radians(), angle2.to_radians())
        }
    })
    .map(handle)
}

/// The arc from `a` through `b` to `c`.
#[pyfunction]
fn make_three_point_arc(a: Xyz, b: Xyz, c: Xyz) -> PyResult<Handle> {
    let (a, b, c) = (point(a), point(b), point(c));
    // The circumcentre, in the plane of the points.
    let (ab, ac) = (b - a, c - a);
    let n = ab.cross(ac);
    if n.length() <= 1e-12 * ab.length() * ac.length() {
        return Err(PyValueError::new_err("an arc through collinear points"));
    }
    let centre = a + (n.cross(ab) * ac.dot(ac) + ac.cross(n) * ab.dot(ab)) * (1.0 / (2.0 * n.dot(n)));
    let radius = centre.distance(a);
    let f = Frame::new(centre, direction((n.x, n.y, n.z))?, direction(((a - centre).x, (a - centre).y, (a - centre).z))?);
    let angle = |p: Point| {
        let d = p - centre;
        d.dot(Vector::from(f.y())).atan2(d.dot(Vector::from(f.x()))).rem_euclid(std::f64::consts::TAU)
    };
    // Counter-clockwise about the normal from a (angle 0), b before c.
    let end = angle(c);
    with_model(|m| make::edge_from_curve_range(m, Curve::Circle(Circle::new(f, radius)), 0.0, end)).map(handle)
}

/// A wire through `edges`, in order.
#[pyfunction]
#[pyo3(signature = (edges, tolerance=0.0))]
fn make_wire(edges: Vec<Handle>, tolerance: f64) -> PyResult<Handle> {
    let edges: Vec<Ref> = edges.iter().map(|h| h.shape).collect();
    with_model(|m| make::wire_within(m, &edges, tolerance)).map(handle)
}

/// Whether an edge, wire or shell is closed topologically: an edge starting and ending at
/// one vertex, a wire whose last edge returns to its first vertex, a shell whose every edge
/// (but degenerate ones) two faces use, or one face along a seam.
#[pyfunction]
fn is_closed(shape: Handle) -> PyResult<bool> {
    with_model(|m| Ok(validity::is_closed(m, shape.shape)))
}

/// The polygon through `points` (closed back to the first if `close`).
#[pyfunction]
#[pyo3(signature = (points, close=false))]
fn make_polygon(points: Vec<Xyz>, close: bool) -> PyResult<Handle> {
    let mut pts: Vec<Point> = points.into_iter().map(point).collect();
    pts.dedup_by(|a, b| a.distance(*b) <= kentron::tolerance::LINEAR);
    if close && pts.len() > 1 && pts[0].distance(pts[pts.len() - 1]) <= kentron::tolerance::LINEAR {
        pts.pop();
    }
    with_model(|m| {
        let n = if close { pts.len() } else { pts.len() - 1 };
        let edges = (0..n).map(|i| make::edge_between(m, pts[i], pts[(i + 1) % pts.len()])).collect::<kentron::Result<Vec<_>>>()?;
        make::wire(m, &edges)
    })
    .map(handle)
}

/// Extend selected margins of the face's UV rectangle with tangent continuity.
#[pyfunction]
fn face_extended_by(face: Handle, length: f64, sides: [bool; 4]) -> PyResult<Handle> {
    use kentron::geometry::{extend::surface_with_margins, surface::TrimmedSurface};
    let [left, right, bottom, top] = sides;
    with_model(|model| {
        let id = face_id(&face.shape)?;
        let (a, b, c, d) = model.face_uv_bounds(id);
        let patch = Surface::Trimmed(TrimmedSurface::new(placed_surface(model, &face.shape)?, a, b, c, d));
        if !sides.contains(&true) || length == 0.0 {
            return make::face_on_surface(model, patch);
        }
        let grown = surface_with_margins(&patch, length, 1, [[left, right], [bottom, top]])
            .ok_or_else(|| kentron::Error::InvalidInput("cannot extend the face's parameter rectangle".into()))?;
        make::face_on_surface(model, Surface::BSpline(grown))
    })
    .map(handle)
}

/// A face on `face`'s surface (placed as it is) covering all of the surface where it is
/// bounded, round the whole of it where it closes, and the face's own range widened by
/// `reach` (in the surface's parameters) where it runs on without end: the surface a feature
/// extruded up to a face ends on.
#[pyfunction]
fn extended_face(face: Handle, reach: f64) -> PyResult<Handle> {
    with_model(|m| {
        let surface = placed_surface(m, &face.shape)?;
        let (fu0, fu1, fv0, fv1) = m.face_uv_bounds(face_id(&face.shape)?);
        let (su0, su1, sv0, sv1) = surface.bounds();
        let range = |lo: f64, hi: f64, s_lo: f64, s_hi: f64, period: Option<f64>| match period {
            Some(p) => (lo, lo + p),
            None => (if s_lo.is_finite() && s_lo > -1e100 { s_lo } else { lo - reach }, if s_hi.is_finite() && s_hi < 1e100 { s_hi } else { hi + reach }),
        };
        let (u0, u1) = range(fu0, fu1, su0, su1, surface.u_period());
        let (v0, v1) = range(fv0, fv1, sv0, sv1, surface.v_period());
        make::face_on_domain(m, surface, u0, u1, v0, v1)
    })
    .map(handle)
}

/// The planar face inside `outer`, with holes inside `inners` (each run clockwise about the
/// face's normal, whichever way it is given).
#[pyfunction]
#[pyo3(signature = (outer, inners=Vec::new()))]
fn make_face(outer: Handle, inners: Vec<Handle>) -> PyResult<Handle> {
    with_model(|m| {
        // Fresh wires through the given ones' edges (a wire bounds one face only).
        let rewire = |m: &mut Model, w: &Ref| {
            let edges = wire_edges(m, w)?;
            make::wire(m, &edges)
        };
        let outer = rewire(m, &outer.shape)?;
        // An open outer wire makes an invalid face (the caller checks validity).
        let open = WireId::from_any(outer.id).is_some_and(|w| m.wire_is_closed(w).is_ok_and(|closed| !closed));
        if open && inners.is_empty() {
            return make::open_face(m, outer);
        }
        let face = make::planar_face(m, outer)?;
        if inners.is_empty() {
            return Ok(face);
        }
        let holes = inners.iter().map(|h| rewire(m, &h.shape)).collect::<kentron::Result<Vec<_>>>()?;
        make::face_with_holes(m, face, &holes)
    })
    .map(handle)
}

/// `profile` (a face or wire) swept along `v`: a prism's faces in CadQuery's order, those
/// swept from the profile's edges first and its ends last, which is what an asymmetric
/// chamfer's first face, and indexing into its faces, go by. [`extrude`], with its history:
/// each profile sub-shape (by node) with what it swept, each profile face's first and last
/// faces in the result, and each profile edge's and vertex's copy at the end.
#[pyfunction]
#[allow(clippy::type_complexity)]
fn extrude_recorded(profile: Handle, v: Xyz) -> PyResult<(Handle, Vec<(Handle, Vec<Handle>)>, Vec<(Handle, Handle, Handle)>, Vec<(Handle, Handle)>)> {
    with_model(|m| {
        let swept = sweep::extrude(m, profile.shape, vector(v))?;
        let generated = swept.history().iter().map(|(n, s)| (handle(Ref::to(*n)), s.iter().map(|&x| handle(x)).collect())).collect();
        let ends = swept.ends().iter().map(|&(n, a, b)| (handle(Ref::to(n)), handle(a), handle(b))).collect();
        let copies = swept.copies().iter().map(|&(n, c)| (handle(Ref::to(n)), handle(c))).collect();
        // (As `extrude` gives it: the sides first; the faces are the same.)
        Ok((handle(sides_first(m, &swept, profile.shape)?), generated, ends, copies))
    })
}

#[pyfunction]
fn extrude(profile: Handle, v: Xyz) -> PyResult<Handle> {
    with_model(|m| {
        let swept = sweep::extrude(m, profile.shape, vector(v))?;
        sides_first(m, &swept, profile.shape)
    })
    .map(handle)
}

/// The planar face `profile` swept along `v` with its sides leaning in by `angle` radians
/// (out for a negative one), arcs the draft closes narrowing to points.
#[pyfunction]
fn extrude_drafted(profile: Handle, v: Xyz, angle: f64) -> PyResult<Handle> {
    with_model(|m| Ok(sweep::extrude_drafted(m, profile.shape, vector(v), angle)?)).map(handle)
}

/// The solid `swept` from `profile` with its shell's faces swept from the profile's edges
/// (in their order) before the others; as it is if it is not one solid of one shell.
fn sides_first(m: &mut Model, swept: &sweep::Sweep, profile: Ref) -> kentron::Result<Ref> {
    use kentron::topo::{child, SolidId};
    let Some(solid) = SolidId::from_any(swept.shape.id) else { return Ok(swept.shape) };
    let shells = m.solid(solid)?.shells().to_vec();
    let [shell] = shells[..] else { return Ok(swept.shape) };
    if !m.solid(solid)?.embedded().is_empty() {
        return Ok(swept.shape);
    }
    let faces = m.shell(shell.id)?.faces().to_vec();
    let mut sides: Vec<AnyId> = Vec::new();
    for edge in m.ids_below(profile.id, Kind::Edge)? {
        for g in swept.generated(Ref::to(edge)) {
            if g.kind() == Kind::Face && !sides.contains(&g.id) {
                sides.push(g.id);
            }
        }
    }
    let rank = |f: &kentron::topo::Child<FaceId>| sides.iter().position(|&n| n == f.id.into()).unwrap_or(sides.len());
    let mut ordered = faces.clone();
    ordered.sort_by_key(rank);
    if ordered.iter().map(|f| f.id).eq(faces.iter().map(|f| f.id)) {
        return Ok(swept.shape);
    }
    let ordered: Vec<_> = ordered.iter().map(|f| child(f.id, f.reversed, f.placement)).collect();
    let new_shell: ShellId = m.add_shell(&ordered)?;
    let new_solid = m.add_solid(&[child(new_shell, shell.reversed, shell.placement)])?;
    Ok(reference(new_solid.into(), swept.shape.reversed, swept.shape.placement, false))
}

/// `profile` revolved by `angle` degrees about the axis through `origin` along `axis`.
#[pyfunction]
fn revolve(profile: Handle, origin: Xyz, axis: Xyz, angle: f64) -> PyResult<Handle> {
    let axis = Axis::new(point(origin), direction(axis)?);
    with_model(|m| sweep::revolve(m, profile.shape, axis, angle.to_radians()).map(|s| s.shape)).map(handle)
}

/// [`revolve`], with its history: each profile sub-shape (by node) with what it swept, each
/// profile face's first and last faces (where the revolution is not whole), and each
/// profile edge's and vertex's copy at its end.
#[pyfunction]
#[allow(clippy::type_complexity)]
fn revolve_recorded(profile: Handle, origin: Xyz, axis: Xyz, angle: f64) -> PyResult<(Handle, Vec<(Handle, Vec<Handle>)>, Vec<(Handle, Handle, Handle)>, Vec<(Handle, Handle)>)> {
    let axis = Axis::new(point(origin), direction(axis)?);
    with_model(|m| {
        let swept = sweep::revolve(m, profile.shape, axis, angle.to_radians())?;
        let generated = swept.history().iter().map(|(n, s)| (handle(Ref::to(*n)), s.iter().map(|&x| handle(x)).collect())).collect();
        let ends = swept.ends().iter().map(|&(n, a, b)| (handle(Ref::to(n)), handle(a), handle(b))).collect();
        let copies = swept.copies().iter().map(|&(n, c)| (handle(Ref::to(n)), handle(c))).collect();
        Ok((handle(swept.shape), generated, ends, copies))
    })
}

/// The loft through `sections` (wires, or vertices at the ends), passing through them
/// spaced as `spacing` says: "chordal" (by their distances apart), "centripetal" (by those
/// distances' square roots) or "uniform" (evenly), CadQuery's names. Their edges are
/// matched as `matching` says: "rays" (by where their edges lie), "length", or "as_given" (in
/// order, none turned or restarted: sections known to correspond, as turned copies of one). With
/// `exact`, B-spline section edges are kept as they are, the surface holding them exactly.
#[pyfunction]
#[pyo3(signature = (sections, solid=true, ruled=false, spacing="chordal", matching="rays", exact=false))]
fn make_loft(sections: Vec<Handle>, solid: bool, ruled: bool, spacing: &str, matching: &str, exact: bool) -> PyResult<Handle> {
    let sections: Vec<Ref> = sections.iter().map(|h| h.shape).collect();
    let spacing = match spacing.to_ascii_lowercase().as_str() {
        "chordal" | "chordlength" => loft::Spacing::ByDistance,
        "centripetal" => loft::Spacing::ByRootDistance,
        "uniform" => loft::Spacing::Even,
        other => return Err(PyValueError::new_err(format!("unknown loft parametrization {other}"))),
    };
    let matching = match matching {
        "rays" => loft::Matching::ByRays,
        "length" => loft::Matching::ByLength,
        "as_given" => loft::Matching::AsGiven,
        other => return Err(PyValueError::new_err(format!("unknown loft matching {other}"))),
    };
    with_model(|m| loft::loft(m, &sections, &loft::LoftOptions { solid, ruled, matching, spacing, exact_splines: exact }).map(|l| l.shape)).map(handle)
}

/// [`make_loft`], with its history: each section edge and vertex (by node) with what it
/// lofted, and the caps on the first and last sections (of a solid).
#[pyfunction]
#[pyo3(signature = (sections, solid=true, ruled=false, spacing="chordal", matching="rays"))]
#[allow(clippy::type_complexity)]
fn make_loft_recorded(sections: Vec<Handle>, solid: bool, ruled: bool, spacing: &str, matching: &str) -> PyResult<(Handle, Vec<(Handle, Vec<Handle>)>, (Option<Handle>, Option<Handle>))> {
    let sections: Vec<Ref> = sections.iter().map(|h| h.shape).collect();
    let spacing = match spacing.to_ascii_lowercase().as_str() {
        "chordal" | "chordlength" => loft::Spacing::ByDistance,
        "centripetal" => loft::Spacing::ByRootDistance,
        "uniform" => loft::Spacing::Even,
        other => return Err(PyValueError::new_err(format!("unknown loft parametrization {other}"))),
    };
    let matching = match matching {
        "rays" => loft::Matching::ByRays,
        "length" => loft::Matching::ByLength,
        "as_given" => loft::Matching::AsGiven,
        other => return Err(PyValueError::new_err(format!("unknown loft matching {other}"))),
    };
    with_model(|m| {
        let lofted = loft::loft(m, &sections, &loft::LoftOptions { solid, ruled, matching, spacing, exact_splines: false })?;
        let generated = lofted.history().iter().map(|(n, s)| (handle(Ref::to(*n)), s.iter().map(|&x| handle(x)).collect())).collect();
        let [first, last] = lofted.caps();
        Ok((handle(lofted.shape), generated, (first.map(handle), last.map(handle))))
    })
}

/// A planar wire offset in its plane ("arc" or "intersection" joins); if `open`, an open
/// wire on one side only (to the right of its direction for a positive distance), its ends
/// not gone round.
#[pyfunction]
#[pyo3(signature = (wire, distance, join="arc", open=false))]
fn offset_wire(wire: Handle, distance: f64, join: &str, open: bool) -> PyResult<Handle> {
    let join = join_of(join)?;
    with_model(|m| if open { offset::open_planar_wire(m, wire.shape, distance, join) } else { offset::planar_wire(m, wire.shape, distance, join) }).map(handle)
}

/// A solid or shell offset along its faces' normals.
#[pyfunction]
#[pyo3(signature = (shape, distance, join="arc"))]
fn offset_shape(shape: Handle, distance: f64, join: &str) -> PyResult<Handle> {
    let join = join_of(join)?;
    with_model(|m| offset::shape(m, shape.shape, distance, join)).map(handle)
}

/// The smallest distance between two shapes, and the closest points.
#[pyfunction]
fn distance(a: Handle, b: Handle) -> PyResult<(f64, Xyz, Xyz)> {
    let d = with_model(|m| kentron::distance::distance(m, a.shape, b.shape))?;
    Ok((d.value, (d.on_first.x, d.on_first.y, d.on_first.z), (d.on_second.x, d.on_second.y, d.on_second.z)))
}

/// Where a point lies with respect to a shape's solids: "in", "out" or "on".
#[pyfunction]
fn classify_point(shape: Handle, point: Xyz) -> PyResult<&'static str> {
    let p = kentron::math::Point::new(point.0, point.1, point.2);
    let at = with_model(|m| kentron::boolean::classify_point(m, shape.shape, p))?;
    Ok(match at {
        kentron::boolean::PointLocation::Inside => "in",
        kentron::boolean::PointLocation::Outside => "out",
        kentron::boolean::PointLocation::Boundary => "on",
    })
}

/// The shape's faces as one triangle mesh: points and index triples.
#[pyfunction]
#[pyo3(signature = (shape, tolerance, angular=0.5, relative=false))]
fn triangulate(shape: Handle, tolerance: f64, angular: f64, relative: bool) -> PyResult<(Vec<Xyz>, Vec<(u32, u32, u32)>)> {
    let options = kentron::meshing::MeshOptions { deflection: tolerance, angle: angular, relative };
    let (nodes, triangles) = with_model(|m| kentron::meshing::triangulate(m, shape.shape, options))?;
    Ok((nodes.iter().map(|p| (p.x, p.y, p.z)).collect(), triangles.iter().map(|t| (t[0], t[1], t[2])).collect()))
}

/// A shape's mesh kept on the Rust side (for analyses over it, without a Python object per
/// node).
#[pyclass(frozen, module = "pykentron._kentron")]
struct Mesh {
    nodes: Vec<kentron::math::Point>,
    triangles: Vec<[u32; 3]>,
}

#[pymethods]
impl Mesh {
    /// How many nodes and triangles.
    fn counts(&self) -> (usize, usize) {
        (self.nodes.len(), self.triangles.len())
    }

    /// The nodes' coordinates (f64, x y z per node) and the triangles' node indices (u32,
    /// three per triangle), as native-endian bytes.
    fn arrays<'py>(&self, py: Python<'py>) -> (Bound<'py, pyo3::types::PyBytes>, Bound<'py, pyo3::types::PyBytes>) {
        let nodes: Vec<u8> = self.nodes.iter().flat_map(|p| [p.x, p.y, p.z]).flat_map(f64::to_ne_bytes).collect();
        let triangles: Vec<u8> = self.triangles.iter().flatten().flat_map(|i| i.to_ne_bytes()).collect();
        (pyo3::types::PyBytes::new(py, &nodes), pyo3::types::PyBytes::new(py, &triangles))
    }
}

/// The shape's mesh, as `triangulate` makes it, kept on the Rust side.
#[pyfunction]
#[pyo3(signature = (shape, tolerance, angular, relative=false))]
fn mesh(shape: Handle, tolerance: f64, angular: f64, relative: bool) -> PyResult<Mesh> {
    let options = kentron::meshing::MeshOptions { deflection: tolerance, angle: angular, relative };
    let (nodes, triangles) = with_model(|m| kentron::meshing::triangulate(m, shape.shape, options))?;
    Ok(Mesh { nodes, triangles })
}

/// Which points of the grid `xs` x `ys` x `zs` lie inside the mesh (by its crossings along
/// +Z): one byte (0 or 1) per point, x-major.
#[pyfunction]
fn voxelize<'py>(py: Python<'py>, mesh: &Mesh, xs: Vec<f64>, ys: Vec<f64>, zs: Vec<f64>) -> Bound<'py, pyo3::types::PyBytes> {
    let inside = kentron::mesh::voxelize(&mesh.nodes, &mesh.triangles, &xs, &ys, &zs);
    let bytes: Vec<u8> = inside.into_iter().map(u8::from).collect();
    pyo3::types::PyBytes::new(py, &bytes)
}

/// A voxel grid's morphology: `operation` ("erode", "dilate", "open" or "close") of the grid
/// `cells` (one byte per cell, x-major, of sizes `dims`) by the structuring element
/// `element` (likewise, of odd sizes `element_dims`, centred), cells outside empty; one
/// byte (0 or 1) per cell.
#[pyfunction]
fn morphology<'py>(py: Python<'py>, operation: &str, cells: &[u8], dims: [usize; 3], element: &[u8], element_dims: [usize; 3]) -> PyResult<Bound<'py, pyo3::types::PyByteArray>> {
    use kentron::voxels;
    if cells.len() != dims.iter().product::<usize>() {
        return Err(PyValueError::new_err("the cells do not fill the grid's sizes"));
    }
    let to_bool = |bytes: &[u8]| bytes.iter().map(|&b| b != 0).collect::<Vec<bool>>();
    let shape = voxels::Element::new(&to_bool(element), element_dims).ok_or_else(|| PyValueError::new_err("a structuring element of odd sizes, filled"))?;
    let grid = to_bool(cells);
    let out = match operation {
        "erode" => voxels::erode(&grid, dims, &shape),
        "dilate" => voxels::dilate(&grid, dims, &shape),
        "open" => voxels::open(&grid, dims, &shape),
        "close" => voxels::close(&grid, dims, &shape),
        other => return Err(PyValueError::new_err(format!("no morphology operation {other:?}"))),
    };
    pyo3::types::PyByteArray::new_with(py, out.len(), |bytes| {
        for (b, &v) in bytes.iter_mut().zip(&out) {
            *b = u8::from(v);
        }
        Ok(())
    })
}

/// A voxel grid's connected parts (cells sharing a face), in the order of their first cells:
/// their numbers of cells and their centres (mean cell indices).
#[pyfunction]
fn components(cells: &[u8], dims: [usize; 3]) -> PyResult<(Vec<usize>, Vec<Xyz>)> {
    if cells.len() != dims.iter().product::<usize>() {
        return Err(PyValueError::new_err("the cells do not fill the grid's sizes"));
    }
    let grid: Vec<bool> = cells.iter().map(|&b| b != 0).collect();
    let found = kentron::voxels::components(&grid, dims);
    Ok(found.into_iter().map(|(n, c)| (n, (c[0], c[1], c[2]))).unzip())
}

/// Writes the shape's mesh to an STL file (`tolerance` relative to each edge's size where
/// `relative`).
#[pyfunction]
#[pyo3(signature = (shape, path, tolerance, angular=0.5, ascii=false, relative=false))]
fn write_stl(shape: Handle, path: &str, tolerance: f64, angular: f64, ascii: bool, relative: bool) -> PyResult<()> {
    let options = kentron::meshing::MeshOptions { deflection: tolerance, angle: angular, relative };
    let (nodes, triangles) = with_model(|m| kentron::meshing::triangulate(m, shape.shape, options))?;
    let mut f = std::fs::File::create(path).map_err(|e| PyValueError::new_err(format!("{path}: {e}")))?;
    kentron::io::stl::write(&nodes, &triangles, &mut f, ascii).map_err(|e| PyValueError::new_err(e.to_string()))
}

/// The shape with faces on the same surfaces, and edges on the same curves, merged.
#[pyfunction]
fn unify_same_domain(shape: Handle) -> PyResult<Handle> {
    with_model(|m| kentron::unify::unify_same_domain(m, shape.shape)).map(handle)
}

/// A solid hollowed out to walls of `thickness`, open at `faces`.
#[pyfunction]
#[pyo3(signature = (shape, faces, thickness, join="arc"))]
fn thick_solid(shape: Handle, faces: Vec<Handle>, thickness: f64, join: &str) -> PyResult<Handle> {
    let join = join_of(join)?;
    let faces: Vec<Ref> = faces.iter().map(|h| h.shape).collect();
    with_model(|m| offset::thick_solid(m, shape.shape, &faces, thickness, join)).map(handle)
}

fn join_of(name: &str) -> PyResult<offset::Join> {
    match name {
        "arc" => Ok(offset::Join::Arc),
        "intersection" => Ok(offset::Join::Intersection),
        other => Err(PyValueError::new_err(format!("unknown join {other}"))),
    }
}

/// `shape` with `edges` rounded by `radius`.
#[pyfunction]
fn fillet(shape: Handle, edges: Vec<Handle>, radius: f64) -> PyResult<Handle> {
    let edges: Vec<Ref> = edges.iter().map(|h| h.shape).collect();
    with_model(|m| blend::fillet(m, shape.shape, &edges, radius)).map(handle)
}

/// A compound of `shapes`.
#[pyfunction]
fn make_compound(shapes: Vec<Handle>) -> PyResult<Handle> {
    // (Compound members are boundary parts: an embedded part's handle is taken as one.)
    let members: Vec<Ref> = shapes.iter().map(|s| reference(s.shape.id, s.shape.reversed, s.shape.placement, false)).collect();
    with_model(|m| Ok(Ref::to(m.add_compound(&members)?))).map(handle)
}

/// A copy of `shape` with its geometry moved by `rows` (any similarity, reflections
/// included), its own placement applied too.
#[pyfunction]
fn transformed(shape: Handle, rows: Rows) -> PyResult<Handle> {
    let t = Transform::from_rows(rows).ok_or_else(|| PyValueError::new_err("a singular transformation"))?;
    with_model(|m| {
        let placement = shape.shape.transform();
        let unplaced = with_placement(&shape.shape, None);
        modify::transform(m, unplaced, &(t * placement), Default::default())
    })
    .map(handle)
}

// --- booleans ------------------------------------------------------------------------------

#[pyfunction]
fn union(a: Handle, b: Handle) -> PyResult<Handle> {
    with_model(|m| boolean::union(m, a.shape, b.shape)).map(handle)
}

#[pyfunction]
fn difference(a: Handle, b: Handle) -> PyResult<Handle> {
    with_model(|m| boolean::difference(m, a.shape, b.shape)).map(handle)
}

#[pyfunction]
fn intersection(a: Handle, b: Handle) -> PyResult<Handle> {
    with_model(|m| boolean::intersection(m, a.shape, b.shape)).map(handle)
}

/// `tool` with its plane faces within `tolerance` of plane faces of `reference` taken onto
/// them (a fuzzy boolean's operand).
#[pyfunction]
fn snapped(tool: Handle, reference: Handle, tolerance: f64) -> PyResult<Handle> {
    with_model(|m| boolean::snapped(m, tool.shape, reference.shape, tolerance)).map(handle)
}

#[pyfunction]
fn section(a: Handle, b: Handle) -> PyResult<Handle> {
    with_model(|m| boolean::section(m, a.shape, b.shape)).map(handle)
}

// --- queries -------------------------------------------------------------------------------

/// (volume, centre of mass).
#[pyfunction]
fn volume(shape: Handle) -> PyResult<(f64, Xyz)> {
    with_model(|m| {
        // Solids from their faces' terms, which the model keeps.
        if let Some((volume, center)) = properties::solid_volume(m, shape.shape) {
            return Ok((volume, xyz(center)));
        }
        let p = properties::volume(m, shape.shape);
        Ok((p.mass, xyz(p.center_of_mass)))
    })
}

/// (area, centre of mass).
#[pyfunction]
fn area(shape: Handle) -> PyResult<(f64, Xyz)> {
    with_model(|m| {
        let p = properties::area(m, shape.shape);
        Ok((p.mass, xyz(p.center_of_mass)))
    })
}

/// (length, centre of mass).
#[pyfunction]
fn length(shape: Handle) -> PyResult<(f64, Xyz)> {
    with_model(|m| {
        let p = properties::length(m, shape.shape);
        Ok((p.mass, xyz(p.center_of_mass)))
    })
}

/// (min corner, max corner); with `use_meshes`, faces carrying meshes count by them.
#[pyfunction]
#[pyo3(signature = (shape, use_meshes=false))]
fn bounding_box(shape: Handle, use_meshes: bool) -> PyResult<(Xyz, Xyz)> {
    with_model(|m| {
        let b = if use_meshes { properties::bounding_box_using_meshes(m, shape.shape) } else { properties::tight_bounding_box(m, shape.shape) };
        Ok((xyz(b.min), xyz(b.max)))
    })
}

/// No validity errors.
#[pyfunction]
fn is_valid(shape: Handle) -> PyResult<bool> {
    with_model(|m| Ok(validity::check(m, shape.shape).errors().next().is_none()))
}

/// The validity errors' descriptions.
#[pyfunction]
fn problems(shape: Handle) -> PyResult<Vec<String>> {
    with_model(|m| Ok(validity::check(m, shape.shape).errors().map(|p| p.description.clone()).collect()))
}

/// The distinct sub-shapes of a kind, in order of first occurrence (edges collapsed to a
/// point left out if `skip_degenerate`). Wires: the free-standing ones, then the faces'
/// boundaries (as wires, see [`loop_wire`]).
#[pyfunction]
#[pyo3(signature = (shape, kind, skip_degenerate=false))]
fn subshapes(shape: Handle, kind: &str, skip_degenerate: bool) -> PyResult<Vec<Handle>> {
    let kind = kind_of(kind)?;
    with_model(|m| {
        let mut found = m.occurrences(&shape.shape, kind)?;
        if kind == Kind::Wire {
            for face in m.occurrences(&shape.shape, Kind::Face)? {
                found.extend(face_wires(m, &face)?);
            }
        }
        if skip_degenerate && kind == Kind::Edge {
            found.retain(|e| EdgeId::from_any(e.id).is_some_and(|e| m.edge(e).is_ok_and(|e| !e.is_degenerate())));
        }
        Ok(found.into_iter().map(handle).collect())
    })
}

/// The direct children (a face's boundaries as wires).
#[pyfunction]
fn children(shape: Handle) -> PyResult<Vec<Handle>> {
    with_model(|m| {
        let kids = m.children(shape.shape.id)?;
        kids.into_iter().map(|c| presented_child(m, &shape.shape, c).map(handle)).collect()
    })
}

#[pyfunction]
fn vertex_point(vertex: Handle) -> PyResult<Xyz> {
    with_model(|m| Ok(xyz(m.placed_point(&vertex.shape)?)))
}

#[pyfunction]
fn tolerance(shape: Handle) -> PyResult<f64> {
    with_model(|m| Ok(m.tolerance_of(shape.shape.id)?.unwrap_or(kentron::tolerance::LINEAR)))
}

/// The kind of a face's surface: "PLANE", "CYLINDER", "CONE", "SPHERE", "TORUS",
/// "BEZIER", "BSPLINE", "REVOLUTION", "EXTRUSION", "OFFSET" or "OTHER" (CadQuery's names).
#[pyfunction]
fn surface_type(face: Handle) -> PyResult<&'static str> {
    with_model(|m| {
        fn name(s: &Surface) -> &'static str {
            match s {
                Surface::Plane(_) => "PLANE",
                Surface::Cylinder(_) => "CYLINDER",
                Surface::Cone(_) => "CONE",
                Surface::Sphere(_) => "SPHERE",
                Surface::Torus(_) => "TORUS",
                Surface::Bezier(_) => "BEZIER",
                Surface::BSpline(_) => "BSPLINE",
                Surface::Revolution(_) => "REVOLUTION",
                Surface::Extrusion(_) => "EXTRUSION",
                Surface::Offset(_) => "OFFSET",
                Surface::Trimmed(t) => name(t.basis()),
            }
        }
        let face = FaceId::from_any(face.shape.id).and_then(|f| m.face(f).ok());
        Ok(face.map_or("OTHER", |f| name(f.surface())))
    })
}

/// The kind of an edge's curve: "LINE", "CIRCLE", "ELLIPSE", "HYPERBOLA", "PARABOLA",
/// "BEZIER", "BSPLINE", "OFFSET" or "OTHER".
#[pyfunction]
fn curve_type(edge: Handle) -> PyResult<&'static str> {
    with_model(|m| {
        fn name(c: &Curve) -> &'static str {
            match c {
                Curve::Line(_) => "LINE",
                Curve::Circle(_) => "CIRCLE",
                Curve::Ellipse(_) => "ELLIPSE",
                Curve::Hyperbola(_) => "HYPERBOLA",
                Curve::Parabola(_) => "PARABOLA",
                Curve::Bezier(_) => "BEZIER",
                Curve::BSpline(_) => "BSPLINE",
                Curve::Offset(_) => "OFFSET",
                Curve::Trimmed(t) => name(t.basis()),
            }
        }
        Ok(edge_curve(m, &edge.shape).map_or("OTHER", |(c, _, _)| name(&c)))
    })
}

/// Points along an edge (as used: reversed edges run backwards), at fractions `ts` of its
/// range.
#[pyfunction]
fn edge_points(edge: Handle, ts: Vec<f64>) -> PyResult<Vec<Xyz>> {
    with_model(|m| {
        let Some((c, a, b)) = edge_curve(m, &edge.shape) else {
            let (v, _) = m.placed_ends(&edge.shape)?;
            return Ok(vec![xyz(m.placed_point(&v)?); ts.len()]);
        };
        let reversed = edge.shape.reversed;
        Ok(ts
            .iter()
            .map(|&t| {
                let s = if reversed { 1.0 - t } else { t };
                xyz(c.point(a + (b - a) * s))
            })
            .collect())
    })
}

/// The unit tangent of an edge (as used) at fraction `t` of its range.
#[pyfunction]
fn edge_tangent(edge: Handle, t: f64) -> PyResult<Xyz> {
    with_model(|m| {
        let (c, a, b) = edge_curve(m, &edge.shape).ok_or_else(|| kentron::Error::InvalidInput("a degenerate edge".into()))?;
        let reversed = edge.shape.reversed;
        let s = if reversed { 1.0 - t } else { t };
        let d = c.d1(a + (b - a) * s).1.normalized();
        Ok(xyz(Point::ORIGIN + if reversed { -d } else { d }))
    })
}

/// (radius, centre) of a circular edge.
#[pyfunction]
fn edge_circle(edge: Handle) -> PyResult<Option<(f64, Xyz)>> {
    with_model(|m| {
        Ok(match edge_curve(m, &edge.shape) {
            Some((Curve::Circle(c), _, _)) => Some((c.radius(), xyz(c.center()))),
            _ => None,
        })
    })
}

/// The face's outward unit normal (as used) at the surface point nearest `p`.
#[pyfunction]
fn face_normal_at(face: Handle, p: Xyz) -> PyResult<Xyz> {
    with_model(|m| {
        let s = placed_surface(m, &face.shape)?;
        let (u, v) = nearest_parameters(&s, point(p));
        let (_, du, dv) = s.d1(u, v);
        let n = du.cross(dv).normalized();
        let n = if m.outward_against_normal(&face.shape)? { -n } else { n };
        Ok(xyz(Point::ORIGIN + n))
    })
}

/// The face's centre of its parameter range (for a normal "at the centre").
#[pyfunction]
fn face_uv_center_point(face: Handle) -> PyResult<Xyz> {
    with_model(|m| {
        let s = placed_surface(m, &face.shape)?;
        let (u0, u1, v0, v1) = m.face_uv_bounds(face_id(&face.shape)?);
        Ok(xyz(s.point(0.5 * (u0 + u1), 0.5 * (v0 + v1))))
    })
}

/// The parameters of the point of `s` nearest `p`: closed-form where the surface has them,
/// refined by Gauss-Newton steps.
fn nearest_parameters(s: &Surface, p: Point) -> (f64, f64) {
    // (Where the surface has no closed-form inverse, from its nearest point found over the
    // whole of it: Newton steps from the middle of a free-form surface can end on another
    // fold of it, or a period or more off.)
    let (mut u, mut v) = s.parameters(p).unwrap_or_else(|| {
        let (u, v, _) = kentron::geometry::extrema::nearest_on_surface(p, s, None);
        (u, v)
    });
    for _ in 0..30 {
        let (q, du, dv) = s.d1(u, v);
        let r = q - p;
        let (a, b, c) = (du.dot(du), du.dot(dv), dv.dot(dv));
        let det = a * c - b * b;
        if det.abs() <= 1e-300 {
            break;
        }
        let (g1, g2) = (r.dot(du), r.dot(dv));
        let (x, y) = ((-g1 * c + g2 * b) / det, (-g2 * a + g1 * b) / det);
        u += x;
        v += y;
        if x.abs() + y.abs() <= 1e-14 {
            break;
        }
    }
    // (Periodic parameters in the surface's own period.)
    let (u0, _, v0, _) = s.bounds();
    if let (Some(period), true) = (s.u_period(), u0.is_finite()) {
        u = u0 + (u - u0).rem_euclid(period);
    }
    if let (Some(period), true) = (s.v_period(), v0.is_finite()) {
        v = v0 + (v - v0).rem_euclid(period);
    }
    (u, v)
}

// --- files ---------------------------------------------------------------------------------

/// Reads a BRep file.
#[pyfunction]
fn read_brep(path: &str) -> PyResult<Handle> {
    let mut f = std::fs::File::open(path).map_err(|e| PyValueError::new_err(format!("{path}: {e}")))?;
    with_model(|m| kentron::io::brep::read(m, &mut f)).map(handle)
}

/// Reads a binary BRep file's contents.
#[pyfunction]
fn read_brep_binary(data: &[u8]) -> PyResult<Handle> {
    with_model(|m| kentron::io::brep::read_binary(m, &mut &data[..])).map(handle)
}

/// A shape in OCCT's binary BRep format (`BinTools`), as bytes.
#[pyfunction]
fn write_brep_binary(py: Python<'_>, shape: Handle) -> PyResult<Py<pyo3::types::PyBytes>> {
    let mut out = Vec::new();
    with_model(|m| kentron::io::brep::write_binary(m, shape.shape, &mut out))?;
    Ok(pyo3::types::PyBytes::new(py, &out).unbind())
}

/// Writes a BRep file.
#[pyfunction]
fn write_brep(shape: Handle, path: &str) -> PyResult<()> {
    let mut f = std::fs::File::create(path).map_err(|e| PyValueError::new_err(format!("{path}: {e}")))?;
    with_model(|m| kentron::io::brep::write(m, shape.shape, &mut f, &Default::default()))
}

/// True for a path ending in `.binstep` (STEP in binary; read either way by its content).
fn is_binstep_path(path: &str) -> bool {
    std::path::Path::new(path).extension().is_some_and(|e| e.eq_ignore_ascii_case("binstep"))
}

/// Reads a STEP file's shapes as one (a compound of its products' shapes, placed).
#[pyfunction]
fn read_step(path: &str) -> PyResult<Handle> {
    let mut f = std::fs::File::open(path).map_err(|e| PyValueError::new_err(format!("{path}: {e}")))?;
    with_model(|m| kentron::io::step::read(m, &mut f)).map(handle)
}

/// A STEP file's products: per root, (name, shape or None, placement rows, colour or None,
/// children).
#[pyfunction]
fn read_step_assembly(py: Python<'_>, path: &str) -> PyResult<Vec<Py<PyAny>>> {
    let mut f = std::fs::File::open(path).map_err(|e| PyValueError::new_err(format!("{path}: {e}")))?;
    let roots = with_model(|m| kentron::io::step::read_assembly(m, &mut f))?;
    fn convert(py: Python<'_>, node: &kentron::io::step::Node) -> PyResult<Py<PyAny>> {
        let children = node.children.iter().map(|c| convert(py, c)).collect::<PyResult<Vec<_>>>()?;
        let shape = node.shape.map(handle);
        let color = node.color.map(|c| (c[0], c[1], c[2], node.alpha.unwrap_or(1.0)));
        let extras = pyo3::types::PyDict::new(py);
        let subshapes: Vec<_> = node.subshapes.iter().map(|s| (handle(s.shape), s.name.clone(), s.color.map(|c| (c[0], c[1], c[2], c[3])), s.layer.clone())).collect();
        extras.set_item("subshapes", subshapes)?;
        extras.set_item("material", node.material.as_ref().map(|m| (m.name.clone(), m.description.clone(), m.density, m.density_unit.clone())))?;
        Ok((node.name.clone(), shape, node.placement.rows(), color, children, extras).into_pyobject(py)?.into_any().unbind())
    }
    roots.iter().map(|n| convert(py, n)).collect()
}

/// A STEP length unit by CadQuery's name for it ("MM", "CM", "M", "KM", "INCH", "FT", "MI",
/// "UM", "NM").
fn length_unit(name: &str) -> PyResult<kentron::io::step::LengthUnit> {
    use kentron::io::step::LengthUnit::*;
    Ok(match name.to_ascii_uppercase().as_str() {
        "MM" => Millimetre,
        "CM" => Centimetre,
        "M" => Metre,
        "KM" => Kilometre,
        "UM" => Micrometre,
        "NM" => Nanometre,
        "INCH" | "IN" => Inch,
        "FT" => Foot,
        "MI" => Mile,
        other => return Err(PyValueError::new_err(format!("unknown length unit {other}"))),
    })
}

/// Writes one shape to a STEP file as a product named `name`, its lengths in `unit` (the
/// file declaring it).
/// `shape` (a wire or an edge: a wire; a face: a face) projected onto the face `target`
/// along `direction`.
#[pyfunction]
fn project_along(shape: Handle, target: Handle, direction: Xyz) -> PyResult<Handle> {
    let d = vector(direction);
    with_model(|m| match shape.shape.kind() {
        Kind::Face => kentron::project::face_along(m, shape.shape, target.shape, d),
        Kind::Edge => {
            let w = make::wire(m, &[shape.shape])?;
            kentron::project::wire_along(m, w, target.shape, d)
        }
        _ => kentron::project::wire_along(m, shape.shape, target.shape, d),
    })
    .map(handle)
}

/// The characters of `text` to be seen that the font at `font_path` (its face `index`) lacks.
#[pyfunction]
#[pyo3(signature = (text, font_path, index = 0))]
fn missing_characters(text: &str, font_path: &str, index: u32) -> PyResult<Vec<char>> {
    kentron::text::missing_characters(&font_file(font_path)?, index, text).map_err(|e| PyValueError::new_err(e.to_string()))
}

fn font_file(path: &str) -> PyResult<Vec<u8>> {
    std::fs::read(path).map_err(|e| PyValueError::new_err(format!("{path}: {e}")))
}

/// The faces of `text` set in the font file at `font_path`, `size` high (its em), aligned
/// across (`left`, `center`, `right`) and up and down (`top`, `center`, `bottom`): a compound
/// of faces in the XY plane. A character the font lacks is set in the first of the `fallbacks`
/// (font file, face index) that has it.
#[pyfunction]
#[pyo3(signature = (text, size, font_path, halign, valign, fallbacks=Vec::new()))]
fn text(text: &str, size: f64, font_path: &str, halign: &str, valign: &str, fallbacks: Vec<(String, u32)>) -> PyResult<Handle> {
    use kentron::text::{Fallback, HorizontalAlignment as H, VerticalAlignment as V};
    let font = font_file(font_path)?;
    let files = fallbacks.iter().map(|(path, _)| font_file(path)).collect::<PyResult<Vec<_>>>()?;
    let fallbacks: Vec<Fallback> = files.iter().zip(&fallbacks).map(|(font, &(_, index))| Fallback { font, index }).collect();
    let h = match halign {
        "left" => H::Left,
        "center" => H::Center,
        "right" => H::Right,
        other => return Err(PyValueError::new_err(format!("unknown horizontal alignment {other}"))),
    };
    let v = match valign {
        "top" => V::Top,
        "center" => V::Center,
        "bottom" => V::Bottom,
        other => return Err(PyValueError::new_err(format!("unknown vertical alignment {other}"))),
    };
    with_model(|m| kentron::text::text_with_fallbacks(m, &font, &fallbacks, text, size, h, v)).map(handle)
}

#[pyfunction]
#[pyo3(signature = (shape, path, name, color=None, unit="MM"))]
fn write_step(shape: Handle, path: &str, name: &str, color: Option<Xyz>, unit: &str) -> PyResult<()> {
    let unit = length_unit(unit)?;
    let mut f = std::fs::File::create(path).map_err(|e| PyValueError::new_err(format!("{path}: {e}")))?;
    let color = color.map(|c| [c.0, c.1, c.2]);
    if is_binstep_path(path) {
        if unit != kentron::io::step::LengthUnit::Millimetre {
            return Err(PyNotImplementedError::new_err("binary STEP in units other than millimetres"));
        }
        return with_model(|m| kentron::io::step::write_binstep(m, shape.shape, name, color, &mut f));
    }
    with_model(|m| kentron::io::step::write_in(m, shape.shape, name, color, unit, &mut f))
}

/// Writes products to a STEP file: nested `(name, shape or None, placement rows, rgb or
/// None, children)` tuples, as `read_step_assembly` gives them.
#[pyfunction]
#[pyo3(signature = (path, roots, unit="MM"))]
fn write_step_assembly(path: &str, roots: Vec<Bound<'_, PyAny>>, unit: &str) -> PyResult<()> {
    let unit = length_unit(unit)?;
    // (name, shape, placement rows, (r, g, b[, a]), children[, {"subshapes": [(shape, name,
    // (r, g, b, a), layer)], "material": (name, description, density, unit)}])
    fn convert(node: &Bound<'_, PyAny>) -> PyResult<kentron::io::step::Node> {
        let tuple = node.cast::<pyo3::types::PyTuple>()?;
        let (name, shape, rows): (String, Option<Handle>, [[f64; 4]; 3]) = (tuple.get_item(0)?.extract()?, tuple.get_item(1)?.extract()?, tuple.get_item(2)?.extract()?);
        let color: Option<Vec<f64>> = tuple.get_item(3)?.extract()?;
        let children: Vec<Bound<'_, PyAny>> = tuple.get_item(4)?.extract()?;
        let placement = Transform::from_rows(rows).ok_or_else(|| PyValueError::new_err("a singular placement"))?;
        let mut subshapes = Vec::new();
        let mut material = None;
        if tuple.len() > 5 {
            let extras = tuple.get_item(5)?;
            if let Ok(list) = extras.get_item("subshapes") {
                let list: Vec<(Handle, Option<String>, Option<Vec<f64>>, Option<String>)> = list.extract()?;
                for (s, name, color, layer) in list {
                    let color = color.map(|c| [c[0], c[1], c[2], c.get(3).copied().unwrap_or(1.0)]);
                    subshapes.push(kentron::io::step::Subshape { shape: s.shape, name, color, layer });
                }
            }
            if let Ok(m) = extras.get_item("material") {
                let m: Option<(String, String, f64, String)> = m.extract()?;
                material = m.map(|(name, description, density, density_unit)| kentron::io::step::Material { name, description, density, density_unit });
            }
        }
        Ok(kentron::io::step::Node {
            name,
            shape: shape.map(|h| h.shape),
            color: color.as_ref().map(|c| [c[0], c[1], c[2]]),
            alpha: color.as_ref().and_then(|c| c.get(3).copied()).filter(|&a| a < 1.0),
            placement,
            children: children.iter().map(convert).collect::<PyResult<Vec<_>>>()?,
            subshapes,
            material,
            layer: None,
            definition: None,
            ..Default::default()
        })
    }
    let roots = roots.iter().map(convert).collect::<PyResult<Vec<_>>>()?;
    let mut f = std::fs::File::create(path).map_err(|e| PyValueError::new_err(format!("{path}: {e}")))?;
    if is_binstep_path(path) {
        if unit != kentron::io::step::LengthUnit::Millimetre {
            return Err(PyNotImplementedError::new_err("binary STEP in units other than millimetres"));
        }
        return with_model(|m| kentron::io::step::write_assembly_binstep(m, &roots, &mut f));
    }
    with_model(|m| kentron::io::step::write_assembly_in(m, &roots, unit, &mut f))
}

#[pymodule]
fn _kentron(m: &Bound<'_, PyModule>) -> PyResult<()> {
    profile::check_environment()?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(profile::profile, m)?)?;
    m.add_function(wrap_pyfunction!(profile::set_profile, m)?)?;
    m.add_function(wrap_pyfunction!(constraints::solve_assembly, m)?)?;
    m.add_function(wrap_pyfunction!(constraints::solve_sketch, m)?)?;
    m.add_class::<Handle>()?;
    m.add_class::<Mesh>()?;
    m.add_function(wrap_pyfunction!(is_closed, m)?)?;
    m.add_function(wrap_pyfunction!(make_box, m)?)?;
    m.add_function(wrap_pyfunction!(make_cylinder, m)?)?;
    m.add_function(wrap_pyfunction!(make_cone, m)?)?;
    m.add_function(wrap_pyfunction!(make_sphere, m)?)?;
    m.add_function(wrap_pyfunction!(make_torus, m)?)?;
    m.add_function(wrap_pyfunction!(make_vertex, m)?)?;
    m.add_function(wrap_pyfunction!(make_line, m)?)?;
    m.add_function(wrap_pyfunction!(make_line_between, m)?)?;
    m.add_function(wrap_pyfunction!(make_circle, m)?)?;
    m.add_function(wrap_pyfunction!(make_three_point_arc, m)?)?;
    m.add_function(wrap_pyfunction!(make_wire, m)?)?;
    m.add_function(wrap_pyfunction!(make_polygon, m)?)?;
    m.add_function(wrap_pyfunction!(make_face, m)?)?;
    m.add_function(wrap_pyfunction!(extended_face, m)?)?;
    m.add_function(wrap_pyfunction!(face_extended_by, m)?)?;
    m.add_function(wrap_pyfunction!(extrude, m)?)?;
    m.add_function(wrap_pyfunction!(extrude_drafted, m)?)?;
    m.add_function(wrap_pyfunction!(revolve, m)?)?;
    m.add_function(wrap_pyfunction!(make_loft, m)?)?;
    m.add_function(wrap_pyfunction!(offset_wire, m)?)?;
    m.add_function(wrap_pyfunction!(offset_shape, m)?)?;
    m.add_function(wrap_pyfunction!(thick_solid, m)?)?;
    m.add_function(wrap_pyfunction!(unify_same_domain, m)?)?;
    m.add_function(wrap_pyfunction!(triangulate, m)?)?;
    m.add_function(wrap_pyfunction!(mesh, m)?)?;
    m.add_function(wrap_pyfunction!(voxelize, m)?)?;
    m.add_function(wrap_pyfunction!(morphology, m)?)?;
    m.add_function(wrap_pyfunction!(components, m)?)?;
    m.add_function(wrap_pyfunction!(missing_characters, m)?)?;
    m.add_function(wrap_pyfunction!(text, m)?)?;
    m.add_function(wrap_pyfunction!(project_along, m)?)?;
    m.add_function(wrap_pyfunction!(write_step, m)?)?;
    m.add_function(wrap_pyfunction!(write_step_assembly, m)?)?;
    m.add_function(wrap_pyfunction!(distance, m)?)?;
    m.add_function(wrap_pyfunction!(classify_point, m)?)?;
    m.add_function(wrap_pyfunction!(write_stl, m)?)?;
    m.add_function(wrap_pyfunction!(fillet, m)?)?;
    m.add_function(wrap_pyfunction!(make_compound, m)?)?;
    m.add_function(wrap_pyfunction!(transformed, m)?)?;
    m.add_function(wrap_pyfunction!(union, m)?)?;
    m.add_function(wrap_pyfunction!(snapped, m)?)?;
    m.add_function(wrap_pyfunction!(extrude_recorded, m)?)?;
    m.add_function(wrap_pyfunction!(revolve_recorded, m)?)?;
    m.add_function(wrap_pyfunction!(make_loft_recorded, m)?)?;
    m.add_function(wrap_pyfunction!(difference, m)?)?;
    m.add_function(wrap_pyfunction!(intersection, m)?)?;
    m.add_function(wrap_pyfunction!(section, m)?)?;
    m.add_function(wrap_pyfunction!(volume, m)?)?;
    m.add_function(wrap_pyfunction!(area, m)?)?;
    m.add_function(wrap_pyfunction!(length, m)?)?;
    m.add_function(wrap_pyfunction!(bounding_box, m)?)?;
    m.add_function(wrap_pyfunction!(is_valid, m)?)?;
    m.add_function(wrap_pyfunction!(problems, m)?)?;
    m.add_function(wrap_pyfunction!(subshapes, m)?)?;
    m.add_function(wrap_pyfunction!(children, m)?)?;
    m.add_function(wrap_pyfunction!(vertex_point, m)?)?;
    m.add_function(wrap_pyfunction!(tolerance, m)?)?;
    m.add_function(wrap_pyfunction!(surface_type, m)?)?;
    m.add_function(wrap_pyfunction!(curve_type, m)?)?;
    m.add_function(wrap_pyfunction!(edge_points, m)?)?;
    m.add_function(wrap_pyfunction!(edge_tangent, m)?)?;
    m.add_function(wrap_pyfunction!(edge_circle, m)?)?;
    m.add_function(wrap_pyfunction!(face_normal_at, m)?)?;
    m.add_function(wrap_pyfunction!(face_uv_center_point, m)?)?;
    m.add_function(wrap_pyfunction!(read_brep, m)?)?;
    m.add_function(wrap_pyfunction!(read_brep_binary, m)?)?;
    m.add_function(wrap_pyfunction!(write_brep, m)?)?;
    m.add_function(wrap_pyfunction!(write_brep_binary, m)?)?;
    m.add_function(wrap_pyfunction!(read_step, m)?)?;
    m.add_function(wrap_pyfunction!(read_step_assembly, m)?)?;
    cadquery::register(m)?;
    Ok(())
}
