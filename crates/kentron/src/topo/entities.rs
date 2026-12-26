//! Entity records and reference values.
//!
//! Fields are crate-private so that the model can keep its invariants; read access is by
//! the getters below (all O(1) unless stated).

use crate::topo::geometry::Motion;
use crate::topo::geometry::{Curve, Curve2, Point, Point2, Polyline, Surface, Transform, TriangleMesh};
use crate::topo::ids::{AnyId, EdgeId, EdgeUseId, FaceId, Kind, LoopId, ShellId, SolidId, VertexId};

// ---------------------------------------------------------------------------------------
// References
// ---------------------------------------------------------------------------------------

/// Largest deviation (per entry of R·Rᵀ − I) accepted by [`is_rigid`].
pub const RIGID_TOLERANCE: f64 = 1e-9;

/// A typed id used in a direction, without placement. Stored by wires
/// (`Directed<EdgeId>`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Directed<I> {
    pub id: I,
    pub reversed: bool,
}

impl<I> Directed<I> {
    /// `id` used forward. O(1).
    pub fn forward(id: I) -> Self {
        Directed { id, reversed: false }
    }
    /// `id` used reversed. O(1).
    pub fn backward(id: I) -> Self {
        Directed { id, reversed: true }
    }
    /// The same use in the other direction. O(1).
    pub fn flipped(self) -> Self {
        Directed { id: self.id, reversed: !self.reversed }
    }
}

impl<I: Into<AnyId>> From<Directed<I>> for Ref {
    fn from(d: Directed<I>) -> Ref {
        Ref::oriented(d.id, d.reversed)
    }
}

/// A typed reference stored by a container: the child, whether it is used reversed, and
/// an optional rigid placement (`None` = identity). Shells hold `Child<FaceId>`, solids
/// `Child<ShellId>`, solid groups `Child<SolidId>`. Equality (`==`) is
/// [`Child::identical`].
#[derive(Debug, Clone, Copy)]
pub struct Child<I> {
    pub id: I,
    pub reversed: bool,
    pub placement: Option<Transform>,
    /// Reference slot for attributes (0 = none); managed by the model.
    pub(crate) slot: u64,
}

impl<I: Copy + PartialEq> Child<I> {
    /// `id` used forward, unplaced. O(1).
    pub fn forward(id: I) -> Self {
        Child { id, reversed: false, placement: None, slot: 0 }
    }
    /// `id` used reversed, unplaced. O(1).
    pub fn backward(id: I) -> Self {
        Child { id, reversed: true, placement: None, slot: 0 }
    }
    /// The same use with the opposite orientation. O(1).
    pub fn flipped(self) -> Self {
        Child { reversed: !self.reversed, ..self }
    }
    /// The same use moved by `t` after its current placement. O(1).
    pub fn placed(self, t: &Transform) -> Self {
        Child { placement: compose_placements(self.placement, Some(*t)), ..self }
    }
    /// The placement as a transform (identity when unplaced). O(1).
    pub fn transform(&self) -> Transform {
        self.placement.unwrap_or(Transform::IDENTITY)
    }
    /// Same child, ignoring orientation and placement. O(1).
    pub fn same_entity(&self, other: &Self) -> bool {
        self.id == other.id
    }
    /// Same child, orientation and placement (as [`Ref::identical`]). O(1).
    pub fn identical(&self, other: &Self) -> bool {
        self.id == other.id
            && self.reversed == other.reversed
            && placement_key(&self.placement) == placement_key(&other.placement)
    }
    /// Normalised placement, no reference slot: the form in which a new stored reference
    /// enters the model.
    pub(crate) fn normalized(self) -> Self {
        Child { placement: normalize_placement(self.placement), slot: 0, ..self }
    }
}

impl<I: Copy + PartialEq> PartialEq for Child<I> {
    fn eq(&self, other: &Self) -> bool {
        self.identical(other)
    }
}

/// A reference to an entity of any kind: the entity, whether it is used reversed, an
/// optional rigid placement (`None` means identity), and whether it is an *embedded*
/// part (lying inside a face or solid without bounding it) rather than a boundary part.
///
/// `Ref` is a plain value; callers hold `Ref`s (or bare ids) and pass the model alongside.
/// Equality (`==`) is [`Ref::identical`]. Build it with [`Ref::to`] / [`Ref::oriented`]
/// and the builder methods.
#[derive(Debug, Clone, Copy)]
pub struct Ref {
    pub id: AnyId,
    pub reversed: bool,
    pub placement: Option<Transform>,
    pub embedded: bool,
    /// Reference slot of the stored reference this came from (0 = none).
    pub(crate) slot: u64,
}

impl Ref {
    /// `id`, forward, unplaced, boundary. O(1).
    pub fn to(id: impl Into<AnyId>) -> Ref {
        Ref { id: id.into(), reversed: false, placement: None, embedded: false, slot: 0 }
    }
    /// `id` with the given orientation, unplaced, boundary. O(1).
    pub fn oriented(id: impl Into<AnyId>, reversed: bool) -> Ref {
        Ref { reversed, ..Ref::to(id) }
    }
    /// The same reference, marked as an embedded part. O(1).
    pub fn as_embedded(self) -> Ref {
        Ref { embedded: true, ..self }
    }
    /// Kind of the referenced entity. O(1).
    pub fn kind(&self) -> Kind {
        self.id.kind()
    }
    /// The same reference with the opposite orientation. O(1).
    pub fn flipped(self) -> Ref {
        Ref { reversed: !self.reversed, ..self }
    }
    /// The same reference moved by `t` after its current placement. O(1).
    pub fn placed(self, t: &Transform) -> Ref {
        Ref { placement: compose_placements(self.placement, Some(*t)), ..self }
    }
    /// The placement as a transform (identity when unplaced). O(1).
    pub fn transform(&self) -> Transform {
        self.placement.unwrap_or(Transform::IDENTITY)
    }
    /// Whether both references name the same entity, ignoring orientation, placement and
    /// whether it is embedded. O(1).
    pub fn same_entity(&self, other: &Ref) -> bool {
        self.id == other.id
    }
    /// Whether both references name the same entity with the same orientation, exactly
    /// the same placement (an identity placement equals no placement; `-0.0 == 0.0`) and
    /// the same embedded flag. Attributes are not compared. O(1).
    pub fn identical(&self, other: &Ref) -> bool {
        self.id == other.id
            && self.reversed == other.reversed
            && self.embedded == other.embedded
            && placement_key(&self.placement) == placement_key(&other.placement)
    }
    /// Normalised placement, no reference slot.
    pub(crate) fn normalized(self) -> Ref {
        Ref { placement: normalize_placement(self.placement), slot: 0, ..self }
    }
}

impl PartialEq for Ref {
    fn eq(&self, other: &Ref) -> bool {
        self.identical(other)
    }
}

impl<I: Into<AnyId>> From<Child<I>> for Ref {
    fn from(c: Child<I>) -> Ref {
        Ref {
            id: c.id.into(),
            reversed: c.reversed,
            placement: normalize_placement(c.placement),
            embedded: false,
            slot: c.slot,
        }
    }
}

/// The placement of something placed by `inner` inside something placed by `outer`:
/// `inner` first, then `outer`. Identity results are normalised to `None`.
pub(crate) fn compose_placements(inner: Option<Transform>, outer: Option<Transform>) -> Option<Transform> {
    let p = match (inner, outer) {
        (Some(i), Some(o)) => Some(i.then(&o)),
        (Some(i), None) => Some(i),
        (None, o) => o,
    };
    normalize_placement(p)
}

pub(crate) fn normalize_placement(p: Option<Transform>) -> Option<Transform> {
    match p {
        Some(t) if t != Transform::IDENTITY => Some(t),
        _ => None,
    }
}

/// Exact, hashable key of a placement (bit patterns, with -0.0 folded into 0.0).
pub(crate) fn placement_key(p: &Option<Transform>) -> Option<[u64; 12]> {
    let t = normalize_placement(*p)?;
    let mut key = [0u64; 12];
    for i in 0..3 {
        for j in 0..4 {
            key[i * 4 + j] = (t.rows()[i][j] + 0.0).to_bits();
        }
    }
    Some(key)
}

/// Whether `t` is a rigid motion: finite entries, orthonormal rotation part (to
/// [`RIGID_TOLERANCE`]) and positive determinant (no mirroring). O(1).
pub fn is_rigid(t: &Transform) -> bool {
    let m = &t.rows();
    if m.iter().flatten().any(|x| !x.is_finite()) {
        return false;
    }
    for i in 0..3 {
        for j in 0..3 {
            let dot: f64 = (0..3).map(|k| m[i][k] * m[j][k]).sum();
            let want = if i == j { 1.0 } else { 0.0 };
            if (dot - want).abs() > RIGID_TOLERANCE {
                return false;
            }
        }
    }
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    det > 0.0
}

// ---------------------------------------------------------------------------------------
// Entities
// ---------------------------------------------------------------------------------------

/// A point with a tolerance.
#[derive(Debug, Clone)]
pub struct Vertex {
    pub(crate) point: Point,
    pub(crate) tolerance: f64,
    pub(crate) stamp: u64,
}

impl Vertex {
    pub fn point(&self) -> Point {
        self.point
    }
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }
    /// Model clock value of this entity's last change.
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// A bounded piece of a 3D curve between two vertices (one vertex when closed). An edge
/// without a curve is degenerate: collapsed to its single vertex.
#[derive(Debug, Clone)]
pub struct Edge {
    pub(crate) start: VertexId,
    pub(crate) end: VertexId,
    pub(crate) curve: Option<Curve>,
    pub(crate) range: (f64, f64),
    pub(crate) tolerance: f64,
    pub(crate) polyline: Option<Polyline>,
    pub(crate) stamp: u64,
}

impl Edge {
    pub fn start(&self) -> VertexId {
        self.start
    }
    pub fn end(&self) -> VertexId {
        self.end
    }
    /// The 3D curve; `None` for a degenerate edge.
    pub fn curve(&self) -> Option<&Curve> {
        self.curve.as_ref()
    }
    /// Parameter range `(start, end)`, `start < end`, used on the curve.
    pub fn range(&self) -> (f64, f64) {
        self.range
    }
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }
    pub fn is_degenerate(&self) -> bool {
        self.curve.is_none()
    }
    pub fn is_closed(&self) -> bool {
        self.start == self.end
    }
    pub fn polyline(&self) -> Option<&Polyline> {
        self.polyline.as_ref()
    }
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// A free-standing ordered chain of edges, each used in a direction, open or closed,
/// outside any face. Edges are shared, not copied.
#[derive(Debug, Clone)]
pub struct Wire {
    pub(crate) edges: Vec<Directed<EdgeId>>,
    pub(crate) stamp: u64,
}

impl Wire {
    pub fn edges(&self) -> &[Directed<EdgeId>] {
        &self.edges
    }
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// The mesh path of an edge use: the polyline of its edge within its face's triangle
/// mesh, in the edge's own direction, as indices into the
/// mesh's points and the matching points in the face's parameter plane (same length).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MeshPath {
    pub indices: Vec<u32>,
    pub points: Vec<Point2>,
}

/// One use of an edge by a face: either in one of the face's loops (a boundary use) or
/// directly by the face (an embedded edge lying inside the face). Records the direction
/// of travel, the 2D curve of the edge in the face's surface parameters, optionally the
/// 2D curve's own parameter range, and optionally its mesh path in the face's mesh.
/// Owned by exactly one loop or face (or none while being built).
///
/// Convention: the 2D curve runs *in the edge's own direction*, whatever the use's
/// direction of travel. It is parameterised over `curve2_range` if set, else over the
/// edge's range; the two ranges correspond by the increasing affine map. Reversing a use
/// therefore flips `reversed` and leaves the 2D curve as it is.
#[derive(Debug, Clone)]
pub struct EdgeUse {
    pub(crate) edge: EdgeId,
    pub(crate) reversed: bool,
    pub(crate) curve2: Option<Curve2>,
    pub(crate) curve2_range: Option<(f64, f64)>,
    pub(crate) mesh_path: Option<MeshPath>,
    pub(crate) owner: Option<AnyId>,
    pub(crate) stamp: u64,
}

impl EdgeUse {
    pub fn edge(&self) -> EdgeId {
        self.edge
    }
    /// Whether the use travels the edge from its end to its start.
    pub fn reversed(&self) -> bool {
        self.reversed
    }
    pub fn curve2(&self) -> Option<&Curve2> {
        self.curve2.as_ref()
    }
    /// The 2D curve's own parameter range, if it differs from (or was set apart from) the
    /// edge's; see `Model::edge_use_curve2_range` for the range in effect.
    pub fn curve2_range(&self) -> Option<(f64, f64)> {
        self.curve2_range
    }
    pub fn mesh_path(&self) -> Option<&MeshPath> {
        self.mesh_path.as_ref()
    }
    /// The owning loop (boundary use) or face (embedded edge), if any.
    pub fn owner(&self) -> Option<AnyId> {
        self.owner
    }
    /// Whether the use is an embedded edge of a face (owned by the face, not a loop).
    pub fn is_embedded(&self) -> bool {
        matches!(self.owner, Some(AnyId::Face(_)))
    }
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// Whether a loop is the outer boundary of its face or bounds a hole.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LoopRole {
    Outer,
    Inner,
}

/// An ordered cycle of edge uses bounding a face. Owned by exactly one face (or none
/// while being built). Convention (not enforced): seen from the face's outward side, the
/// face lies to the left of the direction of travel.
#[derive(Debug, Clone)]
pub struct Loop {
    pub(crate) uses: Vec<EdgeUseId>,
    pub(crate) role: LoopRole,
    pub(crate) owner: Option<FaceId>,
    pub(crate) stamp: u64,
}

impl Loop {
    pub fn uses(&self) -> &[EdgeUseId] {
        &self.uses
    }
    pub fn role(&self) -> LoopRole {
        self.role
    }
    pub fn owner(&self) -> Option<FaceId> {
        self.owner
    }
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// A bounded region of a surface, with optional embedded edges (edge uses owned by the
/// face, each with its 2D curve) and embedded vertices lying inside it.
#[derive(Debug, Clone)]
pub struct Face {
    pub(crate) surface: Surface,
    pub(crate) tolerance: f64,
    pub(crate) flipped: bool,
    pub(crate) loops: Vec<LoopId>,
    pub(crate) embedded_uses: Vec<EdgeUseId>,
    pub(crate) embedded_vertices: Vec<VertexId>,
    pub(crate) mesh: Option<TriangleMesh>,
    pub(crate) stamp: u64,
}

impl Face {
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }
    /// Whether the face's outward side is opposite to the surface normal.
    pub fn flipped(&self) -> bool {
        self.flipped
    }
    /// Boundary loops in stored order. Empty when the face is bounded by its surface's
    /// own limits.
    pub fn loops(&self) -> &[LoopId] {
        &self.loops
    }
    /// Embedded edges (edge uses owned by the face), in stored order.
    pub fn embedded_uses(&self) -> &[EdgeUseId] {
        &self.embedded_uses
    }
    /// Embedded vertices, in stored order.
    pub fn embedded_vertices(&self) -> &[VertexId] {
        &self.embedded_vertices
    }
    pub fn mesh(&self) -> Option<&TriangleMesh> {
        self.mesh.as_ref()
    }
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// A connected set of faces, each used forward or reversed and optionally placed.
#[derive(Debug, Clone)]
pub struct Shell {
    pub(crate) faces: Vec<Child<FaceId>>,
    pub(crate) stamp: u64,
}

impl Shell {
    pub fn faces(&self) -> &[Child<FaceId>] {
        &self.faces
    }
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// A region of space bounded by shells, each used forward or reversed and optionally
/// placed (by convention the first is the outer boundary and the others bound voids),
/// with optional embedded faces, edges and vertices lying inside its volume.
#[derive(Debug, Clone)]
pub struct Solid {
    pub(crate) shells: Vec<Child<ShellId>>,
    pub(crate) embedded: Vec<Ref>,
    pub(crate) stamp: u64,
}

impl Solid {
    pub fn shells(&self) -> &[Child<ShellId>] {
        &self.shells
    }
    /// Embedded faces, edges and vertices (each `Ref` has `embedded == true`).
    pub fn embedded(&self) -> &[Ref] {
        &self.embedded
    }
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// A group of solids that share faces, treated as one: distinct from a compound.
#[derive(Debug, Clone)]
pub struct SolidGroup {
    pub(crate) solids: Vec<Child<SolidId>>,
    pub(crate) stamp: u64,
}

impl SolidGroup {
    pub fn solids(&self) -> &[Child<SolidId>] {
        &self.solids
    }
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// Any collection of entities (except loops and edge uses), each with an orientation and
/// an optional rigid placement. Compounds may nest but never contain themselves.
#[derive(Debug, Clone)]
pub struct Compound {
    pub(crate) members: Vec<Ref>,
    pub(crate) stamp: u64,
}

impl Compound {
    pub fn members(&self) -> &[Ref] {
        &self.members
    }
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}
