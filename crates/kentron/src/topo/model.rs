//! The model: arenas of entities, ids, construction and queries. Local edits are in
//! `local.rs`, attributes in `attrs.rs`.
//!
//! Every mutating method advances the model clock (`epoch`) and stamps the entities it
//! changes with the new clock value; caches rely on this (see `cache.rs`).

use std::collections::{HashMap, HashSet};
use std::sync::atomic::{AtomicU32, Ordering};

use crate::topo::arena::Arena;
use crate::topo::attrs::Attributes;
use crate::topo::entities::*;
use crate::topo::error::{Error, Result};
use crate::topo::geometry::{Curve, Curve2, Point, Surface, Transform};
use crate::topo::ids::*;

/// Source of model serial numbers: each new or duplicated model takes the next one.
/// Wraps after 2^32 models in one process (see DESIGN.md §2).
static NEXT_SERIAL: AtomicU32 = AtomicU32::new(1);

/// All topology of one model. `Model` is `Send + Sync`: any number of threads may read a
/// `&Model` at once; mutation takes `&mut Model`.
///
/// `Model` is deliberately not `Clone`: a clone would share the serial number, so ids of
/// entities created later in one copy could be mistaken for ids of the other. Use
/// [`Model::duplicate`] / [`Model::duplicate_with`], which give the copy a new serial.
#[derive(Debug)]
pub struct Model {
    pub(crate) serial: u32,
    pub(crate) vertices: Arena<Vertex>,
    pub(crate) edges: Arena<Edge>,
    pub(crate) wires: Arena<Wire>,
    pub(crate) uses: Arena<EdgeUse>,
    pub(crate) loops: Arena<Loop>,
    pub(crate) faces: Arena<Face>,
    pub(crate) shells: Arena<Shell>,
    pub(crate) solids: Arena<Solid>,
    pub(crate) groups: Arena<SolidGroup>,
    pub(crate) compounds: Arena<Compound>,
    pub(crate) attrs: HashMap<AnyId, Attributes>,
    pub(crate) ref_attrs: HashMap<u64, Attributes>,
    pub(crate) next_slot: u64,
    pub(crate) clock: u64,
}

impl Default for Model {
    fn default() -> Self {
        Model::new()
    }
}

// ---- validation helpers ---------------------------------------------------------------

pub(crate) fn tolerance_ok(t: f64) -> bool {
    t.is_finite() && t >= 0.0
}

pub(crate) fn point_ok(p: Point) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

pub(crate) fn range_ok(r: (f64, f64)) -> bool {
    r.0.is_finite() && r.1.is_finite() && r.0 < r.1
}

pub(crate) fn check_tolerance(t: f64) -> Result<()> {
    if tolerance_ok(t) {
        Ok(())
    } else {
        Err(Error::InvalidValue("tolerance must be finite and not negative"))
    }
}

pub(crate) fn check_point(p: Point) -> Result<()> {
    if point_ok(p) {
        Ok(())
    } else {
        Err(Error::InvalidValue("point coordinates must be finite"))
    }
}

pub(crate) fn check_range(r: (f64, f64)) -> Result<()> {
    if range_ok(r) {
        Ok(())
    } else {
        Err(Error::InvalidValue("parameter range must be finite with start < end"))
    }
}

pub(crate) fn rigid_placement(p: &Option<Transform>) -> Result<()> {
    match p {
        Some(t) if !is_rigid(t) => Err(Error::NotRigid),
        _ => Ok(()),
    }
}

pub(crate) const DEGENERATE_ENDS: &str = "a degenerate edge (no curve) must start and end at the same vertex";

/// Mutable view of one stored child reference (see `Model::stored_ref_mut`).
pub(crate) struct StoredRef<'a> {
    pub(crate) reversed: &'a mut bool,
    pub(crate) placement: Option<&'a mut Option<Transform>>,
    slot: Option<&'a mut u64>,
    pub(crate) stamp: &'a mut u64,
}

impl StoredRef<'_> {
    pub(crate) fn slot(&self) -> u64 {
        self.slot.as_deref().copied().unwrap_or(0)
    }
    pub(crate) fn set_slot(&mut self, s: u64) {
        if let Some(x) = self.slot.as_deref_mut() {
            *x = s;
        }
    }
}

macro_rules! accessors {
    ($get:ident, $get_mut:ident, $field:ident, $Id:ty, $T:ty) => {
        /// The entity named by `id`; `Error::ForeignId` if another model issued `id`,
        /// `Error::Stale` if its entity was released. O(1).
        pub fn $get(&self, id: $Id) -> Result<&$T> {
            if id.model != self.serial {
                return Err(Error::ForeignId(AnyId::from(id)));
            }
            self.$field.get(id.index, id.generation).ok_or(Error::Stale(AnyId::from(id)))
        }
        pub(crate) fn $get_mut(&mut self, id: $Id) -> Result<&mut $T> {
            if id.model != self.serial {
                return Err(Error::ForeignId(AnyId::from(id)));
            }
            self.$field.get_mut(id.index, id.generation).ok_or(Error::Stale(AnyId::from(id)))
        }
    };
}

macro_rules! putter {
    ($name:ident, $field:ident, $T:ty, $Id:ident, $kind:ident) => {
        /// Stores an entity record as is (stamped with a fresh clock value). O(1) amortised.
        pub(crate) fn $name(&mut self, mut value: $T) -> Result<$Id> {
            value.stamp = self.tick();
            let (index, generation) =
                self.$field.insert(value).ok_or(Error::CapacityExceeded(Kind::$kind))?;
            Ok($Id { model: self.serial, index, generation })
        }
    };
}

/// Evaluates `$body` with `$x` bound to the record of entity `$id`, giving `Some(value)`,
/// or `None` if `$id` names no live entity of this model.
macro_rules! with_record {
    ($self:ident, $id:expr, $x:ident => $body:expr) => {
        match $id {
            AnyId::Vertex(i) => $self.vertex(i).ok().map(|$x| $body),
            AnyId::Edge(i) => $self.edge(i).ok().map(|$x| $body),
            AnyId::Wire(i) => $self.wire(i).ok().map(|$x| $body),
            AnyId::EdgeUse(i) => $self.edge_use(i).ok().map(|$x| $body),
            AnyId::Loop(i) => $self.loop_(i).ok().map(|$x| $body),
            AnyId::Face(i) => $self.face(i).ok().map(|$x| $body),
            AnyId::Shell(i) => $self.shell(i).ok().map(|$x| $body),
            AnyId::Solid(i) => $self.solid(i).ok().map(|$x| $body),
            AnyId::SolidGroup(i) => $self.solid_group(i).ok().map(|$x| $body),
            AnyId::Compound(i) => $self.compound(i).ok().map(|$x| $body),
        }
    };
}

impl Drop for Model {
    /// The values kept for this model's entities go with it.
    fn drop(&mut self) {
        super::kernel::forget_memos_of(self.serial);
    }
}

impl Model {
    /// An empty model. O(1).
    pub fn new() -> Model {
        Model {
            serial: NEXT_SERIAL.fetch_add(1, Ordering::Relaxed),
            vertices: Arena::new(),
            edges: Arena::new(),
            wires: Arena::new(),
            uses: Arena::new(),
            loops: Arena::new(),
            faces: Arena::new(),
            shells: Arena::new(),
            solids: Arena::new(),
            groups: Arena::new(),
            compounds: Arena::new(),
            attrs: HashMap::new(),
            ref_attrs: HashMap::new(),
            next_slot: 0,
            clock: 0,
        }
    }

    /// A copy of the whole model with a new serial number. Every id stored in the copy is
    /// rewritten to the new serial, so ids issued by `self` (before or after this call) are
    /// refused by the copy with `Error::ForeignId`, and vice versa. Slots, generations,
    /// free lists, stamps, attributes and the clock are copied as they are, so listings of
    /// the copy come in the same order. To carry ids across, use [`Model::duplicate_with`].
    /// O(total slots + total stored references + attribute records).
    pub fn duplicate(&self) -> Model {
        self.duplicate_inner()
    }

    /// As [`Model::duplicate`], also returning the counterparts in the copy of the given
    /// ids, in the same order. Fails (creating nothing) if any id names no live entity of
    /// `self`. O(total slots + total stored references + ids).
    pub fn duplicate_with(&self, ids: &[AnyId]) -> Result<(Model, Vec<AnyId>)> {
        for &id in ids {
            self.kind_of(id)?;
        }
        let copy = self.duplicate_inner();
        let serial = copy.serial;
        Ok((copy, ids.iter().map(|id| id.with_model(serial)).collect()))
    }

    fn duplicate_inner(&self) -> Model {
        let m = NEXT_SERIAL.fetch_add(1, Ordering::Relaxed);
        let mut d = Model {
            serial: m,
            vertices: self.vertices.clone(),
            edges: self.edges.clone(),
            wires: self.wires.clone(),
            uses: self.uses.clone(),
            loops: self.loops.clone(),
            faces: self.faces.clone(),
            shells: self.shells.clone(),
            solids: self.solids.clone(),
            groups: self.groups.clone(),
            compounds: self.compounds.clone(),
            attrs: self.attrs.iter().map(|(k, v)| (k.with_model(m), v.clone())).collect(),
            ref_attrs: self.ref_attrs.clone(),
            next_slot: self.next_slot,
            clock: self.clock,
        };
        for e in d.edges.values_mut() {
            e.start = e.start.with_model(m);
            e.end = e.end.with_model(m);
        }
        for w in d.wires.values_mut() {
            for x in w.edges.iter_mut() {
                x.id = x.id.with_model(m);
            }
        }
        for u in d.uses.values_mut() {
            u.edge = u.edge.with_model(m);
            u.owner = u.owner.map(|o| o.with_model(m));
        }
        for l in d.loops.values_mut() {
            for u in l.uses.iter_mut() {
                *u = u.with_model(m);
            }
            l.owner = l.owner.map(|f| f.with_model(m));
        }
        for f in d.faces.values_mut() {
            for l in f.loops.iter_mut() {
                *l = l.with_model(m);
            }
            for u in f.embedded_uses.iter_mut() {
                *u = u.with_model(m);
            }
            for v in f.embedded_vertices.iter_mut() {
                *v = v.with_model(m);
            }
        }
        for s in d.shells.values_mut() {
            for c in s.faces.iter_mut() {
                c.id = c.id.with_model(m);
            }
        }
        for s in d.solids.values_mut() {
            for c in s.shells.iter_mut() {
                c.id = c.id.with_model(m);
            }
            for r in s.embedded.iter_mut() {
                r.id = r.id.with_model(m);
            }
        }
        for g in d.groups.values_mut() {
            for c in g.solids.iter_mut() {
                c.id = c.id.with_model(m);
            }
        }
        for c in d.compounds.values_mut() {
            for r in c.members.iter_mut() {
                r.id = r.id.with_model(m);
            }
        }
        d
    }

    /// This model's serial number, carried by every id it issues. O(1).
    pub fn serial(&self) -> u32 {
        self.serial
    }

    /// The model clock: strictly increases with every mutation. O(1).
    pub fn epoch(&self) -> u64 {
        self.clock
    }

    pub(crate) fn tick(&mut self) -> u64 {
        self.clock += 1;
        self.clock
    }

    accessors!(vertex, vertex_mut, vertices, VertexId, Vertex);
    accessors!(edge, edge_mut, edges, EdgeId, Edge);
    accessors!(wire, wire_mut, wires, WireId, Wire);
    accessors!(edge_use, edge_use_mut, uses, EdgeUseId, EdgeUse);
    accessors!(loop_, loop_mut, loops, LoopId, Loop);
    accessors!(face, face_mut, faces, FaceId, Face);
    accessors!(shell, shell_mut, shells, ShellId, Shell);
    accessors!(solid, solid_mut, solids, SolidId, Solid);
    accessors!(solid_group, solid_group_mut, groups, SolidGroupId, SolidGroup);
    accessors!(compound, compound_mut, compounds, CompoundId, Compound);

    putter!(put_vertex, vertices, Vertex, VertexId, Vertex);
    putter!(put_edge, edges, Edge, EdgeId, Edge);
    putter!(put_wire, wires, Wire, WireId, Wire);
    putter!(put_edge_use, uses, EdgeUse, EdgeUseId, EdgeUse);
    putter!(put_loop, loops, Loop, LoopId, Loop);
    putter!(put_face, faces, Face, FaceId, Face);
    putter!(put_shell, shells, Shell, ShellId, Shell);
    putter!(put_solid, solids, Solid, SolidId, Solid);
    putter!(put_solid_group, groups, SolidGroup, SolidGroupId, SolidGroup);
    putter!(put_compound, compounds, Compound, CompoundId, Compound);

    /// Stamp of a live entity, `None` if the id is stale or foreign. O(1).
    pub(crate) fn stamp_of(&self, id: AnyId) -> Option<u64> {
        with_record!(self, id, x => x.stamp)
    }

    /// Sets the stamp of a live entity (no-op if not live). O(1).
    pub(crate) fn restamp(&mut self, id: AnyId, stamp: u64) {
        match id {
            AnyId::Vertex(i) => self.vertex_mut(i).map(|x| x.stamp = stamp).ok(),
            AnyId::Edge(i) => self.edge_mut(i).map(|x| x.stamp = stamp).ok(),
            AnyId::Wire(i) => self.wire_mut(i).map(|x| x.stamp = stamp).ok(),
            AnyId::EdgeUse(i) => self.edge_use_mut(i).map(|x| x.stamp = stamp).ok(),
            AnyId::Loop(i) => self.loop_mut(i).map(|x| x.stamp = stamp).ok(),
            AnyId::Face(i) => self.face_mut(i).map(|x| x.stamp = stamp).ok(),
            AnyId::Shell(i) => self.shell_mut(i).map(|x| x.stamp = stamp).ok(),
            AnyId::Solid(i) => self.solid_mut(i).map(|x| x.stamp = stamp).ok(),
            AnyId::SolidGroup(i) => self.solid_group_mut(i).map(|x| x.stamp = stamp).ok(),
            AnyId::Compound(i) => self.compound_mut(i).map(|x| x.stamp = stamp).ok(),
        };
    }

    // ---- basic queries ----------------------------------------------------------------

    /// Whether `id` names a live entity of this model. O(1).
    pub fn is_live(&self, id: impl Into<AnyId>) -> bool {
        self.stamp_of(id.into()).is_some()
    }

    /// The kind of a live entity, or `Error::ForeignId` / `Error::Stale`. O(1).
    pub fn kind_of(&self, id: AnyId) -> Result<Kind> {
        if self.is_live(id) {
            Ok(id.kind())
        } else {
            Err(self.dead(id))
        }
    }

    /// The error for an id that names no live entity of this model.
    pub(crate) fn dead(&self, id: AnyId) -> Error {
        if id.model() != self.serial {
            Error::ForeignId(id)
        } else {
            Error::Stale(id)
        }
    }

    /// Number of live entities of `kind`. O(1).
    pub fn count(&self, kind: Kind) -> usize {
        match kind {
            Kind::Vertex => self.vertices.len(),
            Kind::Edge => self.edges.len(),
            Kind::Wire => self.wires.len(),
            Kind::EdgeUse => self.uses.len(),
            Kind::Loop => self.loops.len(),
            Kind::Face => self.faces.len(),
            Kind::Shell => self.shells.len(),
            Kind::Solid => self.solids.len(),
            Kind::SolidGroup => self.groups.len(),
            Kind::Compound => self.compounds.len(),
        }
    }

    /// Tolerance of a vertex, edge or face; `None` for other kinds. O(1).
    pub fn tolerance_of(&self, id: AnyId) -> Result<Option<f64>> {
        Ok(match id {
            AnyId::Vertex(v) => Some(self.vertex(v)?.tolerance),
            AnyId::Edge(e) => Some(self.edge(e)?.tolerance),
            AnyId::Face(f) => Some(self.face(f)?.tolerance),
            other => {
                self.kind_of(other)?;
                None
            }
        })
    }

    /// The vertices at which an edge use starts and ends, in the use's direction of
    /// travel. O(1).
    pub fn edge_use_ends(&self, u: EdgeUseId) -> Result<(VertexId, VertexId)> {
        let eu = self.edge_use(u)?;
        let e = self.edge(eu.edge)?;
        Ok(if eu.reversed { (e.end, e.start) } else { (e.start, e.end) })
    }

    /// The parameter range of an edge use's 2D curve: its own range if set, else its
    /// edge's. O(1).
    pub fn edge_use_curve2_range(&self, u: EdgeUseId) -> Result<(f64, f64)> {
        let eu = self.edge_use(u)?;
        match eu.curve2_range {
            Some(r) => Ok(r),
            None => Ok(self.edge(eu.edge)?.range),
        }
    }

    /// Whether an edge use's 2D curve is parameterised over exactly its edge's range
    /// (true when no range of its own is set, or the set range equals the edge's). O(1).
    pub fn edge_use_range_matches(&self, u: EdgeUseId) -> Result<bool> {
        let eu = self.edge_use(u)?;
        let edge_range = self.edge(eu.edge)?.range;
        Ok(eu.curve2_range.is_none_or(|r| r == edge_range))
    }

    /// The face an edge use belongs to (through its loop, or directly if embedded). O(1).
    pub fn edge_use_face(&self, u: EdgeUseId) -> Result<Option<FaceId>> {
        Ok(match self.edge_use(u)?.owner {
            Some(AnyId::Face(f)) => Some(f),
            Some(AnyId::Loop(l)) => self.loop_(l).ok().and_then(|lp| lp.owner),
            _ => None,
        })
    }

    /// Children in stored order, as references:
    /// edge → its start vertex then its end vertex (one vertex when closed);
    /// wire → its edges (each reversed or not); edge use → its edge (reversed if the use
    /// is); loop → its edge uses; face → its loops, then its embedded edge uses, then its
    /// embedded vertices; shell → its faces; solid → its shells, then its embedded faces,
    /// edges and vertices; solid group → its solids; compound → its members; vertex →
    /// nothing. Embedded parts have `embedded == true`. References stored by shells,
    /// solids, solid groups and compounds carry their placement and reference slot
    /// (for [`Model::attributes_of_ref`]). O(number of children).
    pub fn children(&self, id: AnyId) -> Result<Vec<Ref>> {
        let mut out = Vec::new();
        self.children_into(id, &mut out)?;
        Ok(out)
    }

    /// As [`Model::children`], into a reused buffer (cleared first).
    pub(crate) fn children_into(&self, id: AnyId, out: &mut Vec<Ref>) -> Result<()> {
        out.clear();
        match id {
            AnyId::Vertex(v) => {
                self.vertex(v)?;
            }
            AnyId::Edge(e) => {
                let e = self.edge(e)?;
                out.push(Ref::to(e.start));
                if e.end != e.start {
                    out.push(Ref::to(e.end));
                }
            }
            AnyId::Wire(w) => out.extend(self.wire(w)?.edges.iter().map(|&d| Ref::from(d))),
            AnyId::EdgeUse(u) => {
                let u = self.edge_use(u)?;
                out.push(Ref::oriented(u.edge, u.reversed));
            }
            AnyId::Loop(l) => out.extend(self.loop_(l)?.uses.iter().map(|&u| Ref::to(u))),
            AnyId::Face(f) => {
                let f = self.face(f)?;
                out.extend(f.loops.iter().map(|&l| Ref::to(l)));
                out.extend(f.embedded_uses.iter().map(|&u| Ref::to(u).as_embedded()));
                out.extend(f.embedded_vertices.iter().map(|&v| Ref::to(v).as_embedded()));
            }
            AnyId::Shell(s) => out.extend(self.shell(s)?.faces.iter().map(|&o| Ref::from(o))),
            AnyId::Solid(s) => {
                let s = self.solid(s)?;
                out.extend(s.shells.iter().map(|&o| Ref::from(o)));
                out.extend(s.embedded.iter().copied());
            }
            AnyId::SolidGroup(g) => out.extend(self.solid_group(g)?.solids.iter().map(|&o| Ref::from(o))),
            AnyId::Compound(c) => out.extend(self.compound(c)?.members.iter().copied()),
        }
        Ok(())
    }

    /// Number of children (see [`Model::children`]). O(1).
    pub fn child_count(&self, id: AnyId) -> Result<usize> {
        Ok(match id {
            AnyId::Vertex(v) => {
                self.vertex(v)?;
                0
            }
            AnyId::Edge(e) => {
                let e = self.edge(e)?;
                if e.start == e.end {
                    1
                } else {
                    2
                }
            }
            AnyId::Wire(w) => self.wire(w)?.edges.len(),
            AnyId::EdgeUse(u) => {
                self.edge_use(u)?;
                1
            }
            AnyId::Loop(l) => self.loop_(l)?.uses.len(),
            AnyId::Face(f) => {
                let f = self.face(f)?;
                f.loops.len() + f.embedded_uses.len() + f.embedded_vertices.len()
            }
            AnyId::Shell(s) => self.shell(s)?.faces.len(),
            AnyId::Solid(s) => {
                let s = self.solid(s)?;
                s.shells.len() + s.embedded.len()
            }
            AnyId::SolidGroup(g) => self.solid_group(g)?.solids.len(),
            AnyId::Compound(c) => self.compound(c)?.members.len(),
        })
    }

    /// Mutable view of the stored reference at children-position `index` of a wire, shell,
    /// solid (shells and embedded parts), solid group or compound. O(1).
    pub(crate) fn stored_ref_mut(&mut self, parent: AnyId, index: usize) -> Result<StoredRef<'_>> {
        let len = self.child_count(parent)?;
        if index >= len {
            return Err(Error::IndexOutOfRange { index, len });
        }
        match parent {
            AnyId::Wire(w) => {
                let x = self.wire_mut(w)?;
                let c = &mut x.edges[index];
                Ok(StoredRef { reversed: &mut c.reversed, placement: None, slot: None, stamp: &mut x.stamp })
            }
            AnyId::Shell(s) => {
                let x = self.shell_mut(s)?;
                let c = &mut x.faces[index];
                Ok(StoredRef {
                    reversed: &mut c.reversed,
                    placement: Some(&mut c.placement),
                    slot: Some(&mut c.slot),
                    stamp: &mut x.stamp,
                })
            }
            AnyId::Solid(s) => {
                let x = self.solid_mut(s)?;
                let b = x.shells.len();
                if index < b {
                    let c = &mut x.shells[index];
                    Ok(StoredRef {
                        reversed: &mut c.reversed,
                        placement: Some(&mut c.placement),
                        slot: Some(&mut c.slot),
                        stamp: &mut x.stamp,
                    })
                } else {
                    let c = &mut x.embedded[index - b];
                    Ok(StoredRef {
                        reversed: &mut c.reversed,
                        placement: Some(&mut c.placement),
                        slot: Some(&mut c.slot),
                        stamp: &mut x.stamp,
                    })
                }
            }
            AnyId::SolidGroup(g) => {
                let x = self.solid_group_mut(g)?;
                let c = &mut x.solids[index];
                Ok(StoredRef {
                    reversed: &mut c.reversed,
                    placement: Some(&mut c.placement),
                    slot: Some(&mut c.slot),
                    stamp: &mut x.stamp,
                })
            }
            AnyId::Compound(k) => {
                let x = self.compound_mut(k)?;
                let c = &mut x.members[index];
                Ok(StoredRef {
                    reversed: &mut c.reversed,
                    placement: Some(&mut c.placement),
                    slot: Some(&mut c.slot),
                    stamp: &mut x.stamp,
                })
            }
            _ => Err(Error::NotAllowed(
                "only wires, shells, solids, solid groups and compounds store an orientation per child",
            )),
        }
    }

    // ---- construction -----------------------------------------------------------------

    /// Creates a vertex. O(1) amortised.
    pub fn add_vertex(&mut self, point: Point, tolerance: f64) -> Result<VertexId> {
        check_point(point)?;
        check_tolerance(tolerance)?;
        self.put_vertex(Vertex { point, tolerance, stamp: 0 })
    }

    /// Creates an edge from `start` to `end` along `curve` over `range`. Pass the same
    /// vertex twice for a closed edge. Pass `curve = None` for a degenerate edge, which
    /// then must start and end at the same vertex. O(1) amortised.
    pub fn add_edge(
        &mut self,
        start: VertexId,
        end: VertexId,
        curve: Option<Curve>,
        range: (f64, f64),
        tolerance: f64,
    ) -> Result<EdgeId> {
        self.vertex(start)?;
        self.vertex(end)?;
        check_range(range)?;
        check_tolerance(tolerance)?;
        if curve.is_none() && start != end {
            return Err(Error::InvalidValue(DEGENERATE_ENDS));
        }
        self.put_edge(Edge { start, end, curve, range, tolerance, polyline: None, stamp: 0 })
    }

    /// Creates a free-standing wire from existing edges, each used in a direction, in
    /// order. Edges are shared. The wire need not be connected yet ([`Model::check`]
    /// reports gaps). O(n) for n edges.
    pub fn add_wire(&mut self, edges: &[Directed<EdgeId>]) -> Result<WireId> {
        for d in edges {
            self.edge(d.id)?;
        }
        self.put_wire(Wire { edges: edges.to_vec(), stamp: 0 })
    }

    /// Creates an unowned use of `edge`, traversed reversed or not, with its 2D curve in
    /// the parameters of the surface of the face that will own it, parameterised over the
    /// edge's range (see [`Model::set_edge_use_curve2_range`] for another range). A
    /// missing 2D curve is accepted while building and reported by [`Model::check`].
    /// O(1) amortised.
    pub fn add_edge_use(&mut self, edge: EdgeId, reversed: bool, curve2: Option<Curve2>) -> Result<EdgeUseId> {
        self.edge(edge)?;
        self.put_edge_use(EdgeUse {
            edge,
            reversed,
            curve2,
            curve2_range: None,
            mesh_path: None,
            owner: None,
            stamp: 0,
        })
    }

    pub(crate) fn check_unowned_uses(&self, uses: &[EdgeUseId]) -> Result<()> {
        let mut seen = HashSet::new();
        for &u in uses {
            if self.edge_use(u)?.owner.is_some() {
                return Err(Error::AlreadyOwned(u.into()));
            }
            if !seen.insert(u) {
                return Err(Error::Duplicate(u.into()));
            }
        }
        Ok(())
    }

    /// Creates a loop from unowned edge uses, in order; the loop becomes their owner.
    /// The loop need not close yet ([`Model::check`] reports open loops).
    /// O(n) for n uses.
    pub fn add_loop(&mut self, uses: &[EdgeUseId], role: LoopRole) -> Result<LoopId> {
        self.check_unowned_uses(uses)?;
        let id = self.put_loop(Loop { uses: uses.to_vec(), role, owner: None, stamp: 0 })?;
        for &u in uses {
            self.edge_use_mut(u)?.owner = Some(id.into());
        }
        Ok(id)
    }

    /// Creates a face on `surface` bounded by unowned loops (possibly none); the face
    /// becomes their owner. `flipped` says the face's outward side is opposite to the
    /// surface normal. Embedded edges and vertices are added with
    /// [`Model::insert_child`]. O(n) for n loops.
    pub fn add_face(&mut self, surface: Surface, tolerance: f64, flipped: bool, loops: &[LoopId]) -> Result<FaceId> {
        check_tolerance(tolerance)?;
        let mut seen = HashSet::new();
        for &l in loops {
            if self.loop_(l)?.owner.is_some() {
                return Err(Error::AlreadyOwned(l.into()));
            }
            if !seen.insert(l) {
                return Err(Error::Duplicate(l.into()));
            }
        }
        let id = self.put_face(Face {
            surface,
            tolerance,
            flipped,
            loops: loops.to_vec(),
            embedded_uses: Vec::new(),
            embedded_vertices: Vec::new(),
            mesh: None,
            stamp: 0,
        })?;
        for &l in loops {
            self.loop_mut(l)?.owner = Some(id);
        }
        Ok(id)
    }

    /// Creates a shell from existing faces, each used forward or reversed and optionally
    /// placed (rigidly). Faces are shared, not copied. O(n) for n faces.
    pub fn add_shell(&mut self, faces: &[Child<FaceId>]) -> Result<ShellId> {
        for c in faces {
            self.face(c.id)?;
            rigid_placement(&c.placement)?;
        }
        let faces = faces.iter().map(|c| c.normalized()).collect();
        self.put_shell(Shell { faces, stamp: 0 })
    }

    /// Creates a solid from existing shells (first = outer by convention), each used
    /// forward or reversed and optionally placed (rigidly). Shells are shared, not copied.
    /// Embedded faces, edges and vertices are added with [`Model::insert_child`].
    /// O(n) for n shells.
    pub fn add_solid(&mut self, shells: &[Child<ShellId>]) -> Result<SolidId> {
        for c in shells {
            self.shell(c.id)?;
            rigid_placement(&c.placement)?;
        }
        let shells = shells.iter().map(|c| c.normalized()).collect();
        self.put_solid(Solid { shells, embedded: Vec::new(), stamp: 0 })
    }

    /// Creates a solid group from existing solids (meant to share faces), each used
    /// forward or reversed and optionally placed (rigidly). Solids are shared, not copied.
    /// O(n) for n solids.
    pub fn add_solid_group(&mut self, solids: &[Child<SolidId>]) -> Result<SolidGroupId> {
        for c in solids {
            self.solid(c.id)?;
            rigid_placement(&c.placement)?;
        }
        let solids = solids.iter().map(|c| c.normalized()).collect();
        self.put_solid_group(SolidGroup { solids, stamp: 0 })
    }

    /// Creates a compound of existing entities of any kind except loops and edge uses,
    /// each with an orientation and an optional rigid placement. O(n) for n members.
    pub fn add_compound(&mut self, members: &[Ref]) -> Result<CompoundId> {
        for m in members {
            self.check_member(m)?;
        }
        let members = members.iter().map(|m| m.normalized()).collect();
        self.put_compound(Compound { members, stamp: 0 })
    }

    pub(crate) fn check_member(&self, r: &Ref) -> Result<()> {
        if !self.is_live(r.id) {
            return Err(self.dead(r.id));
        }
        if matches!(r.id.kind(), Kind::Loop | Kind::EdgeUse) {
            return Err(Error::NotAllowed(
                "loops and edge uses have exactly one owner and cannot be compound members",
            ));
        }
        if r.embedded {
            return Err(Error::NotAllowed("compound members are not embedded parts"));
        }
        rigid_placement(&r.placement)
    }

    /// Every live id in the model, by kind (bottom to top) then slot index. O(total slots).
    pub(crate) fn live_ids(&self) -> Vec<AnyId> {
        let m = self.serial;
        let mut v = Vec::new();
        v.extend(self.vertices.iter().map(|(index, generation, _)| AnyId::Vertex(VertexId { model: m, index, generation })));
        v.extend(self.edges.iter().map(|(index, generation, _)| AnyId::Edge(EdgeId { model: m, index, generation })));
        v.extend(self.wires.iter().map(|(index, generation, _)| AnyId::Wire(WireId { model: m, index, generation })));
        v.extend(self.uses.iter().map(|(index, generation, _)| AnyId::EdgeUse(EdgeUseId { model: m, index, generation })));
        v.extend(self.loops.iter().map(|(index, generation, _)| AnyId::Loop(LoopId { model: m, index, generation })));
        v.extend(self.faces.iter().map(|(index, generation, _)| AnyId::Face(FaceId { model: m, index, generation })));
        v.extend(self.shells.iter().map(|(index, generation, _)| AnyId::Shell(ShellId { model: m, index, generation })));
        v.extend(self.solids.iter().map(|(index, generation, _)| AnyId::Solid(SolidId { model: m, index, generation })));
        v.extend(self.groups.iter().map(|(index, generation, _)| AnyId::SolidGroup(SolidGroupId { model: m, index, generation })));
        v.extend(self.compounds.iter().map(|(index, generation, _)| AnyId::Compound(CompoundId { model: m, index, generation })));
        v
    }
}
