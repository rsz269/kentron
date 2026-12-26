//! Copies (within a model and from another model), replacement/removal within a shape,
//! and rigid transforms.

use std::collections::{HashMap, HashSet};

use crate::topo::entities::*;
use crate::topo::error::{typed, Error, Result};
use crate::topo::geometry::{Motion, Transformable};
use crate::topo::geometry::Transform;
use crate::topo::history::{Record, Relation};
use crate::topo::ids::*;
use crate::topo::model::Model;

/// Result of a copy: the new root and one `MadeFrom` record per entity created
/// (children before parents).
#[derive(Debug, Clone, PartialEq)]
pub struct Copied {
    pub root: AnyId,
    pub records: Vec<Record>,
}

/// Result of [`Model::deep_copy_from`]: the new root in this model and the correspondence
/// `(id in the source model, id in this model)` for every entity copied, children before
/// parents (the root's pair last).
#[derive(Debug, Clone, PartialEq)]
pub struct CopiedFrom {
    pub root: AnyId,
    pub pairs: Vec<(AnyId, AnyId)>,
}

impl CopiedFrom {
    /// The counterpart in this model of an entity of the source model, if it was copied.
    /// O(number of pairs); build a map from `pairs` for many lookups.
    pub fn counterpart(&self, source: AnyId) -> Option<AnyId> {
        self.pairs.iter().find(|p| p.0 == source).map(|p| p.1)
    }
}

/// How [`Model::replace_within`] applies its change.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    /// Path copying: every entity on a path from the root to an occurrence of the old
    /// child is copied with the change applied; everything else stays shared with the
    /// original, which is left untouched. The result has a new root.
    CopyOnWrite,
    /// Every entity below the root that refers to the old child is edited in place. Shared
    /// entities are seen changed by every shape that uses them, also outside the root.
    InPlace,
}

/// Result of [`Model::replace_within`]: the root after the change (`None` if the root
/// itself was removed) and the history records.
#[derive(Debug, Clone, PartialEq)]
pub struct Rewritten {
    pub root: Option<AnyId>,
    pub records: Vec<Record>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fate {
    Same,
    Into(AnyId),
    Gone,
}

struct Rw {
    old: AnyId,
    new: Option<AnyId>,
    memo: HashMap<AnyId, Fate>,
    records: Vec<Record>,
}

fn fate_id<I: TypedId>(orig: I, f: Fate) -> Result<Option<I>> {
    match f {
        Fate::Same => Ok(Some(orig)),
        Fate::Into(n) => typed::<I>(n).map(Some),
        Fate::Gone => Ok(None),
    }
}

/// As `fate_id`, for children that cannot be removed (vertices, edges).
fn kept_id<I: TypedId>(orig: I, f: Fate) -> Result<I> {
    fate_id(orig, f)?.ok_or(Error::NotAllowed(CANNOT_REMOVE))
}

fn opt_typed<I: TypedId>(x: Option<AnyId>) -> Result<Option<I>> {
    x.map(typed::<I>).transpose()
}

/// Rebuilds a list of typed child references after their children's fates; `None` if
/// nothing changed.
fn rebuild_children<I: TypedId>(
    model: &mut Model,
    list: Vec<Child<I>>,
    rw: &mut Rw,
) -> Result<Option<Vec<Child<I>>>> {
    let mut kept = Vec::with_capacity(list.len());
    let mut changed = false;
    for o in list {
        let x = model.rewrite(o.id.into(), rw)?;
        changed |= x != Fate::Same;
        if let Some(id) = fate_id(o.id, x)? {
            kept.push(Child { id, ..o });
        }
    }
    Ok(if changed { Some(kept) } else { None })
}

/// As `rebuild_children`, for untyped references.
fn rebuild_refs(model: &mut Model, list: Vec<Ref>, rw: &mut Rw) -> Result<Option<Vec<Ref>>> {
    let mut kept = Vec::with_capacity(list.len());
    let mut changed = false;
    for r in list {
        match model.rewrite(r.id, rw)? {
            Fate::Same => kept.push(r),
            Fate::Into(n) => {
                changed = true;
                kept.push(Ref { id: n, ..r });
            }
            Fate::Gone => changed = true,
        }
    }
    Ok(if changed { Some(kept) } else { None })
}

const CANNOT_REMOVE: &str = "only wires, faces, shells, solids, solid groups and compounds can be removed \
     (vertices and edges are required by their users)";

impl Model {
    // ---- helpers for exclusive children ------------------------------------------------

    /// An unowned copy of an edge use (without mesh path), optionally on another
    /// edge. O(1).
    fn copy_edge_use(&mut self, u: EdgeUseId, edge: Option<EdgeId>) -> Result<EdgeUseId> {
        let mut c = self.edge_use(u)?.clone();
        c.owner = None;
        c.mesh_path = None;
        if let Some(e) = edge {
            c.edge = e;
        }
        self.put_edge_use(c)
    }

    /// A new loop like `template` but made of the given unowned uses. O(n).
    fn adopt_loop(&mut self, template: LoopId, uses: Vec<EdgeUseId>) -> Result<LoopId> {
        let mut c = self.loop_(template)?.clone();
        c.owner = None;
        c.uses = uses.clone();
        let id = self.put_loop(c)?;
        for u in uses {
            self.edge_use_mut(u)?.owner = Some(id.into());
        }
        Ok(id)
    }

    /// A new face like `template` with the given unowned loops and embedded edge uses and
    /// the given embedded vertices. With `keep_mesh` (only for faces copied one to one) the
    /// mesh and the edge-use mesh paths are copied too. O(edge uses).
    fn adopt_face(
        &mut self,
        template: FaceId,
        loops: Vec<LoopId>,
        uses: Vec<EdgeUseId>,
        vertices: Vec<VertexId>,
        keep_mesh: bool,
    ) -> Result<FaceId> {
        let mut c = self.face(template)?.clone();
        c.loops = loops.clone();
        c.embedded_uses = uses.clone();
        c.embedded_vertices = vertices;
        if !keep_mesh {
            c.mesh = None;
        }
        let has_mesh = c.mesh.is_some();
        let id = self.put_face(c)?;
        for l in loops {
            self.loop_mut(l)?.owner = Some(id);
        }
        for u in uses {
            self.edge_use_mut(u)?.owner = Some(id.into());
        }
        if has_mesh {
            let from = self.face_uses(template);
            let to = self.face_uses(id);
            for (a, b) in from.into_iter().zip(to) {
                let p = self.edge_use(a)?.mesh_path.clone();
                self.edge_use_mut(b)?.mesh_path = p;
            }
        }
        Ok(id)
    }

    /// An unowned copy of a loop with copies of its uses (sharing the edges); records one
    /// `rel` record per entity created. O(n).
    fn copy_loop(&mut self, l: LoopId, rel: Relation, records: &mut Vec<Record>) -> Result<LoopId> {
        let uses = self.loop_(l)?.uses.clone();
        let mut fresh = Vec::with_capacity(uses.len());
        for u in uses {
            let n = self.copy_edge_use(u, None)?;
            records.push(Record::new(rel, u.into(), Some(n.into())));
            fresh.push(n);
        }
        let n = self.adopt_loop(l, fresh)?;
        records.push(Record::new(rel, l.into(), Some(n.into())));
        Ok(n)
    }

    /// Copies of a face's embedded edge uses, recording one `rel` record each.
    fn copy_embedded_uses(&mut self, f: FaceId, rel: Relation, records: &mut Vec<Record>) -> Result<Vec<EdgeUseId>> {
        let uses = self.face(f)?.embedded_uses.clone();
        let mut fresh = Vec::with_capacity(uses.len());
        for u in uses {
            let n = self.copy_edge_use(u, None)?;
            records.push(Record::new(rel, u.into(), Some(n.into())));
            fresh.push(n);
        }
        Ok(fresh)
    }

    /// After a copy: every created entity gets its original's attributes, and every
    /// attributed stored reference of a created container a fresh slot with a copy of its
    /// attributes. O(records + their stored references).
    fn carry_all(&mut self, records: &[Record]) {
        for r in records {
            if let Some(out) = r.output {
                self.carry_attributes(r.input, out);
            }
        }
    }

    // ---- copies ----------------------------------------------------------------------

    /// Shallow copy: a new entity with the same data and the same children, which are
    /// shared, not copied. Exception: loops and edge uses have exactly one owner, so a
    /// copied face gets copies of its loops, their uses and its embedded edge uses, and a
    /// copied loop copies of its uses (edges and embedded vertices stay shared). A copied
    /// loop or edge use is unowned. Meshes (with their edge-use mesh paths), edge polylines
    /// and attributes (of the entities and of their stored references) are copied.
    ///
    /// Cost: O(number of children), plus O(number of edge uses) for a face.
    pub fn shallow_copy(&mut self, id: AnyId) -> Result<Copied> {
        let mut records = Vec::new();
        let root: AnyId = match id {
            AnyId::Vertex(v) => {
                let c = self.vertex(v)?.clone();
                self.put_vertex(c)?.into()
            }
            AnyId::Edge(e) => {
                let c = self.edge(e)?.clone();
                self.put_edge(c)?.into()
            }
            AnyId::Wire(w) => {
                let c = self.wire(w)?.clone();
                self.put_wire(c)?.into()
            }
            AnyId::EdgeUse(u) => self.copy_edge_use(u, None)?.into(),
            AnyId::Loop(l) => {
                let n = self.copy_loop(l, Relation::MadeFrom, &mut records)?;
                records.pop(); // the loop's own record is pushed below, as the root
                n.into()
            }
            AnyId::Face(f) => {
                let loops = self.face(f)?.loops.clone();
                let mut fresh = Vec::with_capacity(loops.len());
                for l in loops {
                    fresh.push(self.copy_loop(l, Relation::MadeFrom, &mut records)?);
                }
                let uses = self.copy_embedded_uses(f, Relation::MadeFrom, &mut records)?;
                let vertices = self.face(f)?.embedded_vertices.clone();
                self.adopt_face(f, fresh, uses, vertices, true)?.into()
            }
            AnyId::Shell(s) => {
                let c = self.shell(s)?.clone();
                self.put_shell(c)?.into()
            }
            AnyId::Solid(s) => {
                let c = self.solid(s)?.clone();
                self.put_solid(c)?.into()
            }
            AnyId::SolidGroup(g) => {
                let c = self.solid_group(g)?.clone();
                self.put_solid_group(c)?.into()
            }
            AnyId::Compound(c) => {
                let c = self.compound(c)?.clone();
                self.put_compound(c)?.into()
            }
        };
        records.push(Record::made_from(id, root));
        self.carry_all(&records);
        Ok(Copied { root, records })
    }

    /// Deep copy: every distinct entity at or below `root` (embedded parts included) is
    /// copied exactly once, so sharing inside the shape is reproduced in the copy (an edge
    /// shared by two faces is copied once and shared by the two copied faces). Nothing is
    /// shared with the original. Meshes, polylines and attributes are copied.
    ///
    /// Cost: O(size of shape). Recursion depth = nesting depth of the shape (at most 9
    /// plus the compound nesting depth).
    pub fn deep_copy(&mut self, root: AnyId) -> Result<Copied> {
        self.all_below(root)?; // validates the whole shape before creating anything
        let mut memo = HashMap::new();
        let mut records = Vec::new();
        let new = self.deep(root, &mut memo, &mut records)?;
        self.carry_all(&records);
        Ok(Copied { root: new, records })
    }

    fn deep(&mut self, id: AnyId, memo: &mut HashMap<AnyId, AnyId>, rec: &mut Vec<Record>) -> Result<AnyId> {
        if let Some(&n) = memo.get(&id) {
            return Ok(n);
        }
        let new: AnyId = match id {
            AnyId::Vertex(v) => {
                let c = self.vertex(v)?.clone();
                self.put_vertex(c)?.into()
            }
            AnyId::Edge(e) => {
                let mut c = self.edge(e)?.clone();
                c.start = typed(self.deep(c.start.into(), memo, rec)?)?;
                c.end = typed(self.deep(c.end.into(), memo, rec)?)?;
                self.put_edge(c)?.into()
            }
            AnyId::Wire(w) => {
                let mut c = self.wire(w)?.clone();
                for d in c.edges.iter_mut() {
                    d.id = typed(self.deep(d.id.into(), memo, rec)?)?;
                }
                self.put_wire(c)?.into()
            }
            AnyId::EdgeUse(u) => {
                let mut c = self.edge_use(u)?.clone();
                c.edge = typed(self.deep(c.edge.into(), memo, rec)?)?;
                c.owner = None;
                c.mesh_path = None; // restored by adopt_face
                self.put_edge_use(c)?.into()
            }
            AnyId::Loop(l) => {
                let uses = self.loop_(l)?.uses.clone();
                let mut fresh: Vec<EdgeUseId> = Vec::with_capacity(uses.len());
                for u in uses {
                    fresh.push(typed(self.deep(u.into(), memo, rec)?)?);
                }
                self.adopt_loop(l, fresh)?.into()
            }
            AnyId::Face(f) => {
                let face = self.face(f)?;
                let (loops, uses, verts) =
                    (face.loops.clone(), face.embedded_uses.clone(), face.embedded_vertices.clone());
                let mut nl: Vec<LoopId> = Vec::with_capacity(loops.len());
                for l in loops {
                    nl.push(typed(self.deep(l.into(), memo, rec)?)?);
                }
                let mut nu: Vec<EdgeUseId> = Vec::with_capacity(uses.len());
                for u in uses {
                    nu.push(typed(self.deep(u.into(), memo, rec)?)?);
                }
                let mut nv: Vec<VertexId> = Vec::with_capacity(verts.len());
                for v in verts {
                    nv.push(typed(self.deep(v.into(), memo, rec)?)?);
                }
                self.adopt_face(f, nl, nu, nv, true)?.into()
            }
            AnyId::Shell(s) => {
                let mut c = self.shell(s)?.clone();
                for o in c.faces.iter_mut() {
                    o.id = typed(self.deep(o.id.into(), memo, rec)?)?;
                }
                self.put_shell(c)?.into()
            }
            AnyId::Solid(s) => {
                let mut c = self.solid(s)?.clone();
                for o in c.shells.iter_mut() {
                    o.id = typed(self.deep(o.id.into(), memo, rec)?)?;
                }
                for r in c.embedded.iter_mut() {
                    r.id = self.deep(r.id, memo, rec)?;
                }
                self.put_solid(c)?.into()
            }
            AnyId::SolidGroup(g) => {
                let mut c = self.solid_group(g)?.clone();
                for o in c.solids.iter_mut() {
                    o.id = typed(self.deep(o.id.into(), memo, rec)?)?;
                }
                self.put_solid_group(c)?.into()
            }
            AnyId::Compound(k) => {
                let mut c = self.compound(k)?.clone();
                for m in c.members.iter_mut() {
                    m.id = self.deep(m.id, memo, rec)?;
                }
                self.put_compound(c)?.into()
            }
        };
        memo.insert(id, new);
        rec.push(Record::made_from(id, new));
        Ok(new)
    }

    // ---- copying from another model -------------------------------------------------------

    /// Copies the shape `root` of another model `source` into this one: every distinct
    /// entity at or below `root` (embedded parts included) is copied exactly once, so its
    /// internal sharing is kept; nothing refers back to `source`. Geometry, meshes,
    /// mesh paths and attributes (of entities and of stored references) are copied.
    /// Returns the new root and the correspondence of ids, children before parents.
    ///
    /// Fails, creating nothing, if `root` is not a live entity of `source` (or the shape
    /// below it is corrupted). `source` is only read. Cost: O(size of the shape).
    pub fn deep_copy_from(&mut self, source: &Model, root: AnyId) -> Result<CopiedFrom> {
        source.all_below(root)?;
        let mut memo = HashMap::new();
        let mut pairs = Vec::new();
        let new = self.deep_from(source, root, &mut memo, &mut pairs)?;
        Ok(CopiedFrom { root: new, pairs })
    }

    fn deep_from(
        &mut self,
        src: &Model,
        id: AnyId,
        memo: &mut HashMap<AnyId, AnyId>,
        pairs: &mut Vec<(AnyId, AnyId)>,
    ) -> Result<AnyId> {
        if let Some(&n) = memo.get(&id) {
            return Ok(n);
        }
        let new: AnyId = match id {
            AnyId::Vertex(v) => self.put_vertex(src.vertex(v)?.clone())?.into(),
            AnyId::Edge(e) => {
                let mut c = src.edge(e)?.clone();
                c.start = typed(self.deep_from(src, c.start.into(), memo, pairs)?)?;
                c.end = typed(self.deep_from(src, c.end.into(), memo, pairs)?)?;
                self.put_edge(c)?.into()
            }
            AnyId::Wire(w) => {
                let mut c = src.wire(w)?.clone();
                for d in c.edges.iter_mut() {
                    d.id = typed(self.deep_from(src, d.id.into(), memo, pairs)?)?;
                }
                self.put_wire(c)?.into()
            }
            AnyId::EdgeUse(u) => {
                let mut c = src.edge_use(u)?.clone();
                c.edge = typed(self.deep_from(src, c.edge.into(), memo, pairs)?)?;
                c.owner = None;
                c.mesh_path = None; // restored with the face
                self.put_edge_use(c)?.into()
            }
            AnyId::Loop(l) => {
                let mut c = src.loop_(l)?.clone();
                for u in c.uses.iter_mut() {
                    *u = typed(self.deep_from(src, (*u).into(), memo, pairs)?)?;
                }
                c.owner = None;
                let uses = c.uses.clone();
                let n = self.put_loop(c)?;
                for u in uses {
                    self.edge_use_mut(u)?.owner = Some(n.into());
                }
                n.into()
            }
            AnyId::Face(f) => {
                let mut c = src.face(f)?.clone();
                for l in c.loops.iter_mut() {
                    *l = typed(self.deep_from(src, (*l).into(), memo, pairs)?)?;
                }
                for u in c.embedded_uses.iter_mut() {
                    *u = typed(self.deep_from(src, (*u).into(), memo, pairs)?)?;
                }
                for v in c.embedded_vertices.iter_mut() {
                    *v = typed(self.deep_from(src, (*v).into(), memo, pairs)?)?;
                }
                let (loops, uses) = (c.loops.clone(), c.embedded_uses.clone());
                let n = self.put_face(c)?;
                for l in loops {
                    self.loop_mut(l)?.owner = Some(n);
                }
                for u in uses {
                    self.edge_use_mut(u)?.owner = Some(n.into());
                }
                let from = src.face_uses(f);
                let to = self.face_uses(n);
                for (a, b) in from.into_iter().zip(to) {
                    let p = src.edge_use(a)?.mesh_path.clone();
                    self.edge_use_mut(b)?.mesh_path = p;
                }
                n.into()
            }
            AnyId::Shell(s) => {
                let mut c = src.shell(s)?.clone();
                for o in c.faces.iter_mut() {
                    o.id = typed(self.deep_from(src, o.id.into(), memo, pairs)?)?;
                }
                self.put_shell(c)?.into()
            }
            AnyId::Solid(s) => {
                let mut c = src.solid(s)?.clone();
                for o in c.shells.iter_mut() {
                    o.id = typed(self.deep_from(src, o.id.into(), memo, pairs)?)?;
                }
                for r in c.embedded.iter_mut() {
                    r.id = self.deep_from(src, r.id, memo, pairs)?;
                }
                self.put_solid(c)?.into()
            }
            AnyId::SolidGroup(g) => {
                let mut c = src.solid_group(g)?.clone();
                for o in c.solids.iter_mut() {
                    o.id = typed(self.deep_from(src, o.id.into(), memo, pairs)?)?;
                }
                self.put_solid_group(c)?.into()
            }
            AnyId::Compound(k) => {
                let mut c = src.compound(k)?.clone();
                for m in c.members.iter_mut() {
                    m.id = self.deep_from(src, m.id, memo, pairs)?;
                }
                self.put_compound(c)?.into()
            }
        };
        if let Some(a) = src.attrs.get(&id) {
            self.attrs.insert(new, a.clone());
        }
        self.renew_slots(new, Some(src));
        memo.insert(id, new);
        pairs.push((id, new));
        Ok(new)
    }

    // ---- replace / remove within a shape ------------------------------------------------

    /// Replaces every use of `old` at or below `root` by `new` (same kind), keeping each
    /// use's orientation, placement, embedded flag and reference attributes; with
    /// `new = None`, removes every use of `old` instead (only for wires, faces, shells,
    /// solids, solid groups and compounds, whose users hold lists). Loops and edge uses
    /// have one owner and are edited with `insert_child` / `remove_child` instead.
    ///
    /// See [`Mode`] for copy-on-write versus in-place. Records: `ChangedInto(old → new)`
    /// or `Deleted(old)`, and in copy-on-write mode `ChangedInto(e → e')` for every entity
    /// `e` copied along the way (including the copies of exclusive loops and edge uses).
    /// If `old` does not occur below `root`, nothing changes and no record is made.
    ///
    /// Cost: O(size of shape) in both modes; copy-on-write additionally creates
    /// O(size of the changed paths) entities. In-place with a compound `new` adds
    /// O(size of `new`) for the cycle test.
    pub fn replace_within(&mut self, root: AnyId, old: AnyId, new: Option<AnyId>, mode: Mode) -> Result<Rewritten> {
        self.kind_of(root)?;
        self.kind_of(old)?;
        if matches!(old.kind(), Kind::Loop | Kind::EdgeUse) {
            return Err(Error::NotAllowed(
                "loops and edge uses have exactly one owner; use insert_child/remove_child",
            ));
        }
        match new {
            Some(n) => {
                self.kind_of(n)?;
                if n.kind() != old.kind() {
                    return Err(Error::WrongKind { expected: old.kind(), found: n.kind() });
                }
                if n == old {
                    return Ok(Rewritten { root: Some(root), records: Vec::new() });
                }
            }
            None => {
                if matches!(old.kind(), Kind::Vertex | Kind::Edge) {
                    return Err(Error::NotAllowed(CANNOT_REMOVE));
                }
            }
        }
        // Validate the whole shape first so that no error can occur half-way.
        self.all_below(root)?;
        match mode {
            Mode::CopyOnWrite => self.replace_copy(root, old, new),
            Mode::InPlace => self.replace_in_place(root, old, new),
        }
    }

    fn change_record(old: AnyId, new: Option<AnyId>) -> Record {
        match new {
            Some(n) => Record::changed_into(old, n),
            None => Record::deleted(old),
        }
    }

    fn replace_copy(&mut self, root: AnyId, old: AnyId, new: Option<AnyId>) -> Result<Rewritten> {
        let mut rw = Rw { old, new, memo: HashMap::new(), records: Vec::new() };
        let fate = self.rewrite(root, &mut rw)?;
        let mut records = rw.records;
        self.carry_all(&records);
        if fate != Fate::Same {
            records.insert(0, Self::change_record(old, new));
        }
        let root = match fate {
            Fate::Same => Some(root),
            Fate::Into(n) => Some(n),
            Fate::Gone => None,
        };
        Ok(Rewritten { root, records })
    }

    fn rewrite(&mut self, id: AnyId, rw: &mut Rw) -> Result<Fate> {
        if id == rw.old {
            return Ok(match rw.new {
                Some(n) => Fate::Into(n),
                None => Fate::Gone,
            });
        }
        if let Some(&f) = rw.memo.get(&id) {
            return Ok(f);
        }
        if !self.is_live(id) {
            return Err(self.dead(id));
        }
        if !id.kind().can_contain(rw.old.kind()) {
            return Ok(Fate::Same);
        }
        let fate = match id {
            AnyId::Vertex(_) => Fate::Same,
            AnyId::Edge(e) => {
                let edge = self.edge(e)?.clone();
                let fs = self.rewrite(edge.start.into(), rw)?;
                let fe = self.rewrite(edge.end.into(), rw)?;
                if fs == Fate::Same && fe == Fate::Same {
                    Fate::Same
                } else {
                    let mut c = edge;
                    c.start = kept_id(c.start, fs)?;
                    c.end = kept_id(c.end, fe)?;
                    c.polyline = None;
                    Fate::Into(self.put_edge(c)?.into())
                }
            }
            AnyId::Wire(w) => {
                let mut c = self.wire(w)?.clone();
                let mut changed = false;
                for d in c.edges.iter_mut() {
                    let x = self.rewrite(d.id.into(), rw)?;
                    changed |= x != Fate::Same;
                    d.id = kept_id(d.id, x)?;
                }
                if changed {
                    Fate::Into(self.put_wire(c)?.into())
                } else {
                    Fate::Same
                }
            }
            AnyId::EdgeUse(u) => {
                let edge = self.edge_use(u)?.edge;
                match self.rewrite(edge.into(), rw)? {
                    Fate::Same => Fate::Same,
                    Fate::Gone => return Err(Error::NotAllowed(CANNOT_REMOVE)),
                    Fate::Into(n) => {
                        let e: EdgeId = typed(n)?;
                        Fate::Into(self.copy_edge_use(u, Some(e))?.into())
                    }
                }
            }
            AnyId::Loop(l) => {
                let uses = self.loop_(l)?.uses.clone();
                let mut fates = Vec::with_capacity(uses.len());
                for &u in &uses {
                    fates.push(self.rewrite(u.into(), rw)?);
                }
                if fates.iter().all(|f| *f == Fate::Same) {
                    Fate::Same
                } else {
                    let mut fresh: Vec<EdgeUseId> = Vec::with_capacity(uses.len());
                    for (&u, f) in uses.iter().zip(fates) {
                        match f {
                            Fate::Same => {
                                let c = self.copy_edge_use(u, None)?;
                                rw.records.push(Record::changed_into(u.into(), c.into()));
                                fresh.push(c);
                            }
                            Fate::Into(n) => fresh.push(typed(n)?),
                            Fate::Gone => {}
                        }
                    }
                    Fate::Into(self.adopt_loop(l, fresh)?.into())
                }
            }
            AnyId::Face(f) => {
                let face = self.face(f)?;
                let (loops, uses, verts) =
                    (face.loops.clone(), face.embedded_uses.clone(), face.embedded_vertices.clone());
                let mut lf = Vec::with_capacity(loops.len());
                for &l in &loops {
                    lf.push(self.rewrite(l.into(), rw)?);
                }
                let mut uf = Vec::with_capacity(uses.len());
                for &u in &uses {
                    uf.push(self.rewrite(u.into(), rw)?);
                }
                let mut vf = Vec::with_capacity(verts.len());
                for &v in &verts {
                    vf.push(self.rewrite(v.into(), rw)?);
                }
                if lf.iter().chain(&uf).chain(&vf).all(|x| *x == Fate::Same) {
                    Fate::Same
                } else {
                    let mut nl: Vec<LoopId> = Vec::with_capacity(loops.len());
                    for (&l, x) in loops.iter().zip(lf) {
                        match x {
                            Fate::Same => nl.push(self.copy_loop(l, Relation::ChangedInto, &mut rw.records)?),
                            Fate::Into(n) => nl.push(typed(n)?),
                            Fate::Gone => {}
                        }
                    }
                    let mut nu: Vec<EdgeUseId> = Vec::with_capacity(uses.len());
                    for (&u, x) in uses.iter().zip(uf) {
                        match x {
                            Fate::Same => {
                                let c = self.copy_edge_use(u, None)?;
                                rw.records.push(Record::changed_into(u.into(), c.into()));
                                nu.push(c);
                            }
                            Fate::Into(n) => nu.push(typed(n)?),
                            Fate::Gone => {}
                        }
                    }
                    let mut nv: Vec<VertexId> = Vec::with_capacity(verts.len());
                    for (&v, x) in verts.iter().zip(vf) {
                        let v = kept_id(v, x)?;
                        if !nv.contains(&v) {
                            nv.push(v);
                        }
                    }
                    Fate::Into(self.adopt_face(f, nl, nu, nv, false)?.into())
                }
            }
            AnyId::Shell(s) => {
                let faces = self.shell(s)?.faces.clone();
                match rebuild_children(self, faces, rw)? {
                    None => Fate::Same,
                    Some(kept) => {
                        let mut c = self.shell(s)?.clone();
                        c.faces = kept;
                        Fate::Into(self.put_shell(c)?.into())
                    }
                }
            }
            AnyId::Solid(s) => {
                let solid = self.solid(s)?.clone();
                let shells = rebuild_children(self, solid.shells.clone(), rw)?;
                let embedded = rebuild_refs(self, solid.embedded.clone(), rw)?;
                if shells.is_none() && embedded.is_none() {
                    Fate::Same
                } else {
                    let mut c = solid;
                    if let Some(x) = shells {
                        c.shells = x;
                    }
                    if let Some(x) = embedded {
                        c.embedded = x;
                    }
                    Fate::Into(self.put_solid(c)?.into())
                }
            }
            AnyId::SolidGroup(g) => {
                let solids = self.solid_group(g)?.solids.clone();
                match rebuild_children(self, solids, rw)? {
                    None => Fate::Same,
                    Some(kept) => {
                        let mut c = self.solid_group(g)?.clone();
                        c.solids = kept;
                        Fate::Into(self.put_solid_group(c)?.into())
                    }
                }
            }
            AnyId::Compound(k) => {
                let members = self.compound(k)?.members.clone();
                match rebuild_refs(self, members, rw)? {
                    None => Fate::Same,
                    Some(kept) => {
                        let mut c = self.compound(k)?.clone();
                        c.members = kept;
                        Fate::Into(self.put_compound(c)?.into())
                    }
                }
            }
        };
        if let Fate::Into(n) = fate {
            rw.records.push(Record::changed_into(id, n));
        }
        rw.memo.insert(id, fate);
        Ok(fate)
    }

    fn replace_in_place(&mut self, root: AnyId, old: AnyId, new: Option<AnyId>) -> Result<Rewritten> {
        let all = self.all_below(root)?;
        if let Some(AnyId::Compound(nc)) = new {
            let reach: HashSet<AnyId> = self.ids_below(nc.into(), Kind::Compound)?.into_iter().collect();
            for &p in &all {
                if let AnyId::Compound(c) = p {
                    if reach.contains(&p) && self.compound(c)?.members.iter().any(|m| m.id == old) {
                        return Err(Error::WouldCreateCycle);
                    }
                }
            }
        }
        let mut touched = false;
        let mut buf = Vec::new();
        for p in all {
            self.children_into(p, &mut buf)?;
            if !buf.iter().any(|r| r.id == old) {
                continue;
            }
            touched = true;
            let stamp = self.tick();
            self.restamp(p, stamp);
            match p {
                AnyId::Edge(e) => {
                    let ov: VertexId = typed(old)?;
                    let nv: VertexId = opt_typed(new)?.ok_or(Error::NotAllowed(CANNOT_REMOVE))?;
                    let ed = self.edge_mut(e)?;
                    if ed.start == ov {
                        ed.start = nv;
                    }
                    if ed.end == ov {
                        ed.end = nv;
                    }
                    ed.polyline = None;
                }
                AnyId::Wire(w) => {
                    let oe: EdgeId = typed(old)?;
                    let ne: EdgeId = opt_typed(new)?.ok_or(Error::NotAllowed(CANNOT_REMOVE))?;
                    for d in self.wire_mut(w)?.edges.iter_mut() {
                        if d.id == oe {
                            d.id = ne;
                        }
                    }
                }
                AnyId::EdgeUse(u) => {
                    let ne: EdgeId = opt_typed(new)?.ok_or(Error::NotAllowed(CANNOT_REMOVE))?;
                    self.edge_use_mut(u)?.edge = ne;
                    if let Some(f) = self.edge_use_face(u)? {
                        self.drop_face_mesh(f, stamp);
                    }
                }
                AnyId::Face(f) => {
                    // Only embedded vertices are shared children of a face.
                    let ov: VertexId = typed(old)?;
                    let nv: VertexId = opt_typed(new)?.ok_or(Error::NotAllowed(CANNOT_REMOVE))?;
                    self.drop_face_mesh(f, stamp);
                    let x = self.face_mut(f)?;
                    let mut seen = HashSet::new();
                    for v in x.embedded_vertices.iter_mut() {
                        if *v == ov {
                            *v = nv;
                        }
                    }
                    x.embedded_vertices.retain(|v| seen.insert(*v));
                }
                AnyId::Shell(s) => {
                    let of: FaceId = typed(old)?;
                    let nf: Option<FaceId> = opt_typed(new)?;
                    let sh = self.shell_mut(s)?;
                    match nf {
                        Some(nf) => sh.faces.iter_mut().filter(|o| o.id == of).for_each(|o| o.id = nf),
                        None => sh.faces.retain(|o| o.id != of),
                    }
                }
                AnyId::Solid(s) => {
                    let so = self.solid_mut(s)?;
                    if let AnyId::Shell(os) = old {
                        let ns: Option<ShellId> = opt_typed(new)?;
                        match ns {
                            Some(ns) => so.shells.iter_mut().filter(|o| o.id == os).for_each(|o| o.id = ns),
                            None => so.shells.retain(|o| o.id != os),
                        }
                    } else {
                        match new {
                            Some(n) => so.embedded.iter_mut().filter(|r| r.id == old).for_each(|r| r.id = n),
                            None => so.embedded.retain(|r| r.id != old),
                        }
                    }
                }
                AnyId::SolidGroup(g) => {
                    let os: SolidId = typed(old)?;
                    let ns: Option<SolidId> = opt_typed(new)?;
                    let gr = self.solid_group_mut(g)?;
                    match ns {
                        Some(ns) => gr.solids.iter_mut().filter(|o| o.id == os).for_each(|o| o.id = ns),
                        None => gr.solids.retain(|o| o.id != os),
                    }
                }
                AnyId::Compound(c) => {
                    let cp = self.compound_mut(c)?;
                    match new {
                        Some(n) => cp.members.iter_mut().filter(|m| m.id == old).for_each(|m| m.id = n),
                        None => cp.members.retain(|m| m.id != old),
                    }
                }
                // Loops only hold exclusive children, which `old` cannot be.
                AnyId::Vertex(_) | AnyId::Loop(_) => {}
            }
        }
        let records = if touched { vec![Self::change_record(old, new)] } else { Vec::new() };
        let root = if root == old { new } else { Some(root) };
        Ok(Rewritten { root, records })
    }

    // ---- transforms --------------------------------------------------------------------

    /// Moves the shape `root` by the rigid transform `t`, in place.
    ///
    /// * If `root` is a container (shell, solid, solid group or compound), only the
    ///   placements of its direct children change (each becomes "child placement, then
    ///   `t`"; for a solid this includes its embedded parts); no geometry is touched, so
    ///   entities shared with other shapes do not move there. O(children).
    /// * Otherwise (wire, face and below, where there are no placements) every distinct
    ///   vertex, edge curve and face surface at or below `root` is transformed once; edge
    ///   polylines and face meshes (with their edge-use mesh paths) are dropped. 2D curves
    ///   are unchanged (a rigid motion moves a surface together with its parametrisation).
    ///   Shared entities move for every user, also outside `root`. O(size of shape).
    ///
    /// For a cheap, non-destructive move use [`Ref::placed`]; for a moved copy,
    /// [`Model::transform_copy`]; to turn placements into geometry,
    /// [`Model::bake_placements`].
    pub fn transform_in_place(&mut self, root: AnyId, t: &Transform) -> Result<()> {
        if !is_rigid(t) {
            return Err(Error::NotRigid);
        }
        if matches!(root.kind(), Kind::Shell | Kind::Solid | Kind::SolidGroup | Kind::Compound) {
            let n = self.child_count(root)?;
            let stamp = self.tick();
            for i in 0..n {
                let r = self.stored_ref_mut(root, i)?;
                if let Some(p) = r.placement {
                    *p = compose_placements(*p, Some(*t));
                }
                *r.stamp = stamp;
            }
            self.restamp(root, stamp);
            return Ok(());
        }
        let all = self.all_below(root)?;
        let stamp = self.tick();
        for id in all {
            match id {
                AnyId::Vertex(v) => {
                    let x = self.vertex_mut(v)?;
                    x.point = t.apply(x.point);
                    x.stamp = stamp;
                }
                AnyId::Edge(e) => {
                    let x = self.edge_mut(e)?;
                    x.curve = x.curve.as_ref().map(|c| c.transformed(t));
                    x.polyline = None;
                    x.stamp = stamp;
                }
                AnyId::Face(f) => {
                    self.drop_face_mesh(f, stamp);
                    let x = self.face_mut(f)?;
                    x.surface = x.surface.transformed(t);
                    x.stamp = stamp;
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// A deep copy of `root` moved by the rigid transform `t` (see
    /// [`Model::deep_copy`] and [`Model::transform_in_place`]); the original is unchanged.
    /// Records are those of the deep copy. Cost: O(size of shape).
    pub fn transform_copy(&mut self, root: AnyId, t: &Transform) -> Result<Copied> {
        if !is_rigid(t) {
            return Err(Error::NotRigid);
        }
        let copied = self.deep_copy(root)?;
        self.transform_in_place(copied.root, t)?;
        Ok(copied)
    }

    /// A copy of the shape named by `root` in which every placement (including
    /// `root.placement`) has been applied to the geometry and removed: the result
    /// has the same world geometry and no placements anywhere. `root.reversed` is not
    /// applied (orientation belongs to the reference; keep using it with the result).
    ///
    /// Each distinct (entity, accumulated placement) pair becomes one entity of the
    /// result, so a part placed twice becomes two parts, and sharing under the same
    /// placement is kept. Wires, faces and everything below them that end up unplaced are
    /// reused as they are, not copied. Meshes and polylines of moved entities are dropped;
    /// attributes are kept. Records: `MadeFrom(original → baked)` for each entity created.
    ///
    /// Cost: O(number of placed occurrences visited), as [`Model::refs_below`].
    pub fn bake_placements(&mut self, root: &Ref) -> Result<Copied> {
        self.all_below(root.id)?; // validate before creating anything
        let mut memo = HashMap::new();
        let mut records = Vec::new();
        let new = self.bake(root.id, normalize_placement(root.placement), &mut memo, &mut records)?;
        self.carry_all(&records);
        Ok(Copied { root: new, records })
    }

    fn bake(
        &mut self,
        id: AnyId,
        acc: Option<Transform>,
        memo: &mut HashMap<(AnyId, Option<[u64; 12]>), AnyId>,
        rec: &mut Vec<Record>,
    ) -> Result<AnyId> {
        let key = (id, placement_key(&acc));
        if let Some(&n) = memo.get(&key) {
            return Ok(n);
        }
        let t = acc.unwrap_or(Transform::IDENTITY);
        let new: AnyId = match id {
            // No placements exist below a wire or face: an unplaced subtree is already baked.
            AnyId::Vertex(_) | AnyId::Edge(_) | AnyId::Wire(_) | AnyId::EdgeUse(_) | AnyId::Loop(_) | AnyId::Face(_)
                if acc.is_none() =>
            {
                id
            }
            AnyId::Vertex(v) => {
                let mut c = self.vertex(v)?.clone();
                c.point = t.apply(c.point);
                self.put_vertex(c)?.into()
            }
            AnyId::Edge(e) => {
                let mut c = self.edge(e)?.clone();
                c.start = typed(self.bake(c.start.into(), acc, memo, rec)?)?;
                c.end = typed(self.bake(c.end.into(), acc, memo, rec)?)?;
                c.curve = c.curve.as_ref().map(|k| k.transformed(&t));
                c.polyline = None;
                self.put_edge(c)?.into()
            }
            AnyId::Wire(w) => {
                let mut c = self.wire(w)?.clone();
                for d in c.edges.iter_mut() {
                    d.id = typed(self.bake(d.id.into(), acc, memo, rec)?)?;
                }
                self.put_wire(c)?.into()
            }
            AnyId::EdgeUse(u) => {
                let mut c = self.edge_use(u)?.clone();
                c.edge = typed(self.bake(c.edge.into(), acc, memo, rec)?)?;
                c.owner = None;
                c.mesh_path = None;
                self.put_edge_use(c)?.into()
            }
            AnyId::Loop(l) => {
                let uses = self.loop_(l)?.uses.clone();
                let mut fresh: Vec<EdgeUseId> = Vec::with_capacity(uses.len());
                for u in uses {
                    fresh.push(typed(self.bake(u.into(), acc, memo, rec)?)?);
                }
                self.adopt_loop(l, fresh)?.into()
            }
            AnyId::Face(f) => {
                let face = self.face(f)?;
                let (loops, uses, verts) =
                    (face.loops.clone(), face.embedded_uses.clone(), face.embedded_vertices.clone());
                let mut nl: Vec<LoopId> = Vec::with_capacity(loops.len());
                for l in loops {
                    nl.push(typed(self.bake(l.into(), acc, memo, rec)?)?);
                }
                let mut nu: Vec<EdgeUseId> = Vec::with_capacity(uses.len());
                for u in uses {
                    nu.push(typed(self.bake(u.into(), acc, memo, rec)?)?);
                }
                let mut nv: Vec<VertexId> = Vec::with_capacity(verts.len());
                for v in verts {
                    nv.push(typed(self.bake(v.into(), acc, memo, rec)?)?);
                }
                let n = self.adopt_face(f, nl, nu, nv, false)?;
                let face = self.face_mut(n)?;
                face.surface = face.surface.transformed(&t);
                n.into()
            }
            AnyId::Shell(s) => {
                let mut c = self.shell(s)?.clone();
                for k in c.faces.iter_mut() {
                    let inner = compose_placements(k.placement, acc);
                    k.id = typed(self.bake(k.id.into(), inner, memo, rec)?)?;
                    k.placement = None;
                }
                self.put_shell(c)?.into()
            }
            AnyId::Solid(s) => {
                let mut c = self.solid(s)?.clone();
                for k in c.shells.iter_mut() {
                    let inner = compose_placements(k.placement, acc);
                    k.id = typed(self.bake(k.id.into(), inner, memo, rec)?)?;
                    k.placement = None;
                }
                for r in c.embedded.iter_mut() {
                    let inner = compose_placements(r.placement, acc);
                    r.id = self.bake(r.id, inner, memo, rec)?;
                    r.placement = None;
                }
                self.put_solid(c)?.into()
            }
            AnyId::SolidGroup(g) => {
                let mut c = self.solid_group(g)?.clone();
                for k in c.solids.iter_mut() {
                    let inner = compose_placements(k.placement, acc);
                    k.id = typed(self.bake(k.id.into(), inner, memo, rec)?)?;
                    k.placement = None;
                }
                self.put_solid_group(c)?.into()
            }
            AnyId::Compound(cid) => {
                let mut c = self.compound(cid)?.clone();
                for m in c.members.iter_mut() {
                    let inner = compose_placements(m.placement, acc);
                    m.id = self.bake(m.id, inner, memo, rec)?;
                    m.placement = None;
                }
                self.put_compound(c)?.into()
            }
        };
        memo.insert(key, new);
        if new != id {
            rec.push(Record::made_from(id, new));
        }
        Ok(new)
    }
}
