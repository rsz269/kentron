//! Local edits: setters, inserting and removing children, wires and loops, reversal,
//! meshes and the mesh paths of edge uses, 2D-curve ranges.
//!
//! Every operation validates fully before changing anything, so a refused operation
//! leaves the model as it was (and does not advance the clock).

use crate::topo::entities::*;
use crate::topo::error::{typed, Error, Result};
use crate::topo::geometry::{Curve, Curve2, Point, Polyline, Surface, Transform, TriangleMesh};
use crate::topo::ids::*;
use crate::topo::model::{check_point, check_range, check_tolerance, rigid_placement, Model, DEGENERATE_ENDS};

const NO_PLACEMENT_IN_FACE: &str =
    "placements are only stored on children of shells, solids, solid groups and compounds";
const NO_ORIENTATION: &str =
    "loops in faces, edge uses in loops and embedded parts of faces carry no orientation of their own";

impl Model {
    // ---- vertices and edges -------------------------------------------------------------

    /// Moves a vertex. O(1).
    pub fn set_vertex_point(&mut self, v: VertexId, point: Point) -> Result<()> {
        self.vertex(v)?;
        check_point(point)?;
        let stamp = self.tick();
        let x = self.vertex_mut(v)?;
        x.point = point;
        x.stamp = stamp;
        Ok(())
    }

    /// O(1).
    pub fn set_vertex_tolerance(&mut self, v: VertexId, tolerance: f64) -> Result<()> {
        self.vertex(v)?;
        check_tolerance(tolerance)?;
        let stamp = self.tick();
        let x = self.vertex_mut(v)?;
        x.tolerance = tolerance;
        x.stamp = stamp;
        Ok(())
    }

    /// Changes an edge's curve and range; drops its polyline. `None` (degenerate) needs a
    /// closed edge. O(1).
    pub fn set_edge_curve(&mut self, e: EdgeId, curve: Option<Curve>, range: (f64, f64)) -> Result<()> {
        let ed = self.edge(e)?;
        check_range(range)?;
        if curve.is_none() && ed.start != ed.end {
            return Err(Error::InvalidValue(DEGENERATE_ENDS));
        }
        let stamp = self.tick();
        let x = self.edge_mut(e)?;
        x.curve = curve;
        x.range = range;
        x.polyline = None;
        x.stamp = stamp;
        Ok(())
    }

    /// Changes an edge's vertices; drops its polyline. O(1).
    pub fn set_edge_vertices(&mut self, e: EdgeId, start: VertexId, end: VertexId) -> Result<()> {
        let degenerate = self.edge(e)?.curve.is_none();
        self.vertex(start)?;
        self.vertex(end)?;
        if degenerate && start != end {
            return Err(Error::InvalidValue(DEGENERATE_ENDS));
        }
        let stamp = self.tick();
        let x = self.edge_mut(e)?;
        x.start = start;
        x.end = end;
        x.polyline = None;
        x.stamp = stamp;
        Ok(())
    }

    /// O(1).
    pub fn set_edge_tolerance(&mut self, e: EdgeId, tolerance: f64) -> Result<()> {
        self.edge(e)?;
        check_tolerance(tolerance)?;
        let stamp = self.tick();
        let x = self.edge_mut(e)?;
        x.tolerance = tolerance;
        x.stamp = stamp;
        Ok(())
    }

    /// Attaches (or with `None` removes) an edge's polyline. O(1) plus the move.
    pub fn set_edge_polyline(&mut self, e: EdgeId, polyline: Option<Polyline>) -> Result<()> {
        self.edge(e)?;
        let stamp = self.tick();
        let x = self.edge_mut(e)?;
        x.polyline = polyline;
        x.stamp = stamp;
        Ok(())
    }

    // ---- edge uses ------------------------------------------------------------------------

    /// Changes an edge use's 2D curve; drops the mesh of the face it belongs to (with the
    /// mesh paths of that face's edge uses). O(1), or O(edge uses of the face) when the face
    /// has a mesh.
    pub fn set_edge_use_curve2(&mut self, u: EdgeUseId, curve2: Option<Curve2>) -> Result<()> {
        self.edge_use(u)?;
        let stamp = self.tick();
        let x = self.edge_use_mut(u)?;
        x.curve2 = curve2;
        x.stamp = stamp;
        if let Some(f) = self.edge_use_face(u)? {
            self.drop_face_mesh(f, stamp);
        }
        Ok(())
    }

    /// Sets the parameter range of an edge use's 2D curve (`None`: the edge's range). The
    /// 2D curve's parameter `s` in this range corresponds to the edge's parameter at the
    /// same relative position in the edge's range. Changes no geometry, so the mesh is
    /// kept. O(1).
    pub fn set_edge_use_curve2_range(&mut self, u: EdgeUseId, range: Option<(f64, f64)>) -> Result<()> {
        self.edge_use(u)?;
        if let Some(r) = range {
            check_range(r)?;
        }
        let stamp = self.tick();
        let x = self.edge_use_mut(u)?;
        x.curve2_range = range;
        x.stamp = stamp;
        Ok(())
    }

    /// Attaches (or with `None` removes) the mesh path of an edge use: the polyline of its
    /// edge in the mesh of the face the use belongs to, as indices into the mesh's points
    /// and the matching 2D points, in the edge's own direction (as the 2D curve,
    /// convention (a)). Refused unless the use belongs to a face that has a mesh, every
    /// index is a point of that mesh, both lists have the same length and the 2D points
    /// are finite. O(1) plus the length of the path.
    pub fn set_edge_use_mesh_path(&mut self, u: EdgeUseId, path: Option<MeshPath>) -> Result<()> {
        self.edge_use(u)?;
        if let Some(p) = &path {
            let face = self
                .edge_use_face(u)?
                .ok_or(Error::NotAllowed("a mesh path needs the edge use to belong to a face"))?;
            let mesh = self
                .face(face)?
                .mesh
                .as_ref()
                .ok_or(Error::NotAllowed("a mesh path needs the face to have a mesh"))?;
            if p.indices.len() != p.points.len() {
                return Err(Error::InvalidValue("a mesh path needs one 2D point per index"));
            }
            let n = mesh.nodes().len();
            if let Some(&i) = p.indices.iter().find(|&&i| i as usize >= n) {
                return Err(Error::IndexOutOfRange { index: i as usize, len: n });
            }
            if p.points.iter().any(|q| !q.x.is_finite() || !q.y.is_finite()) {
                return Err(Error::InvalidValue("2D points must be finite"));
            }
        }
        let stamp = self.tick();
        let x = self.edge_use_mut(u)?;
        x.mesh_path = path;
        x.stamp = stamp;
        Ok(())
    }

    // ---- loops and faces ------------------------------------------------------------------

    /// O(1).
    pub fn set_loop_role(&mut self, l: LoopId, role: LoopRole) -> Result<()> {
        self.loop_(l)?;
        let stamp = self.tick();
        let x = self.loop_mut(l)?;
        x.role = role;
        x.stamp = stamp;
        Ok(())
    }

    /// Changes a face's surface; drops its mesh. O(1), or O(edge uses of the face) when it
    /// has a mesh (their mesh paths go with it).
    pub fn set_face_surface(&mut self, f: FaceId, surface: Surface) -> Result<()> {
        self.face(f)?;
        let stamp = self.tick();
        let x = self.face_mut(f)?;
        x.surface = surface;
        x.stamp = stamp;
        self.drop_face_mesh(f, stamp);
        Ok(())
    }

    /// O(1).
    pub fn set_face_tolerance(&mut self, f: FaceId, tolerance: f64) -> Result<()> {
        self.face(f)?;
        check_tolerance(tolerance)?;
        let stamp = self.tick();
        let x = self.face_mut(f)?;
        x.tolerance = tolerance;
        x.stamp = stamp;
        Ok(())
    }

    /// Sets the `flipped` flag only (see [`Model::reverse_face`]); drops the mesh. O(1), or
    /// O(edge uses of the face) when it has a mesh.
    pub fn set_face_flipped(&mut self, f: FaceId, flipped: bool) -> Result<()> {
        self.face(f)?;
        let stamp = self.tick();
        let x = self.face_mut(f)?;
        x.flipped = flipped;
        x.stamp = stamp;
        self.drop_face_mesh(f, stamp);
        Ok(())
    }

    /// Attaches (or with `None` removes) a face's triangle mesh. The edge-use mesh paths of
    /// the previous mesh are dropped. O(1) plus the move, or O(edge uses of the face) when
    /// it had a mesh.
    pub fn set_face_mesh(&mut self, f: FaceId, mesh: Option<TriangleMesh>) -> Result<()> {
        self.face(f)?;
        let stamp = self.tick();
        self.drop_face_mesh(f, stamp);
        let x = self.face_mut(f)?;
        x.mesh = mesh;
        x.stamp = stamp;
        Ok(())
    }

    /// Edge uses belonging to a face: those of its loops, then its embedded ones.
    pub(crate) fn face_uses(&self, f: FaceId) -> Vec<EdgeUseId> {
        let mut out = Vec::new();
        if let Ok(face) = self.face(f) {
            for &l in &face.loops {
                if let Ok(lp) = self.loop_(l) {
                    out.extend_from_slice(&lp.uses);
                }
            }
            out.extend_from_slice(&face.embedded_uses);
        }
        out
    }

    /// Drops a face's mesh and the mesh paths of its edge uses, stamping what changes.
    /// No-op (O(1)) if the face has no mesh; else O(edge uses of the face).
    pub(crate) fn drop_face_mesh(&mut self, f: FaceId, stamp: u64) {
        match self.face_mut(f) {
            Ok(x) if x.mesh.is_some() => {
                x.mesh = None;
                x.stamp = stamp;
            }
            _ => return,
        }
        for u in self.face_uses(f) {
            if let Ok(x) = self.edge_use_mut(u) {
                if x.mesh_path.take().is_some() {
                    x.stamp = stamp;
                }
            }
        }
    }

    /// Reverses a loop in place: its uses in the opposite order, each use's direction
    /// flipped (2D curves unchanged, convention (a)). Drops the face's mesh. O(n).
    pub fn reverse_loop(&mut self, l: LoopId) -> Result<()> {
        let uses = self.loop_(l)?.uses.clone();
        let stamp = self.tick();
        for &u in &uses {
            let x = self.edge_use_mut(u)?;
            x.reversed = !x.reversed;
            x.stamp = stamp;
        }
        let x = self.loop_mut(l)?;
        x.uses.reverse();
        x.stamp = stamp;
        let owner = x.owner;
        if let Some(f) = owner {
            self.drop_face_mesh(f, stamp);
        }
        Ok(())
    }

    /// Reverses a face in place: toggles `flipped` and reverses every loop, so the face
    /// still lies to the left of its loops seen from its (new) outward side. Embedded
    /// edges keep their direction. Drops the mesh. O(edge uses of the face).
    pub fn reverse_face(&mut self, f: FaceId) -> Result<()> {
        let loops = self.face(f)?.loops.clone();
        let stamp = self.tick();
        self.drop_face_mesh(f, stamp);
        for l in loops {
            let uses = self.loop_(l)?.uses.clone();
            for u in uses {
                let x = self.edge_use_mut(u)?;
                x.reversed = !x.reversed;
                x.stamp = stamp;
            }
            let x = self.loop_mut(l)?;
            x.uses.reverse();
            x.stamp = stamp;
        }
        let x = self.face_mut(f)?;
        x.flipped = !x.flipped;
        x.stamp = stamp;
        Ok(())
    }

    // ---- wires ----------------------------------------------------------------------------

    /// The edges of a loop, in order, each with the direction in which the loop travels
    /// it. O(n).
    pub fn loop_edges(&self, l: LoopId) -> Result<Vec<Directed<EdgeId>>> {
        let lp = self.loop_(l)?;
        let mut out = Vec::with_capacity(lp.uses.len());
        for &u in &lp.uses {
            let x = self.edge_use(u)?;
            out.push(Directed { id: x.edge, reversed: x.reversed });
        }
        Ok(out)
    }

    /// A new wire with the same edges, order and directions as a loop (the edges are
    /// shared). The loop is unchanged. O(n).
    pub fn wire_from_loop(&mut self, l: LoopId) -> Result<WireId> {
        let edges = self.loop_edges(l)?;
        self.put_wire(Wire { edges, stamp: 0 })
    }

    /// A new unowned loop following a wire: one new edge use per wire edge, sharing the
    /// edge, travelling it in the wire's direction, with the given 2D curve (one entry per
    /// wire edge, in the parameters of the surface of the face the loop is meant for).
    /// Give the loop to `add_face` or `insert_child`. The wire is unchanged. O(n).
    pub fn loop_from_wire(&mut self, w: WireId, curves2: Vec<Option<Curve2>>, role: LoopRole) -> Result<LoopId> {
        let edges = self.wire(w)?.edges.clone();
        if curves2.len() != edges.len() {
            return Err(Error::InvalidValue("loop_from_wire needs one 2D curve (or None) per wire edge"));
        }
        for d in &edges {
            self.edge(d.id)?;
        }
        let mut uses = Vec::with_capacity(edges.len());
        for (d, c) in edges.iter().zip(curves2) {
            uses.push(self.add_edge_use(d.id, d.reversed, c)?);
        }
        self.add_loop(&uses, role)
    }

    /// Whether a wire is closed: not empty, and its last edge (in its direction) ends where
    /// its first starts. Says nothing about gaps in between (see `check`). O(1).
    pub fn wire_is_closed(&self, w: WireId) -> Result<bool> {
        let wire = self.wire(w)?;
        let (first, last) = match (wire.edges.first(), wire.edges.last()) {
            (Some(f), Some(l)) => (*f, *l),
            _ => return Ok(false),
        };
        Ok(self.directed_ends(first)?.0 == self.directed_ends(last)?.1)
    }

    /// Start and end vertex of an edge travelled in the given direction. O(1).
    pub(crate) fn directed_ends(&self, d: Directed<EdgeId>) -> Result<(VertexId, VertexId)> {
        let e = self.edge(d.id)?;
        Ok(if d.reversed { (e.end, e.start) } else { (e.start, e.end) })
    }

    /// Reverses a wire in place: edges in the opposite order, each direction flipped. O(n).
    pub fn reverse_wire(&mut self, w: WireId) -> Result<()> {
        self.wire(w)?;
        let stamp = self.tick();
        let x = self.wire_mut(w)?;
        x.edges.reverse();
        for d in x.edges.iter_mut() {
            d.reversed = !d.reversed;
        }
        x.stamp = stamp;
        Ok(())
    }

    // ---- stored references -----------------------------------------------------------------

    /// Changes the orientation of the reference at children-position `index` of a wire,
    /// shell, solid (shells and embedded parts), solid group or compound. O(1).
    pub fn set_child_reversed(&mut self, parent: AnyId, index: usize, reversed: bool) -> Result<()> {
        self.stored_ref_mut(parent, index)?;
        let stamp = self.tick();
        let r = self.stored_ref_mut(parent, index)?;
        *r.reversed = reversed;
        *r.stamp = stamp;
        Ok(())
    }

    /// Changes the placement of the reference at children-position `index` of a shell,
    /// solid, solid group or compound (an identity placement is stored as `None`). O(1).
    pub fn set_child_placement(&mut self, parent: AnyId, index: usize, placement: Option<Transform>) -> Result<()> {
        if self.stored_ref_mut(parent, index)?.placement.is_none() {
            return Err(Error::NotAllowed(NO_PLACEMENT_IN_FACE));
        }
        rigid_placement(&placement)?;
        let stamp = self.tick();
        let r = self.stored_ref_mut(parent, index)?;
        if let Some(p) = r.placement {
            *p = normalize_placement(placement);
        }
        *r.stamp = stamp;
        Ok(())
    }

    /// Inserts `child` at children-position `index` of `parent` (positions as in
    /// [`Model::children`]; `index` may equal the length of the segment the child goes
    /// in). What may go where:
    ///
    /// * wire: an edge (orientation kept, no placement);
    /// * loop: an unowned edge use (no orientation or placement on the reference);
    /// * face: an unowned loop among the loops (boundary), or, with `child.embedded`, an
    ///   unowned edge use among the embedded edges or a vertex among the embedded
    ///   vertices; no orientation or placement; drops the face's mesh;
    /// * shell: a face; solid: a shell among the shells, or with `child.embedded` a face,
    ///   edge or vertex among the embedded parts; solid group: a solid; compound: anything
    ///   but a loop or edge use, not embedded, never creating a compound cycle. These
    ///   references keep orientation and a rigid placement.
    ///
    /// Cost: O(n); plus O(size of `child`) for a compound child of a compound (cycle
    /// test); plus O(edge uses of the face) when a face's mesh is dropped.
    pub fn insert_child(&mut self, parent: AnyId, index: usize, child: Ref) -> Result<()> {
        self.kind_of(parent)?;
        if !self.is_live(child.id) {
            return Err(self.dead(child.id));
        }
        let child = child.normalized();
        let ck = child.id.kind();
        let want = |k: Kind| -> Result<()> {
            if ck == k {
                Ok(())
            } else {
                Err(Error::WrongKind { expected: k, found: ck })
            }
        };
        let at = |index: usize, len: usize| -> Result<()> {
            if index <= len {
                Ok(())
            } else {
                Err(Error::IndexOutOfRange { index, len })
            }
        };
        let plain = |r: &Ref| -> Result<()> {
            if r.placement.is_some() {
                Err(Error::NotAllowed(NO_PLACEMENT_IN_FACE))
            } else if r.reversed {
                Err(Error::NotAllowed(NO_ORIENTATION))
            } else {
                Ok(())
            }
        };
        let not_embedded = |r: &Ref| -> Result<()> {
            if r.embedded {
                Err(Error::NotAllowed("only faces and solids hold embedded parts"))
            } else {
                Ok(())
            }
        };
        match parent {
            AnyId::Vertex(_) | AnyId::Edge(_) | AnyId::EdgeUse(_) => Err(Error::NotAllowed(
                "vertices, edges and edge uses have fixed children; use set_edge_vertices",
            )),
            AnyId::Wire(w) => {
                want(Kind::Edge)?;
                not_embedded(&child)?;
                if child.placement.is_some() {
                    return Err(Error::NotAllowed(NO_PLACEMENT_IN_FACE));
                }
                at(index, self.wire(w)?.edges.len())?;
                let stamp = self.tick();
                let x = self.wire_mut(w)?;
                x.edges.insert(index, Directed { id: typed(child.id)?, reversed: child.reversed });
                x.stamp = stamp;
                Ok(())
            }
            AnyId::Loop(l) => {
                want(Kind::EdgeUse)?;
                not_embedded(&child)?;
                plain(&child)?;
                let u: EdgeUseId = typed(child.id)?;
                self.check_unowned_uses(&[u])?;
                at(index, self.loop_(l)?.uses.len())?;
                let stamp = self.tick();
                let x = self.loop_mut(l)?;
                x.uses.insert(index, u);
                x.stamp = stamp;
                let owner = x.owner;
                let y = self.edge_use_mut(u)?;
                y.owner = Some(l.into());
                y.mesh_path = None;
                y.stamp = stamp;
                if let Some(f) = owner {
                    self.drop_face_mesh(f, stamp);
                }
                Ok(())
            }
            AnyId::Face(f) => {
                plain(&child)?;
                let face = self.face(f)?;
                let (nl, nu, nv) = (face.loops.len(), face.embedded_uses.len(), face.embedded_vertices.len());
                match (ck, child.embedded) {
                    (Kind::Loop, false) => {
                        let l: LoopId = typed(child.id)?;
                        if self.loop_(l)?.owner.is_some() {
                            return Err(Error::AlreadyOwned(child.id));
                        }
                        at(index, nl)?;
                        let stamp = self.tick();
                        self.drop_face_mesh(f, stamp);
                        let x = self.face_mut(f)?;
                        x.loops.insert(index, l);
                        x.stamp = stamp;
                        self.loop_mut(l)?.owner = Some(f);
                        Ok(())
                    }
                    (Kind::EdgeUse, true) => {
                        let u: EdgeUseId = typed(child.id)?;
                        self.check_unowned_uses(&[u])?;
                        if index < nl {
                            return Err(Error::NotAllowed("embedded edges come after a face's loops"));
                        }
                        at(index, nl + nu)?;
                        let stamp = self.tick();
                        self.drop_face_mesh(f, stamp);
                        let x = self.face_mut(f)?;
                        x.embedded_uses.insert(index - nl, u);
                        x.stamp = stamp;
                        let y = self.edge_use_mut(u)?;
                        y.owner = Some(f.into());
                        y.mesh_path = None;
                        y.stamp = stamp;
                        Ok(())
                    }
                    (Kind::Vertex, true) => {
                        let v: VertexId = typed(child.id)?;
                        if face.embedded_vertices.contains(&v) {
                            return Err(Error::Duplicate(child.id));
                        }
                        if index < nl + nu {
                            return Err(Error::NotAllowed("embedded vertices come after a face's embedded edges"));
                        }
                        at(index, nl + nu + nv)?;
                        let stamp = self.tick();
                        self.drop_face_mesh(f, stamp);
                        let x = self.face_mut(f)?;
                        x.embedded_vertices.insert(index - nl - nu, v);
                        x.stamp = stamp;
                        Ok(())
                    }
                    (Kind::Loop, true) | (Kind::EdgeUse, false) | (Kind::Vertex, false) => Err(Error::NotAllowed(
                        "a face's boundary is made of loops; edge uses and vertices go inside it as embedded parts",
                    )),
                    _ => Err(Error::WrongKind { expected: Kind::Loop, found: ck }),
                }
            }
            AnyId::Shell(s) => {
                want(Kind::Face)?;
                not_embedded(&child)?;
                rigid_placement(&child.placement)?;
                at(index, self.shell(s)?.faces.len())?;
                let stamp = self.tick();
                let x = self.shell_mut(s)?;
                x.faces.insert(index, Child { id: typed(child.id)?, reversed: child.reversed, placement: child.placement, slot: 0 });
                x.stamp = stamp;
                Ok(())
            }
            AnyId::Solid(s) => {
                rigid_placement(&child.placement)?;
                let nb = self.solid(s)?.shells.len();
                let ne = self.solid(s)?.embedded.len();
                if child.embedded {
                    if !matches!(ck, Kind::Face | Kind::Edge | Kind::Vertex) {
                        return Err(Error::NotAllowed("a solid's embedded parts are faces, edges and vertices"));
                    }
                    if index < nb {
                        return Err(Error::NotAllowed("embedded parts come after a solid's shells"));
                    }
                    at(index, nb + ne)?;
                    let stamp = self.tick();
                    let x = self.solid_mut(s)?;
                    x.embedded.insert(index - nb, child);
                    x.stamp = stamp;
                } else {
                    want(Kind::Shell)?;
                    at(index, nb)?;
                    let stamp = self.tick();
                    let x = self.solid_mut(s)?;
                    x.shells.insert(index, Child { id: typed(child.id)?, reversed: child.reversed, placement: child.placement, slot: 0 });
                    x.stamp = stamp;
                }
                Ok(())
            }
            AnyId::SolidGroup(g) => {
                want(Kind::Solid)?;
                not_embedded(&child)?;
                rigid_placement(&child.placement)?;
                at(index, self.solid_group(g)?.solids.len())?;
                let stamp = self.tick();
                let x = self.solid_group_mut(g)?;
                x.solids.insert(index, Child { id: typed(child.id)?, reversed: child.reversed, placement: child.placement, slot: 0 });
                x.stamp = stamp;
                Ok(())
            }
            AnyId::Compound(c) => {
                self.check_member(&child)?;
                at(index, self.compound(c)?.members.len())?;
                if child.id.kind() == Kind::Compound
                    && (child.id == parent || self.ids_below(child.id, Kind::Compound)?.contains(&parent))
                {
                    return Err(Error::WouldCreateCycle);
                }
                let stamp = self.tick();
                let x = self.compound_mut(c)?;
                x.members.insert(index, child);
                x.stamp = stamp;
                Ok(())
            }
        }
    }

    /// Removes and returns the reference at children-position `index` of `parent`
    /// (positions as in [`Model::children`]; the result keeps its `embedded` flag, so it can
    /// be inserted again). A removed loop or edge use becomes unowned; removing from a
    /// loop or face drops the face's mesh. Attributes of a removed stored reference are
    /// discarded. Nothing is released (see `reclaim`). O(n), plus O(edge uses of the face)
    /// when a mesh is dropped.
    pub fn remove_child(&mut self, parent: AnyId, index: usize) -> Result<Ref> {
        self.kind_of(parent)?;
        if matches!(parent.kind(), Kind::Vertex | Kind::Edge | Kind::EdgeUse) {
            return Err(Error::NotAllowed("vertices, edges and edge uses have fixed children"));
        }
        let kids = self.children(parent)?;
        let len = kids.len();
        let removed = *kids.get(index).ok_or(Error::IndexOutOfRange { index, len })?;
        let stamp = self.tick();
        match parent {
            AnyId::Wire(w) => {
                let x = self.wire_mut(w)?;
                x.edges.remove(index);
                x.stamp = stamp;
            }
            AnyId::Loop(l) => {
                let x = self.loop_mut(l)?;
                let u = x.uses.remove(index);
                x.stamp = stamp;
                let owner = x.owner;
                let y = self.edge_use_mut(u)?;
                y.owner = None;
                y.mesh_path = None;
                y.stamp = stamp;
                if let Some(f) = owner {
                    self.drop_face_mesh(f, stamp);
                }
            }
            AnyId::Face(f) => {
                self.drop_face_mesh(f, stamp);
                let x = self.face_mut(f)?;
                let (nl, nu) = (x.loops.len(), x.embedded_uses.len());
                x.stamp = stamp;
                if index < nl {
                    let l = x.loops.remove(index);
                    self.loop_mut(l)?.owner = None;
                } else if index < nl + nu {
                    let u = x.embedded_uses.remove(index - nl);
                    let y = self.edge_use_mut(u)?;
                    y.owner = None;
                    y.stamp = stamp;
                } else {
                    x.embedded_vertices.remove(index - nl - nu);
                }
            }
            AnyId::Shell(s) => {
                let x = self.shell_mut(s)?;
                x.faces.remove(index);
                x.stamp = stamp;
            }
            AnyId::Solid(s) => {
                let x = self.solid_mut(s)?;
                let nb = x.shells.len();
                if index < nb {
                    x.shells.remove(index);
                } else {
                    x.embedded.remove(index - nb);
                }
                x.stamp = stamp;
            }
            AnyId::SolidGroup(g) => {
                let x = self.solid_group_mut(g)?;
                x.solids.remove(index);
                x.stamp = stamp;
            }
            AnyId::Compound(c) => {
                let x = self.compound_mut(c)?;
                x.members.remove(index);
                x.stamp = stamp;
            }
            // Refused above, before the clock was advanced.
            AnyId::Vertex(_) | AnyId::Edge(_) | AnyId::EdgeUse(_) => {}
        }
        if removed.slot != 0 {
            self.ref_attrs.remove(&removed.slot);
        }
        Ok(removed.normalized())
    }
}
