//! Listing entities below an entity, and finding entities above one.
//!
//! **Order.** Every listing is in *depth-first pre-order*: an entity is reported when it
//! is first reached, children are followed in their stored order (see
//! [`Model::children`]), and an entity reached again is skipped together with its
//! subtree. The order is therefore a pure function of the stored structure; hash sets
//! are used only to answer "seen before?", never to produce an order.

use std::collections::{HashMap, HashSet};

use crate::topo::entities::{compose_placements, placement_key, Ref};
use crate::topo::error::Result;
use crate::topo::ids::{AnyId, Kind, TypedId};
use crate::topo::model::Model;

impl Model {
    /// Every distinct entity of `kind` at or below `root`, each once (identified by id;
    /// orientation and placement ignored), in depth-first pre-order. `root` itself is
    /// included if it is of `kind`.
    ///
    /// Cost: O(size of the part of the shape that can contain `kind`) — the walk does not
    /// descend into entities that cannot contain `kind` (e.g. listing faces never visits
    /// loops). Errors with `Stale` if a stale reference is met (only possible in a
    /// corrupted model; see [`Model::check`]).
    ///
    /// Embedded parts (of faces and solids) and everything below them are included; use
    /// [`Model::boundary_ids_below`] to leave them out, or [`Model::refs_below`], whose
    /// results say whether each occurrence is embedded.
    pub fn ids_below(&self, root: AnyId, kind: Kind) -> Result<Vec<AnyId>> {
        self.walk(root, Some(kind), true)
    }

    /// As [`Model::ids_below`], but not following embedded parts: only what bounds `root`
    /// (and, through compounds, solid groups and wires, what bounds their members).
    /// Same order and cost.
    pub fn boundary_ids_below(&self, root: AnyId, kind: Kind) -> Result<Vec<AnyId>> {
        self.walk(root, Some(kind), false)
    }

    /// Every distinct entity of any kind at or below `root`, in depth-first pre-order,
    /// embedded parts included. O(size of shape).
    pub fn all_below(&self, root: AnyId) -> Result<Vec<AnyId>> {
        self.walk(root, None, true)
    }

    /// Typed form of [`Model::ids_below`], e.g. `let faces: Vec<FaceId> = m.below(solid)?`.
    pub fn below<I: TypedId>(&self, root: impl Into<AnyId>) -> Result<Vec<I>> {
        Ok(self.ids_below(root.into(), I::KIND)?.into_iter().filter_map(I::from_any).collect())
    }

    fn walk(&self, root: AnyId, kind: Option<Kind>, embedded: bool) -> Result<Vec<AnyId>> {
        let mut out = Vec::new();
        let mut seen: HashSet<AnyId> = HashSet::new();
        let mut stack = vec![root];
        let mut buf = Vec::new();
        while let Some(id) = stack.pop() {
            if !self.is_live(id) {
                return Err(self.dead(id));
            }
            if !seen.insert(id) {
                continue;
            }
            if kind.is_none_or(|k| k == id.kind()) {
                out.push(id);
            }
            if kind.is_none_or(|k| id.kind().can_contain(k)) {
                self.children_into(id, &mut buf)?;
                stack.extend(buf.iter().rev().filter(|r| embedded || !r.embedded).map(|r| r.id));
            }
        }
        Ok(out)
    }

    /// Every distinct *occurrence* of an entity of `kind` at or below the reference
    /// `root`: entity plus accumulated placement. The same entity placed twice in an
    /// assembly is reported twice; reached twice under the same placement, once.
    ///
    /// Each result carries the accumulated placement (child placement, then parent's) and
    /// the accumulated orientation (exclusive-or of the orientations along the first path
    /// that reached it; vertices are always reported forward, as a point has no
    /// orientation). Order: depth-first pre-order, as [`Model::ids_below`].
    ///
    /// `embedded` is set on an occurrence reached through an embedded part (it lies inside
    /// a face or solid without bounding it); an entity reached both ways under the same
    /// placement is reported once for each. The result's reference slot is that of the
    /// stored reference it was reached through, if that is a container's reference, so
    /// [`Model::attributes_of_ref`] gives the attributes of that reference.
    ///
    /// Cost: O(number of occurrences visited), i.e. proportional to the shape with every
    /// placed instance counted once per placement.
    pub fn refs_below(&self, root: &Ref, kind: Kind) -> Result<Vec<Ref>> {
        let mut out = Vec::new();
        let mut seen: HashSet<(AnyId, Option<[u64; 12]>, bool)> = HashSet::new();
        let mut stack = vec![Ref { slot: root.slot, ..root.normalized() }];
        let mut buf = Vec::new();
        while let Some(r) = stack.pop() {
            if !self.is_live(r.id) {
                return Err(self.dead(r.id));
            }
            if !seen.insert((r.id, placement_key(&r.placement), r.embedded)) {
                continue;
            }
            if r.id.kind() == kind {
                out.push(r);
            }
            if r.id.kind().can_contain(kind) {
                self.children_into(r.id, &mut buf)?;
                for c in buf.iter().rev() {
                    let reversed = if c.id.kind() == Kind::Vertex { false } else { r.reversed ^ c.reversed };
                    let placement = compose_placements(c.placement, r.placement);
                    stack.push(Ref { id: c.id, reversed, placement, embedded: r.embedded || c.embedded, slot: c.slot });
                }
            }
        }
        Ok(out)
    }

    /// The entities of kind `kind` within `root` that have `entity` below them (for
    /// example the faces using an edge, or the edges meeting at a vertex), each once, in
    /// the pre-order in which they occur under `root`.
    ///
    /// Cost: that of [`AncestorIndex::build`]. For many queries against the same shape,
    /// build an [`AncestorIndex`] once instead.
    pub fn ancestors(&self, root: AnyId, entity: AnyId, kind: Kind) -> Result<Vec<AnyId>> {
        self.kind_of(entity)?;
        let index = AncestorIndex::build(self, root, entity.kind(), kind)?;
        Ok(index.parents_of(entity).to_vec())
    }

    /// The largest change stamp at or below `id`: it grows whenever `id` or anything
    /// below it changes. O(size of shape).
    pub fn subtree_stamp(&self, id: AnyId) -> Result<u64> {
        let mut max = 0;
        for x in self.all_below(id)? {
            if let Some(s) = self.stamp_of(x) {
                max = max.max(s);
            }
        }
        Ok(max)
    }
}

/// Upward adjacency within one shape: for each entity of `child_kind` below `root`, the
/// entities of `parent_kind` below `root` that contain it.
///
/// Built on demand rather than stored, because shared entities (edges, faces, ...) may be
/// used by many shapes and "the faces using this edge" only makes sense within a given
/// shape. Must be rebuilt after the shape changes (it holds ids, not borrows).
#[derive(Debug, Clone)]
pub struct AncestorIndex {
    child_kind: Kind,
    parent_kind: Kind,
    map: HashMap<AnyId, Vec<AnyId>>,
}

/// One distinct entity met by the walk in [`AncestorIndex::build`].
struct WalkNode {
    id: AnyId,
    /// Children worth following (those that are or can contain the child kind).
    pending: Vec<AnyId>,
    /// Local indices of those children, in stored order (repeats kept).
    kids: Vec<usize>,
}

fn walk_node(
    model: &Model,
    id: AnyId,
    child_kind: Kind,
    buf: &mut Vec<Ref>,
    nodes: &mut Vec<WalkNode>,
    local: &mut HashMap<AnyId, usize>,
) -> Result<usize> {
    model.children_into(id, buf)?;
    let mut pending = Vec::new();
    if id.kind().can_contain(child_kind) {
        for r in buf.iter() {
            if !model.is_live(r.id) {
                return Err(model.dead(r.id));
            }
            let k = r.id.kind();
            if k == child_kind || k.can_contain(child_kind) {
                pending.push(r.id);
            }
        }
    }
    let n = nodes.len();
    nodes.push(WalkNode { id, pending, kids: Vec::new() });
    local.insert(id, n);
    Ok(n)
}

impl AncestorIndex {
    /// Builds the index. Each list is in pre-order of the parents under `root` (the
    /// order of [`Model::ids_below`]); `root` itself counts as a parent if it has
    /// `parent_kind`.
    ///
    /// Method: **one** depth-first walk of the shape records each distinct relevant
    /// entity once, with its children (local indices). Ancestor sets are then pushed from
    /// parents to children in reverse post-order of that walk (a topological order, since
    /// the shape is acyclic), deduplicated with a marker array, and finally bucketed by
    /// parent in pre-order, so no sorting is needed.
    ///
    /// Cost: O(S + M), where S is the size of the part of the shape that is or can contain
    /// `child_kind`, and M = Σ over references p→c in it of the number of `parent_kind`
    /// entities at or above p. For the usual queries (faces over edges, edges over
    /// vertices, faces over vertices, solids over faces) each entity has a bounded number
    /// of such ancestors, so M = O(S). (M is also at least the size of the answer.)
    pub fn build(model: &Model, root: AnyId, child_kind: Kind, parent_kind: Kind) -> Result<AncestorIndex> {
        let mut map: HashMap<AnyId, Vec<AnyId>> = HashMap::new();
        model.kind_of(root)?;
        let relevant = |k: Kind| k == child_kind || k.can_contain(child_kind);
        if !parent_kind.can_contain(child_kind) || !relevant(root.kind()) {
            return Ok(AncestorIndex { child_kind, parent_kind, map });
        }

        // 1. The single walk: distinct entities in pre-order (= local index order), their
        //    children, and the post-order.
        let mut nodes: Vec<WalkNode> = Vec::new();
        let mut local: HashMap<AnyId, usize> = HashMap::new();
        let mut buf = Vec::new();
        let mut post: Vec<usize> = Vec::new();
        let first = walk_node(model, root, child_kind, &mut buf, &mut nodes, &mut local)?;
        let mut frames: Vec<(usize, usize)> = vec![(first, 0)];
        while let Some(top) = frames.last_mut() {
            let (n, i) = *top;
            if i < nodes[n].pending.len() {
                top.1 += 1;
                let c = nodes[n].pending[i];
                let k = match local.get(&c) {
                    Some(&k) => k,
                    None => {
                        let k = walk_node(model, c, child_kind, &mut buf, &mut nodes, &mut local)?;
                        frames.push((k, 0));
                        k
                    }
                };
                nodes[n].kids.push(k);
            } else {
                post.push(n);
                frames.pop();
            }
        }

        // 2. Push ancestor sets downwards in topological order.
        let count = nodes.len();
        let mut incoming: Vec<Vec<usize>> = vec![Vec::new(); count];
        let mut mark: Vec<usize> = vec![usize::MAX; count];
        let mut bucket: Vec<Vec<usize>> = vec![Vec::new(); count];
        for &n in post.iter().rev() {
            let arrived = std::mem::take(&mut incoming[n]);
            let mut own = Vec::with_capacity(arrived.len() + 1);
            for p in arrived {
                if mark[p] != n {
                    mark[p] = n;
                    own.push(p);
                }
            }
            if nodes[n].id.kind() == child_kind {
                for &p in &own {
                    bucket[p].push(n);
                }
            }
            if nodes[n].id.kind() == parent_kind {
                own.push(n);
            }
            if !own.is_empty() {
                for &k in &nodes[n].kids {
                    incoming[k].extend_from_slice(&own);
                }
            }
        }

        // 3. Lists ordered by parent pre-order: visit parents in local index order.
        let mut lists: Vec<Vec<AnyId>> = vec![Vec::new(); count];
        for (p, children) in bucket.iter().enumerate() {
            for &c in children {
                lists[c].push(nodes[p].id);
            }
        }
        for (c, list) in lists.into_iter().enumerate() {
            if !list.is_empty() {
                map.insert(nodes[c].id, list);
            }
        }
        Ok(AncestorIndex { child_kind, parent_kind, map })
    }

    /// The parents of `child` (empty if none, or if `child` is not of the indexed kind). O(1).
    pub fn parents_of(&self, child: impl Into<AnyId>) -> &[AnyId] {
        self.map.get(&child.into()).map(|v| v.as_slice()).unwrap_or(&[])
    }

    pub fn child_kind(&self) -> Kind {
        self.child_kind
    }

    pub fn parent_kind(&self) -> Kind {
        self.parent_kind
    }
}
