//! Reclamation of entities that callers no longer reach.
//!
//! Mark and sweep (McCarthy, 1960): mark everything reachable from the ids the caller
//! still holds, then release every unmarked slot. Releasing bumps the slot generation, so
//! every id issued for a released entity is detected as stale from then on, and the slot
//! is reused by later insertions.

use crate::topo::ids::{AnyId, Kind, KINDS};
use crate::topo::model::Model;

/// How many entities of each kind were released.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Reclaimed {
    per_kind: [usize; KINDS],
}

impl Reclaimed {
    /// Released entities of `kind`.
    pub fn get(&self, kind: Kind) -> usize {
        self.per_kind[kind as usize]
    }
    /// Released entities of all kinds.
    pub fn total(&self) -> usize {
        self.per_kind.iter().sum()
    }
}

impl Model {
    fn capacity_of(&self, kind: Kind) -> usize {
        match kind {
            Kind::Vertex => self.vertices.capacity(),
            Kind::Edge => self.edges.capacity(),
            Kind::Wire => self.wires.capacity(),
            Kind::EdgeUse => self.uses.capacity(),
            Kind::Loop => self.loops.capacity(),
            Kind::Face => self.faces.capacity(),
            Kind::Shell => self.shells.capacity(),
            Kind::Solid => self.solids.capacity(),
            Kind::SolidGroup => self.groups.capacity(),
            Kind::Compound => self.compounds.capacity(),
        }
    }

    /// Releases every entity not reachable from `keep` and makes its storage reusable;
    /// attributes of released entities and of stored references that no longer exist are
    /// dropped too.
    ///
    /// Reachable means: an entity in `keep`, anything below a reachable entity (embedded
    /// parts included), and the owner of a reachable loop or edge use (so that keeping a
    /// loop keeps its face whole rather than leaving it with a dangling owner). Stale and
    /// foreign ids in `keep` are ignored.
    ///
    /// Cost: O(reachable entities) to mark plus O(total slots + total stored references +
    /// attribute records) to sweep; memory O(total slots) bytes for the marks.
    pub fn reclaim(&mut self, keep: &[AnyId]) -> Reclaimed {
        let mut marks: Vec<Vec<bool>> = Kind::ALL.iter().map(|&k| vec![false; self.capacity_of(k)]).collect();
        let mut stack: Vec<AnyId> = keep.iter().copied().filter(|id| self.is_live(*id)).collect();
        let mut buf = Vec::new();
        while let Some(id) = stack.pop() {
            let slot = &mut marks[id.kind() as usize];
            let i = id.index() as usize;
            if i >= slot.len() || slot[i] {
                continue;
            }
            slot[i] = true;
            let owner: Option<AnyId> = match id {
                AnyId::EdgeUse(u) => self.edge_use(u).ok().and_then(|x| x.owner),
                AnyId::Loop(l) => self.loop_(l).ok().and_then(|x| x.owner).map(AnyId::from),
                _ => None,
            };
            if let Some(o) = owner {
                if self.is_live(o) {
                    stack.push(o);
                }
            }
            if self.children_into(id, &mut buf).is_ok() {
                for r in &buf {
                    if self.is_live(r.id) {
                        stack.push(r.id);
                    }
                }
            }
        }
        let mut per_kind = [0usize; KINDS];
        for &k in Kind::ALL.iter() {
            let m = &marks[k as usize];
            per_kind[k as usize] = match k {
                Kind::Vertex => self.vertices.sweep(m),
                Kind::Edge => self.edges.sweep(m),
                Kind::Wire => self.wires.sweep(m),
                Kind::EdgeUse => self.uses.sweep(m),
                Kind::Loop => self.loops.sweep(m),
                Kind::Face => self.faces.sweep(m),
                Kind::Shell => self.shells.sweep(m),
                Kind::Solid => self.solids.sweep(m),
                Kind::SolidGroup => self.groups.sweep(m),
                Kind::Compound => self.compounds.sweep(m),
            };
        }
        self.sweep_attributes();
        self.tick();
        Reclaimed { per_kind }
    }
}
