//! Structural consistency check. Never panics; reports every defect found.

use std::collections::{BTreeMap, HashMap, HashSet};

use crate::topo::entities::{is_rigid, Child, LoopRole};
use crate::topo::error::Result;
use crate::topo::geometry::Transform;
use crate::topo::ids::*;
use crate::topo::model::{point_ok, range_ok, tolerance_ok, Model};

/// A structural defect.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Defect {
    /// `from` refers to `to`, which is not a live entity.
    Missing { from: AnyId, to: AnyId },
    /// A tolerance is negative or not finite.
    BadTolerance(AnyId),
    /// A vertex has a non-finite coordinate.
    BadPoint(VertexId),
    /// An edge's parameter range is not finite with start < end.
    BadRange(EdgeId),
    /// An edge without a curve has two different vertices.
    DegenerateNotClosed(EdgeId),
    /// An edge use has no 2D curve.
    MissingCurve2(EdgeUseId),
    /// A loop has no edge uses.
    EmptyLoop(LoopId),
    /// The use at `position` does not end where the next use (cyclically) starts.
    OpenLoop { lp: LoopId, position: usize },
    /// An exclusive child (loop or edge use), or an embedded vertex, is listed twice by
    /// the same parent.
    ListedTwice { child: AnyId, parent: AnyId },
    /// `listed_in` lists `child`, but `child` records `recorded` as its owner.
    OwnerMismatch { child: AnyId, listed_in: AnyId, recorded: Option<AnyId> },
    /// `child` records `owner` as its owner, but `owner` does not list it.
    NotListedByOwner { child: AnyId, owner: AnyId },
    /// A face has more than one outer loop.
    SeveralOuterLoops(FaceId),
    /// A face uses an edge more than once in the same direction (a seam is used once in
    /// each direction).
    EdgeOverused { face: FaceId, edge: EdgeId },
    /// A compound member is a loop or an edge use.
    ForbiddenMember { compound: CompoundId, position: usize },
    /// The placement of the child at `position` of a shell, solid or compound is not rigid.
    NotRigid { parent: AnyId, position: usize },
    /// A compound contains itself.
    CompoundCycle(CompoundId),
    /// A wire has no edges.
    EmptyWire(WireId),
    /// The edge at `position` of a wire does not end where the next one starts (open
    /// wires are fine: the last edge is not compared with the first).
    WireGap { wire: WireId, position: usize },
    /// An edge use's own 2D-curve range is not finite with start < end.
    BadRange2(EdgeUseId),
    /// An edge use has a mesh path but belongs to no face with a mesh.
    MeshPathWithoutMesh(EdgeUseId),
    /// An edge use's mesh path has an index outside its face's mesh, or not one 2D
    /// point per index.
    BadMeshPath(EdgeUseId),
    /// The embedded part at children-position `position` of a solid is not a face, edge
    /// or vertex, or is not marked embedded.
    ForbiddenEmbedded { solid: SolidId, position: usize },
    /// The solid at `position` of a solid group shares no (boundary) face with any other
    /// solid of the group.
    UnsharedSolid { group: SolidGroupId, position: usize },
}

fn check_rigid(parent: AnyId, position: usize, placement: &Option<Transform>, out: &mut Vec<Defect>) {
    if let Some(t) = placement {
        if !is_rigid(t) {
            out.push(Defect::NotRigid { parent, position });
        }
    }
}

impl Model {
    /// Checks every live entity of the model. Defects are reported by kind (bottom to
    /// top), then slot order, then the order of the checks below.
    /// Cost: O(total entities + total references).
    pub fn check(&self) -> Vec<Defect> {
        let ids = self.live_ids();
        self.check_ids(&ids)
    }

    /// Checks every entity reachable from `root` (stale references are reported, not
    /// followed). Defects are reported in pre-order of the entities.
    /// Cost: O(size of shape). `Err(Stale)` only if `root` itself is stale.
    pub fn check_below(&self, root: AnyId) -> Result<Vec<Defect>> {
        if !self.is_live(root) {
            return Err(self.dead(root));
        }
        let mut ids = Vec::new();
        let mut seen = HashSet::new();
        let mut stack = vec![root];
        let mut buf = Vec::new();
        while let Some(id) = stack.pop() {
            if !seen.insert(id) || !self.is_live(id) {
                continue;
            }
            ids.push(id);
            if self.children_into(id, &mut buf).is_ok() {
                stack.extend(buf.iter().rev().map(|r| r.id));
            }
        }
        Ok(self.check_ids(&ids))
    }

    fn check_ids(&self, ids: &[AnyId]) -> Vec<Defect> {
        let mut out = Vec::new();
        for &id in ids {
            self.check_one(id, &mut out);
        }
        self.check_owner_links(ids, &mut out);
        let compounds: Vec<CompoundId> = ids.iter().filter_map(|id| CompoundId::from_any(*id)).collect();
        self.check_compound_cycles(&compounds, &mut out);
        out
    }

    fn missing(&self, from: AnyId, to: AnyId, out: &mut Vec<Defect>) {
        if !self.is_live(to) {
            out.push(Defect::Missing { from, to });
        }
    }

    fn check_one(&self, id: AnyId, out: &mut Vec<Defect>) {
        match id {
            AnyId::Vertex(v) => {
                if let Ok(x) = self.vertex(v) {
                    if !tolerance_ok(x.tolerance) {
                        out.push(Defect::BadTolerance(id));
                    }
                    if !point_ok(x.point) {
                        out.push(Defect::BadPoint(v));
                    }
                }
            }
            AnyId::Edge(e) => {
                if let Ok(x) = self.edge(e) {
                    self.missing(id, x.start.into(), out);
                    if x.end != x.start {
                        self.missing(id, x.end.into(), out);
                    }
                    if !tolerance_ok(x.tolerance) {
                        out.push(Defect::BadTolerance(id));
                    }
                    if !range_ok(x.range) {
                        out.push(Defect::BadRange(e));
                    }
                    if x.curve.is_none() && x.start != x.end {
                        out.push(Defect::DegenerateNotClosed(e));
                    }
                }
            }
            AnyId::Wire(w) => {
                if let Ok(x) = self.wire(w) {
                    if x.edges.is_empty() {
                        out.push(Defect::EmptyWire(w));
                    }
                    let mut ends = Vec::with_capacity(x.edges.len());
                    for d in &x.edges {
                        self.missing(id, d.id.into(), out);
                        ends.push(self.directed_ends(*d).ok());
                    }
                    for (position, pair) in ends.windows(2).enumerate() {
                        if let (Some(a), Some(b)) = (pair[0], pair[1]) {
                            if a.1 != b.0 {
                                out.push(Defect::WireGap { wire: w, position });
                            }
                        }
                    }
                }
            }
            AnyId::EdgeUse(u) => {
                if let Ok(x) = self.edge_use(u) {
                    self.missing(id, x.edge.into(), out);
                    if x.curve2.is_none() {
                        out.push(Defect::MissingCurve2(u));
                    }
                    if let Some(o) = x.owner {
                        self.missing(id, o, out);
                    }
                    if x.curve2_range.is_some_and(|r| !range_ok(r)) {
                        out.push(Defect::BadRange2(u));
                    }
                    if let Some(p) = &x.mesh_path {
                        let mesh = self.edge_use_face(u).ok().flatten().and_then(|f| self.face(f).ok()?.mesh.as_ref());
                        match mesh {
                            None => out.push(Defect::MeshPathWithoutMesh(u)),
                            Some(m) => {
                                if p.indices.len() != p.points.len()
                                    || p.indices.iter().any(|&i| i as usize >= m.nodes().len())
                                {
                                    out.push(Defect::BadMeshPath(u));
                                }
                            }
                        }
                    }
                }
            }
            AnyId::Loop(l) => {
                if let Ok(x) = self.loop_(l) {
                    if x.uses.is_empty() {
                        out.push(Defect::EmptyLoop(l));
                    }
                    let mut seen = HashSet::new();
                    let mut ends = Vec::with_capacity(x.uses.len());
                    let mut resolvable = true;
                    for &u in &x.uses {
                        if !seen.insert(u) {
                            out.push(Defect::ListedTwice { child: u.into(), parent: id });
                        }
                        self.missing(id, u.into(), out);
                        if let Ok(eu) = self.edge_use(u) {
                            if eu.owner != Some(id) {
                                out.push(Defect::OwnerMismatch { child: u.into(), listed_in: id, recorded: eu.owner });
                            }
                        }
                        match self.edge_use_ends(u) {
                            Ok(se) => ends.push(se),
                            Err(_) => resolvable = false,
                        }
                    }
                    if resolvable {
                        let n = ends.len();
                        for i in 0..n {
                            if ends[i].1 != ends[(i + 1) % n].0 {
                                out.push(Defect::OpenLoop { lp: l, position: i });
                            }
                        }
                    }
                    if let Some(f) = x.owner {
                        self.missing(id, f.into(), out);
                    }
                }
            }
            AnyId::Face(f) => {
                if let Ok(x) = self.face(f) {
                    if !tolerance_ok(x.tolerance) {
                        out.push(Defect::BadTolerance(id));
                    }
                    let mut outer = 0;
                    let mut seen = HashSet::new();
                    let mut usage: BTreeMap<EdgeId, (u32, u32)> = BTreeMap::new();
                    for &l in &x.loops {
                        if !seen.insert(l) {
                            out.push(Defect::ListedTwice { child: l.into(), parent: id });
                            continue;
                        }
                        match self.loop_(l) {
                            Err(_) => out.push(Defect::Missing { from: id, to: l.into() }),
                            Ok(lp) => {
                                if lp.owner != Some(f) {
                                    out.push(Defect::OwnerMismatch {
                                        child: l.into(),
                                        listed_in: id,
                                        recorded: lp.owner.map(AnyId::from),
                                    });
                                }
                                if lp.role == LoopRole::Outer {
                                    outer += 1;
                                }
                                for &u in &lp.uses {
                                    if let Ok(eu) = self.edge_use(u) {
                                        let c = usage.entry(eu.edge).or_insert((0, 0));
                                        if eu.reversed {
                                            c.1 += 1;
                                        } else {
                                            c.0 += 1;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    let mut useen = HashSet::new();
                    for &u in &x.embedded_uses {
                        if !useen.insert(u) {
                            out.push(Defect::ListedTwice { child: u.into(), parent: id });
                            continue;
                        }
                        match self.edge_use(u) {
                            Err(_) => out.push(Defect::Missing { from: id, to: u.into() }),
                            Ok(eu) => {
                                if eu.owner != Some(id) {
                                    out.push(Defect::OwnerMismatch { child: u.into(), listed_in: id, recorded: eu.owner });
                                }
                            }
                        }
                    }
                    let mut verts = HashSet::new();
                    for &v in &x.embedded_vertices {
                        self.missing(id, v.into(), out);
                        if !verts.insert(v) {
                            out.push(Defect::ListedTwice { child: v.into(), parent: id });
                        }
                    }
                    if outer > 1 {
                        out.push(Defect::SeveralOuterLoops(f));
                    }
                    for (edge, (fwd, rev)) in usage {
                        if fwd > 1 || rev > 1 {
                            out.push(Defect::EdgeOverused { face: f, edge });
                        }
                    }
                }
            }
            AnyId::Shell(s) => {
                if let Ok(x) = self.shell(s) {
                    for (position, o) in x.faces.iter().enumerate() {
                        self.missing(id, o.id.into(), out);
                        check_rigid(id, position, &o.placement, out);
                    }
                }
            }
            AnyId::Solid(s) => {
                if let Ok(x) = self.solid(s) {
                    for (position, o) in x.shells.iter().enumerate() {
                        self.missing(id, o.id.into(), out);
                        check_rigid(id, position, &o.placement, out);
                    }
                    let nb = x.shells.len();
                    for (i, r) in x.embedded.iter().enumerate() {
                        self.missing(id, r.id, out);
                        if !r.embedded || !matches!(r.id.kind(), Kind::Face | Kind::Edge | Kind::Vertex) {
                            out.push(Defect::ForbiddenEmbedded { solid: s, position: nb + i });
                        }
                        check_rigid(id, nb + i, &r.placement, out);
                    }
                }
            }
            AnyId::SolidGroup(g) => {
                if let Ok(x) = self.solid_group(g) {
                    for (position, o) in x.solids.iter().enumerate() {
                        self.missing(id, o.id.into(), out);
                        check_rigid(id, position, &o.placement, out);
                    }
                    self.check_group_sharing(g, &x.solids, out);
                }
            }
            AnyId::Compound(c) => {
                if let Ok(x) = self.compound(c) {
                    for (position, m) in x.members.iter().enumerate() {
                        self.missing(id, m.id, out);
                        if m.embedded || matches!(m.id.kind(), Kind::Loop | Kind::EdgeUse) {
                            out.push(Defect::ForbiddenMember { compound: c, position });
                        }
                        check_rigid(id, position, &m.placement, out);
                    }
                }
            }
        }
    }

    /// Reports each solid of a group that shares no boundary face with another (distinct)
    /// solid of the group. Solids that cannot be listed (stale references) are skipped;
    /// they are reported as `Missing` elsewhere. O(size of the group).
    fn check_group_sharing(&self, g: SolidGroupId, solids: &[Child<SolidId>], out: &mut Vec<Defect>) {
        let faces: Vec<Option<Vec<AnyId>>> =
            solids.iter().map(|c| self.boundary_ids_below(c.id.into(), Kind::Face).ok()).collect();
        // For each face, the distinct solids using it (at most two are needed).
        let mut users: HashMap<AnyId, (SolidId, Option<SolidId>)> = HashMap::new();
        for (c, fs) in solids.iter().zip(&faces) {
            for &f in fs.iter().flatten() {
                let e = users.entry(f).or_insert((c.id, None));
                if e.0 != c.id && e.1.is_none() {
                    e.1 = Some(c.id);
                }
            }
        }
        for (position, fs) in faces.iter().enumerate() {
            if let Some(fs) = fs {
                if !fs.iter().any(|f| users.get(f).is_some_and(|u| u.1.is_some())) {
                    out.push(Defect::UnsharedSolid { group: g, position });
                }
            }
        }
    }

    /// Reports loops and edge uses whose recorded owner does not list them. Uses a
    /// confirmation pass over the owners in `ids` so the cost stays linear; owners outside
    /// `ids` are consulted directly.
    fn check_owner_links(&self, ids: &[AnyId], out: &mut Vec<Defect>) {
        let in_set: HashSet<AnyId> = ids.iter().copied().collect();
        let mut confirmed: HashSet<AnyId> = HashSet::new();
        for &id in ids {
            match id {
                AnyId::Loop(l) => {
                    if let Ok(x) = self.loop_(l) {
                        for &u in &x.uses {
                            if self.edge_use(u).map(|e| e.owner == Some(id)).unwrap_or(false) {
                                confirmed.insert(u.into());
                            }
                        }
                    }
                }
                AnyId::Face(f) => {
                    if let Ok(x) = self.face(f) {
                        for &l in &x.loops {
                            if self.loop_(l).map(|e| e.owner == Some(f)).unwrap_or(false) {
                                confirmed.insert(l.into());
                            }
                        }
                        for &u in &x.embedded_uses {
                            if self.edge_use(u).map(|e| e.owner == Some(id)).unwrap_or(false) {
                                confirmed.insert(u.into());
                            }
                        }
                    }
                }
                _ => {}
            }
        }
        for &id in ids {
            let owner: Option<AnyId> = match id {
                AnyId::EdgeUse(u) => self.edge_use(u).ok().and_then(|e| e.owner),
                AnyId::Loop(l) => self.loop_(l).ok().and_then(|e| e.owner).map(AnyId::from),
                _ => None,
            };
            let owner = match owner {
                Some(o) => o,
                None => continue,
            };
            if confirmed.contains(&id) || !self.is_live(owner) {
                continue; // a dead owner is already reported as Missing
            }
            let listed = !in_set.contains(&owner)
                && self.children(owner).map(|c| c.iter().any(|r| r.id == id)).unwrap_or(false);
            if !listed {
                out.push(Defect::NotListedByOwner { child: id, owner });
            }
        }
    }

    /// Iterative three-colour depth-first search over compounds (Cormen et al.,
    /// *Introduction to Algorithms*, DFS edge classification: a back edge means a cycle).
    fn check_compound_cycles(&self, starts: &[CompoundId], out: &mut Vec<Defect>) {
        const ON_PATH: u8 = 1;
        const DONE: u8 = 2;
        let mut colour: HashMap<CompoundId, u8> = HashMap::new();
        let mut reported: HashSet<CompoundId> = HashSet::new();
        for &s in starts {
            if colour.contains_key(&s) || !self.is_live(s) {
                continue;
            }
            colour.insert(s, ON_PATH);
            let mut stack: Vec<(CompoundId, usize)> = vec![(s, 0)];
            while let Some(top) = stack.last_mut() {
                let (c, i) = *top;
                let next = match self.compound(c) {
                    Ok(x) if i < x.members.len() => Some(x.members[i].id),
                    _ => None,
                };
                match next {
                    Some(member) => {
                        top.1 += 1;
                        if let AnyId::Compound(n) = member {
                            if !self.is_live(n) {
                                continue;
                            }
                            match colour.get(&n).copied() {
                                Some(ON_PATH) => {
                                    if reported.insert(n) {
                                        out.push(Defect::CompoundCycle(n));
                                    }
                                }
                                Some(_) => {}
                                None => {
                                    colour.insert(n, ON_PATH);
                                    stack.push((n, 0));
                                }
                            }
                        }
                    }
                    None => {
                        colour.insert(c, DONE);
                        stack.pop();
                    }
                }
            }
        }
    }
}
