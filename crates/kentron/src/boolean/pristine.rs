//! Operands left as they were. A result keeps the operands' vertices, edges and faces where
//! it can (shared, not copied), and building it may find them needing a looser tolerance
//! (where the other operand's vertices and edges are merged with them). Loosening the
//! operand's own would change the operands: what the next operation on them makes (the
//! same one again, or an attempt after a failed one) would depend on what was done before.
//! So the result gets copies of such vertices and edges instead, at the looser tolerance
//! (with copies of the operand faces and edges using them), and the operands keep theirs.

use crate::hashing::{FastMap as HashMap, FastSet as HashSet};

use crate::error::Result;
use crate::math::Point;
use crate::topology::{CoEdgeId, EdgeId, FaceId, Model, NodeId, NodeKind, Orientation, Shape, VertexId, WireId};

/// The operands' vertices (points and tolerances) and edges (tolerances) before an
/// operation.
pub(super) struct Pristine {
    operands: Vec<Shape>,
    vertices: Vec<(VertexId, Point, f64)>,
    edges: Vec<(EdgeId, f64)>,
}

thread_local! {
    /// Set while an operation made of booleans on shapes sharing vertices and edges with one
    /// another runs them (see [`in_place`]).
    static IN_PLACE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// `f`, its booleans loosening the operands' own vertices and edges where their results
/// need it (not copies). For an operation building its result from several booleans on
/// shapes sharing vertices and edges (faces of one sweep, fused one after another): what one
/// boolean loosens, the shapes the next takes share.
pub(crate) fn in_place<T>(f: impl FnOnce() -> T) -> T {
    let was = IN_PLACE.with(|c| c.replace(true));
    let result = f();
    IN_PLACE.with(|c| c.set(was));
    result
}

impl Pristine {
    pub fn take(model: &Model, operands: &[Shape]) -> Pristine {
        if IN_PLACE.with(|c| c.get()) {
            return Pristine { operands: Vec::new(), vertices: Vec::new(), edges: Vec::new() };
        }
        let mut seen: HashSet<NodeId> = HashSet::default();
        let (mut vertices, mut edges) = (Vec::new(), Vec::new());
        for &s in operands {
            for v in model.explore(s, NodeKind::Vertex) {
                if let (true, Ok(id)) = (seen.insert(v.node), VertexId::try_from(v.node)) {
                    let record = &model[id];
                    vertices.push((id, record.point, record.tolerance));
                }
            }
            for e in model.explore(s, NodeKind::Edge) {
                if let (true, Ok(id)) = (seen.insert(e.node), EdgeId::try_from(e.node)) {
                    edges.push((id, model[id].tolerance));
                }
            }
        }
        Pristine { operands: operands.to_vec(), vertices, edges }
    }

    /// Gives the operands back their vertices and edges as they were, and `roots` (shapes
    /// of the result) copies of those that changed, as they are now: in place in the
    /// result's own shapes, by copies of the operands' shapes holding them (each root
    /// replaced where it is itself one).
    pub fn restore(&self, model: &mut Model, roots: &mut [Shape]) -> Result<()> {
        let mut changed: HashMap<NodeId, ()> = HashMap::default();
        let mut vertex_now: HashMap<VertexId, (Point, f64)> = HashMap::default();
        for &(id, point, tolerance) in &self.vertices {
            let Some(record) = model.get(id) else { continue };
            if record.point != point || record.tolerance != tolerance {
                vertex_now.insert(id, (record.point, record.tolerance));
                changed.insert(id.into(), ());
            }
        }
        let mut edge_now: HashMap<EdgeId, f64> = HashMap::default();
        for &(id, tolerance) in &self.edges {
            let Some(record) = model.get(id) else { continue };
            if record.tolerance != tolerance {
                edge_now.insert(id, record.tolerance);
                changed.insert(id.into(), ());
            }
        }
        if changed.is_empty() {
            return Ok(());
        }
        // Put back as they were.
        for &(id, point, tolerance) in &self.vertices {
            if vertex_now.contains_key(&id) {
                model.set_vertex_point(id.into(), point, tolerance)?;
            }
        }
        for &(id, tolerance) in &self.edges {
            if edge_now.contains_key(&id) {
                model.set_edge_tolerance(id, tolerance)?;
            }
        }
        // Every node of the operands (the rest of the result's are its own, edited in place).
        let mut theirs: HashSet<NodeId> = HashSet::default();
        for &s in &self.operands {
            theirs.insert(s.node);
            for kind in [NodeKind::Vertex, NodeKind::Edge, NodeKind::Wire, NodeKind::Face, NodeKind::Shell, NodeKind::Solid, NodeKind::CompSolid, NodeKind::Compound] {
                for found in model.explore(s, kind) {
                    theirs.insert(found.node);
                }
            }
        }
        let mut copier = Copier { theirs, vertex_now, edge_now, done: HashMap::default() };
        for root in roots.iter_mut() {
            if let Some(node) = copier.node(model, *root)? {
                *root = Shape { node, ..*root };
            }
        }
        Ok(())
    }
}

struct Copier {
    theirs: HashSet<NodeId>,
    vertex_now: HashMap<VertexId, (Point, f64)>,
    edge_now: HashMap<EdgeId, f64>,
    /// Each node visited, with its copy where it has one.
    done: HashMap<NodeId, Option<NodeId>>,
}

impl Copier {
    /// The copy standing for `shape`'s node in the result, if it needs one (the node itself,
    /// the result's own, edited where its parts were copied).
    fn node(&mut self, model: &mut Model, shape: Shape) -> Result<Option<NodeId>> {
        if let Some(&done) = self.done.get(&shape.node) {
            return Ok(done);
        }
        let copy = match shape.kind() {
            NodeKind::Vertex => self.vertex(model, VertexId::try_from(shape.node).expect("a vertex")).map(NodeId::from),
            NodeKind::Edge => self.edge(model, EdgeId::try_from(shape.node).expect("an edge"))?.map(NodeId::from),
            NodeKind::Wire => self.wire(model, WireId::try_from(shape.node).expect("a wire"))?.map(NodeId::from),
            NodeKind::Face => self.face(model, FaceId::try_from(shape.node).expect("a face"))?.map(NodeId::from),
            NodeKind::CoEdge => None,
            _ => {
                let local = Shape { placement: crate::math::Transform::IDENTITY, orientation: Orientation::Forward, ..shape };
                let children: Vec<Shape> = model.children_local(local).collect();
                let mut copies = Vec::with_capacity(children.len());
                for &child in &children {
                    copies.push(self.node(model, child)?.map(|node| Shape { node, ..child }));
                }
                if copies.iter().all(Option::is_none) {
                    None
                } else if self.theirs.contains(&shape.node) {
                    let copy = model.new_empty(shape.kind());
                    for (child, c) in children.iter().zip(&copies) {
                        model.add(copy, c.unwrap_or(*child))?;
                    }
                    Some(copy.node)
                } else {
                    for (child, c) in children.iter().zip(&copies) {
                        if let Some(c) = c {
                            model.replace_child(local, *child, *c)?;
                        }
                    }
                    None
                }
            }
        };
        self.done.insert(shape.node, copy);
        Ok(copy)
    }

    fn vertex(&mut self, model: &mut Model, id: VertexId) -> Option<VertexId> {
        let &(point, tolerance) = self.vertex_now.get(&id)?;
        Some(model.add_vertex(point, tolerance))
    }

    fn edge(&mut self, model: &mut Model, id: EdgeId) -> Result<Option<EdgeId>> {
        if let Some(&done) = self.done.get(&id.into()) {
            return Ok(done.map(|n| EdgeId::try_from(n).expect("an edge")));
        }
        let (start, end) = (model[id].start, model[id].end);
        let ends = [start, end].map(|u| model.get(u).map(|u| u.vertex));
        let mut moved = [None, None];
        for (k, v) in ends.iter().enumerate() {
            if let Some(v) = v {
                moved[k] = match self.done.get(&NodeId::from(*v)) {
                    Some(&done) => done.map(|n| VertexId::try_from(n).expect("a vertex")),
                    None => {
                        let copy = self.vertex(model, *v);
                        self.done.insert((*v).into(), copy.map(NodeId::from));
                        copy
                    }
                };
            }
        }
        let copy = if self.theirs.contains(&id.into()) {
            if moved == [None, None] && !self.edge_now.contains_key(&id) {
                None
            } else {
                let tolerance = model[id].tolerance.max(self.edge_now.get(&id).copied().unwrap_or(0.0));
                match ends {
                    [Some(a), Some(b)] => {
                        let copy = model.add_edge(moved[0].unwrap_or(a), moved[1].unwrap_or(b), tolerance)?;
                        if let Some((curve, first, last)) = model.edge_curve(Shape::from(id)) {
                            model.set_edge_curve(copy.into(), curve, tolerance)?;
                            model.set_edge_range(copy.into(), first, last)?;
                        }
                        Some(copy)
                    }
                    // (An edge without vertices: only its tolerance moved.)
                    _ => None,
                }
            }
        } else {
            for (k, u) in [start, end].into_iter().enumerate() {
                if let Some(v) = moved[k] {
                    model.replace_edge_vertex(id, u, v)?;
                }
            }
            None
        };
        if let Some(copy) = copy {
            super::record(model.uid(), id.into(), copy.into());
        }
        self.done.insert(id.into(), copy.map(NodeId::from));
        Ok(copy)
    }

    /// The coedges of `wire` on the copies of their edges: in place where the wire is the
    /// result's own; else whether any moved.
    fn coedges(&mut self, model: &mut Model, wire: WireId, in_place: bool) -> Result<Option<Vec<(CoEdgeId, EdgeId)>>> {
        let coedges = model[wire].coedges.clone();
        let mut uses = Vec::with_capacity(coedges.len());
        let mut any = false;
        for c in coedges {
            let edge = model[c].edge;
            let copy = self.edge(model, edge)?;
            any |= copy.is_some();
            if let (Some(copy), true) = (copy, in_place) {
                model[c].edge = copy;
            }
            uses.push((c, copy.unwrap_or(edge)));
        }
        Ok(any.then_some(uses))
    }

    /// A wire like `uses` (its coedges, each with its edge), with their orientations and
    /// pcurves.
    fn wire_like(model: &mut Model, uses: &[(CoEdgeId, EdgeId)]) -> Result<WireId> {
        let mut ids = Vec::with_capacity(uses.len());
        for &(c, edge) in uses {
            let coedge = model.add_coedge(edge, model[c].orientation)?;
            if let Some(pcurve) = model.pcurve(c).cloned() {
                let (first, last) = model.coedge_range(c);
                model.set_pcurve_with_range(coedge, pcurve, first, last)?;
            }
            ids.push(coedge);
        }
        model.add_wire(&ids)
    }

    fn wire(&mut self, model: &mut Model, id: WireId) -> Result<Option<WireId>> {
        let theirs = self.theirs.contains(&id.into());
        match self.coedges(model, id, !theirs)? {
            Some(uses) if theirs => Ok(Some(Self::wire_like(model, &uses)?)),
            _ => Ok(None),
        }
    }

    fn face(&mut self, model: &mut Model, id: FaceId) -> Result<Option<FaceId>> {
        let theirs = self.theirs.contains(&id.into());
        let wires: Vec<Shape> = model.children_local(Shape::from(id)).collect();
        let mut moved = Vec::with_capacity(wires.len());
        for w in &wires {
            let wire = WireId::try_from(w.node).expect("a face holds wires");
            moved.push(self.coedges(model, wire, !theirs)?);
        }
        if !theirs || moved.iter().all(Option::is_none) {
            return Ok(None);
        }
        let face = model.new_empty(NodeKind::Face);
        let tolerance = model.tolerance(Shape::from(id));
        let surface = model.surface(Shape::from(id)).cloned().expect("a face kept by a boolean has a surface");
        model.set_face_surface(face, surface, tolerance)?;
        for (w, uses) in wires.iter().zip(moved) {
            let wire = match uses {
                Some(uses) => Self::wire_like(model, &uses)?,
                None => {
                    let wire = WireId::try_from(w.node).expect("a face holds wires");
                    let uses: Vec<(CoEdgeId, EdgeId)> = model[wire].coedges.iter().map(|&c| (c, model[c].edge)).collect();
                    Self::wire_like(model, &uses)?
                }
            };
            model.add(face, Shape { orientation: w.orientation, ..Shape::from(wire) })?;
        }
        let copy = FaceId::try_from(face.node).expect("a face");
        super::record(model.uid(), id.into(), face.node);
        Ok(Some(copy))
    }
}

#[cfg(test)]
mod tests {
    use crate::boolean;
    use crate::math::{Direction, Frame, Point};
    use crate::primitives::Cuboid;
    use crate::topology::{Model, NodeKind, Shape};
    use crate::{properties, validity};

    /// Boxes at the origin and at `at`, of sizes `a` and `b`.
    fn boxes(model: &mut Model, a: [f64; 3], at: [f64; 3], b: [f64; 3]) -> (Shape, Shape) {
        let first = Cuboid::new(a[0], a[1], a[2]).build(model).unwrap();
        let frame = Frame::new(Point::new(at[0], at[1], at[2]), Direction::Z, Direction::X);
        let second = Cuboid::new(b[0], b[1], b[2]).with_frame(frame).build(model).unwrap();
        (first, second)
    }

    fn tolerances(model: &Model, s: Shape) -> Vec<u64> {
        [NodeKind::Vertex, NodeKind::Edge].into_iter().flat_map(|k| model.unique_subshapes(s, k)).map(|x| model.tolerance(x).to_bits()).collect()
    }

    /// Boxes whose faces are a hair apart (a millionth, about the tolerance) need looser
    /// vertices and edges where they meet: the result's, not the operands'. Each operation
    /// on them then gives what it gives on its own, the same each time and whatever was done
    /// before.
    #[test]
    fn boxes_a_hair_apart_left_as_they_were() {
        let a = [8.264396057746108, 3.0123905068023142, 6.673019216121566];
        let (at, b) = ([5e-8, 0.0, 0.0], [8.264395907746108, 3.0123915068023144, 6.673009216121566]);
        let alone = {
            let mut model = Model::new();
            let (x, y) = boxes(&mut model, a, at, b);
            let r = boolean::intersection(&mut model, x, y).unwrap();
            (properties::volume(&model, r).mass, properties::area(&model, r).mass)
        };
        let mut model = Model::new();
        let (x, y) = boxes(&mut model, a, at, b);
        let before = (tolerances(&model, x), tolerances(&model, y));
        let _ = boolean::union(&mut model, x, y);
        for _ in 0..2 {
            for (p, q) in [(x, y), (y, x)] {
                let r = boolean::intersection(&mut model, p, q).unwrap();
                assert!(validity::check(&model, r).is_valid());
                let found = (properties::volume(&model, r).mass, properties::area(&model, r).mass);
                assert_eq!((found.0.to_bits(), found.1.to_bits()), (alone.0.to_bits(), alone.1.to_bits()));
            }
        }
        assert_eq!((tolerances(&model, x), tolerances(&model, y)), before);
        // (The true common volume, to the gaps' size.)
        let common: f64 = (0..3).map(|i| a[i].min(at[i] + b[i]) - at[i].max(0.0)).product();
        assert!((alone.0 - common).abs() < 1e-4, "{} {common}", alone.0);
    }
}
