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
use crate::topo::{AnyId, EdgeId, EdgeUseId, FaceId, Model, Ref, VertexId};

/// The operands' vertices (points and tolerances) and edges (tolerances) before an
/// operation.
pub(super) struct Pristine {
    operands: Vec<Ref>,
    vertices: Vec<(VertexId, Point, f64)>,
    edges: Vec<(EdgeId, f64)>,
}

impl Pristine {
    pub fn take(model: &Model, operands: &[Ref]) -> Pristine {
        let mut seen: HashSet<AnyId> = HashSet::default();
        let (mut vertices, mut edges) = (Vec::new(), Vec::new());
        for s in operands {
            for v in model.below::<VertexId>(s.id).unwrap_or_default() {
                if seen.insert(v.into()) {
                    if let Ok(x) = model.vertex(v) {
                        vertices.push((v, x.point(), x.tolerance()));
                    }
                }
            }
            for e in model.below::<EdgeId>(s.id).unwrap_or_default() {
                if seen.insert(e.into()) {
                    if let Ok(x) = model.edge(e) {
                        edges.push((e, x.tolerance()));
                    }
                }
            }
        }
        Pristine { operands: operands.to_vec(), vertices, edges }
    }

    /// Gives the operands back their vertices and edges as they were, and `roots` (shapes
    /// of the result) copies of those that changed, as they are now: in place in the
    /// result's own shapes, by copies of the operands' shapes holding them (each root
    /// replaced where it is itself one).
    pub fn restore(&self, model: &mut Model, roots: &mut [Ref]) -> Result<()> {
        let mut changed = false;
        let mut vertex_now: HashMap<VertexId, (Point, f64)> = HashMap::default();
        for &(id, point, tolerance) in &self.vertices {
            let Ok(x) = model.vertex(id) else { continue };
            if x.point() != point || x.tolerance() != tolerance {
                vertex_now.insert(id, (x.point(), x.tolerance()));
                changed = true;
            }
        }
        let mut edge_now: HashMap<EdgeId, f64> = HashMap::default();
        for &(id, tolerance) in &self.edges {
            let Ok(x) = model.edge(id) else { continue };
            if x.tolerance() != tolerance {
                edge_now.insert(id, x.tolerance());
                changed = true;
            }
        }
        if !changed {
            return Ok(());
        }
        // Put back as they were.
        for &(id, point, tolerance) in &self.vertices {
            if vertex_now.contains_key(&id) {
                model.set_vertex_point(id, point)?;
                model.set_vertex_tolerance(id, tolerance)?;
            }
        }
        for &(id, tolerance) in &self.edges {
            if edge_now.contains_key(&id) {
                model.set_edge_tolerance(id, tolerance)?;
            }
        }
        // Every entity of the operands (the rest of the result's are its own, edited in
        // place).
        let mut theirs: HashSet<AnyId> = HashSet::default();
        for s in &self.operands {
            theirs.extend(model.all_below(s.id)?);
        }
        let mut copier = Copier { theirs, vertex_now, edge_now, done: HashMap::default() };
        for root in roots.iter_mut() {
            if let Some(id) = copier.node(model, root.id)? {
                *root = super::refs::retargeted(root, id);
            }
        }
        Ok(())
    }
}

struct Copier {
    theirs: HashSet<AnyId>,
    vertex_now: HashMap<VertexId, (Point, f64)>,
    edge_now: HashMap<EdgeId, f64>,
    /// Each entity visited, with its copy where it has one.
    done: HashMap<AnyId, Option<AnyId>>,
}

impl Copier {
    /// The copy standing for entity `id` in the result, if it needs one (none for the
    /// result's own, edited in place where its parts were copied).
    fn node(&mut self, model: &mut Model, id: AnyId) -> Result<Option<AnyId>> {
        if let Some(&done) = self.done.get(&id) {
            return Ok(done);
        }
        let copy = match id {
            AnyId::Vertex(v) => self.vertex(model, v).map(AnyId::from),
            AnyId::Edge(e) => self.edge(model, e)?.map(AnyId::from),
            AnyId::Face(f) => self.face(model, f)?.map(AnyId::from),
            AnyId::EdgeUse(_) | AnyId::Loop(_) => None,
            _ => {
                // Wires, shells, solids, solid groups and compounds: their children's copies
                // put in their places (in a copy of an operand's own).
                let children = model.children(id)?;
                let mut copies = Vec::with_capacity(children.len());
                for child in &children {
                    copies.push(self.node(model, child.id)?);
                }
                if copies.iter().all(Option::is_none) {
                    None
                } else {
                    let theirs = self.theirs.contains(&id);
                    let target = if theirs { model.shallow_copy(id)?.root } else { id };
                    for (i, (child, c)) in children.iter().zip(&copies).enumerate() {
                        if let Some(c) = c {
                            model.remove_child(target, i)?;
                            model.insert_child(target, i, super::refs::retargeted(child, *c))?;
                        }
                    }
                    theirs.then_some(target)
                }
            }
        };
        self.done.insert(id, copy);
        Ok(copy)
    }

    fn vertex(&mut self, model: &mut Model, id: VertexId) -> Option<VertexId> {
        if let Some(&done) = self.done.get(&id.into()) {
            return done.and_then(|n| n.typed());
        }
        let copy = self.vertex_now.get(&id).and_then(|&(point, tolerance)| model.add_vertex(point, tolerance).ok());
        self.done.insert(id.into(), copy.map(AnyId::from));
        copy
    }

    fn edge(&mut self, model: &mut Model, id: EdgeId) -> Result<Option<EdgeId>> {
        if let Some(&done) = self.done.get(&id.into()) {
            return Ok(done.and_then(|n| n.typed()));
        }
        let (start, end) = {
            let x = model.edge(id)?;
            (x.start(), x.end())
        };
        let moved = [self.vertex(model, start), self.vertex(model, end)];
        let copy = if self.theirs.contains(&id.into()) {
            if moved == [None, None] && !self.edge_now.contains_key(&id) {
                None
            } else {
                let tolerance = model.edge(id)?.tolerance().max(self.edge_now.get(&id).copied().unwrap_or(0.0));
                let copy: EdgeId = model.shallow_copy(id.into())?.root.typed().expect("an edge");
                model.set_edge_vertices(copy, moved[0].unwrap_or(start), moved[1].unwrap_or(end))?;
                model.set_edge_tolerance(copy, tolerance)?;
                Some(copy)
            }
        } else {
            if moved != [None, None] {
                model.set_edge_vertices(id, moved[0].unwrap_or(start), moved[1].unwrap_or(end))?;
            }
            None
        };
        if let Some(copy) = copy {
            super::record(model.serial(), id.into(), copy.into());
        }
        self.done.insert(id.into(), copy.map(AnyId::from));
        Ok(copy)
    }

    /// A new edge use like `u` (direction, 2D curve and its range) on `edge`.
    fn renewed_use(model: &mut Model, u: EdgeUseId, edge: EdgeId) -> Result<EdgeUseId> {
        let x = model.edge_use(u)?;
        let (reversed, curve2, range) = (x.reversed(), x.curve2().cloned(), x.curve2_range());
        let n = model.add_edge_use(edge, reversed, curve2)?;
        if range.is_some() {
            model.set_edge_use_curve2_range(n, range)?;
        }
        Ok(n)
    }

    /// The face's edge uses (boundary and embedded) and embedded vertices on the copies of
    /// their edges and vertices: in place where the face is the result's own, else in a
    /// copy of it, which is returned.
    fn face(&mut self, model: &mut Model, id: FaceId) -> Result<Option<FaceId>> {
        let theirs = self.theirs.contains(&id.into());
        let (loops, embedded_uses, embedded_vertices) = {
            let f = model.face(id)?;
            (f.loops().to_vec(), f.embedded_uses().to_vec(), f.embedded_vertices().to_vec())
        };
        // The copies, by loop and position (`None` for the loop: the embedded uses).
        let mut uses: Vec<(Option<usize>, usize, EdgeId)> = Vec::new();
        for (k, &l) in loops.iter().enumerate() {
            let list = model.loop_(l)?.uses().to_vec();
            for (i, u) in list.into_iter().enumerate() {
                let edge = model.edge_use(u)?.edge();
                if let Some(copy) = self.edge(model, edge)? {
                    uses.push((Some(k), i, copy));
                }
            }
        }
        for (i, &u) in embedded_uses.iter().enumerate() {
            let edge = model.edge_use(u)?.edge();
            if let Some(copy) = self.edge(model, edge)? {
                uses.push((None, i, copy));
            }
        }
        let mut vertices: Vec<(usize, VertexId)> = Vec::new();
        for (i, &v) in embedded_vertices.iter().enumerate() {
            if let Some(copy) = self.vertex(model, v) {
                vertices.push((i, copy));
            }
        }
        if uses.is_empty() && vertices.is_empty() {
            return Ok(None);
        }
        let target: FaceId = if theirs { model.shallow_copy(id.into())?.root.typed().expect("a face") } else { id };
        let (loops, embedded_uses) = {
            let f = model.face(target)?;
            (f.loops().to_vec(), f.embedded_uses().to_vec())
        };
        for (k, i, edge) in uses {
            let (parent, at, old) = match k {
                Some(k) => (AnyId::from(loops[k]), i, model.loop_(loops[k])?.uses()[i]),
                None => (AnyId::from(target), loops.len() + i, embedded_uses[i]),
            };
            let n = Self::renewed_use(model, old, edge)?;
            model.remove_child(parent, at)?;
            let r = Ref::to(n);
            model.insert_child(parent, at, if k.is_none() { r.as_embedded() } else { r })?;
        }
        for (i, v) in vertices {
            let at = loops.len() + embedded_uses.len() + i;
            model.remove_child(target.into(), at)?;
            model.insert_child(target.into(), at, Ref::to(v).as_embedded())?;
        }
        if !theirs {
            return Ok(None);
        }
        super::record(model.serial(), id.into(), target.into());
        Ok(Some(target))
    }
}

#[cfg(test)]
mod tests {
    use crate::boolean;
    use crate::math::{Direction, Frame, Point};
    use crate::primitives::Cuboid;
    use crate::topo::{Model, Kind, Ref};
    use crate::{properties, validity};

    /// Boxes at the origin and at `at`, of sizes `a` and `b`.
    fn boxes(model: &mut Model, a: [f64; 3], at: [f64; 3], b: [f64; 3]) -> (Ref, Ref) {
        let first = Cuboid::new(a[0], a[1], a[2]).build(model).unwrap();
        let frame = Frame::new(Point::new(at[0], at[1], at[2]), Direction::Z, Direction::X);
        let second = Cuboid::new(b[0], b[1], b[2]).with_frame(frame).build(model).unwrap();
        (first, second)
    }

    fn tolerances(model: &Model, s: Ref) -> Vec<u64> {
        [Kind::Vertex, Kind::Edge].into_iter().flat_map(|k| model.ids_below(s.id, k).unwrap()).map(|x| model.tolerance_of(x).unwrap().unwrap().to_bits()).collect()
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
