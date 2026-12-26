//! Conveniences the rest of the kernel uses on top of the topology model: error
//! conversion, short queries, a face builder and a memo for values derived from shapes.
//! Everything here is expressed through the model's public operations.

use std::any::{Any, TypeId};
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::sync::{Arc, Mutex, OnceLock};

use super::geometry::{Curve, Curve2, Point, Surface, Transform, Transformable};
use super::{AnyId, Child, Directed, EdgeId, EdgeUseId, Error, FaceId, Kind, LoopId, LoopRole, Model, Ref, TypedId, VertexId};

impl From<Error> for crate::Error {
    fn from(e: Error) -> Self {
        crate::Error::InvalidInput(format!("topology: {e}"))
    }
}

/// One edge as a face's boundary uses it: the edge, whether the loop runs against the
/// edge's direction, and its curve in the face's surface parameters.
#[derive(Debug, Clone)]
pub struct Side {
    pub edge: EdgeId,
    pub reversed: bool,
    pub curve2: Option<Curve2>,
}

impl Side {
    pub fn new(edge: EdgeId, reversed: bool, curve2: Option<Curve2>) -> Side {
        Side { edge, reversed, curve2 }
    }
}

impl Model {
    /// The point of vertex `v`.
    pub fn point(&self, v: VertexId) -> Result<Point, Error> {
        Ok(self.vertex(v)?.point())
    }

    /// The curve and parameter range of edge `e`; no curve for a degenerate edge.
    pub fn curve_and_range(&self, e: EdgeId) -> Result<(Option<&Curve>, (f64, f64)), Error> {
        let edge = self.edge(e)?;
        Ok((edge.curve(), edge.range()))
    }

    /// The first and last vertex of an edge as `r` uses it (swapped when `r` is reversed).
    pub fn ends(&self, r: &Ref) -> Result<(VertexId, VertexId), Error> {
        let e = EdgeId::from_any(r.id).ok_or(Error::NotAllowed("not an edge"))?;
        let edge = self.edge(e)?;
        Ok(if r.reversed { (edge.end(), edge.start()) } else { (edge.start(), edge.end()) })
    }

    /// Whether the outward side of the face `r` refers to lies against its surface's
    /// normal, counting the face's own flag and the reference's orientation.
    pub fn outward_against_normal(&self, r: &Ref) -> Result<bool, Error> {
        let f = FaceId::from_any(r.id).ok_or(Error::NotAllowed("not a face"))?;
        Ok(self.face(f)?.flipped() != r.reversed)
    }

    /// The distinct entities of type `I` at or below `root`, in listing order.
    pub fn distinct<I: TypedId>(&self, root: &Ref) -> Result<Vec<I>, Error> {
        self.below::<I>(root.id)
    }

    /// Every occurrence of kind `kind` at or below `root`, with orientation and placement
    /// accumulated.
    pub fn occurrences(&self, root: &Ref, kind: Kind) -> Result<Vec<Ref>, Error> {
        self.refs_below(root, kind)
    }

    /// Builds a face from its loops (first = outer), each a list of sides in order of
    /// travel.
    pub fn build_face(&mut self, surface: Surface, tolerance: f64, flipped: bool, loops: &[Vec<Side>]) -> Result<FaceId, Error> {
        let mut ids: Vec<LoopId> = Vec::with_capacity(loops.len());
        for (i, sides) in loops.iter().enumerate() {
            let mut uses: Vec<EdgeUseId> = Vec::with_capacity(sides.len());
            for s in sides {
                uses.push(self.add_edge_use(s.edge, s.reversed, s.curve2.clone())?);
            }
            ids.push(self.add_loop(&uses, if i == 0 { LoopRole::Outer } else { LoopRole::Inner })?);
        }
        self.add_face(surface, tolerance, flipped, &ids)
    }

    /// The edges of loop `l` with the direction it runs them.
    pub fn loop_sides(&self, l: LoopId) -> Result<Vec<Directed<EdgeId>>, Error> {
        self.loop_edges(l)
    }

    /// The point of the vertex `r` refers to, moved by `r`'s placement.
    pub fn placed_point(&self, r: &Ref) -> Result<Point, Error> {
        let v = VertexId::from_any(r.id).ok_or(Error::NotAllowed("not a vertex"))?;
        let p = self.vertex(v)?.point();
        Ok(match &r.placement {
            Some(t) => p.transformed(t),
            None => p,
        })
    }

    /// The surface of the face `r` refers to, moved by `r`'s placement (the surface's own
    /// normal: see [`Model::outward_against_normal`] for the outward side).
    pub fn placed_surface(&self, r: &Ref) -> Result<Surface, Error> {
        let f = FaceId::from_any(r.id).ok_or(Error::NotAllowed("not a face"))?;
        let s = self.face(f)?.surface();
        Ok(match &r.placement {
            Some(t) => s.transformed(t),
            None => s.clone(),
        })
    }

    /// The curve of the edge `r` refers to with its parameter range, moved by `r`'s
    /// placement, in the edge's own direction; `None` for a degenerate edge.
    pub fn placed_curve(&self, r: &Ref) -> Result<Option<(Curve, (f64, f64))>, Error> {
        let e = EdgeId::from_any(r.id).ok_or(Error::NotAllowed("not an edge"))?;
        let edge = self.edge(e)?;
        Ok(edge.curve().map(|c| {
            let c = match &r.placement {
                Some(t) => c.transformed(t),
                None => c.clone(),
            };
            (c, edge.range())
        }))
    }

    /// The first and last vertex of the edge `r` refers to, in the direction `r` runs it,
    /// each carrying `r`'s placement.
    pub fn placed_ends(&self, r: &Ref) -> Result<(Ref, Ref), Error> {
        let (a, b) = self.ends(r)?;
        let at = |v: VertexId| Ref { placement: r.placement, ..Ref::to(v) };
        Ok((at(a), at(b)))
    }

    /// The edges a face's boundary runs through, loop by loop in order of travel (an edge
    /// a loop passes twice, as a seam, twice), each with the direction its loop runs it
    /// composed with `face`'s orientation and carrying `face`'s placement.
    pub fn face_sides(&self, face: &Ref) -> Result<Vec<Ref>, Error> {
        let f = FaceId::from_any(face.id).ok_or(Error::NotAllowed("not a face"))?;
        let mut out = Vec::new();
        for &l in self.face(f)?.loops() {
            for d in self.loop_edges(l)? {
                out.push(Ref { reversed: d.reversed ^ face.reversed, placement: face.placement, ..Ref::to(d.id) });
            }
        }
        Ok(out)
    }
}

/// The typed reference a container stores for `r` (same orientation and placement), or
/// `NotAllowed` if `r` names another kind of entity.
pub fn child_of<I: TypedId + Copy + PartialEq>(r: &Ref) -> Result<Child<I>, Error> {
    let id = I::from_any(r.id).ok_or(Error::NotAllowed("a reference of another kind"))?;
    Ok(child(id, r.reversed, r.placement))
}

/// A placed, oriented reference to a typed entity, as a container stores it.
pub fn child<I: Copy + PartialEq>(id: I, reversed: bool, placement: Option<Transform>) -> Child<I> {
    let c = if reversed { Child::backward(id) } else { Child::forward(id) };
    match placement {
        Some(t) => c.placed(&t),
        None => c,
    }
}

/// A number that changes whenever anything at or below `r`'s entity changes, or when `r`'s
/// orientation or placement differs: the key under which values derived from `r` are kept.
/// O(size of the shape).
pub fn fingerprint(model: &Model, r: &Ref) -> Result<u64, Error> {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    model.serial().hash(&mut h);
    r.id.hash(&mut h);
    model.subtree_stamp(r.id)?.hash(&mut h);
    r.reversed.hash(&mut h);
    if let Some(t) = r.placement {
        for row in t.rows() {
            for x in row {
                (x + 0.0).to_bits().hash(&mut h);
            }
        }
    }
    Ok(h.finish())
}

type MemoKey = (u32, AnyId, TypeId);
type MemoValue = (u64, Arc<dyn Any + Send + Sync>);

const MEMO_CAPACITY: usize = 4096;

fn memo_table() -> &'static Mutex<HashMap<MemoKey, MemoValue>> {
    static TABLE: OnceLock<Mutex<HashMap<MemoKey, MemoValue>>> = OnceLock::new();
    TABLE.get_or_init(|| Mutex::new(HashMap::new()))
}

/// Forgets every value kept for the model with serial `serial` (when that model is
/// dropped: no id of it can be asked about again).
pub(crate) fn forget_memos_of(serial: u32) {
    let mut table = memo_table().lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    if !table.is_empty() {
        table.retain(|key, _| key.0 != serial);
    }
}

/// The value of type `T` derived from `id` under `print`, computed by `compute` if none is
/// kept for that print. Values are kept per model, entity and type; a later `print` replaces
/// an earlier one. The table is emptied when it reaches a fixed size.
pub fn memo<T: Any + Send + Sync>(model: &Model, id: AnyId, print: u64, compute: impl FnOnce() -> T) -> Arc<T> {
    let key = (model.serial(), id, TypeId::of::<T>());
    if let Some((kept, value)) = memo_table().lock().unwrap().get(&key) {
        if *kept == print {
            if let Ok(v) = value.clone().downcast::<T>() {
                return v;
            }
        }
    }
    let value = Arc::new(compute());
    let mut table = memo_table().lock().unwrap();
    if table.len() >= MEMO_CAPACITY {
        table.clear();
    }
    table.insert(key, (print, value.clone() as Arc<dyn Any + Send + Sync>));
    value
}

/// The value of type `T` kept for `id` whatever print it was computed under.
pub fn memo_any<T: Any + Send + Sync>(model: &Model, id: AnyId) -> Option<Arc<T>> {
    let key = (model.serial(), id, TypeId::of::<T>());
    memo_table().lock().unwrap().get(&key).and_then(|(_, v)| v.clone().downcast::<T>().ok())
}

impl Model {
    /// The 2D curve of edge use `u` with the parameter range it is used over: the stored
    /// one or, on a plane without one, the edge's curve projected into the plane's
    /// parameters (over the edge's range). `None` if neither is to be had.
    pub fn curve2_of(&self, u: EdgeUseId) -> Option<(Curve2, f64, f64)> {
        let eu = self.edge_use(u).ok()?;
        if let Some(c) = eu.curve2() {
            let (a, b) = self.edge_use_curve2_range(u).ok()?;
            return Some((c.clone(), a, b));
        }
        let face = self.edge_use_face(u).ok()??;
        let surface = self.face(face).ok()?.surface();
        if !matches!(surface, Surface::Plane(_)) {
            return None;
        }
        let edge = self.edge(eu.edge()).ok()?;
        let (a, b) = edge.range();
        Some((crate::geometry::project::analytic_pcurve(edge.curve()?, surface)?, a, b))
    }

    /// The `(u_min, u_max, v_min, v_max)` box of face `f`'s boundary in its surface's
    /// parameters (each 2D curve sampled), or the surface's own bounds without one.
    pub fn face_uv_bounds(&self, f: FaceId) -> (f64, f64, f64, f64) {
        use crate::geometry::{ParametricCurve, ParametricSurface};
        let mut b = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
        for u in self.face_uses(f) {
            let Some((c, first, last)) = self.curve2_of(u) else { continue };
            for i in 0..=32 {
                let p = c.point(first + (last - first) * i as f64 / 32.0);
                b = (b.0.min(p.x), b.1.max(p.x), b.2.min(p.y), b.3.max(p.y));
            }
        }
        if b.0 > b.1 {
            if let Ok(face) = self.face(f) {
                return face.surface().bounds();
            }
        }
        b
    }
}

// ---- edge uses over a range, edge splitting ----

impl Model {
    /// An unowned use of `edge` whose 2D curve is parameterised over `range` (stored as the
    /// use's own range only where it differs from the edge's).
    pub fn add_edge_use_over(&mut self, edge: EdgeId, reversed: bool, curve2: Curve2, range: (f64, f64)) -> Result<EdgeUseId, Error> {
        let u = self.add_edge_use(edge, reversed, Some(curve2))?;
        if self.edge(edge)?.range() != range {
            self.set_edge_use_curve2_range(u, Some(range))?;
        }
        Ok(u)
    }
}

impl Model {
    /// Gives edge use `u` the 2D curve `curve2` parameterised over `range` (kept as the
    /// use's own range only where it differs from its edge's).
    pub fn set_curve2(&mut self, u: EdgeUseId, curve2: Curve2, range: (f64, f64)) -> Result<(), Error> {
        let edge_range = self.edge(self.edge_use(u)?.edge())?.range();
        self.set_edge_use_curve2(u, Some(curve2))?;
        self.set_edge_use_curve2_range(u, (range != edge_range).then_some(range))
    }
}

impl Model {
    /// Splits `edge` at curve parameter `parameter` (inside its range) into two new edges
    /// meeting at `vertex`, start..vertex and vertex..end, and makes every loop and wire of
    /// the model that uses `edge` use both halves in its place, in its direction of travel
    /// (each half's use keeps the 2D curve, over its part of the use's range). `edge` itself
    /// is left unused by them (reclaimed later); embedded uses are not changed. Returns the
    /// two halves. O(edge uses + wires of the model).
    pub fn split_edge(&mut self, edge: EdgeId, vertex: VertexId, parameter: f64) -> Result<(EdgeId, EdgeId), Error> {
        crate::pieces::set4b::split_edge(self, edge, vertex, parameter)
    }
}

impl Model {
    /// Every live entity of the model that holds `id` among its children (a shell or
    /// compound holding a face, a loop an edge use, ...), each once, in arena order.
    /// O(size of the model).
    pub fn holders(&self, id: AnyId) -> Vec<AnyId> {
        let kind = id.kind();
        self.live_ids()
            .into_iter()
            .filter(|&p| p.kind().can_contain(kind) && self.children(p).is_ok_and(|c| c.iter().any(|r| r.id == id)))
            .collect()
    }
}
