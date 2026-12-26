//! Boolean operations and sections on shapes other than solids: faces and shells, wires and
//! edges, vertices. Which parts each operation keeps of operands of unlike dimensions is what
//! CadQuery scripts rely on.
//!
//! An operand's dimension is that of its highest-dimensional parts (3 with solids, 2 with
//! faces, 1 with edges, 0 with vertices). The operands are split by each other as for
//! solids, then each part (a region of a face, a piece of an edge, a vertex) is placed with
//! respect to the other operand: inside a solid of it, on it, or outside it.
//!
//! * An intersection keeps the parts of the lower-dimensional operand inside or on the other
//!   (of the object if both have the same dimension).
//! * A difference keeps the parts of the object outside the tool; it is defined when the tool's
//!   dimension is at least the object's.
//! * A union keeps all parts, those of the tool on the object once; it is defined for
//!   operands of the same dimension.
//! * A section is the edges where the operands meet: curves where their faces cross, and
//!   pieces of edges of either lying on the other.
//!
//! Faces of a shell argument stay together in shells, edges of a wire argument in wires,
//! as far as those kept still touch.

use crate::hashing::{FastMap as HashMap, FastSet as HashSet};

use crate::error::{Error, Result};
use crate::math::Point;
use crate::topo::{Directed, EdgeId, Model, Ref, VertexId};

use super::refs;

use super::build::{Kept, Output};
use super::geom::{self, on_tol};
use super::graph::{Graph, Location};
use super::split::{self, ArcOnFace, Piece, Region};
use super::Operation;

/// The regions of a face met by nothing, split keeping slits (see [`with_slits`]), kept in
/// the model.
struct SlitRegions(Vec<Region>);

/// Where a part of one operand lies with respect to the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Place {
    /// Inside one of its solids.
    In,
    /// On one of its faces, edges or vertices.
    On,
    Out,
}

impl Graph {
    /// True if both operands are solids and nothing else.
    pub fn only_solids(&self) -> bool {
        self.dimension == [3, 3]
            && self.faces.iter().all(|f| f.solid)
            && self.edges.iter().all(|e| !e.free)
            && self.free_vertices.is_empty()
    }

    /// Where `p` lies with respect to operand `k`.
    fn place(&self, p: Point, k: usize) -> Place {
        for face in self.index().faces_containing(k, p).into_iter().map(|g| &self.faces[g]) {
            if geom::signed_distance(&face.surface, p).abs() <= on_tol()
                && face.locate(p, &self.edges, &self.vertices) != Location::Outside
            {
                return Place::On;
            }
        }
        for e in self.index().edges_containing(k, p).into_iter().map(|i| &self.edges[i]).filter(|e| e.free) {
            if let Some(curve) = &e.curve {
                if geom::project(curve, e.first, e.last, p).1 <= on_tol() {
                    return Place::On;
                }
            }
        }
        if self.free_vertices.iter().any(|&(o, v)| o == k && self.vertices.points[v].distance(p) <= on_tol()) {
            return Place::On;
        }
        let solid_faces = self.solid_faces_of(k);
        let inside = !solid_faces.is_empty()
            && if self.open[k] { self.behind(solid_faces, p) } else { self.contains(k, solid_faces, p) };
        if inside { Place::In } else { Place::Out }
    }

    /// The edges of operand `k` passing through `p`.
    fn edges_along(&self, p: Point, k: usize) -> Vec<usize> {
        self.index()
            .edges_containing(k, p)
            .into_iter()
            .filter(|&i| {
                let e = &self.edges[i];
                e.curve.as_ref().is_some_and(|c| geom::project(c, e.first, e.last, p).1 <= on_tol())
            })
            .collect()
    }

    /// Whether `p` lies on operand `k` or inside a solid of it.
    pub(super) fn is_on(&self, p: Point, k: usize) -> bool {
        self.place(p, k) != Place::Out
    }

    /// A point in the middle of a piece.
    pub(super) fn piece_point(&self, piece: &Piece) -> Point {
        self.piece_middle(piece)
    }

    /// A point in the middle of a piece.
    fn piece_middle(&self, piece: &Piece) -> Point {
        self.edges[piece.edge].point(0.5 * (piece.first + piece.last), &self.vertices)
    }
}

thread_local! {
    /// Whether faces keep the arcs splitting them that bound nothing, as slits.
    static KEEP_SLITS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether faces keep such arcs ([`with_slits`]) on this thread.
pub(super) fn slits_kept() -> bool {
    KEEP_SLITS.with(|k| k.get())
}

/// `f` with the faces of operations on shapes other than solids keeping the arcs on them
/// that bound nothing as slits (loops along the arc and back), for later operations to
/// split there: shapes fused one after another as if all at once.
pub(super) fn with_slits<T>(f: impl FnOnce() -> T) -> T {
    let before = KEEP_SLITS.with(|k| k.replace(true));
    let result = f();
    KEEP_SLITS.with(|k| k.set(before));
    result
}

/// Splits both operands by each other.
fn intersect(graph: &mut Graph) -> (Vec<Piece>, Vec<Vec<usize>>) {
    graph.intersect_edges_with_faces();
    graph.intersect_free_edges();
    graph.intersect_edges_on_faces();
    graph.share_vertices();
    graph.intersect_faces();
    graph.pieces()
}

/// The boolean operation on operands not both solids (already added to `graph`).
pub(super) fn run(model: &mut Model, mut graph: Graph, operation: Operation) -> Result<Ref> {
    let dims = [graph.dimension[0], graph.dimension[1]];
    match operation {
        Operation::Union if dims[0] != dims[1] => {
            return Err(Error::InvalidInput(format!(
                "the union of a {}-dimensional and a {}-dimensional shape is not defined",
                dims[0], dims[1]
            )))
        }
        Operation::Difference if dims[1] < dims[0] => {
            return Err(Error::InvalidInput(format!(
                "the difference of a {}-dimensional shape and a {}-dimensional one is not defined",
                dims[0], dims[1]
            )))
        }
        _ => {}
    }
    let lowest = dims[0].min(dims[1]);
    let keeps = |k: usize, place: Place| match operation {
        Operation::Intersection if dims[0] == dims[1] => k == 0 && place != Place::Out,
        Operation::Intersection => dims[k] == lowest && place != Place::Out,
        Operation::Difference => k == 0 && place == Place::Out,
        Operation::Union => k == 0 || place == Place::Out,
    };
    // Parts of solids are kept only by operations on solids alone.
    for k in 0..2 {
        let wanted = match operation {
            Operation::Intersection => dims[k] == lowest,
            Operation::Difference => k == 0,
            Operation::Union => true,
        };
        if wanted && graph.faces.iter().any(|f| f.operand == k && f.solid) {
            todo!("boolean operations on solids mixed with other shapes");
        }
    }
    let (mut pieces, of_edge) = intersect(&mut graph);

    // Where the parts lie: regions of faces, pieces of edges.
    let mut arcs_of: Vec<Vec<ArcOnFace>> = Vec::with_capacity(graph.faces.len());
    for fi in 0..graph.faces.len() {
        let free = !graph.faces[fi].solid;
        arcs_of.push(if free { graph.arcs_on_face(fi, &mut pieces, &of_edge, None) } else { Vec::new() });
    }
    let mut regions: Vec<(usize, Region, Place)> = Vec::new();
    let keep_slits = KEEP_SLITS.with(|k| k.get());
    for (fi, arcs) in arcs_of.iter().enumerate() {
        let face = &graph.faces[fi];
        if face.solid {
            continue;
        }
        let scale = face.bbox.0.distance(face.bbox.1);
        // A face met by nothing (its arcs its own edges, each whole, in order) is one region,
        // the same each time: kept in the model with the face, as for solids (a sheet fused
        // with others one by one is met by most of them nowhere).
        let untouched = face.regions_key.filter(|_| {
            arcs.len() == face.boundary.len()
                && arcs.iter().zip(&face.boundary).all(|(a, b)| {
                    let (p, e) = (&pieces[a.piece], &graph.edges[b.edge]);
                    p.edge == b.edge && p.first == e.first && p.last == e.last
                })
        });
        let exact = |i: usize, t: f64| graph.arc_point(fi, &arcs[i], &pieces, t);
        let split = || split::split_face_exact(arcs, &pieces, &face.polylines, scale, keep_slits, Some(&exact), None);
        let found = match untouched {
            Some(id) if keep_slits => (*crate::topo::memo(model, id.into(), crate::topo::fingerprint(model, &Ref::to(id))?, || SlitRegions(split()))).0.clone(),
            Some(id) => (*crate::topo::memo(model, id.into(), crate::topo::fingerprint(model, &Ref::to(id))?, || super::FaceRegions(split()))).0.clone(),
            None => split(),
        };
        for region in found {
            let p = geom::surface_point(&face.surface, region.interior);
            let place = graph.place(p, 1 - face.operand);
            regions.push((fi, region, place));
        }
    }
    let mut piece_places: HashMap<usize, Place> = HashMap::default();
    for (ei, e) in graph.edges.iter().enumerate() {
        if let (Some(k), true) = (e.operand, e.free) {
            for &pi in &of_edge[ei] {
                piece_places.insert(pi, graph.place(graph.piece_middle(&pieces[pi]), 1 - k));
            }
        }
    }
    let mut kept: Vec<Kept> = Vec::new();
    for (fi, region, place) in regions {
        let face = &graph.faces[fi];
        if keeps(face.operand, place) {
            kept.push(Kept { face: fi, region, flip: false, far: false });
        }
    }
    // Pieces of edges. Along an edge of the other operand, an edge is split only
    // at the operands' own vertices: consecutive pieces running along the same edge are
    // merged across other points (where the curves cross while within tolerance of each
    // other).
    let original: HashSet<usize> = graph.edges.iter().filter(|e| e.operand.is_some()).flat_map(|e| [e.start, e.end]).collect();
    let mut kept_pieces: Vec<usize> = Vec::new();
    for (ei, e) in graph.edges.iter().enumerate() {
        let (Some(k), true) = (e.operand, e.free) else { continue };
        let mut previous_on: Option<usize> = None;
        let mut previous_along: Vec<usize> = Vec::new();
        for &pi in &of_edge[ei] {
            let place = piece_places[&pi];
            if !keeps(k, place) {
                previous_on = None;
                previous_along.clear();
                continue;
            }
            let merging = place == Place::On && operation != Operation::Difference;
            let along = if merging { graph.edges_along(graph.piece_middle(&pieces[pi]), 1 - k) } else { Vec::new() };
            match previous_on {
                Some(last)
                    if merging
                        && !original.contains(&pieces[pi].start)
                        && along.iter().any(|e| previous_along.contains(e)) =>
                {
                    let (a, b) = (&pieces[kept_pieces[last]], &pieces[pi]);
                    let merged = Piece { edge: ei, first: a.first, last: b.last, start: a.start, end: b.end, rep: pieces.len() };
                    pieces.push(merged);
                    kept_pieces[last] = pieces.len() - 1;
                }
                _ => {
                    kept_pieces.push(pi);
                    previous_on = merging.then_some(kept_pieces.len() - 1);
                }
            }
            previous_along = along;
        }
    }
    // Vertices.
    let kept_vertices: Vec<usize> = graph
        .free_vertices
        .iter()
        .filter(|&&(k, v)| keeps(k, graph.place(graph.vertices.points[v], 1 - k)))
        .map(|&(_, v)| v)
        .collect();

    let mut out = Output::default();
    let mut result: Vec<Ref> = Vec::new();
    let faces = out.faces(model, &graph, &pieces, &arcs_of, &kept)?;
    let containers: Vec<Option<usize>> = kept.iter().map(|k| graph.faces[k.face].container).collect();
    for group in groups(faces.len(), &out.neighbours(), |i, j| containers[i].is_some() && containers[i] == containers[j]) {
        if containers[group[0]].is_none() {
            result.push(faces[group[0]]);
            continue;
        }
        let members: Vec<Ref> = group.iter().map(|&i| faces[i]).collect();
        result.push(refs::shell_of(model, &members)?);
    }
    let edges: Vec<Ref> = kept_pieces.iter().map(|&pi| out.edge(model, &graph, &pieces, pi)).collect::<Result<_>>()?;
    let wire_of: Vec<Option<usize>> = kept_pieces.iter().map(|&pi| graph.edges[pieces[pi].edge].container).collect();
    let mut touching = Vec::new();
    for i in 0..kept_pieces.len() {
        for j in i + 1..kept_pieces.len() {
            let (a, b) = (&pieces[kept_pieces[i]], &pieces[kept_pieces[j]]);
            if [a.start, a.end].iter().any(|v| *v == b.start || *v == b.end) {
                touching.push((i, j));
            }
        }
    }
    for group in groups(edges.len(), &touching, |i, j| wire_of[i].is_some() && wire_of[i] == wire_of[j]) {
        if wire_of[group[0]].is_none() {
            result.push(edges[group[0]]);
            continue;
        }
        // Each edge used as its piece runs in the input wire.
        let used: Vec<Directed<EdgeId>> = group
            .iter()
            .map(|&i| {
                let reversed = graph.edges[pieces[kept_pieces[i]].edge].reversed;
                Directed { id: refs::id_of::<EdgeId>(&edges[i]), reversed: edges[i].reversed != reversed }
            })
            .collect();
        let ordered = connected_order(model, used)?;
        result.push(Ref::to(model.add_wire(&ordered)?));
    }
    for v in kept_vertices {
        let id = out.vertex(model, &graph, v)?;
        result.push(Ref::to(id));
    }
    out.set_tolerances(model, &graph, &pieces)?;
    refs::compound(model, &result)
}

/// The section of two operands (already added to `graph`): a compound of the edges where
/// they meet, and of the points where they touch elsewhere.
pub(super) fn section(model: &mut Model, mut graph: Graph) -> Result<Ref> {
    let (pieces, of_edge) = intersect(&mut graph);
    let mut taken: HashSet<usize> = HashSet::default();
    let mut chosen: Vec<usize> = Vec::new();
    // The faces each edge was found lying on (within its tolerance, which may be looser than
    // where points are placed on a face).
    let mut lying_on: HashMap<usize, Vec<usize>> = HashMap::default();
    for (fi, face) in graph.faces.iter().enumerate() {
        for &e in &face.on_edges {
            lying_on.entry(e).or_default().push(fi);
        }
    }
    for (ei, e) in graph.edges.iter().enumerate() {
        for &pi in &of_edge[ei] {
            let piece = &pieces[pi];
            let meets = match e.operand {
                None => true,
                Some(k) => {
                    let p = graph.piece_middle(piece);
                    let on_face = || lying_on.get(&ei).is_some_and(|faces| faces.iter().any(|&g| graph.faces[g].locate(p, &graph.edges, &graph.vertices) != Location::Outside));
                    e.curve.is_some() && (graph.place(p, 1 - k) == Place::On || on_face())
                }
            };
            if meets && taken.insert(piece.rep) {
                chosen.push(pi);
            }
        }
    }
    let mut out = Output::default();
    let mut result: Vec<Ref> = Vec::new();
    let mut ends: HashSet<usize> = HashSet::default();
    for pi in chosen {
        let edge = out.edge(model, &graph, &pieces, pi)?;
        result.push(refs::forward(edge));
        ends.extend([pieces[pi].start, pieces[pi].end]);
    }
    // Vertices of either operand on the other, away from the section's edges.
    // (An edge's pieces end at its own ends and where it crosses the other operand.)
    let mut vertices: Vec<(usize, usize)> = graph.free_vertices.clone();
    for (ei, e) in graph.edges.iter().enumerate() {
        if let Some(k) = e.operand {
            vertices.extend([(k, e.start), (k, e.end)]);
            vertices.extend(of_edge[ei].iter().flat_map(|&pi| [(k, pieces[pi].start), (k, pieces[pi].end)]));
        }
    }
    for &(k, v) in &vertices {
        if !ends.contains(&v) && graph.place(graph.vertices.points[v], 1 - k) == Place::On {
            ends.insert(v);
            let id = out.vertex(model, &graph, v)?;
            result.push(Ref::to(id));
        }
    }
    out.set_tolerances(model, &graph, &pieces)?;
    refs::compound(model, &result)
}

/// `edges` (each used in a direction) in connected order: each run of them meeting end to
/// start followed through, an open one from its free end; runs not meeting one another in
/// the order their edges first come in `edges`.
fn connected_order(model: &Model, edges: Vec<Directed<EdgeId>>) -> Result<Vec<Directed<EdgeId>>> {
    let mut numbers: HashMap<VertexId, usize> = HashMap::default();
    let mut ends = Vec::with_capacity(edges.len());
    for &d in &edges {
        let (a, b) = model.directed_ends(d)?;
        let count = numbers.len();
        let a = *numbers.entry(a).or_insert(count);
        let count = numbers.len();
        let b = *numbers.entry(b).or_insert(count);
        ends.push((a, b));
    }
    Ok(crate::pieces::connected_order(&ends).into_iter().map(|i| edges[i]).collect())
    }

/// The groups of `0..count` connected by `links` where `joins` allows, each in increasing
/// order, ordered by their first member.
fn groups(count: usize, links: &[(usize, usize)], joins: impl Fn(usize, usize) -> bool) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..count).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    for &(i, j) in links {
        if joins(i, j) {
            let (a, b) = (root(&mut parent, i), root(&mut parent, j));
            parent[a.max(b)] = a.min(b);
        }
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    let mut index_of: crate::hashing::FastMap<usize, usize> = crate::hashing::FastMap::default();
    for i in 0..count {
        let r = root(&mut parent, i);
        let g = *index_of.entry(r).or_insert_with(|| {
            out.push(Vec::new());
            out.len() - 1
        });
        out[g].push(i);
    }
    out
}
