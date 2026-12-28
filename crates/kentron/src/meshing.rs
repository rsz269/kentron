//! Triangulating shapes.
//!
//! 1. Each edge is cut into a polyline, adaptively, until each chord lies within the linear
//!    deflection of the curve and turns by at most the angular deflection; faces sharing an
//!    edge share its nodes.
//! 2. Each face's boundary is mapped into its surface's parameters through the pcurves; on
//!    curved surfaces a grid of interior points is added, spaced by the surface's curvature.
//! 3. The points are triangulated (a Delaunay triangulation in parameter space scaled to
//!    the surface's metric, with the boundary segments then forced in by edge flips), and
//!    the triangles outside the face dropped.

use crate::hashing::{FastMap as HashMap, FastSet};

use crate::error::{Error, Result};
use crate::geometry::surface::Surface;
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Point, Point2, Transformable};
use crate::mesh::{Polyline, TriangleMesh};
use crate::topo::{AnyId, EdgeId, EdgeUseId, FaceId, Kind, MeshPath, Model, Ref, TypedId, VertexId};

mod display;
pub use display::{display, Display, DisplayEdge, DisplayFace};

/// How finely [`mesh_with`] triangulates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshOptions {
    /// The largest distance between the mesh and the geometry.
    pub deflection: f64,
    /// The largest turn, in radians, between neighbouring segments along a curve.
    pub angle: f64,
    /// Whether `deflection` is relative to each edge's and face's bounding-box diagonal,
    /// scaled relative to the shape's overall size and clamped to reasonable lower/upper bounds.
    pub relative: bool,
}

impl Default for MeshOptions {
    fn default() -> Self {
        Self { deflection: 1e-3, angle: 0.5, relative: false }
    }
}

/// Stores a triangle mesh on every face of `shape`, and on every edge use the mesh path of
/// its edge in that mesh (so adjacent faces' meshes match along shared edges; a seam gets
/// one path per use). The meshes deviate from the exact geometry by at most `deflection`.
/// Existing meshes that are fine enough are kept.
pub fn mesh(model: &mut Model, shape: Ref, deflection: f64) -> Result<()> {
    mesh_with(model, shape, MeshOptions { deflection, ..MeshOptions::default() })
}

/// [`mesh`] with an angular deflection too.
pub fn mesh_with(model: &mut Model, shape: Ref, options: MeshOptions) -> Result<()> {
    if !(options.deflection > 0.0) || !(options.angle > 0.0) {
        return Err(Error::InvalidInput("mesh deflections must be positive".into()));
    }
    // Meshes are kept in each entity's own coordinates: the shape unplaced and forward.
    let local = Ref::to(shape.id);
    // Each edge's and face's deflection: the same for all, or relative to each one's size.
    let deflections = options.relative.then(|| relative_deflections(model, local, options.deflection));
    let edge_options = |edge: EdgeId| match &deflections {
        Some((by_edge, _)) => MeshOptions { deflection: by_edge.get(&AnyId::from(edge)).copied().unwrap_or(options.deflection), ..options },
        None => options,
    };
    let face_options = |face: FaceId| match &deflections {
        Some((_, by_face)) => MeshOptions { deflection: by_face.get(&AnyId::from(face)).copied().unwrap_or(options.deflection), ..options },
        None => options,
    };
    // The edges' polylines, then the faces' meshes (on them), each found for all at once and
    // then stored in order.
    let edges: Vec<EdgeId> = model
        .below::<EdgeId>(shape.id)?
        .into_iter()
        .filter(|&edge| {
            let current = model.edge(edge).ok().and_then(|e| e.polyline());
            !current.is_some_and(|p| p.deflection() > 0.0 && p.deflection() <= edge_options(edge).deflection)
        })
        .collect();
    let model_now: &Model = model;
    let polylines = crate::parallel::map(&edges, |&edge| edge_polyline(model_now, edge, edge_options(edge)));
    let mut remeshed: FastSet<EdgeId> = FastSet::default();
    for (&edge, polyline) in edges.iter().zip(polylines) {
        if let Some(polyline) = polyline {
            model.set_edge_polyline(edge, Some(polyline))?;
            remeshed.insert(edge);
        }
    }
    // A mesh recording no deviation (of a plane, say) is exact. (One made for this
    // deflection or a finer one is kept too, though it came out coarser: meshing again
    // makes the same.) A face one of whose edges was cut again is meshed again on the new
    // polyline, so that the faces still meet node to node.
    let faces: Vec<FaceId> = model
        .below::<FaceId>(shape.id)?
        .into_iter()
        .filter(|&face| {
            let d = face_options(face).deflection;
            let current = model
                .face(face)
                .ok()
                .and_then(|f| f.mesh())
                .is_some_and(|m| m.deflection() <= d || m.requested().is_some_and(|r| r <= d));
            !current || model.below::<EdgeId>(face).unwrap_or_default().iter().any(|e| remeshed.contains(e))
        })
        .collect();
    let model_now: &Model = model;
    let meshes = crate::parallel::map(&faces, |&face| face_mesh(model_now, face, face_options(face)));
    for (&face, found) in faces.iter().zip(meshes) {
        if let Some((mesh, paths)) = found? {
            let d = face_options(face).deflection;
            // The mesh first: an edge use takes a mesh path only once its face has the mesh.
            model.set_face_mesh(face, Some(mesh.with_requested(d)))?;
            for (edge_use, path) in paths {
                model.set_edge_use_mesh_path(edge_use, Some(path))?;
            }
        }
    }
    Ok(())
}

/// The absolute deflections a relative `relative` asks for, per edge and per face, by the
/// sizes of their boxes and of the whole shape's ([`crate::pieces::set44::relative_deflections`]).
fn relative_deflections(model: &Model, shape: Ref, relative: f64) -> (HashMap<crate::topo::AnyId, f64>, HashMap<crate::topo::AnyId, f64>) {
    let sides = |r: Ref| {
        let b = crate::properties::tight_bounding_box(model, r);
        if b.is_empty() {
            return [0.0; 3];
        }
        let s = b.size();
        [s.x, s.y, s.z]
    };
    let edges: Vec<AnyId> = model.below::<EdgeId>(shape.id).unwrap_or_default().into_iter().map(AnyId::from).collect();
    let faces: Vec<AnyId> = model.below::<FaceId>(shape.id).unwrap_or_default().into_iter().map(AnyId::from).collect();
    let boxes = |ids: &[AnyId]| -> Vec<[f64; 3]> { crate::parallel::map(ids, |&id| sides(Ref::to(id))) };
    let (by_edge, by_face) = crate::pieces::set44::relative_deflections(relative, sides(shape), &boxes(&edges), &boxes(&faces));
    (edges.into_iter().zip(by_edge).collect(), faces.into_iter().zip(by_face).collect())
}

/// The triangles of `shape`'s faces, meshed as [`mesh_with`] does (and stored there),
/// placed and turned to face outwards, with the nodes shared between faces merged.
pub fn triangulate(model: &mut Model, shape: Ref, options: MeshOptions) -> Result<(Vec<Point>, Vec<[u32; 3]>)> {
    mesh_with(model, shape, options)?;
    let model: &Model = model;
    let mut nodes: Vec<Point> = Vec::new();
    let mut index: HashMap<[u64; 3], u32> = HashMap::default();
    let mut triangles = Vec::new();
    for face in model.refs_below(&shape, Kind::Face)? {
        let Some(id) = FaceId::from_any(face.id) else { continue };
        let Some(mesh) = model.face(id)?.mesh() else { continue };
        let placement = face.transform();
        // The mesh runs counter-clockwise about the surface's normal.
        let inward = model.outward_against_normal(&face)?;
        let ids: Vec<u32> = mesh
            .nodes()
            .iter()
            .map(|p| {
                let q = p.transformed(&placement);
                *index.entry([q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]).or_insert_with(|| {
                    nodes.push(q);
                    (nodes.len() - 1) as u32
                })
            })
            .collect();
        for t in mesh.triangles() {
            let [a, b, c] = t.map(|i| ids[i as usize]);
            if a == b || b == c || a == c {
                continue;
            }
            triangles.push(if inward { [a, c, b] } else { [a, b, c] });
        }
    }
    Ok((nodes, triangles))
}

/// An edge's polyline: parameters and points within the deflections.
fn edge_polyline(model: &Model, edge: EdgeId, options: MeshOptions) -> Option<Polyline> {
    let (curve, first, last) = crate::make::edge_curve(model, &Ref::to(edge))?;
    let params = curve_parameters(&curve, first, last, options);
    let mut points: Vec<Point> = params.iter().map(|&t| curve.point(t)).collect();
    // The ends at the vertices exactly (shared with the other edges there).
    let record = model.edge(edge).ok()?;
    points[0] = model.point(record.start()).ok()?;
    let n = points.len();
    points[n - 1] = model.point(record.end()).ok()?;
    Some(Polyline::new(points).with_parameters(params).with_deflection(options.deflection))
}

/// Parameters along a curve: subdivided until each chord is within the deflection and
/// turns by at most the angle.
fn curve_parameters(curve: &crate::geometry::curve::Curve, first: f64, last: f64, options: MeshOptions) -> Vec<f64> {
    use crate::geometry::curve::Curve;
    if let Curve::Line(_) = curve {
        return vec![first, last];
    }
    let start = 4;
    let mut params = vec![first];
    let mut stack: Vec<(f64, f64, u32)> = (0..start)
        .rev()
        .map(|i| {
            let (a, b) = (first + (last - first) * i as f64 / start as f64, first + (last - first) * (i + 1) as f64 / start as f64);
            (a, b, 0)
        })
        .collect();
    while let Some((a, b, depth)) = stack.pop() {
        let (pa, ta) = curve.d1(a);
        let (pb, tb) = curve.d1(b);
        let m = 0.5 * (a + b);
        let pm = curve.point(m);
        let chord = pa + (pb - pa) * 0.5;
        let sag = pm.distance(chord);
        let (la, lb) = (ta.length(), tb.length());
        let turn = if la > 0.0 && lb > 0.0 { (ta.dot(tb) / (la * lb)).clamp(-1.0, 1.0).acos() } else { 0.0 };
        if depth < 20 && (sag > options.deflection || turn > options.angle) {
            stack.push((m, b, depth + 1));
            stack.push((a, m, depth + 1));
        } else {
            params.push(b);
        }
    }
    params
}

/// A boundary node of a face: its (u, v) and the key of its 3D node.
#[derive(Clone, Copy)]
struct BoundaryNode {
    uv: Point2,
    key: NodeKey,
}

/// What a mesh node stands for: a node of an edge's polyline (or a vertex), or a point
/// inside the face.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum NodeKey {
    Vertex(VertexId),
    OnEdge(EdgeId, usize),
    Inside(usize),
}

/// A face's mesh and, per edge use of its loops, its mesh path; `None` for a face whose
/// boundary lacks 2D curves.
#[allow(clippy::type_complexity)]
fn face_mesh(model: &Model, id: FaceId, options: MeshOptions) -> Result<Option<(TriangleMesh, Vec<(EdgeUseId, MeshPath)>)>> {
    let record = model.face(id)?;
    let surface = record.surface().clone();
    // The boundary loops in (u, v), with their 3D nodes.
    let mut loops: Vec<Vec<BoundaryNode>> = Vec::new();
    // Per edge use, its nodes with their (u, v) on its side, in the edge's own direction.
    let mut chains: Vec<(EdgeUseId, Vec<(NodeKey, Point2)>)> = Vec::new();
    let mut points: HashMap<NodeKey, Point> = HashMap::default();
    for &l in record.loops() {
        let mut nodes: Vec<BoundaryNode> = Vec::new();
        for &c in model.loop_(l)?.uses() {
            let edge_use = model.edge_use(c)?;
            let (edge, reversed) = (edge_use.edge(), edge_use.reversed());
            let Some((pcurve, pf, pl)) = model.curve2_of(c) else { return Ok(None) };
            let e = model.edge(edge)?;
            let (va, vb) = (e.start(), e.end());
            // (parameter on the 2D curve, key, point) along the edge's direction.
            let mut along: Vec<(f64, NodeKey, Point)> = match e.polyline() {
                Some(polyline) if !e.is_degenerate() => {
                    let (ef, el) = e.range();
                    let params = polyline.parameters().expect("meshed edges have parameters");
                    let n = params.len();
                    params
                        .iter()
                        .zip(polyline.nodes())
                        .enumerate()
                        .map(|(i, (&t, &p))| {
                            // The edge's parameter mapped onto the pcurve's range.
                            let s = if el != ef { (t - ef) / (el - ef) } else { 0.0 };
                            let key = if i == 0 { NodeKey::Vertex(va) } else if i == n - 1 { NodeKey::Vertex(vb) } else { NodeKey::OnEdge(edge, i) };
                            (pf + (pl - pf) * s, key, p)
                        })
                        .collect()
                }
                _ => {
                    // A degenerate edge: its vertex all along a stretch of (u, v).
                    let p = model.point(va)?;
                    let k = 8;
                    (0..=k).map(|i| (pf + (pl - pf) * i as f64 / k as f64, NodeKey::Vertex(va), p)).collect()
                }
            };
            // In the direction the loop travels.
            if reversed {
                along.reverse();
            }
            let mut chain = Vec::with_capacity(along.len());
            for (j, &(t, key, p)) in along.iter().enumerate() {
                points.insert(key, p);
                let uv = uv_of(&surface, p, pcurve.point(t));
                chain.push((key, uv));
                // The last node starts the next use.
                if j + 1 < along.len() {
                    nodes.push(BoundaryNode { uv, key });
                }
            }
            // A mesh path runs in the edge's own direction.
            if reversed {
                chain.reverse();
            }
            chains.push((c, chain));
        }
        if nodes.len() >= 3 {
            loops.push(nodes);
        }
    }
    if loops.is_empty() {
        return Ok(None);
    }
    // Scale (u, v) to lengths on the surface.
    let (mut lo, mut hi) = (Point2::new(f64::INFINITY, f64::INFINITY), Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
    for n in loops.iter().flatten() {
        lo = Point2::new(lo.x.min(n.uv.x), lo.y.min(n.uv.y));
        hi = Point2::new(hi.x.max(n.uv.x), hi.y.max(n.uv.y));
    }
    let (mut scale, steps) = metric(&surface, lo, hi, options);
    // Triangulated in units of the grid's cells, so that the triangles keep within a cell or
    // so along the way the surface bends, however long the cells are the other way.
    if (steps.0 > 1 || steps.1 > 1) && hi.x > lo.x && hi.y > lo.y {
        scale = (steps.0 as f64 / (hi.x - lo.x), steps.1 as f64 / (hi.y - lo.y));
    }
    let scaled = |p: Point2| Point2::new(p.x * scale.0, p.y * scale.1);
    // Interior points on a grid, away from the boundary.
    let polygons: Vec<Vec<Point2>> = loops.iter().map(|l| l.iter().map(|n| scaled(n.uv)).collect()).collect();
    let index = PolygonIndex::new(&polygons);
    let mut inside: Vec<Point2> = Vec::new();
    if steps.0 > 1 || steps.1 > 1 {
        let (su, sv) = (scale.0 * (hi.x - lo.x) / steps.0 as f64, scale.1 * (hi.y - lo.y) / steps.1 as f64);
        let clearance = 0.3 * su.min(sv).max(1e-12);
        for i in 0..=steps.0 {
            for j in 0..=steps.1 {
                let uv = Point2::new(lo.x + (hi.x - lo.x) * i as f64 / steps.0 as f64, lo.y + (hi.y - lo.y) * j as f64 / steps.1 as f64);
                let q = scaled(uv);
                if index.inside(q) && index.farther_than(q, clearance) {
                    inside.push(uv);
                }
            }
        }
    }
    // The triangulation, refined where the triangles stray from a curved surface, then the
    // 3D mesh.
    let boundary_points: Vec<Point2> = polygons.iter().flatten().copied().collect();
    let boundary_3d: Vec<Point> = loops.iter().flatten().map(|n| points[&n.key]).collect();
    let mut segments = Vec::new();
    let mut offset = 0;
    for l in &loops {
        for i in 0..l.len() {
            segments.push((offset + i, offset + (i + 1) % l.len()));
        }
        offset += l.len();
    }
    let boundary_edges: FastSet<(usize, usize)> = segments.iter().flat_map(|&(a, b)| [(a, b), (b, a)]).collect();
    let curved = !matches!(surface, Surface::Plane(_));
    let unscale = |q: Point2| Point2::new(q.x / scale.0, q.y / scale.1);
    let mut triangles;
    let mut rounds = 0;
    // (Triangulated once, the points each round adds inserted.)
    let mut all = boundary_points.clone();
    all.extend(inside.iter().map(|&p| scaled(p)));
    let mut cdt = Cdt::new(&all, &segments);
    // The boundary points where the parameters are singular, as `uv_of` tells them, each
    // with whether u (else v) is the parameter left free there.
    let free: Vec<Option<bool>> = loops
        .iter()
        .flatten()
        .map(|n| {
            let (_, du, dv) = surface.d1(n.uv.x, n.uv.y);
            let singular = du.cross(dv).length() <= 1e-12 * (du.length() + dv.length()).powi(2).max(1e-300);
            singular.then(|| du.length() <= dv.length())
        })
        .collect();
    let mut inside_3d: Vec<Point> = if curved {
        inside.iter().map(|uv| surface.point(uv.x, uv.y)).collect()
    } else {
        Vec::new()
    };
    loop {
        triangles = cdt.as_ref().map_or_else(Vec::new, Cdt::triangles);
        let inside_face = triangles_inside(&triangles, &all, &index, &boundary_edges);
        let mut keep = inside_face.into_iter();
        triangles.retain(|_| keep.next().expect("one per triangle"));
        rounds += 1;
        if !curved || rounds > 8 || all.len() > 200_000 {
            break;
        }
        // Inner edges whose chords sag from the surface by more than the deflection get a
        // point at their middle.
        let point3 = |i: usize| if i < boundary_3d.len() { boundary_3d[i] } else { inside_3d[i - boundary_3d.len()] };
        let free = &free;
        let mut added: FastSet<(usize, usize)> = FastSet::default();
        let mut new_points = Vec::new();
        let mut new_points_3d = Vec::new();
        for t in &triangles {
            for k in 0..3 {
                let (a, b) = (t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3]));
                if boundary_edges.contains(&(a, b)) || !added.insert((a, b)) {
                    continue;
                }
                // From a point where the parameters are singular (a pole, an apex), the
                // side runs along the other end's parameter: there the free one is the
                // other end's, so that the middle is that of the chord in space.
                let (mut ua, mut ub) = (unscale(all[a]), unscale(all[b]));
                match (free.get(a).copied().flatten(), free.get(b).copied().flatten()) {
                    (Some(along_u), None) => ua = if along_u { Point2::new(ub.x, ua.y) } else { Point2::new(ua.x, ub.y) },
                    (None, Some(along_u)) => ub = if along_u { Point2::new(ua.x, ub.y) } else { Point2::new(ub.x, ua.y) },
                    _ => {}
                }
                let mid = Point2::new(0.5 * (ua.x + ub.x), 0.5 * (ua.y + ub.y));
                let on_surface = surface.point(mid.x, mid.y);
                let (pa, pb) = (point3(a), point3(b));
                let chord = pa + (pb - pa) * 0.5;
                // Not on (or right by) the boundary, whose nodes are shared with the
                // neighbouring faces.
                let length = all[a].distance(all[b]);
                if on_surface.distance(chord) > options.deflection && index.farther_than(scaled(mid), 0.01 * length) {
                    new_points.push(mid);
                    new_points_3d.push(on_surface);
                }
            }
        }
        if new_points.is_empty() {
            break;
        }
        let added: Vec<Point2> = new_points.iter().map(|&p| scaled(p)).collect();
        if let Some(cdt) = cdt.as_mut() {
            cdt.extend(&added);
        }
        all.extend(added);
        inside.extend(new_points);
        inside_3d.extend(new_points_3d);
    }
    let deflection = if curved { achieved_deflection(&surface, &triangles, &boundary_3d, &inside, &inside_3d, &polygons, unscale) } else { 0.0 };
    let mut keys: Vec<NodeKey> = loops.iter().flatten().map(|n| n.key).collect();
    // Each node's (u, v): where a node stands for several (both sides of a seam, a pole's
    // stretch), the first, which is the same point.
    let mut uv_of_key: HashMap<NodeKey, Point2> = HashMap::default();
    for n in loops.iter().flatten() {
        uv_of_key.entry(n.key).or_insert(n.uv);
    }
    for (k, &uv) in inside.iter().enumerate() {
        let key = NodeKey::Inside(k);
        let pt = if curved { inside_3d[k] } else { surface.point(uv.x, uv.y) };
        points.insert(key, pt);
        uv_of_key.insert(key, uv);
        keys.push(key);
    }
    let mut node_of: HashMap<NodeKey, u32> = HashMap::default();
    let mut nodes: Vec<Point> = Vec::new();
    let mut uv_nodes: Vec<Point2> = Vec::new();
    let mut index = |key: NodeKey| *node_of.entry(key).or_insert_with(|| {
        nodes.push(points[&key]);
        // (A node of a loop too short to triangulate has none: the surface's own.)
        uv_nodes.push(uv_of_key.get(&key).copied().unwrap_or_else(|| {
            let (u, v, _) = crate::geometry::extrema::nearest_on_surface(points[&key], &surface, None);
            Point2::new(u, v)
        }));
        (nodes.len() - 1) as u32
    });
    let mut kept = Vec::new();
    for [a, b, c] in triangles {
        let t = [index(keys[a]), index(keys[b]), index(keys[c])];
        if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] {
            kept.push(t);
        }
    }
    let paths = chains
        .into_iter()
        .map(|(c, chain)| {
            let (indices, points): (Vec<u32>, Vec<Point2>) = chain.into_iter().map(|(key, uv)| (index(key), uv)).unzip();
            (c, MeshPath { indices, points })
        })
        .collect();
    Ok(Some((TriangleMesh::new(nodes, kept).with_uv_nodes(uv_nodes).with_deflection(deflection), paths)))
}

/// Which of `triangles` (over `points`) lie inside `polygons`: by their middles, except that
/// a flat one (whose middle may come out either side of a boundary it lies along) goes with
/// a neighbour across a side that is not on the boundary.
fn triangles_inside(triangles: &[[usize; 3]], points: &[Point2], polygons: &PolygonIndex, boundary_edges: &FastSet<(usize, usize)>) -> Vec<bool> {
    let flat = |t: &[usize; 3]| {
        let (a, b, c) = (points[t[0]], points[t[1]], points[t[2]]);
        let longest = a.distance(b).max(b.distance(c)).max(c.distance(a));
        orient(a, b, c).abs() <= 1e-9 * longest * longest
    };
    let mut inside: Vec<Option<bool>> = triangles
        .iter()
        .map(|t| {
            (!flat(t)).then(|| {
                let c = Point2::new((points[t[0]].x + points[t[1]].x + points[t[2]].x) / 3.0, (points[t[0]].y + points[t[1]].y + points[t[2]].y) / 3.0);
                polygons.inside(c)
            })
        })
        .collect();
    if inside.iter().any(Option::is_none) {
        let mut by_side: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
        for (i, t) in triangles.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if !boundary_edges.contains(&(a, b)) {
                    by_side.entry((a.min(b), a.max(b))).or_default().push(i);
                }
            }
        }
        // (Flat triangles in a row take it from one to the next.)
        let mut changed = true;
        while changed {
            changed = false;
            for i in 0..triangles.len() {
                if inside[i].is_some() {
                    continue;
                }
                let t = triangles[i];
                let found = (0..3).find_map(|k| {
                    let (a, b) = (t[k], t[(k + 1) % 3]);
                    by_side.get(&(a.min(b), a.max(b)))?.iter().find_map(|&j| if j != i { inside[j] } else { None })
                });
                if found.is_some() {
                    inside[i] = found;
                    changed = true;
                }
            }
        }
    }
    inside
        .into_iter()
        .zip(triangles)
        .map(|(known, t)| {
            known.unwrap_or_else(|| {
                let c = Point2::new((points[t[0]].x + points[t[1]].x + points[t[2]].x) / 3.0, (points[t[0]].y + points[t[1]].y + points[t[2]].y) / 3.0);
                polygons.inside(c)
            })
        })
        .collect()
}

/// How far a face's triangles stray from its surface: the largest distance between the
/// middle of a triangle, or of one of its sides, and the surface point it stands for.
fn achieved_deflection(
    surface: &Surface,
    triangles: &[[usize; 3]],
    boundary_3d: &[Point],
    inside: &[Point2],
    inside_3d: &[Point],
    polygons: &[Vec<Point2>],
    unscale: impl Fn(Point2) -> Point2,
) -> f64 {
    let boundary_uv: Vec<Point2> = polygons.iter().flatten().map(|&q| unscale(q)).collect();
    let uv = |i: usize| if i < boundary_uv.len() { boundary_uv[i] } else { inside[i - boundary_uv.len()] };
    let point3 = |i: usize| if i < boundary_3d.len() { boundary_3d[i] } else { inside_3d[i - boundary_3d.len()] };
    let gap = |ids: &[usize]| {
        let n = ids.len() as f64;
        let mid_uv = ids.iter().fold(Point2::new(0.0, 0.0), |m, &i| Point2::new(m.x + uv(i).x / n, m.y + uv(i).y / n));
        let mid = ids.iter().fold(Point::new(0.0, 0.0, 0.0), |m, &i| { let p = point3(i); Point::new(m.x + p.x / n, m.y + p.y / n, m.z + p.z / n) });
        surface.point(mid_uv.x, mid_uv.y).distance(mid)
    };
    // (Each side once, shared by two triangles: the middle of two points is the same either
    // way round.)
    let mut sides: Vec<(usize, usize)> = triangles.iter().flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]).map(|(a, b)| (a.min(b), a.max(b))).collect();
    sides.sort_unstable();
    sides.dedup();
    let within = triangles.iter().map(|t| gap(t)).fold(0.0, f64::max);
    sides.iter().map(|&(a, b)| gap(&[a, b])).fold(within, f64::max)
}

/// The parameters of a boundary point: the surface's own (in the period of `estimate`, the
/// pcurve's), so that the boundary in (u, v) follows the edges exactly even where a pcurve
/// is parametrized otherwise than its edge; the estimate where the point has no parameters
/// of its own (a pole, an apex).
fn uv_of(surface: &Surface, p: Point, estimate: Point2) -> Point2 {
    if surface.point(estimate.x, estimate.y).distance(p) <= 1e-7 {
        return estimate;
    }
    let (u, v) = match surface.parameters(p) {
        Some(uv) => uv,
        None => {
            let (u, v, d) = crate::geometry::extrema::nearest_on_surface(p, surface, Some((estimate.x, estimate.y)));
            if d > 1e-3 {
                return estimate;
            }
            (u, v)
        }
    };
    let near = |x: f64, target: f64, period: Option<f64>| period.map_or(x, |q| x + ((target - x) / q).round() * q);
    let uv = Point2::new(near(u, estimate.x, surface.u_period()), near(v, estimate.y, surface.v_period()));
    // At a singular point u is free: the pcurve's.
    let (_, du, dv) = surface.d1(uv.x, uv.y);
    if du.cross(dv).length() <= 1e-12 * (du.length() + dv.length()).powi(2).max(1e-300) {
        return estimate;
    }
    uv
}

/// The scale of u and v to lengths on the surface (their mean speeds), and the numbers of
/// grid steps across `[lo, hi]` keeping within the deflections.
fn metric(surface: &Surface, lo: Point2, hi: Point2, options: MeshOptions) -> ((f64, f64), (usize, usize)) {
    if let Surface::Plane(_) = surface {
        return ((1.0, 1.0), (1, 1));
    }
    let n = 6;
    let (mut speed_u, mut speed_v, mut bend_u, mut bend_v, mut count) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0);
    let (mut turn_u, mut turn_v) = (0.0f64, 0.0f64);
    for i in 0..=n {
        for j in 0..=n {
            let (u, v) = (lo.x + (hi.x - lo.x) * i as f64 / n as f64, lo.y + (hi.y - lo.y) * j as f64 / n as f64);
            let d = surface.d2(u, v);
            let (lu, lv) = (d.du.length(), d.dv.length());
            speed_u += lu;
            speed_v += lv;
            count += 1.0;
            // Bending: the second derivatives across the tangent plane.
            let normal = d.du.cross(d.dv);
            let nl = normal.length();
            if nl > 0.0 {
                let nn = normal * (1.0 / nl);
                bend_u = bend_u.max(d.duu.dot(nn).abs());
                bend_v = bend_v.max(d.dvv.dot(nn).abs());
                if lu > 0.0 {
                    turn_u = turn_u.max(d.duu.dot(nn).abs() / lu);
                }
                if lv > 0.0 {
                    turn_v = turn_v.max(d.dvv.dot(nn).abs() / lv);
                }
            }
        }
    }
    let (su, sv) = ((speed_u / count).max(1e-12), (speed_v / count).max(1e-12));
    // A step h along u deviates by about bend h² / 8 and turns by turn·h.
    let step = |bend: f64, turn: f64, span: f64| -> usize {
        if span <= 0.0 || (bend <= 1e-12 && turn <= 1e-12) {
            return 1;
        }
        let by_sag = if bend > 0.0 { (8.0 * options.deflection / bend).sqrt() } else { f64::INFINITY };
        let by_turn = if turn > 0.0 { options.angle / turn } else { f64::INFINITY };
        ((span / by_sag.min(by_turn)).ceil() as usize).clamp(1, 400)
    };
    let (mut nu, mut nv) = (step(bend_u, turn_u, hi.x - lo.x), step(bend_v, turn_v, hi.y - lo.y));
    // A grid of a single step one way has no inner points (its ends lie on the boundary),
    // and the triangles would then span the face from side to side: at least one middle row.
    if nu > 1 {
        nv = nv.max(2);
    }
    if nv > 1 {
        nu = nu.max(2);
    }
    ((su, sv), (nu, nv))
}

/// A face's boundary polygons with their segments bucketed in a grid of cells: for the
/// even-odd rule, each row's segments across its heights; for distances, each cell's
/// segments whose boxes meet it. The same answers as [`inside_polygons`] and
/// [`distance_to_polygons`] give, from the segments that can matter (a large face's boundary
/// has thousands, and as many points are placed against it).
struct PolygonIndex {
    segments: Vec<(Point2, Point2)>,
    /// The segments as `[u, v]` pairs.
    uv_segments: Vec<([f64; 2], [f64; 2])>,
    lo: Point2,
    cell: (f64, f64),
    n: usize,
    /// Row `r`'s segments: `rows[r]`; cell `(i, j)`'s: `cells[j * n + i]`.
    rows: Vec<Vec<u32>>,
    cells: Vec<Vec<u32>>,
}

impl PolygonIndex {
    fn new(polygons: &[Vec<Point2>]) -> PolygonIndex {
        let segments: Vec<(Point2, Point2)> = polygons
            .iter()
            .flat_map(|poly| {
                let n = poly.len();
                (0..n).map(move |i| (poly[i], poly[(i + 1) % n]))
            })
            .collect();
        let (mut lo, mut hi) = (Point2::new(f64::INFINITY, f64::INFINITY), Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
        for &(a, _) in &segments {
            lo = Point2::new(lo.x.min(a.x), lo.y.min(a.y));
            hi = Point2::new(hi.x.max(a.x), hi.y.max(a.y));
        }
        let n = ((segments.len() as f64).sqrt() * 0.5).ceil().clamp(1.0, 512.0) as usize;
        let extent = (hi.x - lo.x).max(hi.y - lo.y);
        let size = |w: f64| if w > 0.0 { w / n as f64 } else { extent.max(1.0) };
        let cell = (size(hi.x - lo.x), size(hi.y - lo.y));
        let uv_segments = segments.iter().map(|(a, b)| ([a.x, a.y], [b.x, b.y])).collect();
        let mut index = PolygonIndex { segments, uv_segments, lo, cell, n, rows: vec![Vec::new(); n], cells: vec![Vec::new(); n * n] };
        if !(lo.x.is_finite() && lo.y.is_finite() && hi.x.is_finite() && hi.y.is_finite()) {
            // (Every segment in every row and cell: the brute answer.)
            for k in 0..index.segments.len() as u32 {
                index.rows.iter_mut().for_each(|r| r.push(k));
                index.cells.iter_mut().for_each(|c| c.push(k));
            }
            return index;
        }
        for k in 0..index.segments.len() {
            let (a, b) = index.segments[k];
            let (i0, i1) = (index.column(a.x.min(b.x)), index.column(a.x.max(b.x)));
            let (j0, j1) = (index.row(a.y.min(b.y)), index.row(a.y.max(b.y)));
            for j in j0..=j1 {
                index.rows[j].push(k as u32);
                for i in i0..=i1 {
                    index.cells[j * n + i].push(k as u32);
                }
            }
        }
        index
    }

    fn column(&self, x: f64) -> usize {
        let c = ((x - self.lo.x) / self.cell.0).floor();
        if c.is_nan() { 0 } else { c.clamp(0.0, (self.n - 1) as f64) as usize }
    }

    fn row(&self, y: f64) -> usize {
        let r = ((y - self.lo.y) / self.cell.1).floor();
        if r.is_nan() { 0 } else { r.clamp(0.0, (self.n - 1) as f64) as usize }
    }

    /// [`inside_polygons`]: the segments a horizontal line through `p` can cross are those
    /// whose heights span its, all in its row.
    fn inside(&self, p: Point2) -> bool {
        crate::pieces::set3::inside_listed(&self.uv_segments, &self.rows[self.row(p.y)], [p.x, p.y])
    }

    /// Whether [`distance_to_polygons`] is more than `d`: no segment within `d`, of those in
    /// the cells meeting the square `p ± d` (widened a little for rounding).
    fn farther_than(&self, p: Point2, d: f64) -> bool {
        let margin = 1e-9 * (self.cell.0.max(self.cell.1) * self.n as f64 + p.x.abs() + p.y.abs() + d.abs());
        let r = d + margin;
        let (i0, i1) = (self.column(p.x - r), self.column(p.x + r));
        let (j0, j1) = (self.row(p.y - r), self.row(p.y + r));
        for j in j0..=j1 {
            for i in i0..=i1 {
                for &k in &self.cells[j * self.n + i] {
                    let (a, b) = self.segments[k as usize];
                    let ab = b - a;
                    let len2 = ab.dot(ab);
                    let t = if len2 > 0.0 { ((p - a).dot(ab) / len2).clamp(0.0, 1.0) } else { 0.0 };
                    if p.distance(a + ab * t) <= d {
                        return false;
                    }
                }
            }
        }
        true
    }
}

fn distance_to_polygons(polygons: &[Vec<Point2>], p: Point2) -> f64 {
    let mut best = f64::INFINITY;
    for poly in polygons {
        let n = poly.len();
        for i in 0..n {
            let (a, b) = (poly[i], poly[(i + 1) % n]);
            let ab = b - a;
            let len2 = ab.dot(ab);
            let t = if len2 > 0.0 { ((p - a).dot(ab) / len2).clamp(0.0, 1.0) } else { 0.0 };
            best = best.min(p.distance(a + ab * t));
        }
    }
    best
}

// --- constrained Delaunay triangulation -------------------------------------------------

/// Twice the signed area of `abc` (positive counter-clockwise).
fn orient(a: Point2, b: Point2, c: Point2) -> f64 {
    (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)
}

/// True if `d` lies inside the circumcircle of the counter-clockwise triangle `abc`.
fn in_circle(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    crate::pieces::set3::in_circle([a.x, a.y], [b.x, b.y], [c.x, c.y], [d.x, d.y])
}

/// Triangles (counter-clockwise) over `points` containing every segment (as an edge, or a
/// chain of edges through points lying on it). Coincident points are triangulated once.
#[cfg(test)]
fn constrained_delaunay(points: &[Point2], segments: &[(usize, usize)]) -> Vec<[usize; 3]> {
    Cdt::new(points, segments).map_or_else(Vec::new, |cdt| cdt.triangles())
}

/// A constrained Delaunay triangulation of points (by their indices as given, coincident
/// ones made one), to which points can be added: within the segments it contains, which
/// later points do not undo.
struct Cdt {
    tris: Triangulation,
    /// Points given so far (the triangulation's own indices of the first `n`, then after the
    /// super triangle's three).
    n: usize,
    count: usize,
    same: Vec<usize>,
    grid: HashMap<(i64, i64), Vec<usize>>,
    eps: f64,
    cell: f64,
}

impl Cdt {
    fn new(points: &[Point2], segments: &[(usize, usize)]) -> Option<Self> {
        let n = points.len();
        if n < 3 {
            return None;
        }
        let (mut lo, mut hi) = (points[0], points[0]);
        for p in points {
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
        let size = (hi.x - lo.x).max(hi.y - lo.y).max(1e-12);
        let eps = 1e-12 * size;
        let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
        let mut pts: Vec<Point2> = points.to_vec();
        // A super triangle.
        pts.push(Point2::new(mid.x - 20.0 * size, mid.y - 10.0 * size));
        pts.push(Point2::new(mid.x + 20.0 * size, mid.y - 10.0 * size));
        pts.push(Point2::new(mid.x, mid.y + 20.0 * size));
        let mut tris = Triangulation::new(pts, [n, n + 1, n + 2]);
        tris.reserve(n);
        let mut grid = HashMap::default();
        grid.reserve(n);
        let mut cdt = Cdt { tris, n, count: 0, same: Vec::with_capacity(n), grid, eps, cell: (size * 1e-9).max(1e-300) };
        for i in 0..n {
            cdt.place(i);
        }
        for &(a, b) in segments {
            let (a, b) = (cdt.same[a], cdt.same[b]);
            if a != b {
                cdt.tris.force_edge(a, b, eps);
            }
        }
        Some(cdt)
    }

    /// The triangulation's index of the next point given.
    fn own(&self, k: usize) -> usize {
        if k < self.n { k } else { k + 3 }
    }

    /// Inserts the point at the triangulation's index `i` (the next given), unless it
    /// coincides with one there already.
    fn place(&mut self, i: usize) {
        let p = self.tris.pts[i];
        let key = ((p.x / self.cell).round() as i64, (p.y / self.cell).round() as i64);
        let mut found = None;
        'search: for dx in -1..=1 {
            for dy in -1..=1 {
                if let Some(list) = self.grid.get(&(key.0 + dx, key.1 + dy)) {
                    for &j in list {
                        if self.tris.pts[j].distance(p) <= self.eps {
                            found = Some(j);
                            break 'search;
                        }
                    }
                }
            }
        }
        self.count += 1;
        match found {
            Some(j) => self.same.push(j),
            None => {
                self.same.push(i);
                self.grid.entry(key).or_default().push(i);
                self.tris.insert(i);
            }
        }
    }

    /// Adds points, given after those so far.
    fn extend(&mut self, points: &[Point2]) {
        self.tris.reserve(points.len());
        self.grid.reserve(points.len());
        self.same.reserve(points.len());
        for &p in points {
            let i = self.own(self.count);
            debug_assert_eq!(i, self.tris.pts.len());
            self.tris.pts.push(p);
            self.place(i);
        }
    }

    /// The triangles, by the points' indices as given.
    fn triangles(&self) -> Vec<[usize; 3]> {
        let n = self.n;
        let given = |v: usize| if v < n { Some(v) } else if v >= n + 3 { Some(v - 3) } else { None };
        self.tris.live().filter_map(|t| Some([given(t[0])?, given(t[1])?, given(t[2])?])).collect()
    }
}

/// A triangulation kept as triangles and flat per-edge neighbor indices (`NONE` on outer boundary).
const NONE: u32 = u32::MAX;

struct Triangulation {
    pts: Vec<Point2>,
    tris: Vec<Option<[usize; 3]>>,
    /// `neighbors[i][e]` is the live triangle sharing edge `(t[e], t[(e + 1) % 3])` in reverse,
    /// or `NONE` if none.
    neighbors: Vec<[u32; 3]>,
    free: Vec<usize>,
    last: usize,
    /// Edges made to contain the segments (either way round, as `(min, max)`), which later
    /// insertions do not cross.
    constrained: FastSet<(usize, usize)>,
    /// Reusable scratch buffers for `insert` (zero per-point heap allocations).
    bad_buf: Vec<usize>,
    /// Cavity boundary directed edges `(a, b)` together with the outside neighbor across `(b, a)`.
    boundary_buf: Vec<(usize, usize, u32)>,
    /// Newly created fan triangles `(a, b, tri_idx)` for linking internal spoke edges.
    new_tris_buf: Vec<(usize, usize, u32)>,
    seen_stamp: Vec<u32>,
    stamp: u32,
}

impl Triangulation {
    fn new(pts: Vec<Point2>, first: [usize; 3]) -> Self {
        let mut t = Triangulation {
            pts,
            tris: Vec::new(),
            neighbors: Vec::new(),
            free: Vec::new(),
            last: 0,
            constrained: FastSet::default(),
            bad_buf: Vec::new(),
            boundary_buf: Vec::new(),
            new_tris_buf: Vec::new(),
            seen_stamp: Vec::new(),
            stamp: 0,
        };
        t.alloc_tri(first, [NONE; 3]);
        t
    }

    /// Room for `points` more points' triangles (about two per point).
    fn reserve(&mut self, points: usize) {
        self.tris.reserve(2 * points);
        self.neighbors.reserve(2 * points);
    }

    #[inline]
    fn alloc_tri(&mut self, t: [usize; 3], nbrs: [u32; 3]) -> usize {
        let i = if let Some(slot) = self.free.pop() {
            self.tris[slot] = Some(t);
            self.neighbors[slot] = nbrs;
            slot
        } else {
            let slot = self.tris.len();
            self.tris.push(Some(t));
            self.neighbors.push(nbrs);
            slot
        };
        self.last = i;
        i
    }

    #[inline]
    fn free_tri(&mut self, i: usize) {
        self.tris[i] = None;
        self.neighbors[i] = [NONE; 3];
        self.free.push(i);
    }

    /// Updates `tri`'s neighbor pointer that points to `old` (or shares edge `(b, a)`) to `new`.
    #[inline]
    fn set_neighbor_edge(&mut self, tri: u32, b: usize, a: usize, new: u32) {
        if tri == NONE {
            return;
        }
        let ti = tri as usize;
        if let Some(t) = self.tris[ti] {
            for e in 0..3 {
                if t[e] == b && t[(e + 1) % 3] == a {
                    self.neighbors[ti][e] = new;
                    return;
                }
            }
        }
    }

    /// Finds the live triangle and edge slot `e` with `(t[e], t[(e + 1) % 3]) == (u, v)`.
    fn find_directed_edge(&self, u: usize, v: usize) -> Option<(usize, usize)> {
        for (i, slot) in self.tris.iter().enumerate() {
            if let Some(t) = *slot {
                for e in 0..3 {
                    if t[e] == u && t[(e + 1) % 3] == v {
                        return Some((i, e));
                    }
                }
            }
        }
        None
    }

    fn has_edge(&self, a: usize, b: usize) -> bool {
        for slot in &self.tris {
            if let Some(t) = *slot {
                for e in 0..3 {
                    let (u, v) = (t[e], t[(e + 1) % 3]);
                    if (u == a && v == b) || (u == b && v == a) {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn live(&self) -> impl Iterator<Item = [usize; 3]> + '_ {
        self.tris.iter().flatten().copied()
    }

    /// The triangle containing `p`, by walking from the last one made.
    fn locate(&self, p: Point2) -> Option<usize> {
        let mut i = if self.tris[self.last].is_some() { self.last } else { self.tris.iter().position(Option::is_some)? };
        for _ in 0..self.tris.len() + 10 {
            let t = self.tris[i]?;
            let mut moved = false;
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if orient(self.pts[a], self.pts[b], p) < 0.0 {
                    let j = self.neighbors[i][k];
                    if j != NONE {
                        i = j as usize;
                        moved = true;
                        break;
                    }
                }
            }
            if !moved {
                return Some(i);
            }
        }
        // Walking failed (degenerate configurations): search them all. (A point on a side two
        // triangles share, as along a straight run of the boundary, may by rounding lie a hair
        // outside each of the two: then the one it is least outside of, by its distance from
        // their sides. Left out, it would leave a hole where the boundary turns at it.)
        let outside = |t: &[usize; 3]| {
            (0..3)
                .map(|k| {
                    let (a, b) = (self.pts[t[k]], self.pts[t[(k + 1) % 3]]);
                    -orient(a, b, p) / a.distance(b).max(1e-300)
                })
                .fold(0.0, f64::max)
        };
        (0..self.tris.len())
            .filter_map(|i| Some((i, outside(self.tris[i].as_ref()?))))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(i, _)| i)
    }

    /// Bowyer-Watson insertion of point `p`.
    fn insert(&mut self, p: usize) {
        let Some(start) = self.locate(self.pts[p]) else { return };
        if self.seen_stamp.len() < self.tris.len() {
            self.seen_stamp.resize(self.tris.len(), 0);
        }
        if self.stamp >= u32::MAX - 2 {
            self.seen_stamp.fill(0);
            self.stamp = 0;
        }
        let visited_mark = self.stamp + 1;
        let bad_mark = self.stamp + 2;
        self.stamp = bad_mark;
        // The cavity: triangles whose circumcircle holds the point, grown from the one
        // containing it.
        self.bad_buf.clear();
        self.bad_buf.push(start);
        self.seen_stamp[start] = bad_mark;
        let has_constrained = !self.constrained.is_empty();
        let mut k = 0;
        while k < self.bad_buf.len() {
            let tri_idx = self.bad_buf[k];
            let t = self.tris[tri_idx].expect("live");
            let nbrs = self.neighbors[tri_idx];
            for e in 0..3 {
                let j = nbrs[e];
                if j == NONE {
                    continue;
                }
                if has_constrained {
                    let (a, b) = (t[e], t[(e + 1) % 3]);
                    if self.constrained.contains(&(a.min(b), a.max(b))) {
                        continue;
                    }
                }
                let ju = j as usize;
                if self.seen_stamp[ju] < visited_mark {
                    self.seen_stamp[ju] = visited_mark;
                    let u = self.tris[ju].expect("live");
                    if in_circle(self.pts[u[0]], self.pts[u[1]], self.pts[u[2]], self.pts[p]) {
                        self.seen_stamp[ju] = bad_mark;
                        self.bad_buf.push(ju);
                    }
                }
            }
            k += 1;
        }
        self.boundary_buf.clear();
        for idx in 0..self.bad_buf.len() {
            let tri_idx = self.bad_buf[idx];
            let t = self.tris[tri_idx].expect("live");
            let nbrs = self.neighbors[tri_idx];
            for e in 0..3 {
                let j = nbrs[e];
                let interior = j != NONE && self.seen_stamp[j as usize] == bad_mark;
                if !interior {
                    self.boundary_buf.push((t[e], t[(e + 1) % 3], j));
                }
            }
        }
        for idx in 0..self.bad_buf.len() {
            let i = self.bad_buf[idx];
            self.free_tri(i);
        }
        self.new_tris_buf.clear();
        for idx in 0..self.boundary_buf.len() {
            let (a, b, outer) = self.boundary_buf[idx];
            let ni = self.alloc_tri([a, b, p], [outer, NONE, NONE]) as u32;
            self.set_neighbor_edge(outer, b, a, ni);
            self.new_tris_buf.push((a, b, ni));
        }
        // Link spoke edges `(b, p)` of triangle `i` with `(p, a)` of triangle `j` where `b_i == a_j`.
        let m = self.new_tris_buf.len();
        for i in 0..m {
            let (_, bi, ni) = self.new_tris_buf[i];
            for j in 0..m {
                let (aj, _, nj) = self.new_tris_buf[j];
                if bi == aj {
                    self.neighbors[ni as usize][1] = nj;
                    self.neighbors[nj as usize][2] = ni;
                    break;
                }
            }
        }
    }

    /// Makes `a`-`b` an edge, flipping the edges crossing it; through points lying on the
    /// segment it is forced piecewise.
    fn force_edge(&mut self, a: usize, b: usize, eps: f64) {
        let mut pending = vec![(a, b)];
        let mut guard = 0;
        while let Some((a, b)) = pending.pop() {
            guard += 1;
            if guard > 10_000 {
                return;
            }
            if self.has_edge(a, b) {
                self.constrained.insert((a.min(b), a.max(b)));
                continue;
            }
            let (pa, pb) = (self.pts[a], self.pts[b]);
            let length = pa.distance(pb);
            // A point on the segment splits it.
            let on = self.tris.iter().flatten().flatten().copied().filter(|&v| v != a && v != b).find(|&v| {
                let pv = self.pts[v];
                let t = (pv - pa).dot(pb - pa) / (length * length);
                t > 0.0 && t < 1.0 && orient(pa, pb, pv).abs() / length <= eps.max(1e-9 * length)
            });
            if let Some(v) = on {
                pending.push((v, b));
                pending.push((a, v));
                continue;
            }
            // Sloan's method: the edges crossing the segment are flipped in turn (those whose
            // quadrilateral is not convex wait for their neighbours), new edges still
            // crossing it going back in the queue.
            let mut queue: std::collections::VecDeque<(usize, usize)> = self
                .tris
                .iter()
                .flatten()
                .flat_map(|t| (0..3).map(move |k| (t[k], t[(k + 1) % 3])))
                .filter(|&(u, v)| u < v && u != a && u != b && v != a && v != b)
                .filter(|&(u, v)| self.crosses(u, v, a, b))
                .collect();
            let mut budget = 50 * (queue.len() + 10);
            while let Some((u, v)) = queue.pop_front() {
                budget -= 1;
                if budget == 0 {
                    break;
                }
                match self.flip(u, v) {
                    Some((w, x)) => {
                        if w != a && w != b && x != a && x != b && self.crosses(w, x, a, b) {
                            queue.push_back((w, x));
                        }
                    }
                    None if self.has_edge(u, v) => queue.push_back((u, v)),
                    None => {}
                }
            }
            if self.has_edge(a, b) {
                self.constrained.insert((a.min(b), a.max(b)));
            }
        }
    }

    fn crosses(&self, u: usize, v: usize, a: usize, b: usize) -> bool {
        let (pu, pv, pa, pb) = (self.pts[u], self.pts[v], self.pts[a], self.pts[b]);
        orient(pa, pb, pu) * orient(pa, pb, pv) < 0.0 && orient(pu, pv, pa) * orient(pu, pv, pb) < 0.0
    }

    /// Flips edge `u`-`v` (either way round) if the two triangles beside it make a convex
    /// quadrilateral; the new edge.
    fn flip(&mut self, u: usize, v: usize) -> Option<(usize, usize)> {
        let (i, e1) = self.find_directed_edge(u, v)?;
        let j_u32 = self.neighbors[i][e1];
        if j_u32 == NONE {
            return None;
        }
        let j = j_u32 as usize;
        let t1 = self.tris[i]?;
        let t2 = self.tris[j]?;
        let e2 = (0..3).find(|&e| t2[e] == v && t2[(e + 1) % 3] == u)?;
        let w = t1[(e1 + 2) % 3];
        let x = t2[(e2 + 2) % 3];
        // t1 = (u, v, w) counter-clockwise, t2 = (v, u, x).
        let (pu, pv, pw, px) = (self.pts[u], self.pts[v], self.pts[w], self.pts[x]);
        if orient(pw, px, pv) <= 0.0 || orient(px, pw, pu) <= 0.0 {
            return None;
        }
        let n_vw = self.neighbors[i][(e1 + 1) % 3];
        let n_wu = self.neighbors[i][(e1 + 2) % 3];
        let n_ux = self.neighbors[j][(e2 + 1) % 3];
        let n_xv = self.neighbors[j][(e2 + 2) % 3];
        // Replace i in-place with [w, x, v] (edges w->x: j, x->v: n_xv, v->w: n_vw)
        // and j in-place with [x, w, u] (edges x->w: i, w->u: n_wu, u->x: n_ux).
        self.tris[i] = Some([w, x, v]);
        self.neighbors[i] = [j as u32, n_xv, n_vw];
        self.tris[j] = Some([x, w, u]);
        self.neighbors[j] = [i as u32, n_wu, n_ux];
        self.set_neighbor_edge(n_xv, v, x, i as u32);
        self.set_neighbor_edge(n_wu, u, w, j as u32);
        self.last = i;
        Some((w.min(x), w.max(x)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives::{Cuboid, Cylinder, Sphere};
    use crate::properties;

    fn area_and_volume(nodes: &[Point], triangles: &[[u32; 3]]) -> (f64, f64) {
        let (mut area, mut volume) = (0.0, 0.0);
        for t in triangles {
            let [a, b, c] = t.map(|i| nodes[i as usize]);
            let (ab, ac) = (b - a, c - a);
            area += 0.5 * ab.cross(ac).length();
            volume += (a - Point::ORIGIN).dot((b - Point::ORIGIN).cross(c - Point::ORIGIN)) / 6.0;
        }
        (area, volume)
    }

    /// Closed: every undirected edge used twice, once each way.
    fn closed(triangles: &[[u32; 3]]) -> bool {
        let mut count: HashMap<(u32, u32), i32> = HashMap::default();
        for t in triangles {
            for k in 0..3 {
                *count.entry((t[k], t[(k + 1) % 3])).or_default() += 1;
            }
        }
        count.iter().all(|(&(a, b), &n)| n == 1 && count.get(&(b, a)) == Some(&1))
    }

    /// A point on the line between two others, a side two triangles share when it comes: by
    /// rounding on the outer side of it seen from either triangle, it was found in neither
    /// and left out.
    #[test]
    fn a_point_on_a_side_by_rounding_outside_both_its_triangles() {
        let points = [
            Point2::new(-5.381091271062467, 4.1125064659550645),
            Point2::new(5.174334944020569, -4.3697952568872775),
            Point2::new(5.777616800502569, 1.7583065825485737),
            Point2::new(2.9413405014623444, 2.3566878010270855),
            Point2::new(3.295590476336041, 1.8288096536643228),
        ];
        let segments: Vec<(usize, usize)> = (0..5).map(|i| (i, (i + 1) % 5)).collect();
        let triangles = constrained_delaunay(&points, &segments);
        for (a, b) in segments {
            let sides = triangles.iter().flat_map(|t| (0..3).map(move |k| (t[k], t[(k + 1) % 3])));
            assert!(sides.into_iter().any(|side| side == (a, b) || side == (b, a)), "{a}-{b} is no side of {triangles:?}");
        }
    }

    #[test]
    fn a_box_is_twelve_triangles() {
        let mut model = Model::new();
        let b = Cuboid::new(1.0, 2.0, 3.0).build(&mut model).unwrap();
        let (nodes, triangles) = triangulate(&mut model, b, MeshOptions::default()).unwrap();
        assert_eq!((nodes.len(), triangles.len()), (8, 12));
        assert!(closed(&triangles));
        let (area, volume) = area_and_volume(&nodes, &triangles);
        assert!((area - 22.0).abs() < 1e-12 && (volume - 6.0).abs() < 1e-12);
    }

    #[test]
    fn curved_solids_mesh_closed_and_close() {
        let mut model = Model::new();
        for (shape, deflection) in [
            (Cylinder::new(2.0, 3.0).build(&mut model).unwrap(), 1e-3),
            (Sphere::new(1.5).build(&mut model).unwrap(), 1e-3),
        ] {
            let (nodes, triangles) = triangulate(&mut model, shape, MeshOptions { deflection, angle: 0.3, relative: false }).unwrap();
            assert!(closed(&triangles), "not closed");
            let (_, volume) = area_and_volume(&nodes, &triangles);
            let exact = properties::volume(&model, shape).mass;
            assert!((volume - exact).abs() < 0.01 * exact, "volume {volume} against {exact}");
            assert!(volume < exact + 1e-9, "an inscribed mesh is smaller");
        }
    }

    #[test]
    fn a_tall_cylinder_keeps_within_the_deflection_and_records_it() {
        let mut model = Model::new();
        let cylinder = Cylinder::new(4.0, 6.0).build(&mut model).unwrap();
        mesh_with(&mut model, cylinder, MeshOptions { deflection: 0.02, angle: 0.2, relative: false }).unwrap();
        for face in model.below::<FaceId>(cylinder.id).unwrap() {
            let record = model.face(face).unwrap();
            let mesh = record.mesh().unwrap();
            let Surface::Cylinder(_) = record.surface() else {
                assert_eq!(mesh.deflection(), 0.0, "a plane's mesh is exact");
                continue;
            };
            // Every side's middle lies within the deflection of the radius.
            let nodes = mesh.nodes();
            let mut worst = 0.0f64;
            for t in mesh.triangles() {
                for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                    let (p, q) = (nodes[a as usize], nodes[b as usize]);
                    worst = worst.max(4.0 - (0.5 * (p.x + q.x)).hypot(0.5 * (p.y + q.y)));
                }
            }
            assert!(worst <= 0.02, "sags by {worst}");
            assert!(mesh.deflection() > 0.0 && mesh.deflection() <= 0.02 && mesh.deflection() >= worst - 1e-12);
        }
    }

    /// With a relative deflection every face is meshed for its own size: the same model ten
    /// times as large gets the same triangles, a small box beside a large one a finer mesh than
    /// it, and halving the fraction halves what is asked for.
    #[test]
    fn deflections_relative_to_size() {
        let requested = |scale: f64, relative: f64| -> (Vec<f64>, usize) {
            let mut model = Model::new();
            let large = Cylinder::new(10.0 * scale, 8.0 * scale).build(&mut model).unwrap();
            let small = Cylinder::new(1.0 * scale, 0.8 * scale).build(&mut model).unwrap();
            let both = model.add_compound(&[large, small]).unwrap();
            let both = Ref::to(both);
            mesh_with(&mut model, both, MeshOptions { deflection: relative, angle: 3.0, relative: true }).unwrap();
            let meshes: Vec<_> = model.below::<FaceId>(both.id).unwrap().into_iter().map(|f| model.face(f).unwrap().mesh().unwrap().clone()).collect();
            (meshes.iter().map(|m| m.requested().unwrap()).collect(), meshes.iter().map(|m| m.triangles().len()).sum())
        };
        let (one, triangles) = requested(1.0, 1e-3);
        let (ten, same) = requested(10.0, 1e-3);
        let (half, more) = requested(1.0, 5e-4);
        assert_eq!(triangles, same);
        assert!(more > triangles);
        assert_eq!(one.len(), 6);
        for i in 0..6 {
            assert!((ten[i] - 10.0 * one[i]).abs() < 1e-9 * ten[i] && (half[i] - 0.5 * one[i]).abs() < 1e-9 * one[i]);
        }
        for (large, small) in one[..3].iter().zip(&one[3..]) {
            assert!((small - 0.1 * large).abs() < 1e-9 * large, "{small} beside {large}");
        }
    }

}
