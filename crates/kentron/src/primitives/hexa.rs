//! Task 2: a solid with (up to) six planar faces from the eight corners of a box.
//!
//! Steps: merge corners closer than `LINEAR` into vertices; write each face's corners as a
//! cycle (a fixed table, consistent so that every box edge is run once each way); drop
//! repeated vertices from the cycles and faces left with fewer than three; decide outward
//! from the sign of the enclosed volume; build vertices, edges and faces.

use std::collections::BTreeMap;

use crate::geometry::curve::{Curve, Line};
use crate::math::{Direction, Frame, Point, Vector};
use crate::topo::{Model, Ref, VertexId};

use super::faces::{finite, planar_face, solid_of, EdgeInfo};
use crate::tolerance::LINEAR;
use crate::{Error, Result};

/// Faces in shell order, as (axis, side): axis 0 = X, 1 = Y, 2 = Z (the bit of the corner
/// index), side 0 = low, 1 = high. Base (Z low), top (Z high), then the four sides in the
/// order of their outward directions turning about +Z: +X, +Y, −X, −Y. See NOTES.md.
const FACES: [(usize, usize); 6] = [(2, 0), (2, 1), (0, 1), (1, 1), (0, 0), (1, 0)];

/// The corner indices of a face, in a cycle that runs counter-clockwise about the face's
/// outward direction for corners laid out as a right-handed box (low < high on every
/// axis). With b, c the two other axes in cyclic order after `axis` (so b × c = axis), the
/// high face runs (b, c) = (0,0), (1,0), (1,1), (0,1) and the low face the opposite way.
fn face_corners(axis: usize, side: usize) -> [usize; 4] {
    let b = (axis + 1) % 3;
    let c = (axis + 2) % 3;
    let order: [(usize, usize); 4] =
        if side == 1 { [(0, 0), (1, 0), (1, 1), (0, 1)] } else { [(0, 0), (0, 1), (1, 1), (1, 0)] };
    order.map(|(i, j)| (side << axis) | (i << b) | (j << c))
}

/// Twice the vector area of the polygon `pts` (fan from the first point).
fn area_vector(pts: &[Point]) -> Vector {
    let mut n = Vector::ZERO;
    for i in 1..pts.len().saturating_sub(1) {
        n = n + (pts[i] - pts[0]).cross(pts[i + 1] - pts[0]);
    }
    n
}

pub(crate) fn build(model: &mut Model, frame: &Frame, corners: [Point; 8]) -> Result<Ref> {
    // Outward is worked out from the corners alone; the frame is not needed.
    let _ = frame;
    if !corners.iter().all(|&p| finite(p)) {
        return Err(Error::InvalidInput("corner coordinates must be finite".into()));
    }

    // 1. Vertices: a corner joins the first earlier vertex closer than LINEAR.
    let mut points: Vec<Point> = Vec::new();
    let mut vertex_of = [0usize; 8];
    for (i, &p) in corners.iter().enumerate() {
        vertex_of[i] = match points.iter().position(|q| q.distance(p) < LINEAR) {
            Some(k) => k,
            None => {
                points.push(p);
                points.len() - 1
            }
        };
    }

    // 2. Face cycles of vertex numbers, repeated vertices removed; faces with fewer than
    //    three vertices dropped.
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    for &(axis, side) in &FACES {
        let mut cyc: Vec<usize> = Vec::with_capacity(4);
        for n in face_corners(axis, side) {
            let v = vertex_of[n];
            if cyc.last() != Some(&v) {
                cyc.push(v);
            }
        }
        while cyc.len() > 1 && cyc.first() == cyc.last() {
            cyc.pop();
        }
        if cyc.len() < 3 {
            continue;
        }
        let mut sorted = cyc.clone();
        sorted.sort_unstable();
        sorted.dedup();
        if sorted.len() != cyc.len() {
            return Err(Error::InvalidInput(format!(
                "face (axis {axis}, side {side}) has two opposite corners in one place"
            )));
        }
        cycles.push(cyc);
    }
    if cycles.len() < 4 {
        return Err(Error::InvalidInput("the corners bound no volume".into()));
    }

    // 3. Every edge must be run once each way by the cycles (true by construction for
    //    any merging of corners; checked so that bad input cannot give a broken shell).
    let mut runs: BTreeMap<(usize, usize), [u32; 2]> = BTreeMap::new();
    for cyc in &cycles {
        for i in 0..cyc.len() {
            let (a, b) = (cyc[i], cyc[(i + 1) % cyc.len()]);
            let entry = runs.entry((a.min(b), a.max(b))).or_insert([0, 0]);
            entry[usize::from(a > b)] += 1;
        }
    }
    if runs.values().any(|r| *r != [1, 1]) {
        return Err(Error::InvalidInput("the corners do not bound a closed hexahedron".into()));
    }

    // 4. Outward: the cycles are consistent with each other, so the sign of the volume
    //    they enclose says whether all of them turn about the outward side or all about the
    //    inward one. Volume by the divergence theorem, relative to the centroid.
    let centroid = {
        let s = points.iter().fold(Vector::ZERO, |s, p| s + (*p - Point::ORIGIN));
        Point::ORIGIN + s * (1.0 / points.len() as f64)
    };
    let mut six_volume = 0.0;
    let mut max_area: f64 = 0.0;
    for cyc in &cycles {
        let pts: Vec<Point> = cyc.iter().map(|&k| points[k]).collect();
        for i in 1..pts.len() - 1 {
            six_volume += (pts[0] - centroid).dot((pts[i] - centroid).cross(pts[i + 1] - centroid));
        }
        max_area = max_area.max(area_vector(&pts).length() / 2.0);
    }
    // Thickness of the solid across its largest face, roughly.
    let thick_enough = max_area > 0.0 && six_volume.abs() / 6.0 >= LINEAR * max_area;
    if !thick_enough {
        return Err(Error::InvalidInput("the corners bound no volume".into()));
    }
    if six_volume < 0.0 {
        for cyc in &mut cycles {
            cyc[1..].reverse();
        }
    }

    // 5. Each face's plane: through its first vertex, normal = its outward unit normal.
    let mut planes: Vec<Frame> = Vec::with_capacity(cycles.len());
    for cyc in &cycles {
        let pts: Vec<Point> = cyc.iter().map(|&k| points[k]).collect();
        let n = area_vector(&pts);
        let longest = (0..pts.len()).map(|i| pts[i].distance(pts[(i + 1) % pts.len()])).fold(0.0, f64::max);
        if n.length() / 2.0 < LINEAR * longest {
            return Err(Error::InvalidInput("a face of the hexahedron has no area".into()));
        }
        let normal = Direction::from_vector(n);
        if pts.iter().any(|p| (*p - pts[0]).dot(normal.into()).abs() >= LINEAR) {
            return Err(Error::InvalidInput("the corners of a face are not coplanar".into()));
        }
        let first_edge = Direction::from_vector(pts[1] - pts[0]);
        planes.push(Frame::new(pts[0], normal, first_edge));
    }

    // 6. Topology. Vertices in corner order; edges in order of first use (faces in shell
    //    order, each loop from its first vertex), each running from its lower-numbered
    //    vertex to its higher-numbered one.
    let mut vids: Vec<VertexId> = Vec::with_capacity(points.len());
    for &p in &points {
        vids.push(model.add_vertex(p, LINEAR)?);
    }
    let mut edges: BTreeMap<(usize, usize), EdgeInfo> = BTreeMap::new();
    for cyc in &cycles {
        for i in 0..cyc.len() {
            let (a, b) = (cyc[i], cyc[(i + 1) % cyc.len()]);
            let key = (a.min(b), a.max(b));
            if edges.contains_key(&key) {
                continue;
            }
            let (p, q) = (points[key.0], points[key.1]);
            let curve = Curve::Line(Line::new(p, Direction::from_vector(q - p)));
            let id = model.add_edge(vids[key.0], vids[key.1], Some(curve.clone()), (0.0, p.distance(q)), LINEAR)?;
            edges.insert(key, EdgeInfo { id, curve: Some(curve) });
        }
    }
    let mut faces = Vec::with_capacity(cycles.len());
    for (cyc, plane) in cycles.iter().zip(&planes) {
        let uses: Vec<(&EdgeInfo, bool)> = (0..cyc.len())
            .map(|i| {
                let (a, b) = (cyc[i], cyc[(i + 1) % cyc.len()]);
                (&edges[&(a.min(b), a.max(b))], a > b)
            })
            .collect();
        faces.push(planar_face(model, *plane, &uses)?);
    }
    solid_of(model, &faces)
}
