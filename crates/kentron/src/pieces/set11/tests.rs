//! Tests against a small kernel that knows only straight lines and writes down what it is
//! asked to make. Shapes are described by text, so a test states the whole expected result.

use super::*;
use std::collections::BTreeMap;

/// The kinds of surface the small kernel tells apart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SurfaceKind {
    Plane,
    Cylinder,
    Cone,
    Sphere,
    Torus,
    BSpline,
    Revolution,
}

/// Shape handles: a bit for "reversed", a bit for "an edge" (then edge * 2 + along), else an
/// index into `Mock::shapes`.
const REVERSED: usize = 1 << 24;
const EDGE: usize = 1 << 20;
/// Points nearer than this share a vertex in `vertex_at`.
const MERGE: f64 = 1e-2;
const TOLERANCE: f64 = 1e-7;
const PRECISION: f64 = 1e-3;

#[derive(Default)]
struct Mock {
    file: BTreeMap<usize, Vec<Record>>,
    /// Curves: origin and direction (zero for a closed curve: all its points are one).
    lines: BTreeMap<usize, (P3, P3)>,
    ranges: BTreeMap<usize, (f64, f64)>,
    surfaces: BTreeMap<usize, SurfaceKind>,
    two_d: Vec<usize>,
    no_free_edge: Vec<usize>,
    tessellated: Vec<usize>,
    bad_pcurves: bool,
    /// Whole faces on surfaces without end are refused, as the kernel does.
    endless_refused: bool,

    vertices: Vec<(P3, f64)>,
    vertex_of: BTreeMap<usize, Vertex>,
    edges: Vec<(Vertex, Vertex, Curve, f64, f64)>,
    shapes: Vec<String>,
    log: Vec<String>,
}

fn r(id: usize) -> Value {
    Value::Reference(id)
}
fn refs(ids: &[usize]) -> Value {
    Value::List(ids.iter().map(|id| r(*id)).collect())
}
fn name() -> Value {
    Value::Str(String::new())
}
fn flag(b: bool) -> Value {
    Value::Enumeration(if b { "T" } else { "F" }.to_string())
}
fn rec(kind: &str, params: Vec<Value>) -> Record {
    (kind.to_string(), params)
}
fn sign(b: bool) -> char {
    if b {
        '+'
    } else {
        '-'
    }
}

impl Mock {
    // Writing the file.
    fn put(&mut self, id: usize, kind: &str, params: Vec<Value>) {
        self.file.insert(id, vec![rec(kind, params)]);
    }
    fn vertex_point(&mut self, id: usize, p: P3) {
        let xyz = p.iter().map(|x| Value::Real(*x)).collect();
        self.put(id + 5000, "CARTESIAN_POINT", vec![name(), Value::List(xyz)]);
        self.put(id, "VERTEX_POINT", vec![name(), r(id + 5000)]);
    }
    fn line(&mut self, id: usize, origin: P3, direction: P3) {
        self.put(id, "LINE", vec![name(), Value::Unset, Value::Unset]);
        self.lines.insert(id, (origin, direction));
    }
    fn trimmed(&mut self, id: usize, origin: P3, direction: P3, range: (f64, f64)) {
        self.line(id, origin, direction);
        self.ranges.insert(id, range);
    }
    fn edge_curve(&mut self, id: usize, from: usize, to: usize, curve: usize, same: bool) {
        self.put(id, "EDGE_CURVE", vec![name(), r(from), r(to), r(curve), flag(same)]);
    }
    fn oriented_edge(&mut self, id: usize, edge: usize, orientation: bool) {
        let params = vec![name(), Value::Derived, Value::Derived, r(edge), flag(orientation)];
        self.put(id, "ORIENTED_EDGE", params);
    }
    fn plain_surface(&mut self, id: usize, kind: SurfaceKind) {
        self.put(id, "SOME_SURFACE", vec![name()]);
        self.surfaces.insert(id, kind);
    }
    fn face_on(&mut self, id: usize, bounds: &[usize], surface: usize, same: bool) {
        self.put(id, "ADVANCED_FACE", vec![name(), refs(bounds), r(surface), flag(same)]);
    }
    fn segment(&mut self, id: usize, curve: usize, same: bool) {
        let transition = Value::Enumeration("CONTINUOUS".to_string());
        self.put(id, "COMPOSITE_CURVE_SEGMENT", vec![transition, flag(same), r(curve)]);
    }
    fn composite(&mut self, id: usize, kind: &str, segments: &[usize]) {
        let unknown = Value::Enumeration("U".to_string());
        self.put(id, kind, vec![name(), refs(segments), unknown]);
    }

    // Reading what was made.
    fn text(&self, shape: Shape) -> String {
        let n = shape.0;
        if n & REVERSED != 0 {
            format!("-{}", self.text(Shape(n ^ REVERSED)))
        } else if n & EDGE != 0 {
            let code = n ^ EDGE;
            format!("e{}{}", code / 2, sign(code % 2 == 1))
        } else {
            self.shapes[n].clone()
        }
    }
    fn texts(&self, items: &[Shape]) -> String {
        let all: Vec<String> = items.iter().map(|s| self.text(*s)).collect();
        all.join(" ")
    }
    fn made(&mut self, text: String) -> Shape {
        self.log.push(text.clone());
        self.shapes.push(text);
        Shape(self.shapes.len() - 1)
    }
    fn logged(&self, start: &str) -> usize {
        self.log.iter().filter(|entry| entry.starts_with(start)).count()
    }
}

impl ReaderOps for Mock {
    fn records(&self, id: usize) -> Option<Vec<Record>> {
        self.file.get(&id).cloned()
    }
    fn vertex(&mut self, id: usize) -> Result<Vertex, String> {
        if let Some(v) = self.vertex_of.get(&id) {
            return Ok(*v);
        }
        let point = match self.file.get(&id).map(|records| records.as_slice()) {
            Some([(kind, params)]) if kind == "VERTEX_POINT" => match params.get(1) {
                Some(Value::Reference(point)) => *point,
                _ => return Err("bad vertex".to_string()),
            },
            _ => return Err("not a vertex".to_string()),
        };
        let mut p = Vec::new();
        if let Some([(_, params)]) = self.file.get(&point).map(|records| records.as_slice()) {
            if let Some(Value::List(xyz)) = params.get(1) {
                for x in xyz {
                    if let Value::Real(x) = x {
                        p.push(*x);
                    }
                }
            }
        }
        if p.len() != 3 {
            return Err("bad point".to_string());
        }
        let v = Vertex(self.vertices.len());
        self.vertices.push(([p[0], p[1], p[2]], TOLERANCE));
        self.vertex_of.insert(id, v);
        self.log.push(format!("vertex #{id}"));
        Ok(v)
    }
    fn curve(&mut self, id: usize) -> Result<Curve, String> {
        match self.lines.contains_key(&id) {
            true => Ok(Curve(id)),
            false => Err("no such curve".to_string()),
        }
    }
    fn surface(&mut self, id: usize) -> Result<Surface, String> {
        match self.surfaces.contains_key(&id) {
            true => Ok(Surface(id)),
            false => Err("no such surface".to_string()),
        }
    }
    fn is_curve(&self, id: usize) -> bool {
        self.lines.contains_key(&id)
    }
    fn three_d(&self, id: usize) -> bool {
        !self.two_d.contains(&id)
    }
    fn trim_range(&mut self, id: usize, _c: Curve) -> Result<(f64, f64), String> {
        self.ranges.get(&id).copied().ok_or_else(|| "unbounded".to_string())
    }
    fn range_between(&self, c: Curve, start: P3, end: P3, closed: bool) -> (f64, f64) {
        if closed {
            return (0.0, 6.0);
        }
        let (o, d) = self.lines[&c.0];
        let along = |p: P3| (0..3).map(|i| (p[i] - o[i]) * d[i]).sum::<f64>();
        (along(start), along(end))
    }
    fn curve_point(&self, c: Curve, t: f64) -> P3 {
        let (o, d) = self.lines[&c.0];
        [o[0] + t * d[0], o[1] + t * d[1], o[2] + t * d[2]]
    }
    fn point(&self, v: Vertex) -> P3 {
        self.vertices[v.0].0
    }
    fn tolerance(&self, v: Vertex) -> f64 {
        self.vertices[v.0].1
    }
    fn set_tolerance(&mut self, v: Vertex, tolerance: f64) {
        self.log.push(format!("tolerance v{}", v.0));
        self.vertices[v.0].1 = tolerance;
    }
    fn precision(&self) -> f64 {
        PRECISION
    }
    fn vertex_at(&mut self, p: P3) -> Vertex {
        let near = |q: &(P3, f64)| (0..3).all(|i| (q.0[i] - p[i]).abs() < MERGE);
        if let Some(i) = self.vertices.iter().position(near) {
            return Vertex(i);
        }
        self.vertices.push((p, TOLERANCE));
        Vertex(self.vertices.len() - 1)
    }
    fn add_edge(
        &mut self,
        start: Vertex,
        end: Vertex,
        c: Curve,
        first: f64,
        last: f64,
    ) -> Result<Edge, String> {
        self.edges.push((start, end, c, first, last));
        self.log.push(format!("edge v{} v{} c{}", start.0, end.0, c.0));
        Ok(Edge(self.edges.len() - 1))
    }
    fn note_edge(&mut self, edge: Edge, id: usize) {
        self.log.push(format!("note e{} #{id}", edge.0));
    }
    fn pcurve(
        &mut self,
        edge: &EdgeMade,
        surface_id: usize,
        _s: Surface,
        k: usize,
    ) -> Result<Pcurve, String> {
        if self.bad_pcurves {
            return Err("too far off".to_string());
        }
        self.log.push(format!("pcurve e{} #{surface_id} {k}", edge.edge.0));
        Ok(Pcurve(k))
    }
    fn prepare_loop(&mut self, coedges: Vec<Coedge>, _s: Surface) -> Result<Vec<Coedge>, String> {
        self.log.push("prepare".to_string());
        Ok(coedges)
    }
    fn face(
        &mut self,
        s: Surface,
        loops: Vec<(bool, Vec<Coedge>)>,
        same_sense: bool,
        id: usize,
    ) -> Result<Shape, String> {
        let mut text = format!("face{id} S{}{}", s.0, sign(same_sense));
        for (outer, coedges) in loops {
            let uses: Vec<String> = coedges
                .iter()
                .map(|(e, along, p, _, _)| format!("e{}{}k{}", e.0, sign(*along), p.0))
                .collect();
            let kind = if outer { "outer" } else { "inner" };
            text += &format!(" {kind}({})", uses.join(" "));
        }
        Ok(self.made(text))
    }
    fn finite(&self, s: Surface) -> bool {
        matches!(self.surfaces.get(&s.0), Some(SurfaceKind::Sphere | SurfaceKind::Torus | SurfaceKind::BSpline))
    }
    fn whole_face(&mut self, s: Surface, id: usize) -> Result<Shape, String> {
        if self.endless_refused && matches!(self.surfaces[&s.0], SurfaceKind::Plane | SurfaceKind::Cylinder | SurfaceKind::Cone) {
            return Err("a surface without end".into());
        }
        Ok(self.made(format!("whole{id} S{}", s.0)))
    }
    fn reversed(&self, shape: Shape) -> Shape {
        Shape(shape.0 ^ REVERSED)
    }
    fn edge_shape(&self, edge: Edge, along: bool) -> Shape {
        Shape(EDGE | (edge.0 * 2 + along as usize))
    }
    fn shell(&mut self, faces: &[Shape], id: usize) -> Result<Shape, String> {
        let text = format!("shell{id}[{}]", self.texts(faces));
        Ok(self.made(text))
    }
    fn solid(&mut self, shells: &[Shape]) -> Result<Shape, String> {
        let text = format!("solid[{}]", self.texts(shells));
        Ok(self.made(text))
    }
    fn compound(&mut self, items: &[Shape]) -> Result<Shape, String> {
        let text = format!("compound[{}]", self.texts(items));
        Ok(self.made(text))
    }
    fn wire(&mut self, edges: &[Shape], id: usize) -> Result<Shape, String> {
        let ends: Vec<(Vertex, Vertex)> = edges
            .iter()
            .map(|shape| {
                let code = shape.0 ^ EDGE;
                let (a, b, ..) = self.edges[code / 2];
                if code % 2 == 1 {
                    (a, b)
                } else {
                    (b, a)
                }
            })
            .collect();
        if ends.windows(2).any(|pair| pair[0].1 != pair[1].0) {
            return Err("the edges do not join".to_string());
        }
        let text = format!("wire{id}[{}]", self.texts(edges));
        Ok(self.made(text))
    }
    fn free_edge(&mut self, c: Curve, first: f64, last: f64, id: usize) -> Option<Shape> {
        if self.no_free_edge.contains(&id) {
            return None;
        }
        Some(self.made(format!("free{id} c{} {first}..{last}", c.0)))
    }
    fn point_vertex(&mut self, id: usize) -> Result<Shape, String> {
        Ok(self.made(format!("point{id}")))
    }
    fn tessellated(&mut self, id: usize) -> Result<Option<Shape>, String> {
        if self.tessellated.contains(&id) {
            return Ok(Some(self.made(format!("mesh{id}"))));
        }
        Ok(None)
    }
}

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const MINUS_Y: P3 = [0.0, -1.0, 0.0];
const O: P3 = [0.0; 3];

const SQUARE: &str = "face60 S50+ outer(e0+k0 e1+k0 e2-k0 e3+k0)";

/// A unit square face #60 on plane #50 in the open shell #90: vertices #1-4, curves #11-14,
/// edges #21-24 (#23 against its curve), oriented edges #31-34, loop #40, bound #41.
fn square() -> Mock {
    let mut m = Mock::default();
    m.vertex_point(1, O);
    m.vertex_point(2, X);
    m.vertex_point(3, [1.0, 1.0, 0.0]);
    m.vertex_point(4, Y);
    m.line(11, O, X);
    m.line(12, X, Y);
    m.line(13, Y, X);
    m.line(14, Y, MINUS_Y);
    m.edge_curve(21, 1, 2, 11, true);
    m.edge_curve(22, 2, 3, 12, true);
    m.edge_curve(23, 3, 4, 13, false);
    m.edge_curve(24, 4, 1, 14, true);
    for i in 1..=4 {
        m.oriented_edge(30 + i, 20 + i, true);
    }
    m.put(40, "EDGE_LOOP", vec![name(), refs(&[31, 32, 33, 34])]);
    m.put(41, "FACE_OUTER_BOUND", vec![name(), r(40), flag(true)]);
    m.plain_surface(50, SurfaceKind::Plane);
    m.face_on(60, &[41], 50, true);
    m.put(90, "OPEN_SHELL", vec![name(), refs(&[60])]);
    m
}

fn body_text(m: &mut Mock, id: usize) -> String {
    let shape = Core::new().body(m, id).unwrap().expect("a shape");
    m.text(shape)
}

fn face_text(m: &mut Mock, id: usize) -> String {
    let shape = Core::new().face(m, id).unwrap();
    m.text(shape)
}

/// A unit cube: solid #1000, shell #900. Corner `i` has coordinates the bits of `i`.
fn cube() -> Mock {
    const QUADS: [[usize; 4]; 6] = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut m = Mock::default();
    let corner = |i: usize| -> P3 { [0, 1, 2].map(|axis| ((i >> axis) & 1) as f64) };
    for i in 0..8 {
        m.vertex_point(100 + i, corner(i));
    }
    let mut known: Vec<(usize, usize)> = Vec::new();
    let mut faces = Vec::new();
    for (f, quad) in QUADS.iter().enumerate() {
        let mut uses = Vec::new();
        for side in 0..4 {
            let (a, b) = (quad[side], quad[(side + 1) % 4]);
            let (edge, orientation) = match known.iter().position(|e| *e == (b, a)) {
                Some(n) => (n, false),
                None => {
                    let n = known.len();
                    known.push((a, b));
                    let (p, q) = (corner(a), corner(b));
                    m.line(400 + n, p, [q[0] - p[0], q[1] - p[1], q[2] - p[2]]);
                    m.edge_curve(300 + n, 100 + a, 100 + b, 400 + n, true);
                    (n, true)
                }
            };
            let id = 500 + 4 * f + side;
            m.oriented_edge(id, 300 + edge, orientation);
            uses.push(id);
        }
        m.put(600 + f, "EDGE_LOOP", vec![name(), refs(&uses)]);
        m.put(620 + f, "FACE_OUTER_BOUND", vec![name(), r(600 + f), flag(true)]);
        m.plain_surface(640 + f, SurfaceKind::Plane);
        m.face_on(660 + f, &[620 + f], 640 + f, true);
        faces.push(660 + f);
    }
    m.put(900, "CLOSED_SHELL", vec![name(), refs(&faces)]);
    m.put(1000, "MANIFOLD_SOLID_BREP", vec![name(), r(900)]);
    m
}

#[test]
fn box_solid_shares_edges_and_reads_once() {
    let mut m = cube();
    let mut core = Core::new();
    let solid = core.body(&mut m, 1000).unwrap().unwrap();
    assert!(m.text(solid).starts_with("solid[shell900[face660 "));
    assert_eq!(m.edges.len(), 12);
    assert_eq!(m.vertices.len(), 8);
    assert_eq!(m.logged("face"), 6);
    let text = m.text(solid);
    for e in 0..12 {
        assert_eq!(text.matches(&format!("e{e}+k0")).count(), 1, "edge {e} along");
        assert_eq!(text.matches(&format!("e{e}-k0")).count(), 1, "edge {e} against");
    }
    // Asked again, at every level: the same handles and no more calls.
    let calls = m.log.len();
    assert_eq!(core.body(&mut m, 1000), Ok(Some(solid)));
    let shell = core.shell(&mut m, 900).unwrap();
    assert_eq!(core.body(&mut m, 900), Ok(Some(shell)));
    core.face(&mut m, 663).unwrap();
    core.edge(&mut m, 305).unwrap();
    assert_eq!(m.log.len(), calls);
}

#[test]
fn same_input_same_calls() {
    let (mut a, mut b) = (cube(), cube());
    Core::new().body(&mut a, 1000).unwrap();
    Core::new().body(&mut b, 1000).unwrap();
    assert_eq!(a.log, b.log);
}

#[test]
fn flipped_edge_runs_along_its_curve() {
    let mut m = square();
    let made = Core::new().edge(&mut m, 23).unwrap();
    assert!(made.flipped);
    assert_eq!((made.first, made.last), (0.0, 1.0));
    let (start, end, ..) = m.edges[0];
    assert_eq!(m.point(start), Y);
    assert_eq!(m.point(end), [1.0, 1.0, 0.0]);
    assert_eq!(m.logged("note e0 #23"), 1);
}

#[test]
fn face_uses_flipped_edge_against_it() {
    assert_eq!(face_text(&mut square(), 60), SQUARE);
}

#[test]
fn false_bound_reverses_order_and_senses() {
    let mut m = square();
    m.put(41, "FACE_BOUND", vec![name(), r(40), flag(false)]);
    m.face_on(60, &[41], 50, false);
    assert_eq!(face_text(&mut m, 60), "face60 S50- inner(e3-k0 e2+k0 e1-k0 e0-k0)");
    assert_eq!(m.logged("prepare"), 1);
}

#[test]
fn complex_face_and_parts() {
    let mut m = square();
    m.file.insert(
        60,
        vec![
            rec("ADVANCED_FACE", vec![]),
            rec("FACE", vec![refs(&[41])]),
            rec("FACE_SURFACE", vec![r(50), flag(true)]),
            rec("REPRESENTATION_ITEM", vec![name()]),
        ],
    );
    m.file.insert(
        41,
        vec![rec("FACE_BOUND", vec![r(40), flag(true)]), rec("FACE_OUTER_BOUND", vec![])],
    );
    m.file.insert(
        21,
        vec![rec("EDGE", vec![r(1), r(2)]), rec("EDGE_CURVE", vec![r(11), flag(true)])],
    );
    assert_eq!(face_text(&mut m, 60), SQUARE);
}

#[test]
fn seam_takes_its_two_pcurves() {
    let mut m = square();
    m.oriented_edge(35, 21, false);
    m.put(40, "EDGE_LOOP", vec![name(), refs(&[31, 32, 35])]);
    assert_eq!(face_text(&mut m, 60), "face60 S50+ outer(e0+k0 e1+k0 e0-k1)");
    // Each use keeps its pcurve when the bound is reversed.
    m.put(41, "FACE_OUTER_BOUND", vec![name(), r(40), flag(false)]);
    let again = face_text(&mut m, 60);
    assert!(again.ends_with("+k1 e3-k0 e2-k0)"), "{again}");
}

#[test]
fn vertex_loop_faces() {
    let mut m = square();
    m.put(42, "VERTEX_LOOP", vec![name(), r(1)]);
    m.put(43, "FACE_BOUND", vec![name(), r(42), flag(true)]);
    m.face_on(61, &[43], 50, true);
    m.face_on(62, &[41, 43], 51, true);
    let whole = [
        SurfaceKind::Sphere,
        SurfaceKind::Torus,
        SurfaceKind::BSpline,
        SurfaceKind::Revolution,
    ];
    for kind in whole {
        m.plain_surface(50, kind);
        assert_eq!(face_text(&mut m, 61), "whole61 S50");
    }
    m.face_on(61, &[43], 50, false);
    assert_eq!(face_text(&mut m, 61), "-whole61 S50");
    for kind in [SurfaceKind::Plane, SurfaceKind::Cylinder, SurfaceKind::Cone] {
        m.plain_surface(50, kind);
        m.endless_refused = true;
        assert_eq!(face_text(&mut m, 61), "face61 S50-");
    }
    // Beside another bound it adds nothing, on a sphere too.
    m.plain_surface(51, SurfaceKind::Sphere);
    assert!(face_text(&mut m, 62).starts_with("face62 S51+ outer("));
}

#[test]
fn other_faces_are_errors_naming_the_type() {
    let mut m = square();
    m.put(60, "ORIENTED_FACE", vec![name(), Value::Derived, r(61), flag(true)]);
    let why = Core::new().face(&mut m, 60).unwrap_err();
    assert!(why.contains("#60") && why.contains("ORIENTED_FACE"), "{why}");
}

#[test]
fn pcurve_errors_name_face_edge_and_reason() {
    let mut m = square();
    m.bad_pcurves = true;
    let why = Core::new().face(&mut m, 60).unwrap_err();
    for part in ["#60", "#21", "too far off"] {
        assert!(why.contains(part), "{why}");
    }
}

#[test]
fn solids_with_voids() {
    let mut m = square();
    m.put(91, "CLOSED_SHELL", vec![name(), refs(&[60])]);
    m.face_on(61, &[41], 50, false);
    m.put(92, "CLOSED_SHELL", vec![name(), refs(&[61])]);
    let oriented = vec![name(), Value::Derived, r(92), flag(false)];
    m.put(93, "ORIENTED_CLOSED_SHELL", oriented);
    m.put(95, "BREP_WITH_VOIDS", vec![name(), r(91), refs(&[93])]);
    m.file.insert(
        96,
        vec![
            rec("BREP_WITH_VOIDS", vec![refs(&[93])]),
            rec("GEOMETRIC_REPRESENTATION_ITEM", vec![]),
            rec("MANIFOLD_SOLID_BREP", vec![r(91)]),
            rec("REPRESENTATION_ITEM", vec![name()]),
            rec("SOLID_MODEL", vec![]),
        ],
    );
    m.put(97, "FACETED_BREP", vec![name(), r(91)]);
    let mut core = Core::new();
    let mut read = |id| {
        let shape = core.body(&mut m, id).unwrap().unwrap();
        m.text(shape)
    };
    let simple = read(95);
    assert!(simple.starts_with("solid[shell91["), "{simple}");
    assert!(simple.contains(" -shell92["), "{simple}");
    assert_eq!(read(96), simple);
    assert_eq!(read(97), format!("solid[shell91[{SQUARE}]]"));
    assert_eq!(m.logged("shell"), 2);
}

#[test]
fn oriented_shells() {
    let mut m = square();
    m.put(91, "CLOSED_SHELL", vec![name(), refs(&[60])]);
    for (id, sense) in [(92, true), (93, false)] {
        let params = vec![name(), Value::Derived, r(91), flag(sense)];
        m.put(id, "ORIENTED_CLOSED_SHELL", params);
    }
    m.file.insert(
        94,
        vec![
            rec("CLOSED_SHELL", vec![]),
            rec("CONNECTED_FACE_SET", vec![Value::Derived]),
            rec("ORIENTED_CLOSED_SHELL", vec![r(91), flag(false)]),
        ],
    );
    let mut core = Core::new();
    let plain = core.shell(&mut m, 91).unwrap();
    assert_eq!(core.shell(&mut m, 92), Ok(plain));
    assert_eq!(core.shell(&mut m, 93), Ok(m.reversed(plain)));
    assert_eq!(core.shell(&mut m, 94), Ok(m.reversed(plain)));
    assert_eq!(m.logged("shell"), 1);

    let own = vec![name(), Value::Derived, r(95), flag(true)];
    m.put(95, "ORIENTED_CLOSED_SHELL", own);
    assert!(core.shell(&mut m, 95).unwrap_err().contains("#95"));
}

#[test]
fn surface_models() {
    let mut m = square();
    m.face_on(61, &[41], 50, false);
    m.put(91, "CLOSED_SHELL", vec![name(), refs(&[61])]);
    m.put(95, "SHELL_BASED_SURFACE_MODEL", vec![name(), refs(&[90])]);
    m.put(96, "SHELL_BASED_SURFACE_MODEL", vec![name(), refs(&[90, 91])]);
    assert_eq!(body_text(&mut m, 95), format!("shell90[{SQUARE}]"));
    let two = body_text(&mut m, 96);
    assert!(two.starts_with("compound[shell90[") && two.contains(" shell91["), "{two}");
}

#[test]
fn wireframes() {
    let mut m = square();
    m.put(70, "CONNECTED_EDGE_SET", vec![name(), refs(&[21, 23])]);
    // #21 again, by way of an oriented edge.
    m.put(71, "CONNECTED_EDGE_SET", vec![name(), refs(&[31, 24])]);
    m.put(72, "EDGE_BASED_WIREFRAME_MODEL", vec![name(), refs(&[70, 71])]);
    assert_eq!(body_text(&mut m, 72), "compound[e0+ e1- e2+]");
    assert_eq!(m.edges.len(), 3);
}

/// Curves #71 from (0,0) to (1,0), #72 from (1,1) down to (1,0), #73 far away; segments
/// #75 along #71, #76 against #72, #77 along #73.
fn segments() -> Mock {
    let mut m = Mock::default();
    m.trimmed(71, O, X, (0.0, 1.0));
    m.trimmed(72, [1.0, 1.0, 0.0], MINUS_Y, (0.0, 1.0));
    m.trimmed(73, [9.0, 9.0, 9.0], X, (0.0, 1.0));
    m.segment(75, 71, true);
    m.segment(76, 72, false);
    m.segment(77, 73, true);
    m
}

#[test]
fn composite_curves_in_sets() {
    let mut m = segments();
    m.composite(80, "COMPOSITE_CURVE", &[75, 76]);
    m.composite(81, "COMPOSITE_CURVE", &[75, 77]);
    m.put(85, "GEOMETRIC_CURVE_SET", vec![name(), refs(&[80, 81])]);
    m.put(86, "GEOMETRIC_SET", vec![name(), refs(&[80])]);
    let mut core = Core::new();
    let first = core.body(&mut m, 85).unwrap().unwrap();
    assert_eq!(m.text(first), "compound[wire80[e0+ e1-] e0+ e2+]");
    let second = core.body(&mut m, 86).unwrap().unwrap();
    assert_eq!(m.text(second), "compound[wire80[e0+ e1-]]");
    assert_eq!(m.logged("wire"), 1);
    assert_eq!(m.edges.len(), 3);
}

#[test]
fn segment_sense_alone_decides_the_use() {
    let mut m = segments();
    // #72 as a trimmed curve against its basis: still used as segment #76 says.
    m.line(70, [1.0, 1.0, 0.0], MINUS_Y);
    let master = Value::Enumeration("PARAMETER".to_string());
    let trim = |t: f64| {
        let parameter = Value::Typed("PARAMETER_VALUE".to_string(), vec![Value::Real(t)]);
        Value::List(vec![parameter])
    };
    let params = vec![name(), r(70), trim(1.0), trim(0.0), flag(false), master];
    m.put(72, "TRIMMED_CURVE", params);
    m.composite(80, "COMPOSITE_CURVE", &[75, 76]);
    m.put(85, "GEOMETRIC_CURVE_SET", vec![name(), refs(&[80])]);
    let mut core = Core::new();
    let set = core.body(&mut m, 85).unwrap().unwrap();
    assert_eq!(m.text(set), "compound[wire80[e0+ e1-]]");
    assert!(!core.segment_edge(&mut m, 72).unwrap().flipped);
}

#[test]
fn each_kind_of_set_element() {
    let mut m = segments();
    m.line(10, O, X); // unbounded: no range
    m.trimmed(11, O, X, (0.0, 2e100)); // unbounded: huge range
    m.trimmed(12, O, X, (0.0, 1.0));
    m.two_d.push(12);
    m.trimmed(13, O, X, (0.0, 1.0));
    m.no_free_edge.push(13);
    m.put(20, "CARTESIAN_POINT", vec![name(), Value::List(vec![])]);
    m.put(21, "CARTESIAN_POINT", vec![name(), Value::List(vec![])]);
    m.two_d.push(21);
    m.plain_surface(30, SurfaceKind::Plane);
    m.put(31, "CURVE_BOUNDED_SURFACE", vec![name(), r(30), refs(&[]), flag(true)]);
    for (id, kind) in [
        (32, "B_SPLINE_SURFACE_WITH_KNOTS"),
        (33, "BEZIER_SURFACE"),
        (34, "RECTANGULAR_TRIMMED_SURFACE"),
    ] {
        m.plain_surface(id, SurfaceKind::BSpline);
        m.put(id, kind, vec![name()]);
    }
    m.put(40, "AXIS2_PLACEMENT_3D", vec![name()]);
    m.put(41, "TRIANGULATED_FACE", vec![name()]);
    m.tessellated.push(41);
    m.put(42, "GEOMETRIC_SET", vec![name(), refs(&[20])]);

    let all = [71, 10, 11, 12, 13, 20, 21, 30, 31, 32, 33, 34, 40, 41, 42];
    m.put(50, "GEOMETRIC_SET", vec![name(), refs(&all)]);
    assert_eq!(
        body_text(&mut m, 50),
        "compound[free71 c71 0..1 point20 whole31 S30 whole32 S32 whole33 S33 whole34 S34 \
         mesh41 compound[point20]]"
    );

    m.put(51, "GEOMETRIC_SET", vec![name(), refs(&[10, 11, 12, 13, 21, 30, 40])]);
    assert_eq!(Core::new().body(&mut m, 51), Ok(None));
}

#[test]
fn bodies_of_other_items() {
    let mut m = Mock::default();
    m.put(1, "AXIS2_PLACEMENT_3D", vec![name()]);
    m.put(2, "TRIANGULATED_SURFACE_SET", vec![name()]);
    m.tessellated.push(2);
    assert_eq!(Core::new().body(&mut m, 1), Ok(None));
    let mut core = Core::new();
    let mesh = core.body(&mut m, 2).unwrap();
    assert!(mesh.is_some());
    assert_eq!(core.body(&mut m, 2), Ok(mesh));
    assert_eq!(m.logged("mesh"), 1);
}

#[test]
fn sets_inside_themselves_or_too_deep() {
    let mut m = Mock::default();
    m.put(1, "GEOMETRIC_SET", vec![name(), refs(&[2])]);
    m.put(2, "GEOMETRIC_SET", vec![name(), refs(&[1])]);
    assert!(Core::new().body(&mut m, 1).unwrap_err().contains("#1"));
    for id in 10..5000 {
        m.put(id, "GEOMETRIC_SET", vec![name(), refs(&[id + 1])]);
    }
    assert!(Core::new().body(&mut m, 10).unwrap_err().contains('#'));
}

#[test]
fn curve_bounded_surfaces() {
    let mut m = segments();
    m.plain_surface(30, SurfaceKind::BSpline);
    m.composite(80, "OUTER_BOUNDARY_CURVE", &[75, 76]);
    m.composite(81, "BOUNDARY_CURVE", &[77]);
    m.composite(82, "COMPOSITE_CURVE_ON_SURFACE", &[77]);
    m.composite(83, "COMPOSITE_CURVE", &[77]);
    let with = |ids: &[usize]| vec![name(), r(30), refs(ids), flag(false)];
    m.put(31, "CURVE_BOUNDED_SURFACE", with(&[80, 81, 82, 83]));
    m.put(32, "CURVE_BOUNDED_SURFACE", with(&[]));
    m.put(33, "CURVE_BOUNDED_SURFACE", with(&[71]));
    let mut core = Core::new();
    let face = core.curve_bounded_face(&mut m, 31).unwrap();
    assert_eq!(
        m.text(face),
        "face31 S30+ outer(e0+k0 e1-k0) inner(e2+k0) inner(e2+k0) inner(e2+k0)"
    );
    assert_eq!(m.logged("prepare"), 4);
    assert_eq!(core.curve_bounded_face(&mut m, 31), Ok(face));
    let whole = core.curve_bounded_face(&mut m, 32).unwrap();
    assert_eq!(m.text(whole), "whole32 S30");
    assert!(core.curve_bounded_face(&mut m, 33).unwrap_err().contains("#71"));
}

#[test]
fn pcurves_given_with_the_curve() {
    let mut m = square();
    m.plain_surface(51, SurfaceKind::Cylinder);
    m.put(16, "PCURVE", vec![name(), r(50), r(99)]);
    m.put(17, "PCURVE", vec![name(), r(51), r(99)]);
    let master = Value::Enumeration("CURVE_3D".to_string());
    m.trimmed(15, O, X, (0.0, 1.0));
    m.put(15, "SURFACE_CURVE", vec![name(), r(11), refs(&[16, 50, 17]), master]);
    m.trimmed(18, O, X, (0.0, 1.0));
    m.put(18, "TRIMMED_CURVE", vec![name(), r(15)]);
    m.edge_curve(21, 1, 2, 15, true);
    let expected = vec![(50, 16), (51, 17)];
    let mut core = Core::new();
    assert_eq!(core.edge(&mut m, 21).unwrap().pcurves, expected);
    assert_eq!(core.segment_edge(&mut m, 15).unwrap().pcurves, expected);
    assert_eq!(core.segment_edge(&mut m, 18).unwrap().pcurves, expected);
    // A curve trimmed from itself is an error, not a hang.
    m.trimmed(19, O, X, (0.0, 1.0));
    m.put(19, "TRIMMED_CURVE", vec![name(), r(19)]);
    assert!(core.segment_edge(&mut m, 19).unwrap_err().contains("#19"));
}

#[test]
fn closed_edge_covers_the_period() {
    let mut m = square();
    m.line(11, O, [0.0; 3]);
    m.edge_curve(21, 1, 1, 11, true);
    let made = Core::new().edge(&mut m, 21).unwrap();
    assert_eq!((made.first, made.last), (0.0, 6.0));
    assert_eq!(m.edges[0].0, m.edges[0].1);
}

#[test]
fn edge_tolerance_raised_only_within_precision() {
    // The second vertex off the line by: nothing, less than precision, more than it.
    for (gap, raised) in [(0.0, false), (0.5e-3, true), (5e-3, false)] {
        let mut m = square();
        m.vertex_point(2, [1.0, gap, 0.0]);
        Core::new().edge(&mut m, 21).unwrap();
        let tolerance = m.vertices[1].1;
        if raised {
            assert!(tolerance > gap && tolerance < 1.01 * gap, "{tolerance}");
        } else {
            assert_eq!(tolerance, TOLERANCE);
        }
        assert_eq!(m.logged("tolerance"), raised as usize);
        assert_eq!(m.vertices[0].1, TOLERANCE);
    }
}

#[test]
fn segment_tolerance_covers_any_gap() {
    let gap = 5e-3; // over the file's precision, near enough to share the vertex
    let mut m = segments();
    m.trimmed(74, [1.0 + gap, 0.0, 0.0], X, (0.0, 1.0));
    let mut core = Core::new();
    let first = core.segment_edge(&mut m, 71).unwrap();
    assert_eq!(m.logged("tolerance"), 0);
    core.segment_edge(&mut m, 74).unwrap();
    assert_eq!(m.edges[0].1, m.edges[1].0);
    let tolerance = m.vertices[1].1;
    assert!(tolerance > gap && tolerance < 1.01 * gap, "{tolerance}");
    assert_eq!(core.segment_edge(&mut m, 71), Ok(first));
    assert_eq!(m.edges.len(), 2);
    // Without bounds there is nothing to make an edge of.
    m.line(78, O, X);
    m.trimmed(79, O, X, (-1e100, 1e100));
    assert!(core.segment_edge(&mut m, 78).unwrap_err().contains("#78"));
    assert!(core.segment_edge(&mut m, 79).unwrap_err().contains("#79"));
}

/// Reads body #90 of a spoiled square: whatever happens, an error names an instance.
fn spoiled(m: &mut Mock, what: &str) -> bool {
    match Core::new().body(m, 90) {
        Ok(_) => false,
        Err(why) => {
            assert!(why.contains('#'), "{what}: {why}");
            true
        }
    }
}

#[test]
fn malformed_input_is_an_error() {
    let ids: Vec<usize> = square().file.keys().copied().collect();
    for id in ids {
        let mut m = square();
        m.file.remove(&id);
        // The mock keeps surfaces by number, without their record.
        assert_eq!(spoiled(&mut m, "missing instance"), id != 50, "#{id} missing");

        let mut m = square();
        m.file.insert(id, vec![]);
        spoiled(&mut m, "no records");

        let count = square().file[&id][0].1.len();
        for i in 0..count {
            let junk = [
                Value::Unset,
                Value::Derived,
                Value::Integer(7),
                Value::Real(0.5),
                Value::Str("junk".to_string()),
                Value::Enumeration("U".to_string()),
                Value::Reference(77777),
                Value::Reference(id),
                Value::List(vec![Value::Unset]),
                Value::Typed("JUNK".to_string(), vec![]),
            ];
            for value in junk {
                let mut m = square();
                m.file.get_mut(&id).unwrap()[0].1[i] = value.clone();
                let failed = spoiled(&mut m, "wrong value");
                // Names, derived attributes and what only the kernel reads may be anything.
                let unread = i == 0 || id == 50 || (11..=14).contains(&id);
                let derived = (31..=34).contains(&id) && i < 3;
                if !unread && !derived {
                    assert!(failed, "#{id} attribute {i} as {value:?}");
                }
            }
            let mut m = square();
            m.file.get_mut(&id).unwrap()[0].1.truncate(i);
            let failed = spoiled(&mut m, "missing attribute");
            if id != 50 && !(11..=14).contains(&id) {
                assert!(failed, "#{id} cut to {i} attributes");
            }
        }
    }
}

#[test]
fn wrong_types_are_errors() {
    for id in [21, 31, 40, 41, 60] {
        let mut m = square();
        m.file.get_mut(&id).unwrap()[0].0 = "DIRECTION".to_string();
        let why = Core::new().body(&mut m, 90).unwrap_err();
        assert!(why.contains(&format!("#{id}")) && why.contains("DIRECTION"), "{why}");
    }
    let mut m = square();
    m.put(95, "MANIFOLD_SOLID_BREP", vec![name(), r(90)]);
    assert!(Core::new().body(&mut m, 95).unwrap_err().contains("#90"));
}

#[test]
fn failures_are_not_remembered_as_shapes() {
    let mut m = square();
    m.file.remove(&24);
    let mut core = Core::new();
    assert!(core.body(&mut m, 90).is_err());
    m.edge_curve(24, 4, 1, 14, true);
    let shape = core.body(&mut m, 90).unwrap().unwrap();
    assert_eq!(m.text(shape), format!("shell90[{SQUARE}]"));
}
