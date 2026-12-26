//! The reader's side of the clean-room boundary-representation reader
//! ([`crate::pieces::set11`]): the file's records, the reader's geometry and the model's
//! builders behind handles.

use super::parse::Value;
use super::{is_curve, range, EdgeMade, Reader};
use crate::error::{Error, Result};
use crate::geometry::curve::Curve;
use crate::geometry::curve2::Curve2;
use crate::geometry::surface::Surface;
use crate::geometry::ParametricCurve;
use crate::io::faces::{align_periods, finish_face, split_at_poles};
use crate::math::Point;
use crate::pieces::set11 as core;
use crate::topo::{Child, EdgeId, FaceId, Ref, ShellId, TypedId, VertexId};

/// The kernel objects behind the clean-room reader's handles, kept across the file.
#[derive(Default)]
pub(super) struct Handles {
    vertices: Vec<VertexId>,
    vertex_index: crate::hashing::FastMap<VertexId, usize>,
    edges: Vec<EdgeId>,
    edge_index: crate::hashing::FastMap<EdgeId, usize>,
    curves: Vec<(Curve, f64)>,
    surfaces: Vec<Surface>,
    pcurves: Vec<Curve2>,
    /// (Shared: `reversed` and `edge_shape` add shapes through `&self`.)
    shapes: std::cell::RefCell<Vec<Ref>>,
}

/// The reader as the clean-room reader sees it; the first error a call that cannot return
/// one met, kept.
struct Ops<'r, 'a> {
    r: &'r mut Reader<'a>,
    error: Option<Error>,
}

fn message(e: impl std::fmt::Display) -> String {
    e.to_string()
}

fn xyz(p: Point) -> [f64; 3] {
    [p.x, p.y, p.z]
}

impl Ops<'_, '_> {
    fn shape(&self, r: Ref) -> core::Shape {
        let mut shapes = self.r.handles.shapes.borrow_mut();
        shapes.push(r);
        core::Shape(shapes.len() - 1)
    }
    /// The vertex's handle: one per vertex (the clean-room reader compares them).
    fn vertex_handle(&mut self, v: VertexId) -> core::Vertex {
        let h = &mut self.r.handles;
        let next = h.vertices.len();
        let i = *h.vertex_index.entry(v).or_insert(next);
        if i == next {
            h.vertices.push(v);
        }
        core::Vertex(i)
    }
    /// The edge's handle: one per edge.
    fn edge_handle(&mut self, e: EdgeId) -> core::Edge {
        let h = &mut self.r.handles;
        let next = h.edges.len();
        let i = *h.edge_index.entry(e).or_insert(next);
        if i == next {
            h.edges.push(e);
        }
        core::Edge(i)
    }
    fn coedges(&self, given: &[core::Coedge]) -> Vec<(EdgeId, bool, Curve2, f64, f64)> {
        let h = &self.r.handles;
        given.iter().map(|&(e, along, p, a, b)| (h.edges[e.0], along, h.pcurves[p.0].clone(), a, b)).collect()
    }
}

fn value(x: &super::parse::Exchange, v: &Value) -> core::Value {
    match v {
        Value::Integer(i) => core::Value::Integer(*i),
        Value::Real(r) => core::Value::Real(*r),
        Value::String(s) | Value::Binary(s) => core::Value::Str(s.to_string()),
        Value::Enumeration(_) => core::Value::Enumeration(v.as_enumeration().unwrap_or("").to_string()),
        Value::Reference(r) => core::Value::Reference(*r),
        Value::Unset => core::Value::Unset,
        Value::Derived => core::Value::Derived,
        Value::List(_) => core::Value::List(x.list(v).unwrap_or(&[]).iter().map(|w| value(x, w)).collect()),
        Value::Typed(_) => match x.typed(v) {
            Some((name, params)) => core::Value::Typed(name.to_string(), params.iter().map(|w| value(x, w)).collect()),
            None => core::Value::Unset,
        },
    }
}

impl core::ReaderOps for Ops<'_, '_> {
    fn records(&self, id: usize) -> Option<Vec<core::Record>> {
        let x = self.r.x;
        let i = x.get(id).ok()?;
        Some(i.records().map(|(name, params)| (name.to_string(), params.iter().map(|v| value(x, v)).collect())).collect())
    }
    fn vertex(&mut self, id: usize) -> std::result::Result<core::Vertex, String> {
        let v = self.r.vertex(id).map_err(message)?;
        Ok(self.vertex_handle(v))
    }
    fn curve(&mut self, id: usize) -> std::result::Result<core::Curve, String> {
        let c = self.r.curve(id).map_err(message)?;
        self.r.handles.curves.push(c);
        Ok(core::Curve(self.r.handles.curves.len() - 1))
    }
    fn surface(&mut self, id: usize) -> std::result::Result<core::Surface, String> {
        let s = self.r.surface(id).map_err(message)?;
        self.r.handles.surfaces.push(s);
        Ok(core::Surface(self.r.handles.surfaces.len() - 1))
    }
    fn is_curve(&self, id: usize) -> bool {
        self.r.x.get(id).is_ok_and(|i| is_curve(&i))
    }
    fn three_d(&self, id: usize) -> bool {
        self.r.three_d(id)
    }
    fn trim_range(&mut self, id: usize, c: core::Curve) -> std::result::Result<(f64, f64), String> {
        let (curve, scale) = self.r.handles.curves[c.0].clone();
        self.r.trim_range(id, &curve, scale).map_err(message)
    }
    fn range_between(&self, c: core::Curve, [sx, sy, sz]: [f64; 3], [ex, ey, ez]: [f64; 3], closed: bool) -> (f64, f64) {
        range(&self.r.handles.curves[c.0].0, Point::new(sx, sy, sz), Point::new(ex, ey, ez), closed)
    }
    fn curve_point(&self, c: core::Curve, t: f64) -> [f64; 3] {
        xyz(self.r.handles.curves[c.0].0.point(t))
    }
    fn point(&self, v: core::Vertex) -> [f64; 3] {
        self.r.model.vertex(self.r.handles.vertices[v.0]).map_or([f64::NAN; 3], |v| xyz(v.point()))
    }
    fn tolerance(&self, v: core::Vertex) -> f64 {
        self.r.model.vertex(self.r.handles.vertices[v.0]).map_or(0.0, |v| v.tolerance())
    }
    fn set_tolerance(&mut self, v: core::Vertex, tolerance: f64) {
        if let Err(e) = self.r.model.set_vertex_tolerance(self.r.handles.vertices[v.0], tolerance) {
            self.error.get_or_insert(e.into());
        }
    }
    fn precision(&self) -> f64 {
        self.r.precision
    }
    fn vertex_at(&mut self, [x, y, z]: [f64; 3]) -> core::Vertex {
        match self.r.vertex_at(Point::new(x, y, z)) {
            Ok(v) => self.vertex_handle(v),
            Err(e) => {
                self.error.get_or_insert(e);
                core::Vertex(usize::MAX)
            }
        }
    }
    fn add_edge(&mut self, start: core::Vertex, end: core::Vertex, c: core::Curve, first: f64, last: f64) -> std::result::Result<core::Edge, String> {
        let h = &self.r.handles;
        let (Some(&a), Some(&b)) = (h.vertices.get(start.0), h.vertices.get(end.0)) else { return Err("an edge without its vertices".into()) };
        let curve = h.curves[c.0].0.clone();
        let e = self.r.model.add_edge(a, b, Some(curve), (first, last), crate::tolerance::LINEAR).map_err(message)?;
        Ok(self.edge_handle(e))
    }
    fn note_edge(&mut self, edge: core::Edge, id: usize) {
        let e = self.r.handles.edges[edge.0];
        self.r.edge_instances.insert(e.into(), id);
    }
    fn pcurve(&mut self, edge: &core::EdgeMade, surface_id: usize, s: core::Surface, k: usize) -> std::result::Result<core::Pcurve, String> {
        let h = &self.r.handles;
        let (curve, scale) = h.curves[edge.curve.0].clone();
        let made = EdgeMade { id: h.edges[edge.edge.0], flipped: edge.flipped, curve, first: edge.first, last: edge.last, scale, pcurves: edge.pcurves.clone() };
        let surface = h.surfaces[s.0].clone();
        let p = self.r.coedge_pcurve(&made, surface_id, &surface, k).map_err(message)?;
        self.r.handles.pcurves.push(p);
        Ok(core::Pcurve(self.r.handles.pcurves.len() - 1))
    }
    fn prepare_loop(&mut self, coedges: Vec<core::Coedge>, s: core::Surface) -> std::result::Result<Vec<core::Coedge>, String> {
        let given = self.coedges(&coedges);
        let surface = self.r.handles.surfaces[s.0].clone();
        let mut out = split_at_poles(self.r.model, &mut self.r.gaps, given, &surface, self.r.precision).map_err(message)?;
        align_periods(&mut out, &surface);
        Ok(out
            .into_iter()
            .map(|(e, along, p, a, b)| {
                let e = self.edge_handle(e);
                self.r.handles.pcurves.push(p);
                (e, along, core::Pcurve(self.r.handles.pcurves.len() - 1), a, b)
            })
            .collect())
    }
    fn face(&mut self, s: core::Surface, loops: Vec<(bool, Vec<core::Coedge>)>, same_sense: bool, id: usize) -> std::result::Result<core::Shape, String> {
        let loops = loops.iter().map(|(outer, c)| (*outer, self.coedges(c))).collect();
        let surface = self.r.handles.surfaces[s.0].clone();
        let face = finish_face(self.r.model, &mut self.r.gaps, &surface, crate::tolerance::LINEAR, loops, same_sense).map_err(message)?;
        self.r.face_instances.insert(face.id, id);
        Ok(self.shape(face))
    }
    fn whole_face(&mut self, s: core::Surface, id: usize) -> std::result::Result<core::Shape, String> {
        let surface = self.r.handles.surfaces[s.0].clone();
        let face = crate::make::face_on_surface(self.r.model, surface).map_err(message)?;
        self.r.face_instances.insert(face.id, id);
        Ok(self.shape(face))
    }
    fn finite(&self, s: core::Surface) -> bool {
        let (u1, u2, v1, v2) = crate::geometry::ParametricSurface::bounds(&self.r.handles.surfaces[s.0]);
        [u1, u2, v1, v2].iter().all(|x| x.abs() < crate::tolerance::UNBOUNDED)
    }
    fn reversed(&self, shape: core::Shape) -> core::Shape {
        let r = self.r.handles.shapes.borrow()[shape.0].flipped();
        self.shape(r)
    }
    fn edge_shape(&self, edge: core::Edge, along: bool) -> core::Shape {
        let r = Ref::to(self.r.handles.edges[edge.0]);
        self.shape(if along { r } else { r.flipped() })
    }
    fn shell(&mut self, faces: &[core::Shape], id: usize) -> std::result::Result<core::Shape, String> {
        let mut children = Vec::with_capacity(faces.len());
        for &f in faces {
            let r = self.resolve(f)?;
            let face = FaceId::from_any(r.id).ok_or("a shell's member is not a face")?;
            children.push(if r.reversed { Child::backward(face) } else { Child::forward(face) });
        }
        let shell = self.r.model.add_shell(&children).map_err(message)?;
        let r = Ref::to(shell);
        self.r.shell_instances.insert(r.id, id);
        Ok(self.shape(r))
    }
    fn solid(&mut self, shells: &[core::Shape]) -> std::result::Result<core::Shape, String> {
        let mut children = Vec::with_capacity(shells.len());
        for &s in shells {
            let r = self.resolve(s)?;
            let shell = ShellId::from_any(r.id).ok_or("a solid's member is not a shell")?;
            children.push(if r.reversed { Child::backward(shell) } else { Child::forward(shell) });
        }
        let solid = self.r.model.add_solid(&children).map_err(message)?;
        Ok(self.shape(Ref::to(solid)))
    }
    fn compound(&mut self, items: &[core::Shape]) -> std::result::Result<core::Shape, String> {
        let members = items.iter().map(|&s| self.resolve(s)).collect::<std::result::Result<Vec<_>, String>>()?;
        let c = self.r.model.add_compound(&members).map_err(message)?;
        Ok(self.shape(Ref::to(c)))
    }
    fn wire(&mut self, edges: &[core::Shape], id: usize) -> std::result::Result<core::Shape, String> {
        let members = edges.iter().map(|&s| self.resolve(s)).collect::<std::result::Result<Vec<_>, String>>()?;
        let wire = crate::make::wire(self.r.model, &members).map_err(message)?;
        self.r.item_instances.insert(wire.id, id);
        Ok(self.shape(wire))
    }
    fn free_edge(&mut self, c: core::Curve, first: f64, last: f64, id: usize) -> Option<core::Shape> {
        let curve = self.r.handles.curves[c.0].0.clone();
        let edge = crate::make::edge_from_curve_range(self.r.model, curve, first, last).ok()?;
        self.r.edge_instances.insert(edge.id, id);
        Some(self.shape(edge))
    }
    fn point_vertex(&mut self, id: usize) -> std::result::Result<core::Shape, String> {
        let p = self.r.point(id).map_err(message)?;
        let vertex = crate::make::vertex(self.r.model, p);
        self.r.item_instances.insert(vertex.id, id);
        Ok(self.shape(vertex))
    }
    fn tessellated(&mut self, id: usize) -> std::result::Result<Option<core::Shape>, String> {
        Ok(self.r.tessellated(id).map_err(message)?.map(|r| self.shape(r)))
    }
}

impl Ops<'_, '_> {
    /// The shape behind a handle.
    fn resolve(&self, s: core::Shape) -> std::result::Result<Ref, String> {
        self.r.handles.shapes.borrow().get(s.0).copied().ok_or_else(|| "an unknown shape".into())
    }
}

impl Reader<'_> {
    /// A solid or shell of a representation (`None` for other items, such as placements).
    pub(super) fn body(&mut self, id: usize) -> Result<Option<Ref>> {
        let mut core = std::mem::take(&mut self.core);
        let mut ops = Ops { r: self, error: None };
        let made = core.body(&mut ops, id);
        let error = ops.error.take();
        let made = match made {
            Ok(Some(s)) => Some(ops.resolve(s).map_err(|m| Error::InvalidInput(format!("STEP: {m}")))?),
            Ok(None) => None,
            Err(m) => {
                self.core = core;
                return Err(Error::InvalidInput(format!("STEP: {m}")));
            }
        };
        self.core = core;
        match error {
            Some(e) => Err(e),
            None => Ok(made),
        }
    }
}
