//! Unifying faces and edges that lie on the same geometry: what is left of a model built by
//! booleans, whose faces get split along the other operand's edges.
//!
//! In each shell, neighbouring faces on the same plane or quadric (and facing the same way)
//! become one face, the edges between them dropped; then edges meeting at a vertex of no
//! other edge, on one line or circle, become one edge. Faces that would close round a
//! periodic surface keep one line of the edges between them as the merged face's seam.

use crate::hashing::{FastMap as HashMap, FastSet as HashSet};

use crate::error::Result;
use crate::geometry::curve::{Circle, Curve, Line};
use crate::geometry::curve2::Curve2;
use crate::geometry::project::analytic_pcurve_on_range;
use crate::geometry::surface::Surface;
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::math::{Direction, Point, Point2, Transform2, Transformable2, Vector, Vector2};
use crate::tolerance;
use crate::topo::kernel::child_of;
use crate::topo::{AnyId, EdgeId, FaceId, Kind, LoopRole, Model, Ref, ShellId, SolidId, TypedId, VertexId, WireId};

/// What [`unify_same_domain_with`] merges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnifyOptions {
    pub faces: bool,
    pub edges: bool,
    /// Faces merged only where they lie on the very same surface (pieces of one face split
    /// apart), not on others with the same geometry.
    pub same_surface_only: bool,
}

impl Default for UnifyOptions {
    fn default() -> Self {
        Self { faces: true, edges: true, same_surface_only: false }
    }
}

/// `shape` with faces on the same surfaces, and edges on the same curves, merged. Should
/// the merged shape come out invalid where `shape` is valid, `shape` is returned.
pub fn unify_same_domain(model: &mut Model, shape: Ref) -> Result<Ref> {
    unify_same_domain_with(model, shape, UnifyOptions::default())
}

/// [`unify_same_domain`], merging only faces or only edges if `options` say so.
pub fn unify_same_domain_with(model: &mut Model, shape: Ref, options: UnifyOptions) -> Result<Ref> {
    unify_same_domain_keeping(model, shape, options, &HashSet::default())
}

/// [`unify_same_domain_with`], the faces in `kept` left as they are (not merged with
/// others).
pub(crate) fn unify_same_domain_keeping(model: &mut Model, shape: Ref, options: UnifyOptions, kept: &HashSet<AnyId>) -> Result<Ref> {
    let local = Ref { reversed: false, placement: None, ..shape };
    let result = rebuild(model, local, options, kept)?;
    // A valid shape is not traded for an invalid one.
    if result.id != local.id && !crate::validity::check(model, result).is_valid() && crate::validity::check(model, local).is_valid() {
        return Ok(shape);
    }
    Ok(Ref { reversed: shape.reversed, placement: shape.placement, ..result })
}

/// A new container of `kind` (a shell, solid, solid group or compound) holding `members`
/// (embedded ones of a solid among its embedded parts).
fn container(model: &mut Model, kind: Kind, members: &[Ref]) -> Result<Ref> {
    let id: AnyId = match kind {
        Kind::Shell => {
            let faces = members.iter().map(child_of::<FaceId>).collect::<std::result::Result<Vec<_>, _>>()?;
            model.add_shell(&faces)?.into()
        }
        Kind::Solid => {
            let shells = members.iter().filter(|m| !m.embedded).map(child_of::<ShellId>).collect::<std::result::Result<Vec<_>, _>>()?;
            let solid = model.add_solid(&shells)?;
            for m in members.iter().filter(|m| m.embedded) {
                let at = model.child_count(solid.into())?;
                model.insert_child(solid.into(), at, *m)?;
            }
            solid.into()
        }
        Kind::SolidGroup => {
            let solids = members.iter().map(child_of::<SolidId>).collect::<std::result::Result<Vec<_>, _>>()?;
            model.add_solid_group(&solids)?.into()
        }
        _ => model.add_compound(members)?.into(),
    };
    Ok(Ref::to(id))
}

fn rebuild(model: &mut Model, shape: Ref, options: UnifyOptions, kept: &HashSet<AnyId>) -> Result<Ref> {
    match shape.kind() {
        Kind::Shell => unify_shell(model, shape, options, kept),
        Kind::Compound | Kind::SolidGroup | Kind::Solid => {
            let mut children: Vec<Ref> = model.children(shape.id)?;
            // A compound's own faces are unified together, as if in one shell.
            let faces: Vec<Ref> = children.iter().copied().filter(|c| c.kind() == Kind::Face && c.placement.is_none()).collect();
            if shape.kind() == Kind::Compound && !faces.is_empty() {
                let together = container(model, Kind::Shell, &faces)?;
                let unified = unify_shell(model, together, options, kept)?;
                if unified.id != together.id {
                    let mut members: Vec<Ref> = children.iter().copied().filter(|c| !faces.contains(c)).collect();
                    members.extend(model.children(unified.id)?);
                    let out = container(model, Kind::Compound, &members)?;
                    return rebuild(model, out, options, kept);
                }
                children = model.children(shape.id)?;
            }
            let mut rebuilt = Vec::with_capacity(children.len());
            for child in &children {
                // (A solid's embedded parts are kept as they are.)
                if child.embedded {
                    rebuilt.push(*child);
                    continue;
                }
                let local = Ref { reversed: false, placement: None, ..Ref::to(child.id) };
                rebuilt.push(rebuild(model, local, options, kept)?);
            }
            if rebuilt.iter().zip(&children).all(|(r, c)| r.id == c.id) {
                return Ok(shape);
            }
            let members: Vec<Ref> = rebuilt.iter().zip(&children).map(|(r, c)| Ref { reversed: c.reversed, placement: c.placement, embedded: c.embedded, ..Ref::to(r.id) }).collect();
            container(model, shape.kind(), &members)
        }
        // A face alone: its edges merged, as in a shell of it alone.
        Kind::Face => {
            let alone = container(model, Kind::Shell, &[shape])?;
            let unified = unify_shell(model, alone, options, kept)?;
            match model.children(unified.id)?[..] {
                [face] if unified.id != alone.id => Ok(face),
                _ => Ok(shape),
            }
        }
        Kind::Wire if options.edges => unify_wire(model, shape),
        _ => Ok(shape),
    }
}

/// A wire alone with its edges merged where consecutive ones lie on one line or one circle
/// and meet at a vertex of no other edge of it: lines into the segment between the group's
/// ends, arcs into the arc of the circle they run round together.
fn unify_wire(model: &mut Model, wire: Ref) -> Result<Ref> {
    let Some(w) = WireId::from_any(wire.id) else { return Ok(wire) };
    if wire.placement.is_some() {
        return Ok(wire);
    }
    // (The edges in the order the wire runs them, each the way it runs it.)
    let mut edges: Vec<Ref> = model.wire(w)?.edges().iter().map(|d| Ref::oriented(d.id, d.reversed ^ wire.reversed)).collect();
    if wire.reversed {
        edges.reverse();
    }
    if edges.len() < 2 {
        return Ok(wire);
    }
    let untrimmed = |(c, a, b): (Curve, f64, f64)| match c {
        Curve::Trimmed(t) if matches!(t.basis(), Curve::Line(_) | Curve::Circle(_)) => (t.basis().clone(), a, b),
        c => (c, a, b),
    };
    let ids: Vec<EdgeId> = edges.iter().filter_map(|e| EdgeId::from_any(e.id)).collect();
    let Some(curves) = ids.iter().map(|&e| edge_curve(model, e).map(untrimmed)).collect::<Option<Vec<_>>>() else { return Ok(wire) };
    let ends: Vec<(VertexId, VertexId)> = edges.iter().map(|e| model.ends(e)).collect::<std::result::Result<Vec<_>, _>>()?;
    let mut uses: HashMap<VertexId, usize> = HashMap::default();
    for (a, b) in &ends {
        *uses.entry(*a).or_default() += 1;
        *uses.entry(*b).or_default() += 1;
    }
    // (Each edge joins the one before it where they share a carrier and the vertex between
    // them is theirs alone.)
    let joins = |i: usize, j: usize| ends[i].1 == ends[j].0 && uses[&ends[i].1] == 2 && same_carrier(&curves[i], &curves[j]);
    let n = edges.len();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for i in 0..n {
        match groups.last_mut() {
            Some(g) if joins(*g.last().expect("a group"), i) => g.push(i),
            _ => groups.push(vec![i]),
        }
    }
    // (Round a closed wire: the last group goes on into the first.)
    if groups.len() > 1 && joins(n - 1, 0) {
        let last = groups.pop().expect("groups");
        groups[0].splice(0..0, last);
    }
    if groups.iter().all(|g| g.len() == 1) {
        return Ok(wire);
    }
    let mut out = Vec::with_capacity(groups.len());
    for g in &groups {
        let (first, last) = (g[0], g[g.len() - 1]);
        if g.len() == 1 {
            out.push(edges[first]);
            continue;
        }
        let (start, end) = (ends[first].0, ends[last].1);
        let (p, q) = (model.point(start)?, model.point(end)?);
        let tolerance = g.iter().map(|&i| edge_tol(model, ids[i])).fold(tolerance::LINEAR, f64::max);
        let (curve, from, to, forward) = match &curves[first].0 {
            Curve::Line(_) => {
                let Some(direction) = Direction::try_from_vector(q - p) else { return Ok(wire) };
                (Curve::Line(Line::new(p, direction)), 0.0, p.distance(q), true)
            }
            Curve::Circle(c) => {
                // The arcs' angles together, from the group's start the way the first runs.
                let angle = |x: Point| {
                    let d = x - c.center();
                    d.dot(Vector::from(c.frame().y())).atan2(d.dot(Vector::from(c.frame().x())))
                };
                let sweep: f64 = g.iter().map(|&i| (curves[i].2 - curves[i].1).abs()).sum();
                let along = !edges[first].reversed;
                let a = angle(p);
                if along { (curves[first].0.clone(), a, a + sweep, true) } else { (curves[first].0.clone(), a - sweep, a, false) }
            }
            _ => return Ok(wire),
        };
        let (v0, v1) = if forward { (start, end) } else { (end, start) };
        let id = model.add_edge(v0, v1, Some(curve), (from, to), tolerance)?;
        out.push(Ref::oriented(id, !forward));
    }
    crate::make::wire(model, &out)
}

/// An edge's use in a face's loop, relative to the face.
#[derive(Clone)]
struct Use {
    edge: EdgeId,
    /// Whether the loop runs the edge against its direction.
    reversed: bool,
    pcurve: Option<Curve2>,
    first: f64,
    last: f64,
}

/// A face to be: the original one (as the shell holds it) while unchanged.
struct Spec {
    original: Option<Ref>,
    /// The original faces it is made of.
    sources: Vec<AnyId>,
    /// Reversed in the shell (its loops below as they run on the face's surface the right
    /// way round: a face turned against its surface taken as one reversed in the shell).
    reversed: bool,
    surface: Surface,
    tolerance: f64,
    loops: Vec<Vec<Use>>,
}

fn unify_shell(model: &mut Model, shell: Ref, options: UnifyOptions, kept: &HashSet<AnyId>) -> Result<Ref> {
    // (A merged face found unsound (a pcurve carried over from one piece astray from an edge
    // of another, by more than the edge allows): its pieces left as they are, the rest merged
    // still.)
    let mut frozen: HashSet<AnyId> = kept.clone();
    loop {
        let (out, unsound) = unify_shell_once(model, shell, options, &frozen)?;
        if unsound.is_empty() {
            return Ok(out);
        }
        frozen.extend(unsound);
    }
}

/// [`unify_shell`] with the faces in `frozen` not merged; with the original faces of the
/// merged faces found unsound (the shell then not to be used).
fn unify_shell_once(model: &mut Model, shell: Ref, options: UnifyOptions, frozen: &HashSet<AnyId>) -> Result<(Ref, Vec<AnyId>)> {
    let mut specs: Vec<Spec> = Vec::new();
    for face in model.children(shell.id)? {
        let Some(id) = FaceId::from_any(face.id) else { return Ok((shell, Vec::new())) };
        let (surface, tolerance, flipped, loop_ids) = {
            let f = model.face(id)?;
            (f.surface().clone(), f.tolerance(), f.flipped(), f.loops().to_vec())
        };
        let mut loops = Vec::new();
        for l in loop_ids {
            let mut uses: Vec<Use> = Vec::new();
            for &c in model.loop_(l)?.uses() {
                let record = model.edge_use(c)?;
                let (pcurve, first, last) = match model.curve2_of(c) {
                    Some((p, a, b)) => (Some(p), a, b),
                    None => (None, 0.0, 0.0),
                };
                uses.push(Use { edge: record.edge(), reversed: record.reversed(), pcurve, first, last });
            }
            if flipped {
                uses.reverse();
                for u in &mut uses {
                    u.reversed = !u.reversed;
                }
            }
            loops.push(uses);
        }
        specs.push(Spec { original: Some(face), sources: vec![face.id], reversed: face.reversed ^ flipped, tolerance, surface, loops });
    }
    let mut changed = options.faces && merge_faces(model, &mut specs, options.same_surface_only, frozen);
    if options.edges {
        changed |= drop_seams(&mut specs);
        changed |= merge_edges(model, &mut specs)?;
        changed |= merge_degenerate(model, &mut specs)?;
    }
    if !changed {
        return Ok((shell, Vec::new()));
    }
    let mut faces = Vec::with_capacity(specs.len());
    let mut unsound = Vec::new();
    for spec in specs {
        let face = match spec.original {
            Some(face) => face,
            None => {
                let face = build_face(model, &spec)?;
                if spec.sources.len() > 1 && !crate::validity::check(model, face).is_valid() {
                    unsound.extend(spec.sources.iter().copied());
                }
                Ref { reversed: spec.reversed, ..face }
            }
        };
        faces.push(face);
    }
    Ok((container(model, Kind::Shell, &faces)?, unsound))
}

fn build_face(model: &mut Model, spec: &Spec) -> Result<Ref> {
    // The outer loop (the largest) first.
    let mut order: Vec<usize> = (0..spec.loops.len()).collect();
    order.sort_by(|&a, &b| loop_area(&spec.loops[b]).abs().total_cmp(&loop_area(&spec.loops[a]).abs()));
    let mut loops = Vec::with_capacity(order.len());
    for (k, i) in order.into_iter().enumerate() {
        let mut uses = Vec::new();
        for u in &spec.loops[i] {
            let edge_use = match &u.pcurve {
                Some(p) => {
                    let edge_use = model.add_edge_use_over(u.edge, u.reversed, p.clone(), (u.first.min(u.last), u.first.max(u.last)))?;
                    // (A pcurve carried over from another face's parametrization may stray from
                    // the edge by a few rounding errors more than the edge allows: the edge made
                    // that much more tolerant, up to a hundredth of a micron.)
                    if let Some((curve, first, last)) = edge_curve(model, u.edge) {
                        let stray = (0..=8)
                            .map(|k| {
                                let s = k as f64 / 8.0;
                                let uv = p.point(u.first + (u.last - u.first) * s);
                                spec.surface.point(uv.x, uv.y).distance(curve.point(first + (last - first) * s))
                            })
                            .fold(0.0, f64::max);
                        let tolerance = edge_tol(model, u.edge);
                        if stray > tolerance && stray <= 1e-5 {
                            model.set_edge_tolerance(u.edge, 1.5 * stray)?;
                        }
                    }
                    edge_use
                }
                None => model.add_edge_use(u.edge, u.reversed, None)?,
            };
            uses.push(edge_use);
        }
        loops.push(model.add_loop(&uses, if k == 0 { LoopRole::Outer } else { LoopRole::Inner })?);
    }
    Ok(Ref::to(model.add_face(spec.surface.clone(), spec.tolerance, false, &loops)?))
}

/// Seams a face does without: where a face on a periodic surface runs along a seam edge of
/// its own both ways and its loop closes without it, the pieces after the seam shifted a
/// whole period (a sphere's cap round its seam's meridian, say). The edges the seam ended at
/// may then merge, as a circle round the cap in one edge.
fn drop_seams(specs: &mut [Spec]) -> bool {
    let mut uses: HashMap<EdgeId, usize> = HashMap::default();
    for u in specs.iter().flat_map(|s| s.loops.iter().flatten()) {
        *uses.entry(u.edge).or_default() += 1;
    }
    let mut changed = false;
    for spec in specs.iter_mut() {
        let periods = [spec.surface.u_period(), spec.surface.v_period()];
        if periods.iter().all(Option::is_none) {
            continue;
        }
        let tol = 1e-7;
        for l in 0..spec.loops.len() {
            let uses_here = &spec.loops[l];
            let Some((i, j)) = (0..uses_here.len()).find_map(|i| {
                let e = uses_here[i].edge;
                (uses[&e] == 2).then(|| (i + 1..uses_here.len()).find(|&j| uses_here[j].edge == e).map(|j| (i, j))).flatten()
            }) else {
                continue;
            };
            let n = uses_here.len();
            let a: Vec<usize> = (i + 1..j).collect();
            let b: Vec<usize> = (j + 1..n).chain(0..i).collect();
            if a.is_empty() || uses_here.iter().any(|u| u.pcurve.is_none()) {
                continue;
            }
            let Some(ends) = a.iter().chain(&b).map(|&k| uv_ends(&uses_here[k])).collect::<Option<Vec<_>>>() else { continue };
            let (a_ends, b_ends) = ends.split_at(a.len());
            // The shift taking the pieces after the seam on from those before it: a whole
            // period, closing the loop.
            let shift = if b.is_empty() { Vector2::new(0.0, 0.0) } else { a_ends[a.len() - 1].1 - b_ends[0].0 };
            let whole = |x: f64, period: Option<f64>| match period {
                Some(p) => ((x / p).round() * p - x).abs() <= tol,
                None => x.abs() <= tol,
            };
            if !whole(shift.x, periods[0]) || !whole(shift.y, periods[1]) || (shift.x.abs() <= tol && shift.y.abs() <= tol && !b.is_empty()) {
                continue;
            }
            let last = if b.is_empty() { a_ends[a.len() - 1].1 } else { b_ends[b.len() - 1].1 + shift };
            if (last - a_ends[0].0).length() > tol {
                continue;
            }
            let moved = Transform2::translation(shift);
            let mut new_loop: Vec<Use> = Vec::with_capacity(n - 2);
            for &k in &a {
                let u = &uses_here[k];
                new_loop.push(Use { edge: u.edge, reversed: u.reversed, pcurve: u.pcurve.clone(), first: u.first, last: u.last });
            }
            for &k in &b {
                let u = &uses_here[k];
                new_loop.push(Use { edge: u.edge, reversed: u.reversed, pcurve: u.pcurve.as_ref().map(|p| p.transformed(&moved)), first: u.first, last: u.last });
            }
            spec.loops[l] = new_loop;
            spec.original = None;
            changed = true;
        }
    }
    changed
}

/// The ends of a use, in the direction it runs.
fn ends(model: &Model, edge: EdgeId, reversed: bool) -> (VertexId, VertexId) {
    let (a, b) = model.edge(edge).map(|e| (e.start(), e.end())).expect("a live edge");
    if reversed { (b, a) } else { (a, b) }
}

/// A use's (u, v) at its start and end.
fn uv_ends(u: &Use) -> Option<(Point2, Point2)> {
    let p = u.pcurve.as_ref()?;
    let (s, e) = if u.reversed { (u.last, u.first) } else { (u.first, u.last) };
    Some((p.point(s), p.point(e)))
}

fn loop_area(uses: &[Use]) -> f64 {
    let mut points = Vec::new();
    for u in uses {
        let Some(p) = &u.pcurve else { continue };
        let (a, b) = if u.reversed { (u.last, u.first) } else { (u.first, u.last) };
        for j in 0..8 {
            points.push(p.point(a + (b - a) * j as f64 / 8.0));
        }
    }
    let n = points.len();
    (0..n).map(|i| points[i].x * points[(i + 1) % n].y - points[(i + 1) % n].x * points[i].y).sum::<f64>() / 2.0
}

/// True for planes, quadrics and tori: surfaces whose edges have closed-form pcurves, or
/// pcurves carried from one framing of them to another.
fn elementary(s: &Surface) -> bool {
    matches!(s, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_))
}

/// True if two elementary surfaces are the same point set.
pub(crate) fn same_domain(a: &Surface, b: &Surface) -> bool {
    let tol = tolerance::LINEAR;
    let parallel = |x: Direction, y: Direction| Vector::from(x).cross(Vector::from(y)).length() <= 1e-9;
    let on_axis = |origin: Point, z: Direction, p: Point| {
        let d = p - origin;
        let z = Vector::from(z);
        (d - z * d.dot(z)).length() <= tol
    };
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            parallel(p.normal(), q.normal()) && (q.origin() - p.origin()).dot(Vector::from(p.normal())).abs() <= tol
        }
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            parallel(p.frame().z(), q.frame().z())
                && on_axis(p.frame().origin(), p.frame().z(), q.frame().origin())
                && (p.radius() - q.radius()).abs() <= tol
        }
        (Surface::Cone(p), Surface::Cone(q)) => {
            let (zp, zq) = (Vector::from(p.frame().z()), Vector::from(q.frame().z()));
            let same_way = zp.dot(zq) > 0.0;
            let angle = if same_way { q.semi_angle() } else { -q.semi_angle() };
            parallel(p.frame().z(), q.frame().z())
                && p.apex().distance(q.apex()) <= tol
                && (p.semi_angle() - angle).abs() <= 1e-9
        }
        (Surface::Sphere(p), Surface::Sphere(q)) => {
            p.frame().origin().distance(q.frame().origin()) <= tol && (p.radius() - q.radius()).abs() <= tol
        }
        // (The axis the same way: turned over, the tube's angles would run the other way.)
        (Surface::Torus(p), Surface::Torus(q)) => {
            Vector::from(p.frame().z()).dot(Vector::from(q.frame().z())) > 0.0
                && parallel(p.frame().z(), q.frame().z())
                && p.frame().origin().distance(q.frame().origin()) <= tol
                && (p.major_radius() - q.major_radius()).abs() <= tol
                && (p.minor_radius() - q.minor_radius()).abs() <= tol
        }
        _ => false,
    }
}

/// The unit normal `∂u × ∂v` of an elementary surface at a point on it.
fn normal(surface: &Surface, p: Point) -> Option<Vector> {
    let (u, v) = surface.parameters(p)?;
    let (_, du, dv) = surface.d1(u, v);
    let n = du.cross(dv);
    (n.length() > 1e-12).then(|| n.normalized())
}

fn sign(o: bool) -> f64 {
    if o { -1.0 } else { 1.0 }
}

/// Merges groups of neighbouring faces on the same surface. True if any were.
fn merge_faces(model: &Model, specs: &mut Vec<Spec>, same_surface_only: bool, frozen: &HashSet<AnyId>) -> bool {
    // Where each edge is used.
    let mut uses_of: HashMap<EdgeId, Vec<usize>> = HashMap::default();
    for (fi, spec) in specs.iter().enumerate() {
        for l in &spec.loops {
            for u in l {
                uses_of.entry(u.edge).or_default().push(fi);
            }
        }
    }
    let mut parent: Vec<usize> = (0..specs.len()).collect();
    fn find(parent: &mut [usize], i: usize) -> usize {
        let mut r = i;
        while parent[r] != r {
            r = parent[r];
        }
        parent[i] = r;
        r
    }
    let mut internal: HashSet<EdgeId> = HashSet::default();
    for (&edge, faces) in &uses_of {
        let [f, g] = faces[..] else { continue };
        // (Pieces of one face, on the very same surface, merge whatever the surface: their
        // pcurves are on one parametrization.)
        let pieces = same_surface_only && specs[f].surface == specs[g].surface;
        if [f, g].iter().any(|&k| specs[k].sources.iter().any(|n| frozen.contains(n))) {
            continue;
        }
        if f == g || (!pieces && (!elementary(&specs[f].surface) || !same_domain(&specs[f].surface, &specs[g].surface))) {
            continue;
        }
        if same_surface_only && !pieces {
            continue;
        }
        let Some((curve, first, last)) = edge_curve(model, edge) else { continue };
        let p = curve.point(0.5 * (first + last));
        let (Some(nf), Some(ng)) = (normal(&specs[f].surface, p), normal(&specs[g].surface, p)) else { continue };
        if (nf * sign(specs[f].reversed)).dot(ng * sign(specs[g].reversed)) <= 0.0 {
            continue;
        }
        internal.insert(edge);
        let (a, b) = (find(&mut parent, f), find(&mut parent, g));
        parent[a] = b;
    }
    // (In the order of their first faces: the merged faces come out in the same order
    // whatever the edges' ids.)
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut group_of: HashMap<usize, usize> = HashMap::default();
    for i in 0..specs.len() {
        let r = find(&mut parent, i);
        let g = *group_of.entry(r).or_insert(groups.len());
        if g == groups.len() {
            groups.push(Vec::new());
        }
        groups[g].push(i);
    }
    let mut merged: Vec<(Vec<usize>, Spec)> = Vec::new();
    for group in groups.into_iter().filter(|g| g.len() > 1) {
        // (Faces that would close round a periodic surface: one line of the edges between
        // them left as the merged face's seam, at the surface's own seam where one runs
        // there.)
        let merged_group = merge_group(model, specs, &group, &internal).or_else(|| {
            seam_lines(model, specs, &group, &internal).into_iter().find_map(|seam| {
                let internal: HashSet<EdgeId> = internal.difference(&seam).copied().collect();
                merge_group(model, specs, &group, &internal)
            })
        });
        if std::env::var_os("UNIFY_DEBUG").is_some() && matches!(specs[group[0]].surface, Surface::Sphere(_)) {
            eprintln!("group {:?} sphere surfaces {:?} merged={} seams={:?}", group, group.iter().map(|&i| format!("{:?}", specs[i].surface)).collect::<Vec<_>>(), merged_group.is_some(), seam_lines(model, specs, &group, &internal).iter().map(|l| { let i: HashSet<EdgeId> = internal.difference(l).copied().collect(); let e = *l.iter().next().unwrap(); let (c, a, b) = edge_curve(model, e).unwrap(); (c.point(0.5*(a+b)), merge_group(model, specs, &group, &i).is_some()) }).collect::<Vec<_>>());
        }
        if let Some(mut spec) = merged_group {
            spec.sources = group.iter().flat_map(|&i| specs[i].sources.iter().copied()).collect();
            merged.push((group, spec));
        }
    }
    if merged.is_empty() {
        return false;
    }
    let gone: HashSet<usize> = merged.iter().flat_map(|(g, _)| g.iter().copied()).collect();
    let mut kept: Vec<Spec> = std::mem::take(specs).into_iter().enumerate().filter(|(i, _)| !gone.contains(i)).map(|(_, s)| s).collect();
    kept.extend(merged.into_iter().map(|(_, s)| s));
    *specs = kept;
    true
}

/// The edges between the faces of `group` that could be a seam of the face they merge into:
/// those along one isoparametric line round which its first face's surface is periodic, a set
/// for each such line, the surface's own seam first, then the nearest to it.
fn seam_lines(model: &Model, specs: &[Spec], group: &[usize], internal: &HashSet<EdgeId>) -> Vec<HashSet<EdgeId>> {
    let surface = &specs[group[0]].surface;
    let periods = [surface.u_period(), surface.v_period()];
    if periods.iter().all(Option::is_none) {
        return Vec::new();
    }
    let mut edges: Vec<EdgeId> = group.iter().flat_map(|&s| specs[s].loops.iter().flatten()).map(|u| u.edge).filter(|e| internal.contains(e)).collect();
    edges.sort_unstable();
    edges.dedup();
    // (Each line: the direction across which it runs, its parameter there (within a period
    // from 0), its edges.)
    let mut lines: Vec<(usize, f64, HashSet<EdgeId>)> = Vec::new();
    for edge in edges {
        let Some((curve, first, last)) = edge_curve(model, edge) else { continue };
        // (Within the edge: at a pole, where a meridian may end, the angle round is any.)
        let Some(uvs) = [0.25, 0.5, 0.75].iter().map(|&s| surface.parameters(curve.point(first + (last - first) * s))).collect::<Option<Vec<(f64, f64)>>>() else { continue };
        for (d, period) in periods.iter().enumerate() {
            let Some(period) = *period else { continue };
            let at = |uv: &(f64, f64)| if d == 0 { uv.0 } else { uv.1 };
            let across = |uv: &(f64, f64)| if d == 0 { uv.1 } else { uv.0 };
            // (Within a period of 0, the nearer side: an edge on the seam reads either end.)
            let wrapped = |x: f64| x - (x / period).round() * period;
            let x = wrapped(at(&uvs[0]));
            let tolerance = 1e-9 * period.max(1.0);
            if uvs.iter().any(|uv| wrapped(at(uv) - x).abs() > tolerance) || (across(&uvs[2]) - across(&uvs[0])).abs() <= tolerance {
                continue;
            }
            match lines.iter_mut().find(|(e, y, _)| *e == d && wrapped(x - *y).abs() <= tolerance) {
                Some(line) => {
                    line.2.insert(edge);
                }
                None => lines.push((d, x, HashSet::from_iter([edge]))),
            }
        }
    }
    lines.sort_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
    lines.into_iter().map(|(_, _, edges)| edges).collect()
}

/// One face for a group, on its first face's surface; `None` where that does not work out
/// (no closed-form pcurves, a loop closing round a period).
fn merge_group(model: &Model, specs: &[Spec], group: &[usize], internal: &HashSet<EdgeId>) -> Option<Spec> {
    let base = &specs[group[0]];
    let surface = base.surface.clone();
    let reversed = base.reversed;
    // The new face's loops: the group's loops spliced where they meet, each followed in its
    // own order (backwards in a face turned the other way in the shell) until an edge between
    // the group's faces, then on from that edge's other use (seams, used twice by one face,
    // are kept).
    let after = |s: usize, l: usize, i: usize| {
        let n = specs[s].loops[l].len();
        (s, l, if specs[s].reversed == reversed { (i + 1) % n } else { (i + n - 1) % n })
    };
    let mut twin: HashMap<(usize, usize, usize), (usize, usize, usize)> = HashMap::default();
    let mut by_edge: HashMap<EdgeId, Vec<(usize, usize, usize)>> = HashMap::default();
    for &s in group {
        for (l, uses) in specs[s].loops.iter().enumerate() {
            for (i, u) in uses.iter().enumerate() {
                if internal.contains(&u.edge) {
                    by_edge.entry(u.edge).or_default().push((s, l, i));
                }
            }
        }
    }
    for places in by_edge.values() {
        let [a, b] = places[..] else { return None };
        twin.insert(a, b);
        twin.insert(b, a);
    }
    let mut done: HashSet<(usize, usize, usize)> = HashSet::default();
    let mut loops = Vec::new();
    for &s in group {
        for (l, uses) in specs[s].loops.iter().enumerate() {
            for i in 0..uses.len() {
                let start = (s, l, i);
                if done.contains(&start) || twin.contains_key(&start) {
                    continue;
                }
                let mut chain: Vec<Use> = Vec::new();
                let mut at = start;
                loop {
                    if !done.insert(at) {
                        // Back where it started, or (inconsistent loops) elsewhere.
                        if at != start {
                            return None;
                        }
                        break;
                    }
                    let (fs, fl, fi) = at;
                    let spec = &specs[fs];
                    let u = &spec.loops[fl][fi];
                    let in_shell = u.reversed ^ spec.reversed;
                    let (pcurve, first, last) = match edge_curve(model, u.edge) {
                        // (A degenerate edge, at a pole: no curve in space, its pcurve the
                        // face's own, carried onto the group's surface.)
                        None if spec.surface == surface => (u.pcurve.clone()?, u.first, u.last),
                        None => (u.pcurve.as_ref()?.transformed(&reparametrization(&spec.surface, &surface)?), u.first, u.last),
                        Some((curve, first, last)) => {
                            // A closed-form pcurve, else (a section traced between faces of boolean
                            // operands) the face's own, on the very surface.
                            // (Not where it misses the edge's ends: a line a hair off the surface's
                            // ruling, as a cut near tangency leaves one, takes the face's own.)
                            let fits = |p: &Curve2| {
                                let tolerance = edge_tol(model, u.edge).max(tolerance::LINEAR);
                                [first, last].iter().all(|&t| {
                                    let uv = p.point(t);
                                    surface.point(uv.x, uv.y).distance(curve.point(t)) <= tolerance
                                })
                            };
                            match analytic_pcurve_on_range(&curve, &surface, first, last).filter(|p| u.pcurve.is_none() || fits(p)) {
                                Some(p) => (p, first, last),
                                None if spec.surface == surface => (u.pcurve.clone()?, u.first, u.last),
                                None => (u.pcurve.as_ref()?.transformed(&reparametrization(&spec.surface, &surface)?), u.first, u.last),
                            }
                        }
                    };
                    chain.push(Use { edge: u.edge, reversed: in_shell ^ reversed, pcurve: Some(pcurve), first, last });
                    // The next use, across edges between the group's faces.
                    let mut next = after(fs, fl, fi);
                    let mut steps = 0;
                    while let Some(&other) = twin.get(&next) {
                        done.insert(next);
                        done.insert(other);
                        next = after(other.0, other.1, other.2);
                        steps += 1;
                        if steps > 4 * group.len() + 64 {
                            return None;
                        }
                    }
                    at = next;
                }
                if !align(&mut chain, &surface) {
                    return None;
                }
                loops.push(chain);
            }
        }
    }
    gather(&mut loops, &surface);
    let tolerance = group.iter().map(|&i| specs[i].tolerance).fold(0.0, f64::max);
    Some(Spec { original: None, sources: Vec::new(), reversed, surface, tolerance, loops })
}

/// The map from `from`'s parameters to `to`'s, for a plane or cylinder on the very same
/// point set, framed otherwise.
fn reparametrization(from: &Surface, to: &Surface) -> Option<Transform2> {
    match (from, to) {
        (Surface::Plane(a), Surface::Plane(b)) => {
            let (a, b) = (a.frame(), b.frame());
            let (x, y) = (Vector::from(b.x()), Vector::from(b.y()));
            let (ax, ay) = (Vector::from(a.x()), Vector::from(a.y()));
            let o = a.origin() - b.origin();
            Some(Transform2::orthogonal([[ax.dot(x), ay.dot(x)], [ax.dot(y), ay.dot(y)]], Vector2::new(o.dot(x), o.dot(y))))
        }
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            let (a, b) = (a.frame(), b.frame());
            let (x, y, z) = (Vector::from(b.x()), Vector::from(b.y()), Vector::from(b.z()));
            // (Round the same way about the axis, or the other way where it points the other
            // way, from the angle of the one's start round the other.)
            let s = Vector::from(a.z()).dot(z).signum();
            let turn = Vector::from(a.x()).dot(y).atan2(Vector::from(a.x()).dot(x));
            Some(Transform2::orthogonal([[s, 0.0], [0.0, s]], Vector2::new(turn, (a.origin() - b.origin()).dot(z))))
        }
        // (One cone, its axis the same way: round from the one's start, and along its lines
        // by how far apart their reference circles are.)
        (Surface::Cone(a), Surface::Cone(b)) => {
            let (fa, fb) = (a.frame(), b.frame());
            let (x, y, z) = (Vector::from(fb.x()), Vector::from(fb.y()), Vector::from(fb.z()));
            let cos = b.semi_angle().cos();
            if Vector::from(fa.z()).dot(z) <= 0.0 || (a.semi_angle() - b.semi_angle()).abs() > 1e-9 || cos.abs() < 1e-9 {
                return None;
            }
            let turn = Vector::from(fa.x()).dot(y).atan2(Vector::from(fa.x()).dot(x));
            Some(Transform2::orthogonal([[1.0, 0.0], [0.0, 1.0]], Vector2::new(turn, (fa.origin() - fb.origin()).dot(z) / cos)))
        }
        // (One torus, its axis the same way: round from the one's start, the tube the same.)
        (Surface::Torus(a), Surface::Torus(b)) => {
            let (fa, fb) = (a.frame(), b.frame());
            let (x, y, z) = (Vector::from(fb.x()), Vector::from(fb.y()), Vector::from(fb.z()));
            if Vector::from(fa.z()).dot(z) <= 0.0 {
                return None;
            }
            let turn = Vector::from(fa.x()).dot(y).atan2(Vector::from(fa.x()).dot(x));
            Some(Transform2::orthogonal([[1.0, 0.0], [0.0, 1.0]], Vector2::new(turn, 0.0)))
        }
        _ => None,
    }
}

/// Shifts loops by whole periods into the span of the largest one (each aligned from its own
/// first pcurve, a hole may come out a period away from the loop around it).
fn gather(loops: &mut [Vec<Use>], surface: &Surface) {
    let periods = [surface.u_period(), surface.v_period()];
    if loops.len() < 2 || periods.iter().all(Option::is_none) {
        return;
    }
    let span = |uses: &[Use]| -> ([f64; 2], [f64; 2]) {
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for (a, b) in uses.iter().filter_map(uv_ends) {
            for p in [a, b] {
                lo = [lo[0].min(p.x), lo[1].min(p.y)];
                hi = [hi[0].max(p.x), hi[1].max(p.y)];
            }
        }
        (lo, hi)
    };
    let largest = (0..loops.len()).max_by(|&a, &b| loop_area(&loops[a]).abs().total_cmp(&loop_area(&loops[b]).abs())).expect("loops");
    let (lo, hi) = span(&loops[largest]);
    for (k, uses) in loops.iter_mut().enumerate() {
        if k == largest {
            continue;
        }
        let (a, b) = span(uses);
        let mut shift = [0.0; 2];
        for d in 0..2 {
            let Some(p) = periods[d] else { continue };
            // (The middle of the loop brought nearest the middle of the largest.)
            shift[d] = ((0.5 * (lo[d] + hi[d]) - 0.5 * (a[d] + b[d])) / p).round() * p;
        }
        if shift != [0.0; 2] {
            let t = Transform2::translation(Vector2::new(shift[0], shift[1]));
            for u in uses.iter_mut() {
                u.pcurve = u.pcurve.as_ref().map(|p| p.transformed(&t));
            }
        }
    }
}

/// Shifts the pcurves of a loop by whole periods so that each starts where the one before
/// ends; false if the loop then does not close (it runs round a period).
fn align(uses: &mut [Use], surface: &Surface) -> bool {
    let periods = [surface.u_period(), surface.v_period()];
    let shift = |period: Option<f64>, target: f64, at: f64| period.map_or(0.0, |p| ((target - at) / p).round() * p);
    let mut previous: Option<Point2> = None;
    for u in uses.iter_mut() {
        let Some((start, end)) = uv_ends(u) else { return false };
        if let Some(prev) = previous {
            let (du, dv) = (shift(periods[0], prev.x, start.x), shift(periods[1], prev.y, start.y));
            if du != 0.0 || dv != 0.0 {
                let t = Transform2::translation(Vector2::new(du, dv));
                u.pcurve = u.pcurve.as_ref().map(|p| p.transformed(&t));
            }
            previous = Some(Point2::new(end.x + du, end.y + dv));
        } else {
            previous = Some(end);
        }
    }
    let (Some(first), Some(last)) = (uses.first().and_then(uv_ends), previous) else { return false };
    (first.0.x - last.x).abs() <= 1e-6 && (first.0.y - last.y).abs() <= 1e-6
}

/// Merges chains of edges joined at vertices of no other edge, along one line or circle,
/// into single edges. True if any were.
/// Merges degenerate edges one after another in a loop (at a pole, where faces round it
/// were merged): one edge, its pcurve the line along both. True if any were.
fn merge_degenerate(model: &mut Model, specs: &mut [Spec]) -> Result<bool> {
    let mut uses: HashMap<EdgeId, usize> = HashMap::default();
    for u in specs.iter().flat_map(|s| s.loops.iter().flatten()) {
        *uses.entry(u.edge).or_default() += 1;
    }
    let degenerate = |model: &Model, e: EdgeId| model.edge(e).is_ok_and(|e| e.is_degenerate());
    let mut changed = false;
    for spec in specs.iter_mut() {
        for l in 0..spec.loops.len() {
            loop {
                let n = spec.loops[l].len();
                if n < 3 {
                    break;
                }
                // Two degenerate uses in a row, each the edge's only one, their pcurves
                // continuing one another along a line.
                let found = (0..n).find_map(|i| {
                    let (a, b) = (&spec.loops[l][i], &spec.loops[l][(i + 1) % n]);
                    if a.edge == b.edge || uses[&a.edge] != 1 || uses[&b.edge] != 1 || !degenerate(model, a.edge) || !degenerate(model, b.edge) {
                        return None;
                    }
                    let (va, vb) = (ends(model, a.edge, false).0, ends(model, b.edge, false).0);
                    let ((s, m), (m2, e)) = (uv_ends(a)?, uv_ends(b)?);
                    let (along, rest) = (m - s, e - m2);
                    let length = (e - s).length();
                    let straight = (va == vb && m.distance(m2) <= 1e-9 && length > 1e-12)
                        .then(|| along.cross(rest).abs() <= 1e-9 * along.length().max(1e-12) * rest.length().max(1e-12) && along.dot(rest) >= 0.0)
                        .unwrap_or(false);
                    straight.then_some((i, va, s, e, length))
                });
                let Some((i, vertex, start, end, length)) = found else { break };
                let tolerance = edge_tol(model, spec.loops[l][i].edge).max(edge_tol(model, spec.loops[l][(i + 1) % n].edge));
                // (No curve in space: its range is its pcurve's.)
                let edge = model.add_edge(vertex, vertex, None, (0.0, length), tolerance)?;
                let line = crate::geometry::curve2::Line2::new(start, crate::math::Direction2::from_vector(end - start));
                let merged = Use { edge, reversed: false, pcurve: Some(Curve2::Line(line)), first: 0.0, last: length };
                let j = (i + 1) % n;
                spec.loops[l][i] = merged;
                spec.loops[l].remove(j);
                *uses.entry(edge).or_default() = 1;
                spec.original = None;
                changed = true;
            }
        }
    }
    Ok(changed)
}

fn merge_edges(model: &mut Model, specs: &mut [Spec]) -> Result<bool> {
    // The edges at each vertex, and each edge's ends.
    let mut at_vertex: HashMap<VertexId, Vec<EdgeId>> = HashMap::default();
    let mut edges: Vec<EdgeId> = Vec::new();
    let mut seen: HashSet<EdgeId> = HashSet::default();
    for spec in specs.iter() {
        for l in &spec.loops {
            for u in l {
                if seen.insert(u.edge) {
                    edges.push(u.edge);
                    let (a, b) = ends(model, u.edge, false);
                    at_vertex.entry(a).or_default().push(u.edge);
                    if b != a {
                        at_vertex.entry(b).or_default().push(u.edge);
                    }
                }
            }
        }
    }
    // (A trimmed line or circle as that line or circle, over the same parameters.)
    let untrimmed = |(c, a, b): (Curve, f64, f64)| match c {
        Curve::Trimmed(t) if matches!(t.basis(), Curve::Line(_) | Curve::Circle(_)) => (t.basis().clone(), a, b),
        c => (c, a, b),
    };
    let curves: HashMap<EdgeId, (Curve, f64, f64)> = edges.iter().filter_map(|&e| Some((e, untrimmed(edge_curve(model, e)?)))).collect();
    // The faces using each edge.
    let mut faces_of: HashMap<EdgeId, Vec<usize>> = HashMap::default();
    for (si, spec) in specs.iter().enumerate() {
        for u in spec.loops.iter().flatten() {
            faces_of.entry(u.edge).or_default().push(si);
        }
    }
    for faces in faces_of.values_mut() {
        faces.sort_unstable();
    }
    // The other edge at a vertex of two, if the two lie on one line or circle, or are other
    // curves (pieces of one section) between the same two faces.
    let general = |c: &(Curve, f64, f64)| !matches!(c.0, Curve::Line(_) | Curve::Circle(_));
    let continues = |e: EdgeId, v: VertexId| -> Option<EdgeId> {
        let list = at_vertex.get(&v)?;
        let [x, y] = list[..] else { return None };
        let f = if x == e { y } else { x };
        let (ce, cf) = (curves.get(&e)?, curves.get(&f)?);
        let one_section = general(ce) && general(cf) && faces_of.get(&e)?.len() == 2 && faces_of.get(&e) == faces_of.get(&f);
        (f != e && (same_carrier(ce, cf) || one_section)).then_some(f)
    };
    let mut in_chain: HashSet<EdgeId> = HashSet::default();
    let mut changed = false;
    for &e in &edges {
        if in_chain.contains(&e) || !curves.contains_key(&e) {
            continue;
        }
        // Grown both ways from e: edges in order, with the vertices between and at the ends.
        let (a, b) = ends(model, e, false);
        if a == b {
            continue;
        }
        let mut chain: Vec<EdgeId> = vec![e];
        let mut members: HashSet<EdgeId> = [e].into_iter().collect();
        let (mut head, mut tail) = (a, b);
        let mut cyclic = false;
        for forwards in [true, false] {
            loop {
                let (last, at) = if forwards { (*chain.last().expect("edge"), tail) } else { (chain[0], head) };
                let Some(next) = continues(last, at) else { break };
                if members.contains(&next) {
                    cyclic = true;
                    break;
                }
                let (p, q) = ends(model, next, false);
                if p == q {
                    break;
                }
                let far = if p == at { q } else { p };
                members.insert(next);
                if forwards {
                    chain.push(next);
                    tail = far;
                } else {
                    chain.insert(0, next);
                    head = far;
                }
            }
            if cyclic {
                break;
            }
        }
        in_chain.extend(chain.iter().copied());
        if cyclic && chain.len() >= 2 {
            changed |= merge_cycle(model, specs, &chain, &curves)?;
            continue;
        }
        // (Arcs of a circle ending where they start, at a vertex of other edges too (a
        // seam's): one closed edge round it.)
        let closed_circle = head == tail && matches!(curves[&e].0, Curve::Circle(_));
        if cyclic || chain.len() < 2 || (head == tail && !closed_circle) {
            continue;
        }
        changed |= merge_chain(model, specs, &chain, head, tail, &curves)?;
    }
    Ok(changed)
}

/// Arcs of one circle going all the way round it (split where a seam, now gone, met it), in
/// faces whose loops are those arcs alone: one closed edge round the circle, from the first
/// arc's start, its pcurves fitted from where each loop's first arc starts.
fn merge_cycle(model: &mut Model, specs: &mut [Spec], chain: &[EdgeId], curves: &HashMap<EdgeId, (Curve, f64, f64)>) -> Result<bool> {
    let tau = std::f64::consts::TAU;
    let Curve::Circle(_) = &curves[&chain[0]].0 else { return Ok(false) };
    let span: f64 = chain.iter().map(|e| (curves[e].2 - curves[e].1).abs()).sum();
    if (span - tau).abs() > 1e-9 {
        return Ok(false);
    }
    let members: HashSet<EdgeId> = chain.iter().copied().collect();
    let (head, _) = ends(model, chain[0], false);
    let circle = curves[&chain[0]].0.clone();
    let start = curves[&chain[0]].1;
    let (first, last) = (start, start + tau);
    let tolerance = chain.iter().map(|&e| edge_tol(model, e)).fold(0.0, f64::max);
    let mut replacements: Vec<(usize, usize, Use)> = Vec::new();
    for (si, spec) in specs.iter().enumerate() {
        for (li, l) in spec.loops.iter().enumerate() {
            if !l.iter().any(|u| members.contains(&u.edge)) {
                continue;
            }
            if l.len() != chain.len() || !l.iter().all(|u| members.contains(&u.edge)) {
                return Ok(false);
            }
            let Some(u0) = l.iter().find(|u| u.edge == chain[0]) else { return Ok(false) };
            // (Run as the first arc runs in it, from its start at the head.)
            let Some((at_head, _)) = uv_ends(&Use { edge: u0.edge, reversed: false, pcurve: u0.pcurve.clone(), first: u0.first, last: u0.last }) else { return Ok(false) };
            let Some(pcurve) = crate::geometry::project::pcurve_on_range_from(&circle, &spec.surface, first, last, &[tolerance.max(1e-7)], Some((at_head.x, at_head.y))) else { return Ok(false) };
            replacements.push((si, li, Use { edge: chain[0], reversed: u0.reversed, pcurve: Some(Curve2::BSpline(pcurve)), first, last }));
        }
    }
    if replacements.is_empty() {
        return Ok(false);
    }
    let edge = model.add_edge(head, head, Some(circle), (first, last), tolerance)?;
    for (si, li, mut u) in replacements {
        u.edge = edge;
        specs[si].original = None;
        specs[si].loops[li] = vec![u];
    }
    Ok(true)
}

/// True if two edges' curves are one line or one circle.
fn same_carrier(a: &(Curve, f64, f64), b: &(Curve, f64, f64)) -> bool {
    let tol = tolerance::LINEAR;
    match (&a.0, &b.0) {
        (Curve::Line(x), Curve::Line(y)) => {
            let dx = Vector::from(x.direction);
            let off = |p: Point| {
                let d = p - x.origin;
                (d - dx * d.dot(dx)).length()
            };
            dx.cross(Vector::from(y.direction)).length() <= 1e-9 && off(y.origin) <= tol
        }
        (Curve::Circle(x), Curve::Circle(y)) => {
            let axis = |c: &Circle| Vector::from(c.frame().x()).cross(Vector::from(c.frame().y()));
            x.center().distance(y.center()) <= tol && (x.radius() - y.radius()).abs() <= tol && axis(x).cross(axis(y)).length() <= 1e-9
        }
        _ => false,
    }
}

/// [`merge_general_chain`] for pieces of one curve over abutting ranges, with one pcurve in
/// each face (as a face split and merged back leaves its edges): the curve itself over their
/// union, and the pcurve likewise. `None` where the chain is not so.
fn merge_pieces_of_one_curve(
    model: &mut Model,
    specs: &mut [Spec],
    chain: &[EdgeId],
    head: VertexId,
    tail: VertexId,
    curves: &HashMap<EdgeId, (Curve, f64, f64)>,
) -> Result<Option<bool>> {
    let curve = &curves[&chain[0]].0;
    if chain.iter().any(|e| &curves[e].0 != curve) {
        return Ok(None);
    }
    let mut ranges: Vec<(f64, f64)> = chain.iter().map(|e| { let (_, a, b) = curves[e]; (a.min(b), a.max(b)) }).collect();
    ranges.sort_by(|x, y| x.0.total_cmp(&y.0));
    if ranges.windows(2).any(|w| (w[1].0 - w[0].1).abs() > 1e-9 * (1.0 + w[0].1.abs())) {
        return Ok(None);
    }
    let (first, last) = (ranges[0].0, ranges[ranges.len() - 1].1);
    // The edge runs along the curve from the vertex at its start.
    let (pa, pb) = (model.point(head).expect("a live vertex"), model.point(tail).expect("a live vertex"));
    let (start, end) = if curve.point(first).distance(pa) <= curve.point(first).distance(pb) { (head, tail) } else { (tail, head) };
    let members: HashSet<EdgeId> = chain.iter().copied().collect();
    let mut replacements: Vec<(usize, usize, usize, usize, Use)> = Vec::new();
    for (si, spec) in specs.iter().enumerate() {
        for (li, l) in spec.loops.iter().enumerate() {
            let n = l.len();
            if !l.iter().any(|u| members.contains(&u.edge)) {
                continue;
            }
            if n <= chain.len() {
                return Ok(None);
            }
            let Some(begin) = (0..n).find(|&i| members.contains(&l[i].edge) && !members.contains(&l[(i + n - 1) % n].edge)) else {
                return Ok(None);
            };
            let count = (0..n).take_while(|&k| members.contains(&l[(begin + k) % n].edge)).count();
            if count != chain.len() || l.iter().filter(|u| members.contains(&u.edge)).count() != count {
                return Ok(None);
            }
            // One pcurve for all the pieces, used all the same way.
            let uses: Vec<&Use> = (0..count).map(|k| &l[(begin + k) % n]).collect();
            let (Some(pcurve), reversed) = (uses[0].pcurve.clone(), uses[0].reversed) else { return Ok(None) };
            if uses.iter().any(|u| u.pcurve.as_ref() != Some(&pcurve) || u.reversed != reversed) {
                return Ok(None);
            }
            let u = Use { edge: chain[0], reversed, pcurve: Some(pcurve), first, last };
            replacements.push((si, li, begin, count, u));
        }
    }
    if replacements.is_empty() {
        return Ok(None);
    }
    let tolerance = chain.iter().map(|&e| edge_tol(model, e)).fold(tolerance::LINEAR, f64::max);
    let edge = model.add_edge(start, end, Some(curve.clone()), (first, last), tolerance)?;
    for (si, li, begin, count, mut u) in replacements {
        u.edge = edge;
        let spec = &mut specs[si];
        spec.original = None;
        let l = &mut spec.loops[li];
        l.rotate_left(begin);
        l.splice(0..count, std::iter::once(u));
    }
    Ok(Some(true))
}

/// Replaces a chain of edges (in order, from vertex `head` to `tail`) by one edge in every
/// loop using them, if each such face takes a closed-form pcurve for it. True if done.
fn merge_chain(
    model: &mut Model,
    specs: &mut [Spec],
    chain: &[EdgeId],
    head: VertexId,
    tail: VertexId,
    curves: &HashMap<EdgeId, (Curve, f64, f64)>,
) -> Result<bool> {
    let (pa, pb) = (model.point(head).expect("a live vertex"), model.point(tail).expect("a live vertex"));
    let (first_curve, f0, l0) = &curves[&chain[0]];
    let (curve, first, last) = match first_curve {
        Curve::Line(_) => {
            let Some(direction) = Direction::try_from_vector(pb - pa) else { return Ok(false) };
            (Curve::Line(Line::new(pa, direction)), 0.0, pa.distance(pb))
        }
        Curve::Circle(_) => {
            let span: f64 = chain.iter().map(|e| (curves[e].2 - curves[e].1).abs()).sum();
            if (head == tail) != (span >= std::f64::consts::TAU - 1e-9) || span > std::f64::consts::TAU + 1e-9 {
                return Ok(false);
            }
            // Along the chain from head: the first edge's circle, turned to run that way.
            let (s, _) = ends(model, chain[0], false);
            let mut circle = first_curve.clone();
            if s != head {
                circle.reverse();
            }
            let _ = (f0, l0);
            let tau = std::f64::consts::TAU;
            let start = crate::geometry::extrema::nearest_on_curve(pa, &circle, 0.0, tau).parameter;
            // The end at the tail vertex itself, near where the spans add up to.
            let guess = start + span;
            let at_tail = crate::geometry::extrema::nearest_on_curve(pb, &circle, 0.0, tau).parameter;
            let end = if head == tail { start + tau } else { at_tail + ((guess - at_tail) / tau).round() * tau };
            if !(end > start) {
                return Ok(false);
            }
            (circle, start, end)
        }
        _ => return merge_general_chain(model, specs, chain, head, tail, curves),
    };
    let members: HashSet<EdgeId> = chain.iter().copied().collect();
    // Each loop's runs of the chain's edges (two on a seam, one each side of it): where each
    // starts, and the new use.
    let mut replacements: Vec<(usize, usize, Vec<(usize, Use)>)> = Vec::new();
    for (si, spec) in specs.iter().enumerate() {
        for (li, l) in spec.loops.iter().enumerate() {
            let n = l.len();
            if !l.iter().any(|u| members.contains(&u.edge)) {
                continue;
            }
            if n < chain.len() || (n == chain.len() && head != tail) {
                return Ok(false);
            }
            // A run starts after a use not in the chain; in a loop of the chain alone (round
            // a circle), at the head, along the chain or back.
            let begins: Vec<usize> = if n == chain.len() {
                let along = |k: usize| ends(model, l[k].edge, l[k].reversed).0 == head;
                (0..n).filter(|&i| (l[i].edge == chain[0] || l[i].edge == chain[chain.len() - 1]) && along(i)).take(1).collect()
            } else {
                (0..n).filter(|&i| members.contains(&l[i].edge) && !members.contains(&l[(i + n - 1) % n].edge)).collect()
            };
            if begins.is_empty() || begins.len() > 2 || l.iter().filter(|u| members.contains(&u.edge)).count() != begins.len() * chain.len() {
                return Ok(false);
            }
            let mut runs = Vec::new();
            for &begin in &begins {
                let count = (0..n).take_while(|&k| members.contains(&l[(begin + k) % n].edge)).count();
                if count != chain.len() {
                    return Ok(false);
                }
                let first_use = &l[begin];
                // (Round a closed circle, both ends at the head: along the chain where the run
                // starts with its first edge.)
                let forward = if head == tail { first_use.edge == chain[0] && (chain.len() > 1 || ends(model, first_use.edge, first_use.reversed).0 == head) } else { ends(model, first_use.edge, first_use.reversed).0 == head };
                let reversed = !forward;
                let Some(pcurve) = analytic_pcurve_on_range(&curve, &spec.surface, first, last) else { return Ok(false) };
                let mut u = Use { edge: chain[0], reversed, pcurve: Some(pcurve), first, last };
                let (Some((start, _)), Some((new_start, _))) = (uv_ends(first_use), uv_ends(&u)) else { return Ok(false) };
                let shift = |period: Option<f64>, target: f64, at: f64| period.map_or(0.0, |p| ((target - at) / p).round() * p);
                let (du, dv) = (shift(spec.surface.u_period(), start.x, new_start.x), shift(spec.surface.v_period(), start.y, new_start.y));
                if du != 0.0 || dv != 0.0 {
                    u.pcurve = u.pcurve.map(|p| p.transformed(&Transform2::translation(Vector2::new(du, dv))));
                }
                runs.push((begin, u));
            }
            replacements.push((si, li, runs));
        }
    }
    if replacements.is_empty() {
        return Ok(false);
    }
    let tolerance = chain.iter().map(|&e| edge_tol(model, e)).fold(0.0, f64::max);
    let edge = model.add_edge(head, tail, Some(curve), (first, last), tolerance)?;
    for (si, li, runs) in replacements {
        let spec = &mut specs[si];
        spec.original = None;
        let l = &mut spec.loops[li];
        let n = l.len();
        // Each run's uses replaced by the one (rotated so that the first run starts the
        // loop: no run wraps round; the later ones replaced first, so that the earlier ones'
        // places hold).
        let offset = runs[0].0;
        l.rotate_left(offset);
        let mut runs: Vec<(usize, Use)> = runs.into_iter().map(|(b, u)| ((b + n - offset) % n, Use { edge, ..u })).collect();
        runs.sort_by_key(|r| std::cmp::Reverse(r.0));
        for (begin, u) in runs {
            l.splice(begin..begin + chain.len(), std::iter::once(u));
        }
    }
    Ok(true)
}

/// [`merge_chain`] for a chain of other curves (pieces of one section between two faces):
/// one curve fitted through points along them, and in each face a pcurve fitted through its
/// own pcurves' points there, both by the chord length along the chain.
fn merge_general_chain(
    model: &mut Model,
    specs: &mut [Spec],
    chain: &[EdgeId],
    head: VertexId,
    tail: VertexId,
    curves: &HashMap<EdgeId, (Curve, f64, f64)>,
) -> Result<bool> {
    if let Some(done) = merge_pieces_of_one_curve(model, specs, chain, head, tail, curves)? {
        return Ok(done);
    }
    const SAMPLES: usize = 32;
    // Each edge's parameters along the chain, from head to tail.
    let mut at = head;
    let mut runs: Vec<(EdgeId, Vec<f64>)> = Vec::new();
    for (k, &e) in chain.iter().enumerate() {
        let (s, f) = ends(model, e, false);
        let (_, a, b) = curves[&e];
        let (from, to, next) = if s == at { (a, b, f) } else if f == at { (b, a, s) } else { return Ok(false) };
        let skip = usize::from(k > 0);
        runs.push((e, (skip..=SAMPLES).map(|i| from + (to - from) * i as f64 / SAMPLES as f64).collect()));
        at = next;
    }
    if at != tail {
        return Ok(false);
    }
    let points: Vec<Point> = runs.iter().flat_map(|(e, ts)| ts.iter().map(|&t| curves[e].0.point(t))).collect();
    let mut params = vec![0.0];
    for w in points.windows(2) {
        params.push(params[params.len() - 1] + w[0].distance(w[1]));
    }
    let length = params[params.len() - 1];
    if !(length > 0.0) {
        return Ok(false);
    }
    let Ok(fitted) = crate::geometry::fit::interpolate_with_parameters(&points, &params) else { return Ok(false) };
    // Within the chain's tolerance of the curves, halfway between the samples.
    let tolerance = chain.iter().map(|&e| edge_tol(model, e)).fold(tolerance::LINEAR, f64::max);
    let mut k = 0;
    for (e, ts) in &runs {
        for w in ts.windows(2) {
            let s = 0.5 * (params[k] + params[k + 1]);
            if fitted.point(s).distance(curves[e].0.point(0.5 * (w[0] + w[1]))) > tolerance {
                return Ok(false);
            }
            k += 1;
        }
        k += 1;
    }
    let members: HashSet<EdgeId> = chain.iter().copied().collect();
    let mut replacements: Vec<(usize, usize, usize, usize, Use)> = Vec::new();
    for (si, spec) in specs.iter().enumerate() {
        for (li, l) in spec.loops.iter().enumerate() {
            let n = l.len();
            if !l.iter().any(|u| members.contains(&u.edge)) {
                continue;
            }
            if n <= chain.len() {
                return Ok(false);
            }
            let Some(begin) = (0..n).find(|&i| members.contains(&l[i].edge) && !members.contains(&l[(i + n - 1) % n].edge)) else {
                return Ok(false);
            };
            let count = (0..n).take_while(|&k| members.contains(&l[(begin + k) % n].edge)).count();
            if count != chain.len() || l.iter().filter(|u| members.contains(&u.edge)).count() != count {
                return Ok(false);
            }
            // The face's own pcurves at the chain's points, unwrapped across its periods.
            let mut uv: Vec<Point2> = Vec::with_capacity(points.len());
            for (e, ts) in &runs {
                let Some(pcurve) = l.iter().find(|u| u.edge == *e).and_then(|u| u.pcurve.as_ref()) else { return Ok(false) };
                for &t in ts {
                    let mut q = pcurve.point(t);
                    if let Some(&last) = uv.last() {
                        let unwrap = |x: f64, near: f64, period: Option<f64>| period.map_or(x, |p| x + ((near - x) / p).round() * p);
                        q = Point2::new(unwrap(q.x, last.x, spec.surface.u_period()), unwrap(q.y, last.y, spec.surface.v_period()));
                    }
                    uv.push(q);
                }
            }
            let Ok(pcurve) = crate::geometry::fit::interpolate_with_parameters(&uv, &params) else { return Ok(false) };
            let first_use = &l[begin];
            let reversed = ends(model, first_use.edge, first_use.reversed).0 != head;
            let u = Use { edge: chain[0], reversed, pcurve: Some(Curve2::BSpline(pcurve)), first: 0.0, last: length };
            replacements.push((si, li, begin, count, u));
        }
    }
    if replacements.is_empty() {
        return Ok(false);
    }
    let edge = model.add_edge(head, tail, Some(Curve::BSpline(fitted)), (0.0, length), tolerance)?;
    for (si, li, begin, count, mut u) in replacements {
        u.edge = edge;
        let spec = &mut specs[si];
        spec.original = None;
        let l = &mut spec.loops[li];
        l.rotate_left(begin);
        l.splice(0..count, std::iter::once(u));
    }
    Ok(true)
}

/// The curve of edge `e` with its range (unplaced); `None` for a degenerate edge.
fn edge_curve(model: &Model, e: EdgeId) -> Option<(Curve, f64, f64)> {
    let edge = model.edge(e).ok()?;
    let (a, b) = edge.range();
    Some((edge.curve()?.clone(), a, b))
}

/// The tolerance of edge `e`.
fn edge_tol(model: &Model, e: EdgeId) -> f64 {
    model.edge(e).map_or(0.0, |e| e.tolerance())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boolean;
    use crate::math::Frame;
    use crate::primitives::{Cuboid, Cylinder};
    use crate::{properties, validity};

    /// A cylinder's side split in two halves (each from its seam to the opposite line), then
    /// unified: one face round again, with one seam, and one edge round each end.
    #[test]
    fn halves_of_a_cylinder_merged_round_a_seam() {
        let mut model = Model::new();
        let cylinder = Cylinder::new(2.0, 3.0).build(&mut model).unwrap();
        let split = crate::heal::split_closed_faces(&mut model, cylinder).unwrap();
        assert_eq!(model.occurrences(&split, Kind::Face).unwrap().len(), 4);
        let unified = unify_same_domain(&mut model, split).unwrap();
        assert!(validity::check(&model, unified).is_valid());
        assert_eq!(model.occurrences(&unified, Kind::Face).unwrap().len(), 3);
        assert_eq!(model.occurrences(&unified, Kind::Edge).unwrap().len(), 3);
        assert_eq!(model.occurrences(&unified, Kind::Vertex).unwrap().len(), 2);
        let volume = properties::volume(&model, unified).mass;
        assert!((volume - std::f64::consts::PI * 12.0).abs() < 1e-9, "{volume}");
    }

    /// A sphere of radius 1 and a 0.5 x 4 x 4 box through its middle, fused and unified:
    /// where the box's sides cut the sphere, one circle each (the sphere's seam
    /// crossing one of them leaves its cap in pieces, merged, and the circle in two arcs,
    /// merged round), 14 edges in all: the box's 12 and the two circles.
    #[test]
    fn a_circle_split_by_a_seam_merged_round() {
        let mut model = Model::new();
        let sphere = crate::primitives::Sphere::new(1.0).build(&mut model).unwrap();
        let slab = Cuboid::from_corners(Point::new(-0.25, -2.0, -2.0), Point::new(0.25, 2.0, 2.0)).build(&mut model).unwrap();
        let fused = boolean::union(&mut model, sphere, slab).unwrap();
        let unified = unify_same_domain(&mut model, fused).unwrap();
        let report = validity::check(&model, unified);
        assert!(report.problems.is_empty(), "{report:?}");
        assert_eq!(model.occurrences(&unified, Kind::Edge).unwrap().len(), 14);
        let v = properties::volume(&model, unified).mass;
        let caps = std::f64::consts::PI * (4.0 / 3.0 - (0.5 - 2.0 * 0.25f64.powi(3) / 3.0));
        assert!((v - (8.0 + caps)).abs() < 1e-6, "{v}");
    }

    /// The offset all round a segment (each side cut in two pieces, an arc round each end)
    /// unified: one line each side, the arcs kept: a stadium.
    #[test]
    fn a_wire_alone_has_its_pieces_of_one_line_merged() {
        let mut model = Model::new();
        // (A segment in two parts: an arc round each end and two lines on each side.)
        let halves = [(0.0, 4.0), (4.0, 10.0)].map(|(a, b)| crate::make::edge_between(&mut model, Point::new(a, 0.0, 0.0), Point::new(b, 0.0, 0.0)).unwrap());
        let segment = crate::make::wire(&mut model, &halves).unwrap();
        let around = crate::offset::planar_wire(&mut model, segment, 1.0, crate::offset::Join::Arc).unwrap();
        assert_eq!(model.wire(WireId::from_any(around.id).unwrap()).unwrap().edges().to_vec().len(), 6);
        let merged = unify_same_domain(&mut model, around).unwrap();
        let edges = model.wire(WireId::from_any(merged.id).unwrap()).unwrap().edges().to_vec();
        assert_eq!(edges.len(), 4);
        assert_eq!(edges.iter().filter(|&&e| matches!(model.edge(e.id).unwrap().curve(), Some(Curve::Line(_)))).count(), 2);
        assert!(model.wire_is_closed(WireId::from_any(merged.id).unwrap()).unwrap());
        let length = properties::length(&model, merged).mass;
        assert!((length - (20.0 + 2.0 * std::f64::consts::PI)).abs() < 1e-9, "{length}");
    }

    fn cuboid(model: &mut Model, corner: (f64, f64, f64), size: (f64, f64, f64)) -> Ref {
        let frame = Frame::new(Point::new(corner.0, corner.1, corner.2), Direction::Z, Direction::X);
        Cuboid::new(size.0, size.1, size.2).with_frame(frame).build(model).unwrap()
    }

    fn counts(model: &Model, shape: Ref) -> (usize, usize) {
        (model.occurrences(&shape, Kind::Face).unwrap().len(), model.occurrences(&shape, Kind::Edge).unwrap().len())
    }

    #[test]
    fn boxes_side_by_side_become_one() {
        let mut model = Model::new();
        let a = cuboid(&mut model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let b = cuboid(&mut model, (1.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let fused = boolean::union(&mut model, a, b).unwrap();
        let clean = unify_same_domain(&mut model, fused).unwrap();
        assert!(validity::check(&model, clean).is_valid(), "{:?}", validity::check(&model, clean));
        assert_eq!(counts(&model, clean), (6, 12));
        assert!((properties::volume(&model, clean).mass - 2.0).abs() < 1e-12);
    }

    #[test]
    fn a_face_alone_has_its_edges_in_line_merged() {
        // A square with a vertex partway along a side, alone and in a compound of it alone.
        let mut model = Model::new();
        let corners = [(0.0, 5.0), (0.0, 10.0), (10.0, 10.0), (10.0, 0.0), (0.0, 0.0)];
        let vertices: Vec<Ref> = corners.iter().map(|&(x, y)| crate::make::vertex(&mut model, Point::new(x, y, 0.0))).collect();
        let edges: Vec<Ref> = (0..5).map(|i| crate::make::edge(&mut model, vertices[i], vertices[(i + 1) % 5]).unwrap()).collect();
        let wire = crate::make::wire(&mut model, &edges).unwrap();
        let face = crate::make::planar_face(&mut model, wire).unwrap();
        let clean = unify_same_domain(&mut model, face).unwrap();
        assert_eq!(clean.kind(), Kind::Face);
        assert_eq!(counts(&model, clean), (1, 4));
        assert!((properties::area(&model, clean).mass - 100.0).abs() < 1e-12);
        let compound = Ref::to(model.add_compound(&[face]).unwrap());
        let clean = unify_same_domain(&mut model, compound).unwrap();
        assert_eq!(counts(&model, clean), (1, 4));
    }

    #[test]
    fn holes_kept_within_the_period_of_their_outer_loop() {
        // A cylinder with its bottom edge rounded and a hole in its side, and a cylinder on
        // top of it: their sides join, the hole's loop in the period of the side's outer one
        // (or a cut through the top then goes wrong).
        let mut model = Model::new();
        // (Each an extruded disc, as CadQuery's are.)
        let disc = |model: &mut Model, centre: (f64, f64, f64), normal: Direction, x: Direction, radius: f64, length: f64| {
            let frame = Frame::new(Point::new(centre.0, centre.1, centre.2), normal, x);
            let circle = crate::make::edge_from_curve(model, crate::geometry::curve::Curve::Circle(crate::geometry::curve::Circle::new(frame, radius))).unwrap();
            let wire = crate::make::wire(model, &[circle]).unwrap();
            let face = crate::make::planar_face(model, wire).unwrap();
            crate::sweep::extrude(model, face, Vector::from(normal) * length).unwrap().shape
        };
        let mut base = disc(&mut model, (0.0, 0.0, 0.0), Direction::Z, Direction::X, 12.5, 16.0);
        let bottom: Vec<Ref> = model.occurrences(&base, Kind::Edge).unwrap().into_iter().filter(|&e| crate::properties::bounding_box(&model, e).max.z < 1.0).collect();
        base = crate::blend::fillet(&mut model, base, &bottom, 1.25).unwrap();
        let hole = disc(&mut model, (-20.0, -5.0, 8.0), Direction::X, Direction::Y, 2.0, 10.0);
        base = boolean::difference(&mut model, base, hole).unwrap();
        let top = disc(&mut model, (0.0, 0.0, 16.0), Direction::Z, Direction::X, 12.5, 4.75);
        let fused = boolean::union(&mut model, base, top).unwrap();
        let clean = unify_same_domain(&mut model, fused).unwrap();
        assert!(validity::check(&model, clean).is_valid(), "{:?}", validity::check(&model, clean));
        let volume = properties::volume(&model, clean).mass;
        let pocket = cuboid(&mut model, (-3.0, -3.0, 16.0), (6.0, 6.0, 4.75));
        let cut = boolean::difference(&mut model, clean, pocket).unwrap();
        assert!(validity::check(&model, cut).is_valid(), "{:?}", validity::check(&model, cut));
        let removed = volume - properties::volume(&model, cut).mass;
        assert!((removed - 36.0 * 4.75).abs() < 1e-6, "{removed}");
    }

    #[test]
    fn a_slot_of_a_box_and_two_cylinders() {
        // A box with half cylinders at its ends: their halves inside the box go, the planar
        // sides join across the cylinders' tangent lines: two flat sides, two round
        // ends, top and bottom.
        let mut model = Model::new();
        let mut slot = cuboid(&mut model, (0.0, -1.0, 0.0), (4.0, 2.0, 1.0));
        for x in [0.0, 4.0] {
            let frame = Frame::new(Point::new(x, 0.0, 0.0), Direction::Z, Direction::X);
            let c = Cylinder::new(1.0, 1.0).with_frame(frame).build(&mut model).unwrap();
            slot = boolean::union(&mut model, slot, c).unwrap();
        }
        let volume = properties::volume(&model, slot).mass;
        let clean = unify_same_domain(&mut model, slot).unwrap();
        assert!(validity::check(&model, clean).is_valid(), "{:?}", validity::check(&model, clean));
        assert!((properties::volume(&model, clean).mass - volume).abs() < 1e-9);
        assert_eq!(counts(&model, clean).0, 6);
    }
}
