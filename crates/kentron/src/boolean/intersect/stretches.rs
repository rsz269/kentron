//! The section edges of two faces: what [`crate::pieces::set46::stretches`] is told of the
//! faces, their vertices and edges, and the edges made of its answer.

use super::*;
use crate::pieces::set46 as wanted;
use wanted::{Side, P3};

fn p3(p: Point) -> P3 {
    [p.x, p.y, p.z]
}

fn point([x, y, z]: P3) -> Point {
    Point::new(x, y, z)
}

/// Where two free-form faces cross at an edge they share (see
/// [`Graph::crossings_at_shared_edges`]).
pub(super) struct Corner {
    pub vertex: usize,
    pub place: Point,
    /// How far round it the faces are within the tolerance of each other.
    pub radius: f64,
    /// The edges through it.
    pub edges: Vec<usize>,
}

/// A stretch of a section, by the section's number and its parameters, and the vertices at its
/// ends (`None`: a closed section taken whole).
#[derive(Debug)]
pub(super) struct Piece {
    pub curve: usize,
    pub first: f64,
    pub last: f64,
    pub ends: Option<(usize, usize)>,
}

/// A section as a curve, with a box holding it and its points already computed.
struct SectionCurve<'a>(&'a Section, (P3, P3), Vec<(f64, P3)>);

impl<'a> SectionCurve<'a> {
    fn new(section: &'a Section) -> Self {
        let (lo, hi) = section.range();
        let line = matches!(section, Section::Open(Curve::Line(_), ..));
        // (A curve bending unevenly: its points between its knots, close enough to show how.)
        let uneven: Vec<(f64, Point)> = match section {
            Section::Open(curve, ..) | Section::Closed(curve, _) if !matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) | Curve::Parabola(_) | Curve::Hyperbola(_)) => {
                let mut at: Vec<f64> = [lo, hi].into_iter().chain(curve.breaks().into_iter().filter(|&t| t > lo && t < hi)).collect();
                at.sort_by(f64::total_cmp);
                at.dedup_by(|b, a| *b - *a <= 1e-12 * (hi - lo));
                *at.last_mut().unwrap() = hi;
                let spans = (at.len() - 1).max(1);
                let each = (64 / spans).max(8.min(4096 / spans)).max(1);
                let inner = at.windows(2).flat_map(|w| (0..each).map(move |i| w[0] + (w[1] - w[0]) * i as f64 / each as f64));
                inner.chain([hi]).map(|t| (t, section.point(t))).collect()
            }
            _ => Vec::new(),
        };
        let points: Vec<Point> = match section {
            _ if !uneven.is_empty() => uneven.iter().map(|x| x.1).collect(),
            Section::Sampled(points, ..) => points.clone(),
            _ if line => vec![section.point(lo), section.point(hi)],
            _ => (0..=64).map(|i| section.point(lo + (hi - lo) * i as f64 / 64.0)).collect(),
        };
        let mut b = crate::math::BoundingBox::EMPTY;
        for &p in &points {
            b.add_point(p);
        }
        // (It strays from its samples by less than their spacing, a line not at all.)
        let spacing = if line { 0.0 } else { points.windows(2).map(|w| w[0].distance(w[1])).fold(0.0, f64::max) };
        let b = b.enlarged(spacing);
        let laid = match section {
            Section::Sampled(points, closed, _) => {
                let first = closed.then_some(points[0]);
                points.iter().copied().chain(first).enumerate().map(|(i, p)| (i as f64, p3(p))).collect()
            }
            // (Its branches join at whole parameters, at an angle or not.)
            Section::Chain(..) => {
                let samples = section.chain_projection_samples().expect("a chain");
                let step = (hi - lo) / samples.len() as f64;
                samples.iter().enumerate().map(|(i, &p)| (step * i as f64, p3(p))).chain([(hi, p3(section.point(hi)))]).collect()
            }
            // (Points enough for a line or a circle: the piece need not look for its own.)
            Section::Open(Curve::Line(_) | Curve::Circle(_), ..) | Section::Closed(Curve::Circle(_), _) => {
                let n = points.len() - 1;
                points.iter().enumerate().map(|(i, &p)| (if i == n { hi } else { lo + (hi - lo) * i as f64 / n as f64 }, p3(p))).collect()
            }
            _ => uneven.iter().map(|&(t, p)| (t, p3(p))).collect(),
        };
        SectionCurve(section, (p3(b.min), p3(b.max)), laid)
    }

    fn near(&self, p: Point, reach: f64) -> bool {
        let (lo, hi) = self.1;
        p3(p).iter().enumerate().all(|(k, &x)| x >= lo[k] - reach && x <= hi[k] + reach)
    }
}

impl wanted::Curve for SectionCurve<'_> {
    fn range(&self) -> (f64, f64) {
        self.0.range()
    }
    fn closed(&self) -> bool {
        self.0.closed()
    }
    fn point(&self, t: f64) -> P3 {
        p3(self.0.point(t))
    }
    fn nearest(&self, p: P3) -> (f64, f64) {
        self.0.project(point(p))
    }
    fn bounds(&self) -> (P3, P3) {
        self.1
    }
    fn laid(&self) -> &[(f64, P3)] {
        &self.2
    }
}

struct EdgeCurve<'a>(&'a Curve, &'a Edge);

impl wanted::Curve for EdgeCurve<'_> {
    fn range(&self) -> (f64, f64) {
        (self.1.first, self.1.last)
    }
    fn closed(&self) -> bool {
        self.1.start == self.1.end && self.1.last > self.1.first
    }
    fn point(&self, t: f64) -> P3 {
        let (lo, hi) = self.range();
        p3(self.0.point(if self.closed() && !(lo..=hi).contains(&t) { lo + (t - lo).rem_euclid(hi - lo) } else { t }))
    }
    fn nearest(&self, p: P3) -> (f64, f64) {
        geom::project(self.0, self.1.first, self.1.last, point(p))
    }
    fn bounds(&self) -> (P3, P3) {
        (p3(self.1.bbox.0), p3(self.1.bbox.1))
    }
    fn laid(&self) -> &[(f64, P3)] {
        &[]
    }
}

struct Pair<'a> {
    graph: &'a Graph,
    faces: [&'a Face; 2],
    curves: &'a [Section],
    /// How far the faces' edges may stray from their surfaces.
    drift: f64,
    /// The smaller face's size.
    scale: f64,
    /// The vertices where edges meet either face.
    met: crate::hashing::FastSet<usize>,
}

impl Pair<'_> {
    fn sine(&self, p: Point) -> f64 {
        geom::normal_at_point(&self.faces[0].surface, p).cross(geom::normal_at_point(&self.faces[1].surface, p)).length()
    }

    /// How far `p` is off the surface it is farther from.
    fn off(&self, p: Point) -> f64 {
        self.faces.iter().map(|f| geom::signed_distance(&f.surface, p).abs()).fold(0.0, f64::max)
    }

    /// How near vertex `v` a section surely passes it, and how far off it may.
    fn reach(&self, v: usize, traced: bool) -> (f64, f64) {
        let tolerance = on_tol();
        let p = self.graph.vertices.points[v];
        let allowance = self.graph.loose_vertices.get(&v).copied();
        let mut sure = allowance.unwrap_or(tolerance);
        let off = self.off(p);
        if traced && off <= sure {
            let sine = self.sine(p);
            if sine >= 0.02 {
                sure /= sine;
            }
        }
        // (A vertex where an edge meets a face may lie off the surfaces by as far as the
        // edges stray, or, taken as exact, by a few times the tolerance all the same.)
        let met = self.met.contains(&v);
        let stray = if self.drift > tolerance { self.drift } else if off > tolerance && off <= 10.0 * tolerance { 1.5 * off } else { 0.0 };
        if !met || stray == 0.0 || stray > 1e4 * tolerance {
            return (sure, sure);
        }
        let q = onto_both(&self.faces[0].surface, &self.faces[1].surface, p);
        let sine = self.sine(q);
        let slack = (stray / sine.max(1e-12)).min(10.0 * stray);
        if sine > 0.05 && q.distance(p) <= slack { (sure, slack.max(sure)) } else { (sure, sure) }
    }

    /// Whether `p`, off the face's surface, is found in its parameters on its boundary.
    fn beside_bound(&self, face: &Face, p: Point) -> bool {
        let uv = geom::uv_of(&face.surface, p);
        if geom::surface_point(&face.surface, uv).distance(p) <= self.drift + 10.0 * on_tol() {
            return false;
        }
        let near = 1e-7 * ((face.u_range.1 - face.u_range.0).abs() + (face.v_range.1 - face.v_range.0).abs());
        let flat = |[u, v]: geom::Uv| Point::new(u, v, 0.0);
        face.polylines.iter().flat_map(|line| line.windows(2)).any(|w| segment_gap(flat(w[0]), flat(w[1]), flat(uv)).0 <= near)
    }
}

impl wanted::Faces for Pair<'_> {
    fn side(&self, face: usize, curve: usize, t: f64, p: P3) -> Side {
        let (p, f) = (point(p), self.faces[face]);
        // (A marched section may be followed a little past the surfaces' bounds.)
        if let Section::Sampled(_, _, traced) = &self.curves[curve] {
            if traced.st.is_some() {
                let near = 10.0 * (self.drift + on_tol());
                if traced.off_at(t, p) > near {
                    return Side::Outside;
                }
                if traced.beyond_bounds(t) {
                    return if f.near_boundary(p, near, &self.graph.edges, &self.graph.vertices) { Side::Boundary } else { Side::Outside };
                }
                if self.beside_bound(f, p) {
                    return Side::Boundary;
                }
            }
        }
        match f.locate(p, &self.graph.edges, &self.graph.vertices) {
            Location::Inside => Side::Inside,
            Location::Boundary => Side::Boundary,
            Location::Outside => Side::Outside,
        }
    }

    fn fine_side(&self, face: usize, p: P3) -> Option<Side> {
        let near = [on_tol(), 10.0 * (self.drift + on_tol())];
        let inside = near.iter().find_map(|&near| self.faces[face].inside_by_nearest_edge(point(p), near, &self.graph.edges))?;
        Some(if inside { Side::Inside } else { Side::Outside })
    }

    fn blur(&self, p: P3) -> f64 {
        let tolerance = self.drift + 10.0 * on_tol();
        (tolerance / self.sine(point(p)).max(1e-12)).min(1e-3 * self.scale).max(tolerance)
    }
}

impl Graph {
    /// The edges of either face lying on the other's surface.
    pub(super) fn edges_on_other(&self, fa: usize, fb: usize) -> Vec<usize> {
        let of = |f: usize, other: usize| {
            let on: crate::hashing::FastSet<usize> = self.faces[other].on_edges.iter().copied().collect();
            self.faces[f].boundary.iter().map(|b| b.edge).filter(move |e| on.contains(e))
        };
        of(fa, fb).chain(of(fb, fa)).collect()
    }

    /// Of `curves`, where the surfaces of faces `fa` and `fb` meet, the stretches wanted as
    /// section edges. `met`: for each curve, the vertices found on it, with its parameter
    /// there.
    fn section_stretches(&self, fa: usize, fb: usize, curves: &[Section], mut met: Vec<Vec<(f64, usize)>>, corners: &[Corner]) -> Vec<Piece> {
        if curves.is_empty() {
            return Vec::new();
        }
        let mut pair = {
            let faces = [&self.faces[fa], &self.faces[fb]];
            let size = |f: &Face| f.bbox.0.distance(f.bbox.1);
            Pair { graph: self, faces, curves, drift: faces[0].drift.max(faces[1].drift), scale: size(faces[0]).min(size(faces[1])), met: Default::default() }
        };
        let place = |v: usize| self.vertices.points[v];
        let both_freeform = pair.faces.iter().all(|f| geom::freeform(&f.surface));
        let traced = curves.iter().any(|c| matches!(c, Section::Sampled(..)));

        // Coming by a corner, a section ends on it where it comes within its radius, and
        // leaves it where it parts from there; or its trace was given up short of it.
        // (Those stretches between, and the vertices near a corner no section passes there.)
        let mut rounding: Vec<Vec<(f64, f64)>> = vec![Vec::new(); curves.len()];
        let mut about: Vec<Vec<(Point, f64)>> = vec![Vec::new(); curves.len()];
        for (k, (section, met)) in curves.iter().zip(&mut met).enumerate() {
            for c in corners {
                let stretches = section.stretches_at_corner(c.place, c.radius);
                let short = if stretches.is_empty() { section.end_short_of(c.place) } else { None };
                if let Some(at) = short {
                    let reach = section.point(at).distance(c.place).max(c.radius);
                    met.retain(|m| place(m.1).distance(c.place) > reach);
                    met.push((at, c.vertex));
                    about[k].push((c.place, reach));
                }
                if !stretches.is_empty() {
                    met.retain(|m| m.1 != c.vertex && !stretches.iter().any(|s| s.0 <= m.0 && m.0 <= s.1));
                    about[k].push((c.place, c.radius));
                }
                for (t0, t1) in stretches {
                    met.push((t0, c.vertex));
                    if t1 > t0 {
                        met.push((t1, c.vertex));
                        rounding[k].push((t0, t1));
                    }
                }
            }
        }

        // The vertices that may be on a section, and those of the edges either face has lying on
        // the other (farther off it, where the surfaces are nearly tangent: a section runs along
        // them from one to the next all the same).
        let on_other: crate::hashing::FastSet<usize> = self.edges_on_other(fa, fb).into_iter().collect();
        let sections: Vec<SectionCurve> = curves.iter().map(SectionCurve::new).collect();
        let margin = on_tol().max(10.0 * pair.drift.min(1e4 * on_tol()));
        let wide = margin + 1e-3 * pair.scale;
        let near = |v: usize, joint: bool| {
            let p = place(v);
            sections.iter().any(|s| s.near(p, if joint { wide } else { margin })) && (joint || pair.faces.iter().all(|f| geom::box_contains(&f.bbox, p)))
        };
        let mut vertices: Vec<usize> = Vec::new();
        for f in pair.faces {
            vertices.extend(f.vertices_on.iter().copied().filter(|&v| near(v, false)));
            for b in &f.boundary {
                let e = &self.edges[b.edge];
                let joint = !on_other.is_empty() && on_other.contains(&b.edge);
                vertices.extend([e.start, e.end].into_iter().chain(e.splits.iter().map(|s| s.1)).filter(|&v| near(v, joint)));
            }
        }
        vertices.extend(met.iter().flatten().map(|m| m.1));
        vertices.sort_unstable();
        vertices.dedup();
        // (A stretch of an open curve ends at vertices.)
        if vertices.is_empty() && curves.iter().all(|c| !c.closed()) {
            return Vec::new();
        }
        pair.met = pair.faces.iter().flat_map(|f| f.vertices_on.iter().copied()).filter(|v| vertices.binary_search(v).is_ok()).collect();
        let number: HashMap<usize, usize> = vertices.iter().enumerate().map(|(i, &v)| (v, i)).collect();
        let known: Vec<wanted::Known> = vertices
            .iter()
            .map(|&v| {
                let (sure, slack) = pair.reach(v, traced);
                wanted::Known { place: p3(place(v)), sure, slack, merged: corners.iter().find(|c| c.vertex == v).map_or(0.0, |c| c.radius) }
            })
            .collect();

        // The faces' edges near both.
        let widened = |f: &Face| {
            let m = Vector::new(1.0, 1.0, 1.0) * (1e-3 * pair.scale + margin);
            (f.bbox.0 - m, f.bbox.1 + m)
        };
        let boxes = pair.faces.map(widened);
        let mut uses: Vec<(usize, [bool; 2], [bool; 2])> = Vec::new();
        let mut place_of: HashMap<usize, usize> = HashMap::default();
        for (k, f) in pair.faces.iter().enumerate() {
            for b in &f.boundary {
                let e = &self.edges[b.edge];
                if e.curve.is_none() || !boxes.iter().all(|x| geom::boxes_overlap(x, &e.bbox)) {
                    continue;
                }
                let i = *place_of.entry(b.edge).or_insert_with(|| {
                    uses.push((b.edge, [false; 2], [false; 2]));
                    uses.len() - 1
                });
                uses[i].1[k] |= b.bounds;
                uses[i].2[k] |= !b.bounds;
                uses[i].2[1 - k] |= on_other.contains(&b.edge);
            }
        }
        let edge_curves: Vec<EdgeCurve> = uses.iter().map(|u| EdgeCurve(self.edges[u.0].curve.as_ref().unwrap(), &self.edges[u.0])).collect();
        let on: Vec<Vec<usize>> = uses
            .iter()
            .map(|u| {
                let e = &self.edges[u.0];
                [e.start, e.end].into_iter().chain(e.splits.iter().map(|s| s.1)).filter_map(|v| number.get(&v).copied()).collect()
            })
            .collect();
        let edges: Vec<wanted::Edge> = uses
            .iter()
            .zip(&edge_curves)
            .zip(&on)
            .map(|((u, curve), on)| wanted::Edge { curve, on, bounds: u.1, lies: [u.2[0] && !u.1[0], u.2[1] && !u.1[1]] })
            .collect();

        let numbered: Vec<Vec<(f64, usize)>> = met.iter().map(|m| m.iter().map(|&(t, v)| (t, number[&v])).collect()).collect();
        // (A vertex off either surface by more than that is on no section, be one carried on past
        // the surfaces' bounds near it.)
        let off: Vec<bool> = vertices.iter().zip(&known).map(|(&v, k)| pair.off(place(v)) > k.slack).collect();
        // (Where a section meets an edge against a surface not free-form, other vertices close
        // by are that meeting, found only roughly where the surfaces touch.)
        let not_on: Vec<Vec<usize>> = met
            .iter()
            .zip(&about)
            .map(|(met, about)| {
                let beside = |v: usize| {
                    !met.iter().any(|m| m.1 == v)
                        && (about.iter().any(|&(c, reach)| place(v).distance(c) <= reach)
                            || !both_freeform && met.iter().any(|m| place(m.1).distance(place(v)) <= 1e3 * on_tol()))
                };
                (0..vertices.len()).filter(|&i| beside(vertices[i]) || off[i] && !met.iter().any(|m| m.1 == vertices[i])).collect()
            })
            .collect();
        let rough: Vec<Vec<(usize, f64)>> = curves
            .iter()
            .zip(&sections)
            .map(|(c, s)| {
                if !matches!(c, Section::Sampled(..)) {
                    return Vec::new();
                }
                (0..vertices.len()).filter(|&i| s.near(place(vertices[i]), on_tol())).filter_map(|i| Some((i, c.rough_at(place(vertices[i]))?))).collect()
            })
            .collect();
        let meetings: Vec<wanted::Meeting> = (0..curves.len()).map(|i| wanted::Meeting { curve: &sections[i], met: &numbered[i], not_on: &not_on[i], rough: &rough[i] }).collect();
        // (An edge a hair beside the section all the way is met so between free-form faces
        // only: a plate's wall along the offset face of its mirror image.)
        let beside = if both_freeform { (pair.drift + 10.0 * on_tol()).min(100.0 * on_tol()) } else { 0.0 };
        let found = wanted::stretches(&meetings, &pair, &known, &edges, wanted::Setting { tolerance: on_tol(), beside });

        found
            .into_iter()
            .map(|s| Piece { curve: s.curve, first: s.from.0, last: s.to.0, ends: s.from.1.zip(s.to.1).map(|(a, b)| (vertices[a], vertices[b])) })
            // (Not between the ends of a stretch rounding a corner.)
            .filter(|s| !rounding[s.curve].iter().any(|r| r.0 <= s.first && s.last <= r.1))
            .collect()
    }

    /// Adds the section edges of faces `fa` and `fb` ([`Self::section_stretches`]).
    pub(super) fn add_section_edges(&mut self, fa: usize, fb: usize, curves: &[Section], met: Vec<Vec<(f64, usize)>>, corners: &[Corner]) {
        for s in self.section_stretches(fa, fb, curves, met, corners) {
            let section = &curves[s.curve];
            let (v0, v1) = s.ends.unwrap_or_else(|| {
                let v = self.vertices.add(section.point(s.first));
                (v, v)
            });
            let (curve, first, last) = section.edge_curve(s.first, s.last, self.vertices.points[v0], self.vertices.points[v1]);
            let mut edge = Edge::new(Some(curve), first, last, v0, v1, &self.vertices, None);
            edge.fitted = matches!(section, Section::Chain(..) | Section::Sampled(..));
            self.edges.push(edge);
            let i = self.edges.len() - 1;
            self.faces[fa].sections.push(i);
            self.faces[fb].sections.push(i);
        }
    }
}
