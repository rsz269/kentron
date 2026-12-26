//! Lofting: a shell or solid passing through a series of sections.
//!
//! The sections are wires (or vertices at either end, where the loft closes to a point).
//! Each face of the result runs between corresponding edges of consecutive sections:
//!
//! 1. The sections' edges are paired ([`crate::pieces::set43::pairing`]), wires split where the
//!    others have corners.
//! 2. Corresponding edges are sampled at the same fractions of their ranges and interpolated
//!    by B-splines sharing their knots (lines stay exact, of degree 1).
//! 3. Across the sections the poles are interpolated smoothly, or joined pairwise by straight
//!    lines (a ruled loft), giving one B-spline surface per edge (per edge and pair of sections
//!    when ruled). Where the first section is also the last, the loft closes on itself.
//! 4. The section curves and the curves across them are the surfaces' isoparametric curves,
//!    so faces meet exactly along shared edges. A solid is closed by faces on the end sections.
//!
//! Between two sections, corresponding lines in one plane make a planar face and corresponding
//! coaxial arcs at the same angles a conical, cylindrical or planar one.

use crate::error::{Error, Result};
use crate::geometry::curve::{BSplineCurve, Curve};
use crate::geometry::curve2::{BSplineCurve2, Curve2};
use crate::geometry::fit;
use crate::geometry::surface::{BSplineSurface, Cone, Cylinder, KnotVector, Plane, Surface};
use crate::geometry::ParametricSurface;
use crate::geometry::ParametricCurve;
use crate::math::{Direction, Frame, Point, Point2, Transform2, Transformable2, Vector, Vector2};
use crate::pieces::set43::{pairing, Joint, Outline, Pairing};
use crate::properties;
use crate::sweep::shapes::{self, Bound};
use crate::topo::{AnyId, EdgeId, Kind, Model, Ref, VertexId};

/// How [`loft`] joins its sections.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct LoftOptions {
    /// Close the loft with faces on its end sections into a solid (planar, or fillings of
    /// sections in no one plane).
    pub solid: bool,
    /// Join consecutive sections by straight lines instead of a smooth surface through all.
    pub ruled: bool,
    /// How the sections' edges are matched up.
    pub matching: Matching,
    /// Where a smooth loft passes through each section, along the way across them.
    pub spacing: Spacing,
    /// B-spline section edges kept as they are (made alike with the others), not sampled:
    /// so that the surface holds them exactly, as the walls a face is thickened with hold
    /// its offset's edges.
    pub exact_splines: bool,
}

/// Where a smooth [`loft`] passes through its sections, along its parameter across them
/// (which shapes the surface between them: through three or more sections, it bulges
/// differently).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Spacing {
    /// Spaced as the sections are apart: by the mean distance between their points sampled
    /// alike.
    #[default]
    ByDistance,
    /// By the square roots of those distances.
    ByRootDistance,
    /// Evenly, whatever the distances (as CadQuery's lofts ask for).
    Even,
}

/// How [`loft`] matches up the edges of its sections (splitting some, so that all have as
/// many).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Matching {
    /// Sections with different numbers of edges are split at the fractions of their length
    /// where the others have vertices; closed ones start at the vertex nearest to the
    /// previous section's start.
    #[default]
    ByLength,
    /// By how they are made ([`crate::pieces::set43`]'s pairing): edge by edge, from the start
    /// and the way round that twist least, where they have as many edges; else by where these
    /// lie: corner to corner where the sections have as many, or point to point as seen from
    /// the sections' middles, splitting edges where another section has a vertex. By length
    /// where that finds no match.
    ByRays,
    /// The sections as they are: their edges matched in order, none turned or restarted
    /// (split by length only if their numbers of edges differ).
    AsGiven,
}

/// A loft, with the shapes generated from its sections' edges and vertices.
#[derive(Debug, Clone, PartialEq)]
pub struct Loft {
    pub shape: Ref,
    generated: Vec<(AnyId, Vec<Ref>)>,
    /// The caps closing a solid loft on its first and last sections.
    caps: [Option<Ref>; 2],
}

impl Loft {
    /// The caps closing a solid loft on its first and last sections (where it has them).
    pub fn caps(&self) -> [Option<Ref>; 2] {
        self.caps
    }

    /// Every section edge and vertex (by node) with what it lofted.
    pub fn history(&self) -> &[(AnyId, Vec<Ref>)] {
        &self.generated
    }

    /// The shapes lofted from `input`: from an edge of a section, the faces running from
    /// its pieces (across all sections); from a vertex, the edges across the sections from
    /// it (all of them from a vertex section). Empty if `input` is not part of a section.
    pub fn generated(&self, input: Ref) -> Vec<Ref> {
        self.generated.iter().filter(|(node, _)| *node == input.id).flat_map(|(_, s)| s.clone()).collect()
    }
}

/// The shell (or solid, with `options.solid`) through `sections`: wires, or vertices as the
/// first or last section.
pub fn loft(model: &mut Model, sections: &[Ref], options: &LoftOptions) -> Result<Loft> {
    // (Only for a solid: a shell through sections on one plane, as between a circle and the
    // circle round it, is the flat band between them, as a wall of a thickened face is.)
    if options.solid && sections_out_of_order(model, sections) {
        return Err(Error::InvalidInput("loft sections on parallel planes out of order: the loft would fold back through itself".into()));
    }
    loft_traced(model, sections, options, &[], false, false)
}

/// Whether `sections` (wires, or vertices first and last) all lie on parallel planes (a
/// vertex at its place across them) but not in order across those planes: each section
/// further on than the last, the same way (none on the plane of the one before). A loft
/// through such sections runs back over itself, or flat along a plane, and bounds no solid
/// (a shell through them may well be one: a flat band between two sections on one plane).
/// (A solid through sections across parallel planes meets each plane once.)
fn sections_out_of_order(model: &Model, sections: &[Ref]) -> bool {
    // Points spanning what each section's curves lie in: a line's ends, a conic's centre and
    // its frame's axes, a spline's poles (its curve within their hull); a vertex's point.
    // (Not samples along the curves: a helix sampled once a turn would look flat.)
    fn spanning(curve: &Curve, first: f64, last: f64) -> Option<Vec<Point>> {
        let frame = |f: &Frame| vec![f.origin(), f.origin() + Vector::from(f.x()), f.origin() + Vector::from(f.y())];
        Some(match curve {
            Curve::Line(_) => vec![curve.point(first), curve.point(last)],
            Curve::Circle(c) => frame(c.frame()),
            Curve::Ellipse(c) => frame(c.frame()),
            Curve::Hyperbola(c) => frame(c.frame()),
            Curve::Parabola(c) => frame(c.frame()),
            Curve::Bezier(b) => b.poles().to_vec(),
            Curve::BSpline(b) => b.poles().to_vec(),
            Curve::Trimmed(t) => spanning(t.basis(), first, last)?,
            Curve::Offset(_) => return None,
        })
    }
    let mut points: Vec<Vec<Point>> = Vec::with_capacity(sections.len());
    for &s in sections {
        if s.kind() == Kind::Vertex {
            let Ok(p) = shapes::point_of(model, &s) else { return false };
            points.push(vec![p]);
            continue;
        }
        let mut pts = Vec::new();
        let Ok(edges) = shapes::distinct(model, &s, Kind::Edge) else { return false };
        for edge in edges {
            let Ok(Some((curve, first, last))) = shapes::curve_of(model, &edge) else { return false };
            let Some(more) = spanning(&curve, first, last) else { return false };
            pts.extend(more);
        }
        if pts.is_empty() {
            return false;
        }
        points.push(pts);
    }
    // The plane of each wire (through its two samples farthest apart and the sample farthest
    // from their line), all parallel.
    let mut normal: Option<Vector> = None;
    for p in points.iter().filter(|p| p.len() > 1) {
        let a = p[0];
        let Some(&b) = p.iter().max_by(|x, y| x.distance(a).total_cmp(&y.distance(a))) else { return false };
        let off = |q: &Point| (*q - a).cross(b - a).length();
        let Some(&c) = p.iter().max_by(|x, y| off(x).total_cmp(&off(y))) else { return false };
        let n = (b - a).cross(c - a);
        if !(n.length() > crate::tolerance::LINEAR * (b - a).length()) {
            return false;
        }
        let n = n.normalized();
        let c = a;
        let flat = p.iter().all(|q| (*q - c).dot(n).abs() <= crate::tolerance::LINEAR);
        if !flat {
            return false;
        }
        match normal {
            None => normal = Some(n),
            Some(m) if m.cross(n).length() <= crate::tolerance::ANGULAR => {}
            Some(_) => return false,
        }
    }
    let Some(n) = normal else { return false };
    let heights: Vec<f64> = points.iter().map(|p| Vector::new(p[0].x, p[0].y, p[0].z).dot(n)).collect();
    let steps: Vec<f64> = heights.windows(2).map(|w| w[1] - w[0]).collect();
    let rising = steps.iter().all(|&d| d > crate::tolerance::LINEAR);
    let falling = steps.iter().all(|&d| d < -crate::tolerance::LINEAR);
    !(rising || falling)
}

/// [`loft`] of sections closing on themselves (the last the first again), periodic across
/// them: smooth where it closes, as a tool round a closed path is. (A loft closing on itself
/// otherwise passes through the first section again as through any other.)
pub(crate) fn loft_periodic(model: &mut Model, sections: &[Ref], options: &LoftOptions) -> Result<Loft> {
    loft_traced(model, sections, options, &[], false, true)
}

/// [`loft`], its faces through circle arcs that all sections have at the same place exact:
/// rational across them, their homogeneous poles interpolated along the loft, the arcs the
/// section edges as they are (where the arcs' B-spline forms match; else as [`loft`] has
/// them, sampled).
pub(crate) fn loft_exact_arcs(model: &mut Model, sections: &[Ref], options: &LoftOptions) -> Result<Loft> {
    loft_traced(model, sections, options, &[], true, false)
}

/// [`loft`], a smooth one smooth only between the sections at `breaks` (their indices): a face
/// per edge and stretch between breaks, meeting the next at the break's edges.
pub(crate) fn loft_breaking(model: &mut Model, sections: &[Ref], options: &LoftOptions, breaks: &[usize]) -> Result<Ref> {
    loft_traced(model, sections, options, breaks, false, false).map(|l| l.shape)
}

/// `sections` (wires, or vertices first and last) made to match as a loft matches them:
/// wires of as many edges, split where `matching` says, turned and started alike. Vertex
/// sections as they are. With each, its edges' sources: (edge made, the section's edge it is
/// or is part of).
pub(crate) fn compatible_sections(model: &mut Model, sections: &[Ref], matching: Matching) -> Result<Vec<(Ref, Vec<(AnyId, AnyId)>)>> {
    let mut marks = Marks::default();
    let mut parsed = sections.iter().map(|&s| Section::read(model, s, &mut marks)).collect::<Result<Vec<_>>>()?;
    let closed = parsed.iter().find_map(|s| if let Section::Wire(w) = s { Some(w.closed) } else { None }).unwrap_or(false);
    if parsed.iter().any(|s| matches!(s, Section::Wire(w) if w.closed != closed)) {
        return Err(Error::InvalidInput("sections must be all closed or all open".into()));
    }
    make_compatible(&mut parsed, closed, false, matching, &mut marks);
    let mut out = Vec::with_capacity(sections.len());
    for (section, &original) in parsed.iter().zip(sections) {
        match section {
            Section::Point(..) => out.push((original, Vec::new())),
            Section::Wire(w) => {
                let mut edges = Vec::with_capacity(w.pieces.len());
                let mut sources = Vec::new();
                for piece in &w.pieces {
                    let (curve, first, last) = piece.forward();
                    let edge = crate::make::edge_from_curve_range(model, curve, first, last)?;
                    if let Some(source) = piece.edge {
                        sources.push((edge.id, source));
                    }
                    edges.push(edge);
                }
                out.push((crate::make::wire_within(model, &edges, 1e3 * crate::tolerance::LINEAR)?, sources));
            }
        }
    }
    Ok(out)
}

fn loft_traced(model: &mut Model, sections: &[Ref], options: &LoftOptions, breaks: &[usize], exact_arcs: bool, periodic: bool) -> Result<Loft> {
    if sections.len() < 2 {
        return Err(Error::InvalidInput("a loft needs two sections or more".into()));
    }
    let mut marks = Marks::default();
    let mut parsed = Vec::with_capacity(sections.len());
    for (k, &s) in sections.iter().enumerate() {
        let section = Section::read(model, s, &mut marks)?;
        if matches!(section, Section::Point(..)) && k != 0 && k != sections.len() - 1 {
            return Err(Error::InvalidInput("only the first and last sections of a loft can be vertices".into()));
        }
        parsed.push(section);
    }
    let closed = match parsed.iter().find_map(|s| if let Section::Wire(w) = s { Some(w.closed) } else { None }) {
        Some(c) => c,
        None => return Err(Error::InvalidInput("a loft needs a wire among its sections".into())),
    };
    if parsed.iter().any(|s| matches!(s, Section::Wire(w) if w.closed != closed)) {
        return Err(Error::InvalidInput("a loft's wires must be all closed or all open".into()));
    }
    if options.solid && !closed {
        return Err(Error::InvalidInput("a solid loft needs closed sections".into()));
    }
    // The same wire first and last: the loft closes on itself, like a ring (a solid one
    // bounded by its shell alone).
    let looped = sections.len() > 2 && sections[0] == sections[sections.len() - 1];
    let ring = looped && options.solid;
    let shell_options = LoftOptions { solid: options.solid && !ring, ..*options };
    make_compatible(&mut parsed, closed, looped, options.matching, &mut marks);
    let grid = Grid::sample(&parsed, options.spacing, exact_arcs, options.exact_splines);
    let mut built = build(model, &parsed, &grid, closed, looped, periodic && looped, &shell_options, breaks)?;
    if ring {
        let shells = shapes::distinct(model, &built.shape, Kind::Shell)?;
        let [shell] = shells[..] else {
            return Err(Error::Failed(format!("a loft closing on itself made {} shells, not one", shells.len())));
        };
        let mut solid = shapes::add_solid(model, &[shell])?;
        if crate::properties::volume(model, solid).mass < 0.0 {
            solid = shapes::add_solid(model, &[shell.flipped()])?;
        }
        built.shape = solid;
    }
    // What each section's edges and vertices generated: the faces of their pieces' columns
    // and the edges across at their boundaries.
    let mut generated: Vec<(AnyId, Vec<Ref>)> = Vec::new();
    let mut add = |node: AnyId, shapes: &[Ref]| {
        let at = match generated.iter().position(|(n, _)| *n == node) {
            Some(at) => at,
            None => {
                generated.push((node, Vec::new()));
                generated.len() - 1
            }
        };
        for s in shapes {
            if !generated[at].1.contains(s) {
                generated[at].1.push(*s);
            }
        }
    };
    for section in &parsed {
        match section {
            Section::Point(_, Some(vertex)) => add(*vertex, &built.across.concat()),
            Section::Point(_, None) => {}
            Section::Wire(w) => {
                for (i, piece) in w.pieces.iter().enumerate() {
                    if let Some(edge) = piece.edge {
                        add(edge, &built.columns[i]);
                    }
                    if let Some(vertex) = marks.sources[piece.start] {
                        add(vertex, &built.across[i]);
                    }
                    if !w.closed && i == w.pieces.len() - 1 {
                        if let Some(vertex) = marks.sources[piece.end] {
                            add(vertex, &built.across[i + 1]);
                        }
                    }
                }
            }
        }
    }
    Ok(Loft { shape: built.shape, generated, caps: built.caps })
}

/// One edge of a section (or part of one): its curve over a range, in the direction of the
/// wire.
#[derive(Clone)]
struct Piece {
    curve: Curve,
    first: f64,
    last: f64,
    /// The vertices at its start and end, as [`Marks`] number them.
    start: usize,
    end: usize,
    /// The section's edge it is (part of).
    edge: Option<AnyId>,
}

impl Piece {
    /// The point at fraction `s` of the range.
    fn at(&self, s: f64) -> Point {
        self.curve.point(self.first + (self.last - self.first) * s)
    }

    fn straight(&self) -> bool {
        matches!(self.curve, Curve::Line(_))
    }

    fn reversed(&self) -> Piece {
        Piece { curve: self.curve.clone(), first: self.last, last: self.first, start: self.end, end: self.start, edge: self.edge }
    }

    /// The pieces before and after fraction `s`, meeting at vertex `mark`.
    fn split(&self, s: f64, mark: usize) -> (Piece, Piece) {
        let t = self.first + (self.last - self.first) * s;
        (Piece { last: t, end: mark, ..self.clone() }, Piece { first: t, start: mark, ..self.clone() })
    }

    /// The curve with its range running forwards (the curve reversed if need be).
    fn forward(&self) -> (Curve, f64, f64) {
        if self.first <= self.last {
            return (self.curve.clone(), self.first, self.last);
        }
        let mut curve = self.curve.clone();
        let (first, last) = (curve.reversed_parameter(self.first), curve.reversed_parameter(self.last));
        curve.reverse();
        (curve, first, last)
    }

    fn length(&self) -> f64 {
        (0..16).map(|i| self.at(i as f64 / 16.0).distance(self.at((i + 1) as f64 / 16.0))).sum()
    }
}

/// The sections' vertices, numbered, each with the vertex of the input it is (none where
/// edges were split).
#[derive(Default)]
struct Marks {
    sources: Vec<Option<AnyId>>,
}

impl Marks {
    fn add(&mut self, source: Option<AnyId>) -> usize {
        self.sources.push(source);
        self.sources.len() - 1
    }

    /// The number of input vertex `source` (the same for each use of it).
    fn of(&mut self, source: AnyId) -> usize {
        match self.sources.iter().position(|s| *s == Some(source)) {
            Some(mark) => mark,
            None => self.add(Some(source)),
        }
    }
}

#[derive(Clone)]
struct WireSection {
    pieces: Vec<Piece>,
    closed: bool,
}

#[derive(Clone)]
enum Section {
    Wire(WireSection),
    /// A vertex section: its point, and the input vertex.
    Point(Point, Option<AnyId>),
}

impl Section {
    fn read(model: &Model, shape: Ref, marks: &mut Marks) -> Result<Section> {
        if shape.kind() == Kind::Vertex {
            return Ok(Section::Point(shapes::point_of(model, &shape)?, Some(shape.id)));
        }
        let mut pieces = Vec::new();
        for edge in model.refs_below(&shape, Kind::Edge)? {
            let Some((curve, first, last)) = shapes::curve_of(model, &edge)? else { continue };
            let (start, end) = shapes::ends_of(model, &edge)?;
            let piece = Piece { curve, first, last, start: 0, end: 0, edge: Some(edge.id) };
            let mut piece = if edge.reversed { piece.reversed() } else { piece };
            (piece.start, piece.end) = (marks.of(start.id), marks.of(end.id));
            pieces.push(piece);
        }
        if pieces.is_empty() {
            return match model.refs_below(&shape, Kind::Vertex)?.first() {
                Some(v) => Ok(Section::Point(shapes::point_of(model, v)?, Some(v.id))),
                None => Err(Error::InvalidInput("an empty loft section".into())),
            };
        }
        let size = pieces.iter().map(Piece::length).sum::<f64>();
        let tolerance = 1e-6 * size.max(1.0);
        let mut pieces = in_order(pieces, tolerance)?;
        let count = pieces.len();
        let gap = pieces[0].at(0.0).distance(pieces[count - 1].at(1.0));
        let closed = gap <= tolerance;
        if closed {
            pieces[count - 1].end = pieces[0].start;
        }
        Ok(Section::Wire(WireSection { pieces, closed }))
    }
}

/// The pieces in the order they connect, each turned to run along the section (a wire used
/// reversed lists its edges backwards); the first keeps its direction.
fn in_order(pieces: Vec<Piece>, tolerance: f64) -> Result<Vec<Piece>> {
    let xyz = |p: Point| [p.x, p.y, p.z];
    let ends: Vec<_> = pieces.iter().map(|p| (xyz(p.at(0.0)), xyz(p.at(1.0)))).collect();
    let path = crate::pieces::set43::section_path(&ends, tolerance).ok_or_else(|| Error::InvalidInput("a loft section's edges do not connect".into()))?;
    Ok(path.into_iter().map(|(i, turned)| if turned { pieces[i].reversed() } else { pieces[i].clone() }).collect())
}

fn wire(s: &Section) -> &WireSection {
    match s {
        Section::Wire(w) => w,
        Section::Point(..) => unreachable!(),
    }
}

fn wire_mut(s: &mut Section) -> &mut WireSection {
    match s {
        Section::Wire(w) => w,
        Section::Point(..) => unreachable!(),
    }
}

/// Splits wires to equal edge counts, and orients and rotates each wire to follow the
/// previous one.
fn make_compatible(sections: &mut Vec<Section>, closed: bool, looped: bool, matching: Matching, marks: &mut Marks) {
    let wires: Vec<usize> = (0..sections.len()).filter(|&k| matches!(sections[k], Section::Wire(_))).collect();
    let counts: Vec<usize> = wires.iter().map(|&k| wire(&sections[k]).pieces.len()).collect();
    let split = match matching {
        Matching::ByLength => counts.iter().any(|&c| c != counts[0]),
        Matching::AsGiven => {
            if counts.iter().any(|&c| c != counts[0]) {
                let all = all_fractions(sections, &wires);
                for &k in &wires {
                    split_at_fractions(wire_mut(&mut sections[k]), &all, marks);
                }
            }
            return;
        }
        Matching::ByRays => {
            let outlines: Vec<Outline> = wires.iter().map(|&k| outline(wire(&sections[k]))).collect();
            if pairing(&outlines) == Pairing::ByPlace && match_by_place(sections, &wires, looped, marks) {
                return;
            }
            counts.iter().any(|&c| c != counts[0])
        }
    };
    // Orientation first (it changes where the vertices fall along the wire).
    for pair in wires.windows(2) {
        let (prev, this) = (wire(&sections[pair[0]]), wire(&sections[pair[1]]));
        let flip = if closed {
            let (a, b) = (normal(prev), normal(this));
            // (Where the planes are near square to each other, the normals do not tell: the
            // way round whose vertices, from the best start, lie nearest the previous one's.)
            if a.dot(b).abs() < 0.5 * a.length() * b.length() && prev.pieces.len() == this.pieces.len() {
                let reversed: Vec<Piece> = this.pieces.iter().rev().map(Piece::reversed).collect();
                gap_from_best_start(prev, &reversed) < gap_from_best_start(prev, &this.pieces)
            } else {
                a.dot(b) < 0.0
            }
        } else {
            let (a0, a1) = (prev.pieces[0].at(0.0), prev.pieces[prev.pieces.len() - 1].at(1.0));
            let (b0, b1) = (this.pieces[0].at(0.0), this.pieces[this.pieces.len() - 1].at(1.0));
            a0.distance(b1) + a1.distance(b0) < a0.distance(b0) + a1.distance(b1)
        };
        if flip {
            let w = wire_mut(&mut sections[pair[1]]);
            w.pieces = w.pieces.iter().rev().map(Piece::reversed).collect();
        }
    }
    // Equal edge counts: split each wire where the others have vertices (by length).
    if split {
        let all = all_fractions(sections, &wires);
        for &k in &wires {
            split_at_fractions(wire_mut(&mut sections[k]), &all, marks);
        }
    }
    // Each closed wire after the first starts where the loft from the one before twists least.
    if closed {
        let samples = |s: &Section| -> Vec<[[f64; 3]; 3]> {
            let at = |p: &Piece, t: f64| {
                let q = p.at(t);
                [q.x, q.y, q.z]
            };
            wire(s).pieces.iter().map(|p| [at(p, 0.0), at(p, 1.0 / 3.0), at(p, 2.0 / 3.0)]).collect()
        };
        for pair in wires.windows(2) {
            let start = crate::pieces::set40::best_start(&samples(&sections[pair[0]]), &samples(&sections[pair[1]]));
            wire_mut(&mut sections[pair[1]]).pieces.rotate_left(start);
        }
    }
}

/// The least sum of distances between `prev`'s vertices and `pieces`' taken in order from
/// some start.
fn gap_from_best_start(prev: &WireSection, pieces: &[Piece]) -> f64 {
    let n = pieces.len();
    (0..n)
        .map(|i| (0..n).map(|k| prev.pieces[k].at(0.0).distance(pieces[(k + i) % n].at(0.0))).sum::<f64>())
        .fold(f64::INFINITY, f64::min)
}

/// The fractions of their length where the wires have vertices, of all wires.
fn all_fractions(sections: &[Section], wires: &[usize]) -> Vec<f64> {
    let fractions = |w: &WireSection| -> Vec<f64> {
        let lengths: Vec<f64> = w.pieces.iter().map(Piece::length).collect();
        let total: f64 = lengths.iter().sum();
        let mut at = 0.0;
        lengths[..lengths.len() - 1].iter().map(|l| {
            at += l;
            at / total
        }).collect()
    };
    let mut all: Vec<f64> = wires.iter().flat_map(|&k| fractions(wire(&sections[k]))).collect();
    all.sort_by(f64::total_cmp);
    all.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    all
}

/// The wire's joints, its derivatives taken the way it runs.
fn outline(w: &WireSection) -> Outline {
    let n = w.pieces.len();
    let derivative = |p: &Piece, t: f64| {
        let d = p.curve.d1(t).1 * (p.last - p.first).signum();
        [d.x, d.y, d.z]
    };
    let joints = (0..if w.closed { n } else { n - 1 }).map(|i| {
        let (a, b) = (&w.pieces[i], &w.pieces[(i + 1) % n]);
        Joint { arriving: derivative(a, a.last), leaving: derivative(b, b.first) }
    });
    Outline { closed: w.closed, joints: joints.collect() }
}

/// Splits `w`'s pieces so that it has a vertex at each of `fractions` of its length (those
/// not already at a vertex).
fn split_at_fractions(w: &mut WireSection, fractions: &[f64], marks: &mut Marks) {
    let lengths: Vec<f64> = w.pieces.iter().map(Piece::length).collect();
    let total: f64 = lengths.iter().sum();
    let mut out = Vec::new();
    let mut start = 0.0;
    for (piece, length) in w.pieces.iter().zip(&lengths) {
        let end = start + length / total;
        let mut rest = piece.clone();
        let mut rest_from = start;
        for &f in fractions.iter().filter(|&&f| f > start + 1e-9 && f < end - 1e-9) {
            // The fraction of what remains of the piece, by parameter (proportional to
            // length for lines and circles).
            let s = (f - rest_from) / (end - rest_from);
            let (a, b) = rest.split(s, marks.add(None));
            out.push(a);
            rest = b;
            rest_from = f;
        }
        out.push(rest);
        start = end;
    }
    w.pieces = out;
}

impl crate::pieces::set38::Outline for WireSection {
    fn edges(&self) -> usize {
        self.pieces.len()
    }

    fn point(&self, edge: usize, s: f64) -> [f64; 3] {
        let p = self.pieces[edge].at(s);
        [p.x, p.y, p.z]
    }

    fn closed(&self) -> bool {
        self.pieces[0].at(0.0).distance(self.pieces[self.pieces.len() - 1].at(1.0)) <= 1e-5
    }
}

/// Matches the wire sections `wires` by where their edges lie ([`Matching::ByRays`],
/// [`crate::pieces::set38::correspond`]): each split where it needs vertices to match the
/// others', run the way that suits the one before and started where that one starts. False
/// (the sections as they were) where it cannot be done.
fn match_by_place(sections: &mut [Section], wires: &[usize], looped: bool, marks: &mut Marks) -> bool {
    use crate::pieces::set38;
    let outlines: Vec<&dyn set38::Outline> = wires.iter().map(|&k| wire(&sections[k]) as &dyn set38::Outline).collect();
    // (A ring only where the outlines themselves close it: not where a point does.)
    let ring = looped && wires.first() == Some(&0) && wires.len() == sections.len();
    let Some(matched) = set38::correspond(&outlines, ring) else { return false };
    for (&k, m) in wires.iter().zip(matched) {
        let w = wire_mut(&mut sections[k]);
        // The splits, each a fraction of its edge as given: of what remains of it after the
        // ones before.
        let mut pieces = Vec::with_capacity(w.pieces.len() + m.splits.len());
        for (i, piece) in w.pieces.iter().enumerate() {
            let mut rest = piece.clone();
            let mut rest_from = 0.0;
            for &(_, s) in m.splits.iter().filter(|(e, _)| *e == i) {
                let (a, b) = rest.split((s - rest_from) / (1.0 - rest_from), marks.add(None));
                pieces.push(a);
                rest = b;
                rest_from = s;
            }
            pieces.push(rest);
        }
        if m.reversed {
            pieces = pieces.iter().rev().map(Piece::reversed).collect();
        }
        pieces.rotate_left(m.start);
        w.pieces = pieces;
    }
    true
}

/// The Newell normal of a closed wire (its enclosed area's vector).
fn normal(w: &WireSection) -> Vector {
    let points: Vec<Point> = w.pieces.iter().flat_map(|p| (0..8).map(move |i| p.at(i as f64 / 8.0))).collect();
    let n = points.len();
    (0..n).fold(Vector::ZERO, |acc, i| acc + (points[i] - Point::ORIGIN).cross(points[(i + 1) % n] - Point::ORIGIN) * 0.5)
}

/// Per edge: the sections' curves as B-splines with shared knots, the parameters along the
/// edge and across the sections.
struct Grid {
    /// `curves[i][k]`: edge `i` of section `k`, over [0, 1].
    curves: Vec<Vec<BSplineCurve>>,
    /// Whether edge `i`'s curves are its sections' arcs exactly (rational), not samples.
    exact: Vec<bool>,
    /// Whether edge `i`'s curves are its sections' B-spline edges as they are (made alike),
    /// not samples.
    alike: Vec<bool>,
    /// The sections' positions across the loft, from 0 to 1.
    across: Vec<f64>,
}

impl Grid {
    fn sample(sections: &[Section], spacing: Spacing, exact_arcs: bool, exact_splines: bool) -> Grid {
        let edges = sections.iter().find_map(|s| if let Section::Wire(w) = s { Some(w.pieces.len()) } else { None }).expect("a wire");
        let mut curves: Vec<Vec<BSplineCurve>> = Vec::with_capacity(edges);
        let mut exact = vec![false; edges];
        let mut alike_rows = vec![false; edges];
        // (The rows a mean spacing across is measured on: the sampled ones also where the
        // surface has exact rows, which have far fewer poles.)
        let mut measured: Vec<Option<Vec<BSplineCurve>>> = Vec::with_capacity(edges);
        // Where B-spline sections are lofted, their edges as they are (made alike), for
        // those the samples would not follow.
        let alike = made_alike(sections, edges);
        for i in 0..edges {
            let exact_row = exact_arcs.then(|| exact_rows(sections, i)).flatten();
            let straight = sections.iter().all(|s| match s {
                Section::Wire(w) => w.pieces[i].straight(),
                Section::Point(..) => true,
            });
            // Each section's edge sampled 64 times a turn (at least 64 times), in powers of two
            // (as one winding round many times, a helix, needs to be told apart turn by turn):
            // the same edge the same way whatever it is lofted to (faces lofted from it apart
            // meet along one curve); the coarser ones' knots then refined to the finest's (a
            // fit's knots lie among those of one twice as fine).
            let samples = |s: &Section| -> usize {
                let Section::Wire(w) = s else { return 1 };
                if straight {
                    return 1;
                }
                const PROBE: usize = 1024;
                let points: Vec<Point> = (0..=PROBE).map(|j| w.pieces[i].at(j as f64 / PROBE as f64)).collect();
                let turn: f64 = points.windows(3).map(|q| (q[1] - q[0]).angle(q[2] - q[1])).filter(|a| a.is_finite()).sum();
                let mut n = 64;
                while (n as f64) < turn / std::f64::consts::TAU * 64.0 && n < 8192 {
                    n *= 2;
                }
                n
            };
            let counts: Vec<usize> = sections.iter().map(samples).collect();
            let finest = counts.iter().copied().max().expect("a section");
            let row = |(s, &n): (&Section, &usize)| -> BSplineCurve {
                let n = if matches!(s, Section::Point(..)) { finest } else { n };
                let params: Vec<f64> = (0..=n).map(|j| j as f64 / n as f64).collect();
                let points: Vec<Point> = match s {
                    Section::Wire(w) => params.iter().map(|&t| w.pieces[i].at(t)).collect(),
                    Section::Point(p, _) => vec![*p; params.len()],
                };
                let mut curve = fit::interpolate_with_parameters(&points, &params).expect("increasing parameters");
                if n < finest {
                    let params: Vec<f64> = (0..=finest).map(|j| j as f64 / finest as f64).collect();
                    let fine = fit::interpolate_with_parameters(&params.iter().map(|&t| Point::new(t, 0.0, 0.0)).collect::<Vec<_>>(), &params).expect("increasing parameters");
                    let knots: Vec<(f64, usize)> = fine.knots().iter().map(|&k| (k, 1)).collect();
                    curve.insert_knots(&knots);
                }
                curve
            };
            let sampled: Vec<BSplineCurve> = sections.iter().zip(&counts).map(row).collect();
            // (Sampled, unless that strays from a section's B-spline edge, as one whose knots
            // crowd where the samples are too far apart to follow it does.)
            let strays = |rows: &[BSplineCurve]| -> bool {
                sections.iter().zip(rows).zip(&counts).any(|((s, r), &n)| match s {
                    Section::Wire(w) if exact_spline(&w.pieces[i]).is_some() => {
                        let piece = &w.pieces[i];
                        let size = piece.length().max(crate::tolerance::LINEAR);
                        let worst = (0..4 * n).map(|j| {
                            let t = (j as f64 + 0.5) / (4 * n) as f64;
                            r.point(t).distance(piece.at(t))
                        }).fold(0.0, f64::max);
                        // (Far, a hundredth of the edge's length: nearer, the samples are as
                        // others lofted from the edge take them.)
                        worst > 1e-2 * size
                    }
                    _ => false,
                })
            };
            let sampled: Vec<BSplineCurve> = match alike.as_ref().filter(|_| exact_splines || strays(&sampled)) {
                Some(splines) => {
                    alike_rows[i] = true;
                    let like = splines.iter().flatten().next().map(|cs| cs[i].clone()).expect("a wire section");
                    splines
                        .iter()
                        .zip(sections)
                        .map(|(cs, s)| match (cs, s) {
                            (Some(cs), _) => cs[i].clone(),
                            (None, Section::Point(p, _)) => BSplineCurve::new(vec![*p; like.poles().len()], like.knots().to_vec(), like.multiplicities().to_vec(), like.degree()),
                            (None, Section::Wire(_)) => unreachable!("a wire section's splines"),
                        })
                        .collect()
                }
                None => sampled,
            };
            match exact_row {
                Some(rows) => {
                    curves.push(rows);
                    measured.push(Some(sampled));
                    exact[i] = true;
                }
                None => {
                    curves.push(sampled);
                    measured.push(None);
                }
            }
        }
        // Across: by the mean distance between consecutive sections' rows (or as `spacing`
        // says otherwise).
        let mut across = vec![0.0];
        for k in 1..sections.len() {
            // (The sampled rows: where the surface has exact rows, as many points.)
            let (mut sum, mut count) = (0.0, 0);
            for (row, sampled) in curves.iter().zip(&measured) {
                let row = sampled.as_ref().unwrap_or(row);
                for j in 0..row[k].poles().len() {
                    sum += row[k].poles()[j].distance(row[k - 1].poles()[j]);
                    count += 1;
                }
            }
            let distance = (sum / count as f64).max(1e-9);
            let step = match spacing {
                Spacing::ByDistance => distance,
                Spacing::ByRootDistance => distance.sqrt(),
                Spacing::Even => 1.0,
            };
            across.push(across[k - 1] + step);
        }
        let total = across[across.len() - 1];
        for v in &mut across {
            *v /= total;
        }
        Grid { curves, exact, alike: alike_rows, across }
    }

    /// The surface of edge `i` over sections `from..=to`: its poles interpolated across the
    /// sections, with the curves across them.
    /// With `periodic` (the rows closing on themselves, the last the first again): periodic
    /// across, through the rows but the last, smooth where it closes.
    fn surface(&self, i: usize, from: usize, to: usize, periodic: bool) -> (Surface, Vec<BSplineCurve>) {
        let rows = &self.curves[i][from..=to];
        let across: Vec<f64> = self.across[from..=to].to_vec();
        let count = rows[0].poles().len();
        let through = |points: &[Point]| -> BSplineCurve {
            if periodic {
                let m = points.len() - 1;
                if let Ok(c) = fit::interpolate_periodic_with_parameters(&points[..m], &across[..m], across[m] - across[0]) {
                    return c;
                }
            }
            polynomial_through(points, &across)
        };
        let knots_across = |c: &BSplineCurve| {
            if c.is_periodic() {
                KnotVector::periodic(c.knots().to_vec(), c.multiplicities().to_vec(), c.degree())
            } else {
                KnotVector::new(c.knots().to_vec(), c.multiplicities().to_vec(), c.degree())
            }
        };
        if rows.iter().any(|r| r.is_rational()) {
            // Rational rows: their homogeneous poles (w P, and w) interpolated alike.
            let weight = |r: &BSplineCurve, j: usize| r.weights().map_or(1.0, |w| w[j]);
            let columns: Vec<(BSplineCurve, BSplineCurve)> = (0..count)
                .map(|j| {
                    let points: Vec<Point> = rows.iter().map(|r| Point::ORIGIN + (r.poles()[j] - Point::ORIGIN) * weight(r, j)).collect();
                    let weights: Vec<Point> = rows.iter().map(|r| Point::new(weight(r, j), 0.0, 0.0)).collect();
                    (through(&points), through(&weights))
                })
                .collect();
            let projected = |(h, w): &(BSplineCurve, BSplineCurve)| -> (Vec<Point>, Vec<f64>) {
                let ws: Vec<f64> = w.poles().iter().map(|p| p.x).collect();
                (h.poles().iter().zip(&ws).map(|(&p, &w)| Point::ORIGIN + (p - Point::ORIGIN) * (1.0 / w)).collect(), ws)
            };
            let (poles, weights): (Vec<Vec<Point>>, Vec<Vec<f64>>) = columns.iter().map(projected).unzip();
            let u = KnotVector::new(rows[0].knots().to_vec(), rows[0].multiplicities().to_vec(), rows[0].degree());
            let (h0, _) = &columns[0];
            let v = knots_across(h0);
            let surface = Surface::BSpline(BSplineSurface::new(poles, u, v).with_weights(weights));
            // The curves across at u = 0 and u = 1 (rational where their weights vary).
            let ends = [0, count - 1].map(|j| {
                let (p, w) = projected(&columns[j]);
                let curve = if h0.is_periodic() {
                    BSplineCurve::new_periodic(p, h0.knots().to_vec(), h0.multiplicities().to_vec(), h0.degree())
                } else {
                    BSplineCurve::new(p, h0.knots().to_vec(), h0.multiplicities().to_vec(), h0.degree())
                };
                if w.iter().all(|&x| x == 1.0) { curve } else { curve.with_weights(w) }
            });
            return (surface, ends.to_vec());
        }
        let columns: Vec<BSplineCurve> = (0..count)
            .map(|j| {
                let points: Vec<Point> = rows.iter().map(|r| r.poles()[j]).collect();
                through(&points)
            })
            .collect();
        let poles: Vec<Vec<Point>> = columns.iter().map(|c| c.poles().to_vec()).collect();
        let u = KnotVector::new(rows[0].knots().to_vec(), rows[0].multiplicities().to_vec(), rows[0].degree());
        let v = knots_across(&columns[0]);
        let surface = Surface::BSpline(BSplineSurface::new(poles, u, v));
        // The curves across at u = 0 and u = 1 interpolate the end points of the rows.
        let ends = [0, count - 1].map(|j| columns[j].clone());
        (surface, ends.to_vec())
    }
}

/// The sections' edges as B-splines sharing degree, rationality and, edge by edge, knots
/// (none for a point section) where any edge is a B-spline (or Bézier) curve, taken as it
/// is; else `None`.
fn made_alike(sections: &[Section], edges: usize) -> Option<Vec<Option<Vec<BSplineCurve>>>> {
    use crate::pieces::set7;
    let ats: Vec<Vec<Box<dyn Fn(f64) -> [f64; 3] + '_>>> = sections
        .iter()
        .map(|s| match s {
            Section::Wire(w) => w.pieces.iter().map(|p| Box::new(move |t: f64| xyz(p.at(t))) as Box<dyn Fn(f64) -> [f64; 3]>).collect(),
            Section::Point(..) => Vec::new(),
        })
        .collect();
    let given: Vec<set7::Section> = sections
        .iter()
        .zip(&ats)
        .map(|(s, at)| match s {
            Section::Wire(w) => set7::Section::Wire(
                w.pieces.iter().zip(at).map(|(p, at)| set7::Piece { spline_kind: spline_kind(&p.curve), form: spline_form(p), at: at.as_ref(), straight: p.straight() }).collect(),
            ),
            Section::Point(p, _) => set7::Section::Point(xyz(*p)),
        })
        .collect();
    Some(set7::made_alike(&given, edges)?.into_iter().map(|s| s.map(|cs| cs.iter().map(kernel_spline).collect())).collect())
}

/// A piece of a B-spline or Bézier section edge as it is, over [0, 1] from its start to its
/// end; `None` for other edges.
fn exact_spline(piece: &Piece) -> Option<BSplineCurve> {
    if !spline_kind(&piece.curve) {
        return None;
    }
    let (form, first, last) = spline_form(piece)?;
    crate::pieces::set7::stretch(&form, first, last).as_ref().map(kernel_spline)
}

fn xyz(p: Point) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// Whether the curve is a B-spline or Bézier curve (or a stretch of one).
fn spline_kind(curve: &Curve) -> bool {
    match curve {
        Curve::BSpline(_) | Curve::Bezier(_) => true,
        Curve::Trimmed(t) => spline_kind(t.basis()),
        _ => false,
    }
}

/// The piece's curve as a clamped B-spline, with the parameters of the piece's start and
/// end on it: B-spline and Bézier curves as they are, others by their exact conversion.
fn spline_form(piece: &Piece) -> Option<(crate::pieces::set7::BSpline, f64, f64)> {
    let (lo, hi) = (piece.first.min(piece.last), piece.first.max(piece.last));
    let (b, first, last) = if spline_kind(&piece.curve) {
        (crate::geometry::convert::curve_to_bspline(&piece.curve)?.clamped(), piece.first, piece.last)
    } else {
        let trimmed = Curve::Trimmed(crate::geometry::curve::TrimmedCurve::new(piece.curve.clone(), lo, hi));
        let b = crate::geometry::convert::curve_to_bspline(&trimmed)?.clamped();
        let (k0, k1) = (b.knots()[0], b.knots()[b.knots().len() - 1]);
        if piece.first > piece.last { (b, k1, k0) } else { (b, k0, k1) }
    };
    let form = crate::pieces::set7::BSpline {
        degree: b.degree(),
        poles: b.poles().iter().map(|p| xyz(*p)).collect(),
        weights: b.weights().map(|w| w.to_vec()),
        knots: b.knots().to_vec(),
        multiplicities: b.multiplicities().to_vec(),
    };
    Some((form, first, last))
}

fn kernel_spline(c: &crate::pieces::set7::BSpline) -> BSplineCurve {
    let poles = c.poles.iter().map(|&[x, y, z]| Point::new(x, y, z)).collect();
    let curve = BSplineCurve::new(poles, c.knots.clone(), c.multiplicities.clone(), c.degree);
    match &c.weights {
        Some(w) => curve.with_weights(w.clone()),
        None => curve,
    }
}

/// Edge `i` of each section as its circle arc exactly, a rational B-spline over [0, 1] from
/// the piece's start to its end, where every section's is an arc and their B-spline forms
/// have the same degree and knots; else `None`.
fn exact_rows(sections: &[Section], i: usize) -> Option<Vec<BSplineCurve>> {
    let mut rows = Vec::with_capacity(sections.len());
    for s in sections {
        let Section::Wire(w) = s else { return None };
        let piece = &w.pieces[i];
        if !matches!(piece.curve, Curve::Circle(_)) {
            return None;
        }
        let (lo, hi) = (piece.first.min(piece.last), piece.first.max(piece.last));
        let trimmed = Curve::Trimmed(crate::geometry::curve::TrimmedCurve::new(piece.curve.clone(), lo, hi));
        let mut b = crate::geometry::convert::curve_to_bspline(&trimmed)?.clamped();
        if piece.first > piece.last {
            b.reverse();
        }
        let (k0, k1) = (b.knots()[0], b.knots()[b.knots().len() - 1]);
        if !(k1 > k0) {
            return None;
        }
        let knots: Vec<f64> = b.knots().iter().map(|k| (k - k0) / (k1 - k0)).collect();
        let row = BSplineCurve::new(b.poles().to_vec(), knots, b.multiplicities().to_vec(), b.degree());
        rows.push(match b.weights() {
            Some(w) => row.with_weights(w.to_vec()),
            None => row,
        });
    }
    let first = rows.first()?;
    let alike = |r: &BSplineCurve| {
        r.degree() == first.degree() && r.multiplicities() == first.multiplicities() && r.knots().len() == first.knots().len() && r.knots().iter().zip(first.knots()).all(|(a, b)| (a - b).abs() <= 1e-12)
    };
    rows.iter().all(alike).then_some(rows)
}

/// The curve through `points` at `params` across a loft's sections: a cubic B-spline
/// (or lower degree when fewer than four sections are given).
fn polynomial_through(points: &[Point], params: &[f64]) -> BSplineCurve {
    let degree = (points.len() - 1).min(3);
    fit::interpolate_with_parameters_of_degree(points, params, degree).expect("increasing parameters")
}

/// A 2D segment from `a` to `b` over parameters `[t0, t1]`.
fn segment(a: Point2, b: Point2, t0: f64, t1: f64) -> Curve2 {
    Curve2::BSpline(BSplineCurve2::new(vec![a, b], vec![t0, t1], vec![2, 2], 1))
}

/// A built loft: the shape, the faces of each column (running from the sections' edges at an
/// index) and the edges across at each boundary between columns.
struct Built {
    shape: Ref,
    columns: Vec<Vec<Ref>>,
    across: Vec<Vec<Ref>>,
    /// The caps on the first and last sections (of a solid).
    caps: [Option<Ref>; 2],
}

fn build(model: &mut Model, sections: &[Section], grid: &Grid, closed: bool, looped: bool, periodic: bool, options: &LoftOptions, breaks: &[usize]) -> Result<Built> {
    let edges = grid.curves.len();
    let n = sections.len();
    // The section whose vertices and edges stand for section `k` (the first for the last
    // when the loft closes on itself).
    let same = |k: usize| if looped && k == n - 1 { 0 } else { k };
    let spans: Vec<(usize, usize)> = if options.ruled {
        (0..n - 1).map(|k| (k, k + 1)).collect()
    } else {
        let mut stops: Vec<usize> = std::iter::once(0).chain(breaks.iter().copied().filter(|&b| b > 0 && b < n - 1)).chain(std::iter::once(n - 1)).collect();
        stops.dedup();
        stops.windows(2).map(|w| (w[0], w[1])).collect()
    };
    // Vertices: per section and boundary between edges (one for a point section).
    let boundaries = if closed { edges } else { edges + 1 };
    let vertices: Vec<Vec<VertexId>> = (0..n)
        .map(|k| match &sections[k] {
            Section::Point(p, _) => Ok(vec![model.add_vertex(*p, crate::tolerance::LINEAR)?; boundaries]),
            Section::Wire(_) => (0..boundaries)
                .map(|b| {
                    let p = if b < edges { grid.curves[b][k].point(0.0) } else { grid.curves[edges - 1][k].point(1.0) };
                    Ok(model.add_vertex(p, crate::tolerance::LINEAR)?)
                })
                .collect(),
        })
        .collect::<Result<_>>()?;
    let vertex = |k: usize, b: usize| vertices[same(k)][b % boundaries];
    // Section edges where faces start or end: (edge, section) -> edge id (degenerate at a
    // point section).
    // Analytic faces between two sections (their section edges keep the exact curves).
    let analytic: Vec<Option<Surface>> = (0..edges)
        .map(|i| match (n, looped, &sections[0], &sections[n - 1]) {
            (2, false, Section::Wire(a), Section::Wire(b)) => ruled_surface(&a.pieces[i], &b.pieces[i]),
            _ => None,
        })
        .collect();
    // (Each with the range of its curve that the face's parameter from 0 to 1 across runs
    // over.)
    let mut section_edges: std::collections::HashMap<(usize, usize), (EdgeId, (f64, f64))> = std::collections::HashMap::new();
    let mut section_edge = |model: &mut Model, i: usize, k: usize| -> Result<(EdgeId, (f64, f64))> {
        let k = same(k);
        if let Some(&e) = section_edges.get(&(i, k)) {
            return Ok(e);
        }
        let (start, end) = (vertex(k, i), vertex(k, i + 1));
        let mut range = (0.0, 1.0);
        let id = if let Section::Wire(w) = &sections[k] {
            let (curve, first, last) = w.pieces[i].forward();
            if analytic[i].is_some() {
                range = (first, last);
                model.add_edge(start, end, Some(curve), (first, last), crate::tolerance::LINEAR)?
            } else if matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)) && !grid.exact[i] {
                // A line or conic stays one (as its section's edge, meeting the faces beyond
                // it on the same curve), over the same fraction of its range as the face's
                // boundary across: within the tolerance of that boundary from it.
                let grid_curve = &grid.curves[i][k];
                let off = (0..=64)
                    .map(|j| j as f64 / 64.0)
                    .map(|t| grid_curve.point(t).distance(curve.point(first + (last - first) * t)))
                    .fold(0.0, f64::max);
                range = (first, last);
                model.add_edge(start, end, Some(curve), (first, last), crate::tolerance::LINEAR.max(2.0 * off))?
            } else {
                // (A B-spline section edge as it is, over [0, 1] as its row: the same curve
                // whatever it is lofted to, its row only its knots refined.)
                let row = exact_spline(&w.pieces[i]).filter(|_| grid.alike[i]).unwrap_or_else(|| grid.curves[i][k].clone());
                let domain = (row.first_parameter(), row.last_parameter());
                model.add_edge(start, end, Some(Curve::BSpline(row)), domain, crate::tolerance::LINEAR)?
            }
        } else {
            // (A point section: a degenerate edge.)
            model.add_edge(start, end, None, range, crate::tolerance::LINEAR)?
        };
        section_edges.insert((i, k), (id, range));
        Ok((id, range))
    };
    let mut faces = Vec::new();
    let mut columns: Vec<Vec<Ref>> = vec![Vec::new(); edges];
    let mut across: Vec<Vec<Ref>> = vec![Vec::new(); boundaries];
    for &(from, to) in &spans {
        let (v0, v1) = (grid.across[from], grid.across[to]);
        // The edges across, at each boundary (shared by the faces on either side).
        let mut across_edges: Vec<Option<EdgeId>> = vec![None; boundaries];
        let mut surfaces = Vec::with_capacity(edges);
        for i in 0..edges {
            // (Periodic across where asked, a loft closing on itself in one span.)
            let (surface, ends) = grid.surface(i, from, to, periodic && from == 0 && to == n - 1);
            for (b, curve) in [(i, &ends[0]), (i + 1, &ends[1])] {
                let slot = b % boundaries;
                if across_edges[slot].is_none() {
                    // Over the sections' positions, rescaled to the span.
                    let id = model.add_edge(vertex(from, b), vertex(to, b), Some(Curve::BSpline(curve.clone())), (v0, v1), crate::tolerance::LINEAR)?;
                    across_edges[slot] = Some(id);
                    across[slot].push(Ref::to(id));
                }
            }
            surfaces.push(surface);
        }
        for (i, surface) in surfaces.into_iter().enumerate() {
            let (bottom, bottom_range) = section_edge(model, i, from)?;
            let (top, top_range) = section_edge(model, i, to)?;
            let (left, right) = (across_edges[i % boundaries].expect("edge"), across_edges[(i + 1) % boundaries].expect("edge"));
            let uv = |u: f64, v: f64| Point2::new(u, v);
            let (surface, mut parts) = match &analytic[i] {
                Some(analytic) => (analytic.clone(), analytic_parts(model, analytic, [bottom, right, top, left], (v0, v1))?),
                None => (
                    surface,
                    vec![
                        (bottom, false, segment(uv(0.0, v0), uv(1.0, v0), bottom_range.0, bottom_range.1), bottom_range),
                        (right, false, segment(uv(1.0, v0), uv(1.0, v1), v0, v1), (v0, v1)),
                        (top, true, segment(uv(0.0, v1), uv(1.0, v1), top_range.0, top_range.1), top_range),
                        (left, true, segment(uv(0.0, v0), uv(0.0, v1), v0, v1), (v0, v1)),
                    ],
                ),
            };
            // A loop turning clockwise in the surface's parameters (an analytic surface facing
            // the other way): the face is used reversed, its loop run backwards.
            let reversed = loop_area(&parts) < 0.0;
            if reversed {
                parts.reverse();
                for part in &mut parts {
                    part.1 = !part.1;
                }
            }
            let bounds: Vec<Bound> = parts.into_iter().map(|(edge, back, pcurve, range)| Bound::new(edge, back, Some(pcurve), Some(range))).collect();
            let face = Ref::oriented(shapes::add_face(model, surface, crate::tolerance::LINEAR, &[bounds])?, reversed);
            faces.push(face);
            columns[i].push(face);
        }
    }
    if !options.solid {
        let shell = shapes::add_shell(model, &faces)?;
        return Ok(Built { shape: shell, columns, across, caps: [None, None] });
    }
    // Caps on the end sections, using their edges the other way round.
    let mut caps = [None, None];
    // (`backwards`: the cap runs the section's edges against their direction.)
    for (end, (k, backwards)) in [(0, true), (n - 1, false)].into_iter().enumerate() {
        let Section::Wire(w) = &sections[k] else { continue };
        // The cap's boundary runs counter-clockwise about its plane's normal. (A section not
        // in one plane, as a wire projected onto a curved face: capped by the filling of
        // least bending energy, on its edges.)
        let order: Vec<usize> = if backwards { (0..edges).rev().collect() } else { (0..edges).collect() };
        let plane = match plane_of(w, if backwards { -1.0 } else { 1.0 }) {
            Ok(plane) => plane,
            Err(Error::InvalidInput(m)) if m.contains("not planar") => {
                let mut runs = Vec::with_capacity(edges);
                for &i in &order {
                    let (edge, _) = section_edge(model, i, k)?;
                    let (curve, first, last) = shapes::curve_of(model, &Ref::to(edge))?.expect("a section edge has a curve");
                    runs.push((edge, backwards, curve, first, last));
                }
                let cap = crate::fill::face_on_loop(model, &runs, &Default::default())?;
                faces.push(cap);
                caps[end] = Some(cap);
                continue;
            }
            Err(e) => return Err(e),
        };
        let mut bounds = Vec::with_capacity(edges);
        for i in order {
            let (edge, _) = section_edge(model, i, k)?;
            let (curve, first, last) = shapes::curve_of(model, &Ref::to(edge))?.expect("a section edge has a curve");
            let pcurve = crate::geometry::project::analytic_pcurve(&curve, &Surface::Plane(plane))
                .ok_or_else(|| Error::InvalidInput("a loft's end section is not planar".into()))?;
            bounds.push(Bound::new(edge, backwards, Some(pcurve), Some((first, last))));
        }
        let face = Ref::to(shapes::add_face(model, Surface::Plane(plane), crate::tolerance::LINEAR, &[bounds])?);
        faces.push(face);
        caps[end] = Some(face);
    }
    let shell = shapes::add_shell(model, &faces)?;
    // (Its sign from the faces' terms, kept in the model for the checks to come.)
    let volume = properties::closed_shell_volume(model, shell);
    let solid = shapes::add_solid(model, &[if volume < 0.0 { shell.flipped() } else { shell }])?;
    Ok(Built { shape: solid, columns, across, caps })
}

/// The analytic surface ruled between two corresponding pieces, if they make one: lines in
/// one plane, or arcs about one axis at the same angles (a cone, a cylinder, or a flat ring).
fn ruled_surface(a: &Piece, b: &Piece) -> Option<Surface> {
    const TOL: f64 = crate::tolerance::LINEAR;
    let ends = [a.at(0.0), a.at(1.0), b.at(0.0), b.at(1.0)];
    match (&a.curve, &b.curve) {
        (Curve::Line(_), Curve::Line(_)) => {
            let [a0, a1, b0, b1] = ends;
            let span = (a1 - a0).length().max((b1 - b0).length());
            let normal = [(b0 - a0), (b1 - a0)]
                .into_iter()
                .map(|d| (a1 - a0).cross(d))
                .max_by(|x, y| x.length().total_cmp(&y.length()))?;
            if normal.length() <= 1e-9 * span * span {
                return None;
            }
            let plane = Plane::new(a0, Direction::try_from_vector(normal)?);
            ends.iter().all(|&p| plane.distance(p) <= TOL).then_some(Surface::Plane(plane))
        }
        (Curve::Circle(ca), Curve::Circle(cb)) => {
            let axis = |c: &crate::geometry::curve::Circle| Vector::from(c.frame().x()).cross(Vector::from(c.frame().y()));
            let z = axis(ca);
            let offset = cb.center() - ca.center();
            let height = offset.dot(z);
            if axis(cb).cross(z).length() > 1e-9 || (offset - z * height).length() > TOL {
                return None;
            }
            // Corresponding points at the same angles about the axis.
            let radial = |p: Point, c: Point| {
                let d = p - c;
                Direction::try_from_vector(d - z * d.dot(z))
            };
            let aligned = [0.0, 0.5, 1.0].iter().all(|&s| match (radial(a.at(s), ca.center()), radial(b.at(s), cb.center())) {
                (Some(p), Some(q)) => Vector::from(p).dot(Vector::from(q)) > 1.0 - 1e-12,
                _ => false,
            });
            if !aligned {
                return None;
            }
            let x = radial(a.at(0.0), ca.center())?;
            let (ra, rb) = (ca.radius(), cb.radius());
            if height.abs() <= TOL {
                if (ra - rb).abs() <= TOL {
                    return None;
                }
                return Some(Surface::Plane(Plane::new(ca.center(), Direction::try_from_vector(z)?)));
            }
            // The axis towards the second arc.
            let up = Direction::try_from_vector(z * height.signum())?;
            let frame = Frame::new(ca.center(), up, x);
            if (ra - rb).abs() <= TOL {
                return Some(Surface::Cylinder(Cylinder::new(frame, ra)));
            }
            Some(Surface::Cone(Cone::new(frame, (rb - ra).atan2(height.abs()), ra)))
        }
        _ => None,
    }
}

/// The coedges (edge, orientation, pcurve, range) of an analytic face between sections,
/// from its `[bottom, right, top, left]` edges: the section edges' pcurves in closed form,
/// the edges across straight in the surface's parameters.
#[allow(clippy::type_complexity)]
fn analytic_parts(
    model: &Model,
    surface: &Surface,
    [bottom, right, top, left]: [EdgeId; 4],
    (v0, v1): (f64, f64),
) -> Result<Vec<(EdgeId, bool, Curve2, (f64, f64))>> {
    let pcurve = |edge: EdgeId| -> Result<(Curve2, f64, f64)> {
        let (curve, first, last) = shapes::curve_of(model, &Ref::to(edge))?.expect("a section edge has a curve");
        let p = crate::geometry::project::analytic_pcurve(&curve, surface)
            .ok_or_else(|| Error::InvalidInput("no pcurve on a loft's analytic face".into()))?;
        Ok((p, first, last))
    };
    let (pb, fb, lb) = pcurve(bottom)?;
    let (mut pt, ft, lt) = pcurve(top)?;
    let (b0, b1) = (pb.point(fb), pb.point(lb));
    // The top in the same period as the bottom (their ends at the same angles).
    if let Some(period) = surface.u_period() {
        let du = ((b0.x - pt.point(ft).x) / period).round() * period;
        if du != 0.0 {
            pt = pt.transformed(&Transform2::translation(Vector2::new(du, 0.0)));
        }
    }
    let (t0, t1) = (pt.point(ft), pt.point(lt));
    Ok(vec![
        (bottom, false, pb, (fb, lb)),
        (right, false, segment(b1, t1, v0, v1), (v0, v1)),
        (top, true, pt, (ft, lt)),
        (left, true, segment(b0, t0, v0, v1), (v0, v1)),
    ])
}

/// The signed area of a loop of coedges in parameter space (positive counter-clockwise).
fn loop_area(parts: &[(EdgeId, bool, Curve2, (f64, f64))]) -> f64 {
    let mut points = Vec::new();
    for (_, backwards, pcurve, (a, b)) in parts {
        let (a, b) = if !*backwards { (*a, *b) } else { (*b, *a) };
        for j in 0..16 {
            points.push(pcurve.point(a + (b - a) * j as f64 / 16.0));
        }
    }
    let n = points.len();
    (0..n).map(|i| points[i].x * points[(i + 1) % n].y - points[(i + 1) % n].x * points[i].y).sum::<f64>() / 2.0
}

/// The plane of a closed planar wire, normal along its Newell normal times `sign`. Fails if
/// the wire is not planar.
fn plane_of(w: &WireSection, sign: f64) -> Result<Plane> {
    // (A lone circle or ellipse in its own plane, its normal the way it runs round: however
    // small, as an arrow's tip, whose sampled normal is mostly rounding.)
    if let [piece] = &w.pieces[..] {
        let frame = match &piece.curve {
            Curve::Circle(c) => Some(*c.frame()),
            Curve::Ellipse(e) => Some(*e.frame()),
            _ => None,
        };
        if let Some(frame) = frame {
            let z = Vector::from(frame.z()) * (piece.last - piece.first).signum() * sign;
            return Ok(Plane::new(frame.origin(), Direction::from_vector(z)));
        }
    }
    let n = normal(w) * sign;
    let direction = Direction::try_from_vector(n).ok_or_else(|| Error::InvalidInput("a loft's end section encloses no area".into()))?;
    let points: Vec<Point> = w.pieces.iter().flat_map(|p| (0..8).map(move |i| p.at(i as f64 / 8.0))).collect();
    let center = Point::ORIGIN + points.iter().fold(Vector::ZERO, |acc, p| acc + (*p - Point::ORIGIN)) / points.len() as f64;
    let plane = Plane::new(center, direction);
    let size = points.iter().map(|p| p.distance(center)).fold(0.0, f64::max);
    if points.iter().any(|&p| plane.distance(p) > 1e-7 * size.max(1.0)) {
        return Err(Error::InvalidInput("a loft's end section is not planar".into()));
    }
    Ok(plane)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::curve::{Circle, TrimmedCurve};
    use crate::make;
    use crate::math::Frame;

    fn circle(model: &mut Model, z: f64, radius: f64, normal: Direction) -> Ref {
        let frame = Frame::new(Point::new(0.0, 0.0, z), normal, Direction::X);
        let edge = make::edge_from_curve(model, Curve::Circle(Circle::new(frame, radius))).unwrap();
        make::wire(model, &[edge]).unwrap()
    }

    fn polygon(model: &mut Model, points: &[[f64; 3]]) -> Ref {
        let p: Vec<Point> = points.iter().map(|c| Point::new(c[0], c[1], c[2])).collect();
        let edges: Vec<Ref> = (0..p.len()).map(|i| make::edge_between(model, p[i], p[(i + 1) % p.len()]).unwrap()).collect();
        make::wire(model, &edges).unwrap()
    }

    /// A smooth loft through circles of radius 5, 6 and 5 at heights 0, 1 and 10: through
    /// them evenly, its radius is 5 + 4v − 4v² at the height 16v² − 6v, its volume π ∫ r² z′ dv =
    /// 322π; by their distances apart, it bulges further between the two near ones.
    #[test]
    fn three_sections_spaced_evenly_or_by_distance() {
        let mut model = Model::new();
        let sections: Vec<Ref> = [(0.0, 5.0), (1.0, 6.0), (10.0, 5.0)].iter().map(|&(z, r)| circle(&mut model, z, r, Direction::Z)).collect();
        let volume = |model: &mut Model, spacing: Spacing| {
            let options = LoftOptions { solid: true, spacing, ..Default::default() };
            let solid = loft(model, &sections, &options).unwrap().shape;
            properties::volume(model, solid).mass
        };
        let even = volume(&mut model, Spacing::Even);
        assert!((even - 322.0 * std::f64::consts::PI).abs() < 1e-3, "{even}");
        assert!(volume(&mut model, Spacing::ByDistance) > even + 100.0);
    }

    /// A stand's profile (a block with a U cut out of its top by a circle arc) lofted through
    /// four sections whose arc dips far deeper in some: whatever the spacing, a closed solid
    /// whose volume is within 20% of the trapezoid rule's from the sections' areas (the
    /// smooth loft cuts the corners the rule's straight runs keep); spaced by the sections'
    /// distances apart, a different solid from one spaced evenly.
    #[test]
    fn sections_spaced_by_their_distances_apart() {
        let mut model = Model::new();
        let profile = |model: &mut Model, z: f64, under: f64, valley: f64| {
            let p = |x: f64, y: f64| Point::new(x, y, z);
            // The circle through (±62, 50) and (0, valley), its angle counted from its lowest point.
            let sagitta = 50.0 - valley;
            let radius = (62.0 * 62.0 + sagitta * sagitta) / (2.0 * sagitta);
            let half = (62.0 / radius).atan2(1.0 - sagitta / radius);
            let frame = Frame::new(p(0.0, valley + radius), Direction::new(0.0, 0.0, -1.0), Direction::new(0.0, -1.0, 0.0));
            let arc = Curve::Trimmed(TrimmedCurve::new(Curve::Circle(Circle::new(frame, radius)), -half, half));
            let mut edges = vec![
                make::edge_between(model, p(-70.0, under), p(70.0, under)).unwrap(),
                make::edge_between(model, p(70.0, under), p(70.0, 50.0)).unwrap(),
                make::edge_between(model, p(70.0, 50.0), p(62.0, 50.0)).unwrap(),
            ];
            edges.push(make::edge_from_curve(model, arc).unwrap());
            edges.push(make::edge_between(model, p(-62.0, 50.0), p(-70.0, 50.0)).unwrap());
            edges.push(make::edge_between(model, p(-70.0, 50.0), p(-70.0, under)).unwrap());
            make::wire(model, &edges).unwrap()
        };
        let sections: Vec<Ref> = [(0.0, 0.0, 35.0), (25.0, 7.0, 15.0), (37.0, 9.0, 42.0), (45.0, 10.0, 42.0)].iter().map(|&(z, u, v)| profile(&mut model, z, u, v)).collect();
        let volume = |model: &mut Model, spacing: Spacing| {
            let solid = loft(model, &sections, &LoftOptions { solid: true, spacing, ..Default::default() }).unwrap().shape;
            properties::volume(model, solid).mass
        };
        let zs = [0.0, 25.0, 37.0, 45.0];
        let areas: Vec<f64> = sections.iter().map(|&w| {
            let face = make::planar_face(&mut model, w).unwrap();
            properties::area(&model, face).mass
        }).collect();
        let trapezoids: f64 = (1..4).map(|k| 0.5 * (areas[k] + areas[k - 1]) * (zs[k] - zs[k - 1])).sum();
        let mut volumes = Vec::new();
        for spacing in [Spacing::ByDistance, Spacing::ByRootDistance, Spacing::Even] {
            let v = volume(&mut model, spacing);
            assert!(v > 0.8 * trapezoids && v < trapezoids, "{spacing:?}: {v} against {trapezoids}");
            volumes.push(v);
        }
        assert!((volumes[0] - volumes[2]).abs() > 0.01 * volumes[2], "{volumes:?}");
    }

    /// A loft from a circle up to a rectangle through a smaller circle: the bottom circle's
    /// pieces (split to match the rectangle's sides) stay arcs of it, the rectangle's sides
    /// lines, as the faces beyond (a cylinder the loft stands on) meet them; the faces between
    /// hold to them within the edges' tolerances (the middle section is no edge: the faces run
    /// on through it).
    #[test]
    fn a_loft_keeps_its_sections_lines_and_arcs() {
        let mut model = Model::new();
        let sections = [
            circle(&mut model, 0.0, 3.0, Direction::Z),
            circle(&mut model, 2.0, 2.5, Direction::Z),
            polygon(&mut model, &[[-2.0, -1.0, 4.0], [2.0, -1.0, 4.0], [2.0, 1.0, 4.0], [-2.0, 1.0, 4.0]]),
        ];
        let options = LoftOptions { solid: true, ..Default::default() };
        let solid = loft(&mut model, &sections, &options).unwrap().shape;
        let report = crate::validity::check(&model, solid);
        assert!(report.is_valid(), "{report:?}");
        let mut arcs = 0;
        let mut lines = 0;
        for e in crate::sweep::shapes::distinct(&model, &solid, Kind::Edge).unwrap() {
            let Some((curve, first, last)) = crate::sweep::shapes::curve_of(&model, &e).unwrap() else { continue };
            let (a, b) = (curve.point(first), curve.point(last));
            if (a.z - b.z).abs() > 1e-9 {
                continue;
            }
            match curve {
                Curve::Circle(_) => arcs += 1,
                Curve::Line(_) => lines += 1,
                _ => panic!("a section edge at z {} made {curve:?}", a.z),
            }
        }
        assert_eq!((arcs, lines), (4, 4));
    }

    /// A wall ruled between an edge of a Schwarz plate (an arc) and the edge of the plate's
    /// offset across from it (a B-spline), as the plate is thickened: with `exact_splines`
    /// the wall holds the offset's edge as it is (sampled, it strays from it by 1e-5, and
    /// the thickened solid's edge there from its wall as far).
    #[test]
    fn a_thickened_plates_wall_holds_its_offsets_edge_exactly() {
        let mut model = Model::new();
        let mut read = |text: &str| crate::io::brep::read(&mut model, &mut text.as_bytes()).unwrap();
        let (edge, offset) = (read(include_str!("boolean/tests/thickened_plate_wall_edge.brep")), read(include_str!("boolean/tests/thickened_plate_wall_offset.brep")));
        let (low, high) = (make::wire(&mut model, &[edge]).unwrap(), make::wire(&mut model, &[offset]).unwrap());
        let edge_id = crate::sweep::shapes::distinct(&model, &offset, Kind::Edge).unwrap()[0];
        let (curve, first, last) = crate::sweep::shapes::curve_of(&model, &edge_id).unwrap().unwrap();
        let strays = |model: &mut Model, exact_splines: bool| {
            let wall = loft(model, &[low, high], &LoftOptions { ruled: true, exact_splines, ..Default::default() }).unwrap().shape;
            let face = crate::sweep::shapes::distinct(&model, &wall, Kind::Face).unwrap()[0];
            let surface = crate::sweep::shapes::surface_of(&model, &face).unwrap().clone();
            (0..=100).map(|i| crate::geometry::extrema::nearest_on_surface(curve.point(first + (last - first) * i as f64 / 100.0), &surface, None).2).fold(0.0, f64::max)
        };
        let sampled = strays(&mut model, false);
        let exact = strays(&mut model, true);
        assert!(sampled > 1e-6, "{sampled}");
        assert!(exact < 1e-9, "{exact}");
    }

    /// A strip 0.1 high ruled between a helix winding forty times round a unit cylinder
    /// (pitch 0.4) and the same 0.1 higher: its area is 0.1 times the cylinder's
    /// circumference forty times, its turns told apart.
    #[test]
    fn a_strip_ruled_between_helices_winding_forty_times() {
        use crate::geometry::fit;
        let mut model = Model::new();
        let (turns, pitch) = (40.0, 0.4);
        let helix = |model: &mut Model, dz: f64| {
            let n = 32 * turns as usize;
            let params: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
            let points: Vec<Point> = params.iter().map(|&t| {
                let a = std::f64::consts::TAU * turns * t;
                Point::new(a.cos(), a.sin(), pitch * turns * t + dz)
            }).collect();
            let edge = make::edge_from_curve(model, Curve::BSpline(fit::interpolate_with_parameters(&points, &params).unwrap())).unwrap();
            make::wire(model, &[edge]).unwrap()
        };
        let (low, high) = (helix(&mut model, 0.0), helix(&mut model, 0.1));
        let strip = loft(&mut model, &[low, high], &LoftOptions { ruled: true, ..Default::default() }).unwrap().shape;
        let area = properties::area(&model, strip).mass;
        let expected = 0.1 * std::f64::consts::TAU * turns;
        assert!((area - expected).abs() < 1e-4 * expected, "area {area} not {expected}");
    }

    /// A solid loft between two circles keeps its caps: the first on the bottom circle, the
    /// last on the top one, both faces of the solid; a shell has none.
    #[test]
    fn solid_lofts_keep_their_caps() {
        let mut model = Model::new();
        let bottom = circle(&mut model, 0.0, 10.0, Direction::Z);
        let top = circle(&mut model, 40.0, 6.0, Direction::Z);
        let lofted = loft(&mut model, &[bottom, top], &LoftOptions { solid: true, ..Default::default() }).unwrap();
        let [Some(first), Some(last)] = lofted.caps() else { panic!("caps {:?}", lofted.caps()) };
        let faces = crate::sweep::shapes::distinct(&model, &lofted.shape, Kind::Face).unwrap();
        assert!(faces.iter().any(|f| f.id == first.id) && faces.iter().any(|f| f.id == last.id));
        let z = |s: Ref| properties::area(&model, s).center_of_mass.z;
        assert!(z(first).abs() < 1e-9 && (z(last) - 40.0).abs() < 1e-9);
        let shell = loft(&mut model, &[bottom, top], &LoftOptions::default()).unwrap();
        assert_eq!(shell.caps(), [None, None]);
    }

    #[test]
    fn circles_running_opposite_ways_make_a_frustum() {
        let mut model = Model::new();
        let bottom = circle(&mut model, 0.0, 10.0, Direction::Z);
        let top = circle(&mut model, 40.0, 6.0, Direction::NEG_Z);
        let shell = loft(&mut model, &[bottom, top], &LoftOptions::default()).unwrap().shape;
        assert_eq!(shell.kind(), Kind::Shell);
        let slant = (16.0f64 + 1600.0).sqrt();
        let area = properties::area(&model, shell).mass;
        assert!((area - std::f64::consts::PI * 16.0 * slant).abs() < 1e-3 * area, "area {area}");
        assert!(crate::validity::check(&model, shell).errors().next().is_none());
    }

    #[test]
    fn a_ruled_solid_between_squares_of_different_edge_counts() {
        let mut model = Model::new();
        let bottom = polygon(&mut model, &[[0., 0., 0.], [2., 0., 0.], [2., 2., 0.], [0., 2., 0.]]);
        // The same square at height 1, with its first side in two edges.
        let top = polygon(&mut model, &[[0., 0., 1.], [1., 0., 1.], [2., 0., 1.], [2., 2., 1.], [0., 2., 1.]]);
        let solid = loft(&mut model, &[bottom, top], &LoftOptions { solid: true, ruled: true, ..Default::default() }).unwrap().shape;
        assert_eq!(solid.kind(), Kind::Solid);
        assert_eq!(crate::sweep::shapes::distinct(&model, &solid, Kind::Face).unwrap().len(), 5 + 2);
        let volume = properties::volume(&model, solid).mass;
        assert!((volume - 4.0).abs() < 1e-9, "volume {volume}");
        assert!(crate::validity::check(&model, solid).errors().next().is_none());
    }

    #[test]
    fn a_loft_to_a_vertex_is_a_cone() {
        let mut model = Model::new();
        let base = circle(&mut model, 0.0, 10.0, Direction::Z);
        let apex = make::vertex(&mut model, Point::new(0.0, 0.0, 40.0));
        let solid = loft(&mut model, &[base, apex], &LoftOptions { solid: true, ..Default::default() }).unwrap().shape;
        let volume = properties::volume(&model, solid).mass;
        let cone = std::f64::consts::PI * 100.0 * 40.0 / 3.0;
        assert!((volume - cone).abs() < 1e-4 * cone, "volume {volume}");
    }

    /// A loft from a circle all but a point (an arrow's tip, as cq_warehouse draws one) out
    /// through wider ones along a slanted axis: capped in the tiny circle's own plane, whose
    /// sampled normal is mostly rounding.
    #[test]
    fn a_loft_from_a_circle_all_but_a_point() {
        let mut model = Model::new();
        let axis = Vector::new(1.0, 3.0, -1.0).normalized();
        let tip = Point::new(42.6578125, 83.1, 10.0);
        let ring = |model: &mut Model, back: f64, radius: f64| {
            let frame = Frame::from_z(tip - axis * back, Direction::from_vector(axis));
            let edge = make::edge_from_curve(model, Curve::Circle(Circle::new(frame, radius))).unwrap();
            make::wire(model, &[edge]).unwrap()
        };
        let sections = [ring(&mut model, 0.0, 1e-4), ring(&mut model, 1.5, 0.2), ring(&mut model, 3.0, 0.5)];
        let solid = loft(&mut model, &sections, &LoftOptions { solid: true, ..Default::default() }).unwrap().shape;
        let report = crate::validity::check(&model, solid);
        assert!(report.is_valid(), "{report:?}");
        // (A smooth loft through the three: near the two cones through them.)
        let cones = std::f64::consts::PI * 1.5 / 3.0 * ((1e-8 + 1e-4 * 0.2 + 0.04) + (0.04 + 0.1 + 0.25));
        let volume = properties::volume(&model, solid).mass;
        assert!((volume - cones).abs() < 0.2 * cones, "{volume} vs {cones}");
    }

    #[test]
    fn outlines_matched_by_rays_start_where_all_their_vertices_lie_nearest() {
        let mut model = Model::new();
        let c = |grow: f64, z: f64| -> Vec<[f64; 3]> {
            let (x, y, wall) = (2.75 + grow, 3.075 + grow, 2.0);
            vec![[-x, -y, z], [-x, y, z], [2.75, y, z], [2.75, y - wall, z], [-x + wall, y - wall, z], [-x + wall, -y + wall, z], [2.75, -y + wall, z], [2.75, -y, z]]
        };
        let (low, high) = (c(0.0, 0.0), c(3.0, 4.0));
        let sections = [polygon(&mut model, &low), polygon(&mut model, &high)];
        let options = LoftOptions { solid: true, matching: Matching::ByRays, ..Default::default() };
        let solid = loft(&mut model, &sections, &options).unwrap().shape;
        let report = crate::validity::check(&model, solid);
        assert!(report.is_valid(), "{report:?}");
        for f in crate::sweep::shapes::distinct(&model, &solid, Kind::Face).unwrap() {
            assert!(matches!(crate::sweep::shapes::surface_of(&model, &f).ok(), Some(Surface::Plane(_))), "{:?}", crate::sweep::shapes::surface_of(&model, &f).ok());
        }
    }

    #[test]
    fn a_square_matched_to_a_circle_by_rays_keeps_its_history() {
        let mut model = Model::new();
        let square = polygon(&mut model, &[[-10., -10., 0.], [10., -10., 0.], [10., 10., 0.], [-10., 10., 0.]]);
        let circle = circle(&mut model, 20.0, 10.0, Direction::Z);
        let options = LoftOptions { ruled: true, matching: Matching::ByRays, ..Default::default() };
        let lofted = loft(&mut model, &[square, circle], &options).unwrap();
        // The rays from the circle's centre through the square's corners split the circle,
        // and the one through the circle's vertex (at x = 10) the square's side there.
        assert_eq!(crate::sweep::shapes::distinct(&model, &lofted.shape, Kind::Face).unwrap().len(), 5);
        let sides: Vec<usize> = crate::sweep::shapes::distinct(&model, &square, Kind::Edge).unwrap().into_iter().map(|e| lofted.generated(e).len()).collect();
        assert_eq!(sides, [1, 2, 1, 1]);
        let arc = crate::sweep::shapes::distinct(&model, &circle, Kind::Edge).unwrap()[0];
        assert_eq!(lofted.generated(arc).len(), 5);
        for corner in crate::sweep::shapes::distinct(&model, &square, Kind::Vertex).unwrap() {
            let across = lofted.generated(corner);
            assert_eq!(across.len(), 1);
            // From the corner straight up and in to the circle.
            let length = properties::length(&model, across[0]).mass;
            assert!((length - (400.0 + (200f64.sqrt() - 10.0).powi(2)).sqrt()).abs() < 1e-6, "length {length}");
        }
    }

    /// A triangle ruled to a circle by rays: the ray through the circle's vertex (at angle 0)
    /// splits the triangle's side there, at a third of it; those through the triangle's
    /// corners split the circle: four faces, a closed valid solid. Three parallel circles
    /// are not split.
    #[test]
    fn a_triangle_matched_to_a_circle_by_rays() {
        let mut model = Model::new();
        let corner = |a: f64| [10.0 * a.to_radians().cos(), 10.0 * a.to_radians().sin(), 0.0];
        let triangle = polygon(&mut model, &[corner(90.0), corner(210.0), corner(330.0)]);
        let round = circle(&mut model, 10.0, 5.0, Direction::Z);
        let options = LoftOptions { ruled: true, solid: true, matching: Matching::ByRays, ..Default::default() };
        let lofted = loft(&mut model, &[triangle, round], &options).unwrap();
        let report = crate::validity::check(&model, lofted.shape);
        assert!(report.is_valid(), "{report:?}");
        let sides = crate::sweep::shapes::distinct(&model, &lofted.shape, Kind::Face).unwrap().into_iter().filter(|&f| !matches!(crate::sweep::shapes::surface_of(&model, &f).ok(), Some(Surface::Plane(_)))).count();
        assert_eq!(sides, 4);
        let a = crate::sweep::shapes::distinct(&model, &round, Kind::Edge).unwrap()[0];
        assert_eq!(lofted.generated(a).len(), 4);
        // Three parallel circles: a face each way up, no split.
        let mut model = Model::new();
        let rings: Vec<Ref> = [(0.0, 3.0), (5.0, 4.0), (10.0, 3.0)].iter().map(|&(z, r)| circle(&mut model, z, r, Direction::Z)).collect();
        let lofted = loft(&mut model, &rings, &LoftOptions { matching: Matching::ByRays, ..Default::default() }).unwrap();
        assert_eq!(crate::sweep::shapes::distinct(&model, &lofted.shape, Kind::Face).unwrap().len(), 1);
    }

    /// A loft from a square to one with a corner lifted (a section in no one plane): the end
    /// capped by a filling on its edges, the solid closed.
    #[test]
    fn a_section_in_no_plane_is_capped_by_a_filling() {
        let mut model = Model::new();
        let low = polygon(&mut model, &[[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]]);
        let high = polygon(&mut model, &[[0.0, 0.0, 10.0], [10.0, 0.0, 10.0], [10.0, 10.0, 12.0], [0.0, 10.0, 10.0]]);
        let built = loft(&mut model, &[low, high], &LoftOptions { solid: true, ruled: true, ..Default::default() }).unwrap();
        let report = crate::validity::check(&model, built.shape);
        assert!(report.is_valid(), "{report:?}");
        // (Between 1000, the box, and 1000 plus the lifted corner's pyramid over the top.)
        let volume = crate::properties::volume(&model, built.shape).mass;
        assert!(volume > 1000.0 && volume < 1000.0 + 100.0 * 2.0 / 2.0, "{volume}");
    }

    /// A ruled shell between a circle of radius 10 and one of 11 round it on one plane (a
    /// wall of a thickened cylinder's face, between its rim and its offset's): the flat
    /// band between them, π·(11² - 10²); as a solid, refused (it would bound nothing).
    #[test]
    fn a_shell_between_sections_on_one_plane_is_the_band_between_them() {
        let ruled = LoftOptions { solid: false, ruled: true, ..Default::default() };
        let mut model = Model::new();
        let sections = [circle(&mut model, 5.0, 10.0, Direction::Z), circle(&mut model, 5.0, 11.0, Direction::Z)];
        let built = loft(&mut model, &sections, &ruled).unwrap();
        let area = crate::properties::area(&model, built.shape).mass;
        let expected = std::f64::consts::PI * (121.0 - 100.0);
        assert!((area - expected).abs() < 1e-6 * expected, "{area}");
        assert!(loft(&mut model, &sections, &LoftOptions { solid: true, ruled: true, ..Default::default() }).is_err());
    }

    /// Sections on parallel planes, lofted in order up or down them; out of order (the third
    /// back below the second) or two on one plane, the loft would fold back on itself:
    /// refused. Ruled through equal circles in order: the cylinder, π·4·3.
    #[test]
    fn sections_out_of_order_across_their_planes_are_refused() {
        let ruled = LoftOptions { solid: true, ruled: true, ..Default::default() };
        let smooth = LoftOptions { solid: true, ..Default::default() };
        for (heights, fits) in [([0.0, 1.0, 3.0], true), ([3.0, 1.0, 0.0], true), ([0.0, 3.0, 2.5], false), ([0.0, 2.0, 2.0], false)] {
            for options in [&ruled, &smooth] {
                let mut model = Model::new();
                let sections: Vec<Ref> = heights.iter().map(|&z| circle(&mut model, z, 2.0, Direction::Z)).collect();
                let result = loft(&mut model, &sections, options);
                assert_eq!(result.is_ok(), fits, "{heights:?}: {:?}", result.as_ref().err());
                if let (Ok(built), true) = (result, options.ruled) {
                    let volume = crate::properties::volume(&model, built.shape).mass;
                    // (The circles as the loft's surface fits them.)
                    assert!((volume - std::f64::consts::PI * 4.0 * 3.0).abs() < 1e-6 * volume, "{volume}");
                }
            }
        }
    }
}
