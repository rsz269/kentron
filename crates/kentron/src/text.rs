//! Text as planar faces, from the glyph outlines of a TrueType or OpenType font.

use crate::error::{Error, Result};
use crate::geometry::curve::BezierCurve;
use crate::geometry::curve::{Curve, Line};
use crate::geometry::ParametricCurve;
use crate::math::{Direction, Point, Vector};
use crate::pieces::set43::{set_text, Across, Font, Metrics, Up};
use crate::topo::{Directed, Model, Ref};

/// Where a text's lines stand across: their pen's start at x = 0 (`Left`), their middle
/// (`Center`) or their end (`Right`), each by the line's advance.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum HorizontalAlignment {
    #[default]
    Left,
    Center,
    Right,
}

/// Where a text stands up and down: the font's ascender of the first line at y = 0
/// (`Top`), the last line's baseline there (`Bottom`), or the middle of its lines (`Center`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum VerticalAlignment {
    #[default]
    Top,
    Center,
    Bottom,
}

/// A font for characters another one lacks: the bytes of a TrueType or OpenType file and the
/// index of the face in it.
#[derive(Debug, Clone, Copy)]
pub struct Fallback<'a> {
    pub font: &'a [u8],
    pub index: u32,
}

/// The faces of `text` set in the font `font` (the bytes of a TrueType or OpenType file,
/// its first face) at em height `size`, aligned as given: a compound of faces in the XY
/// plane facing +Z (empty for text with no glyph outlines, as spaces).
pub fn text(model: &mut Model, font: &[u8], text: &str, size: f64, horizontal: HorizontalAlignment, vertical: VerticalAlignment) -> Result<Ref> {
    text_with_fallbacks(model, font, &[], text, size, horizontal, vertical)
}

/// Characters Unicode has for how others are joined, shaped or broken: nothing to be seen.
fn is_ignorable(c: char) -> bool {
    matches!(c, '\u{ad}' | '\u{34f}' | '\u{61c}' | '\u{180b}'..='\u{180f}' | '\u{200b}'..='\u{200f}' | '\u{202a}'..='\u{202e}' | '\u{2060}'..='\u{206f}' | '\u{fe00}'..='\u{fe0f}' | '\u{feff}' | '\u{e0000}'..='\u{e0fff}')
}

/// The characters of `text` that are to be seen and that the font's face `index` lacks, each
/// once.
pub fn missing_characters(font: &[u8], index: u32, text: &str) -> Result<Vec<char>> {
    let face = parsed(font, index)?;
    let missing: std::collections::BTreeSet<char> =
        text.chars().filter(|c| !c.is_whitespace() && !c.is_control() && !is_ignorable(*c) && face.glyph_index(*c).is_none()).collect();
    Ok(missing.into_iter().collect())
}

/// Like [`text`], a character `font` lacks set in the first of `fallbacks` that has it, at
/// the same em height. The lines stand as `font` has them.
pub fn text_with_fallbacks(model: &mut Model, font: &[u8], fallbacks: &[Fallback], text: &str, size: f64, horizontal: HorizontalAlignment, vertical: VerticalAlignment) -> Result<Ref> {
    if !(size > 0.0 && size.is_finite()) {
        return Err(Error::InvalidInput(format!("text size must be positive, got {size}")));
    }
    let mut faces = vec![parsed(font, 0)?];
    for f in fallbacks {
        faces.push(parsed(f.font, f.index)?);
    }
    let scales = faces.iter().map(|f| size / f64::from(f.units_per_em())).collect();
    let fonts = Fonts { faces, scales };
    let across = match horizontal {
        HorizontalAlignment::Left => Across::Left,
        HorizontalAlignment::Center => Across::Center,
        HorizontalAlignment::Right => Across::Right,
    };
    let up = match vertical {
        VerticalAlignment::Top => Up::Top,
        VerticalAlignment::Center => Up::Center,
        VerticalAlignment::Bottom => Up::Bottom,
    };
    let mut members: Vec<Ref> = Vec::new();
    let tolerance = 1e-9 * size.max(1.0);
    for placed in set_text(&fonts, fonts.metrics(), text, across, up) {
        let (face, scale, id) = fonts.find(placed.glyph);
        let mut outline = Outline::default();
        if face.outline_glyph(id, &mut outline).is_none() {
            continue;
        }
        let origin = Vector::new(placed.x, placed.y, 0.0);
        let at = |(x, y): (f32, f32)| Point::new(f64::from(x) * scale, f64::from(y) * scale, 0.0) + origin;
        let contours: Vec<Vec<Segment<Point>>> = outline.contours.iter().map(|c| c.iter().map(|s| s.map(at)).collect()).collect();
        members.extend(glyph_faces(model, &contours, tolerance)?);
    }
    Ok(Ref::to(model.add_compound(&members)?))
}

fn parsed(font: &[u8], index: u32) -> Result<ttf_parser::Face<'_>> {
    ttf_parser::Face::parse(font, index).map_err(|e| Error::InvalidInput(format!("not a font: {e}")))
}

/// The fonts of a text, the main one first, each with its scale from font units. A glyph's
/// number is its font's place times 65536 and its own number there.
struct Fonts<'a> {
    faces: Vec<ttf_parser::Face<'a>>,
    scales: Vec<f64>,
}

impl Fonts<'_> {
    fn find(&self, glyph: u32) -> (&ttf_parser::Face<'_>, f64, ttf_parser::GlyphId) {
        let k = (glyph >> 16) as usize;
        (&self.faces[k], self.scales[k], ttf_parser::GlyphId(glyph as u16))
    }

    /// How high and low the main font stands: with CFF outlines, as its glyphs' bounding box
    /// and with no gap between lines; with TrueType ones, by its own metrics.
    fn metrics(&self) -> Metrics {
        let (face, scale) = (&self.faces[0], self.scales[0]);
        let tables = face.tables();
        let (ascender, descender, gap) = if tables.cff.is_some() || tables.cff2.is_some() {
            let b = face.global_bounding_box();
            (b.y_max, b.y_min, 0)
        } else {
            (face.ascender(), face.descender(), face.line_gap())
        };
        Metrics { ascender: f64::from(ascender) * scale, descender: f64::from(descender) * scale, line_gap: f64::from(gap) * scale }
    }
}

impl Font for Fonts<'_> {
    fn glyph(&self, c: char) -> u32 {
        let found = self.faces.iter().enumerate().find_map(|(k, f)| f.glyph_index(c).map(|id| ((k as u32) << 16) | u32::from(id.0)));
        found.unwrap_or(0)
    }

    fn advance(&self, glyph: u32) -> f64 {
        let (face, scale, id) = self.find(glyph);
        f64::from(face.glyph_hor_advance(id).unwrap_or(0)) * scale
    }

    fn kerning(&self, left: u32, right: u32) -> f64 {
        if left >> 16 != right >> 16 {
            return 0.0;
        }
        let (face, scale, a) = self.find(left);
        let (_, _, b) = self.find(right);
        let Some(kern) = face.tables().kern else { return 0.0 };
        let tables = kern.subtables.into_iter().filter(|t| t.horizontal && !t.variable);
        tables.filter_map(|t| t.glyphs_kerning(a, b)).next().map_or(0.0, |k| f64::from(k) * scale)
    }
}

/// A segment of a glyph's outline: its points (the ends, and the control points between).
#[derive(Debug, Clone)]
enum Segment<P = (f32, f32)> {
    Line(P, P),
    Quadratic(P, P, P),
    Cubic(P, P, P, P),
}

impl<P: Copy> Segment<P> {
    fn map<Q>(&self, f: impl Fn(P) -> Q) -> Segment<Q> {
        match *self {
            Segment::Line(a, b) => Segment::Line(f(a), f(b)),
            Segment::Quadratic(a, b, c) => Segment::Quadratic(f(a), f(b), f(c)),
            Segment::Cubic(a, b, c, d) => Segment::Cubic(f(a), f(b), f(c), f(d)),
        }
    }

    fn start(&self) -> P {
        match *self {
            Segment::Line(a, _) | Segment::Quadratic(a, _, _) | Segment::Cubic(a, _, _, _) => a,
        }
    }

    fn end(&self) -> P {
        match *self {
            Segment::Line(_, b) | Segment::Quadratic(_, _, b) | Segment::Cubic(_, _, _, b) => b,
        }
    }
}

/// A glyph's outline as `ttf_parser` reads it: contours of segments.
#[derive(Default)]
struct Outline {
    contours: Vec<Vec<Segment>>,
    at: (f32, f32),
    start: (f32, f32),
}

impl ttf_parser::OutlineBuilder for Outline {
    fn move_to(&mut self, x: f32, y: f32) {
        self.contours.push(Vec::new());
        self.at = (x, y);
        self.start = (x, y);
    }

    fn line_to(&mut self, x: f32, y: f32) {
        self.push(Segment::Line(self.at, (x, y)));
    }

    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32) {
        self.push(Segment::Quadratic(self.at, (x1, y1), (x, y)));
    }

    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32) {
        self.push(Segment::Cubic(self.at, (x1, y1), (x2, y2), (x, y)));
    }

    fn close(&mut self) {
        if self.at != self.start {
            self.push(Segment::Line(self.at, self.start));
        }
    }
}

impl Outline {
    fn push(&mut self, s: Segment) {
        self.at = s.end();
        if let Some(c) = self.contours.last_mut() {
            c.push(s);
        }
    }
}

/// The faces of a glyph's contours: each contour inside an even number of the others bounds
/// a face, with those directly inside it as its holes.
fn glyph_faces(model: &mut Model, contours: &[Vec<Segment<Point>>], tolerance: f64) -> Result<Vec<Ref>> {
    // Each contour without its segments too short to matter, with a polygon along it.
    let contours: Vec<Vec<Segment<Point>>> = contours
        .iter()
        .map(|c| c.iter().filter(|s| s.start().distance(s.end()) > tolerance || !matches!(s, Segment::Line(..))).cloned().collect::<Vec<_>>())
        .filter(|c: &Vec<Segment<Point>>| !c.is_empty())
        .collect();
    let polygons: Vec<Vec<Point>> = contours.iter().map(|c| polygon(c)).collect();
    let areas: Vec<f64> = polygons.iter().map(|p| signed_area(p)).collect();
    let keep: Vec<usize> = (0..contours.len()).filter(|&i| areas[i].abs() > tolerance * tolerance).collect();
    // How many others hold each.
    let inside = |i: usize, j: usize| i != j && contains(&polygons[j], polygons[i][0]);
    let depth: Vec<usize> = (0..contours.len()).map(|i| keep.iter().filter(|&&j| inside(i, j)).count()).collect();
    let mut faces = Vec::new();
    for &i in keep.iter().filter(|&&i| depth[i] % 2 == 0) {
        // (Outer contours counter-clockwise, holes clockwise: the face facing +Z.)
        let outer = wire(model, &oriented(&contours[i], areas[i] > 0.0), tolerance)?;
        let mut face = crate::make::planar_face(model, outer)?;
        let mut holes = Vec::new();
        for &j in keep.iter().filter(|&&j| depth[j] == depth[i] + 1 && inside(j, i)) {
            holes.push(wire(model, &oriented(&contours[j], areas[j] < 0.0), tolerance)?);
        }
        if !holes.is_empty() {
            face = crate::make::face_with_holes(model, face, &holes)?;
        }
        faces.push(face);
    }
    Ok(faces)
}

/// A contour as it is (`keep`), or run the other way round.
fn oriented(contour: &[Segment<Point>], keep: bool) -> Vec<Segment<Point>> {
    if keep {
        return contour.to_vec();
    }
    contour
        .iter()
        .rev()
        .map(|s| match *s {
            Segment::Line(a, b) => Segment::Line(b, a),
            Segment::Quadratic(a, b, c) => Segment::Quadratic(c, b, a),
            Segment::Cubic(a, b, c, d) => Segment::Cubic(d, c, b, a),
        })
        .collect()
}

/// The closed wire of a contour: an edge per segment, between shared vertices.
fn wire(model: &mut Model, contour: &[Segment<Point>], tolerance: f64) -> Result<Ref> {
    let n = contour.len();
    let vertices = contour.iter().map(|s| model.add_vertex(s.start(), tolerance)).collect::<crate::topo::Result<Vec<_>>>()?;
    let mut coedges = Vec::with_capacity(n);
    for (k, s) in contour.iter().enumerate() {
        let (a, b) = (vertices[k], vertices[(k + 1) % n]);
        let end = model.point(b)?;
        let (curve, last) = match *s {
            Segment::Line(p, _) => {
                let d = end - p;
                let direction = Direction::try_from_vector(d).ok_or_else(|| Error::InvalidInput("a glyph's segment of no length".into()))?;
                (Curve::Line(Line::new(p, direction)), d.length())
            }
            Segment::Quadratic(p, c, _) => (Curve::Bezier(BezierCurve::new(vec![p, c, end])), 1.0),
            Segment::Cubic(p, c1, c2, _) => (Curve::Bezier(BezierCurve::new(vec![p, c1, c2, end])), 1.0),
        };
        let edge = model.add_edge(a, b, Some(curve), (0.0, last), tolerance)?;
        coedges.push(Directed::forward(edge));
    }
    Ok(Ref::to(model.add_wire(&coedges)?))
}

/// Points along a contour (each curve sampled).
fn polygon(contour: &[Segment<Point>]) -> Vec<Point> {
    let mut points = Vec::new();
    for s in contour {
        match *s {
            Segment::Line(a, _) => points.push(a),
            Segment::Quadratic(a, b, c) => {
                let curve = BezierCurve::new(vec![a, b, c]);
                points.extend((0..8).map(|k| curve.point(k as f64 / 8.0)));
            }
            Segment::Cubic(a, b, c, d) => {
                let curve = BezierCurve::new(vec![a, b, c, d]);
                points.extend((0..8).map(|k| curve.point(k as f64 / 8.0)));
            }
        }
    }
    points
}

/// The area a polygon encloses in the XY plane, positive counter-clockwise.
fn signed_area(points: &[Point]) -> f64 {
    let n = points.len();
    0.5 * (0..n).map(|i| {
        let (p, q) = (points[i], points[(i + 1) % n]);
        p.x * q.y - q.x * p.y
    }).sum::<f64>()
}

/// Whether `p` lies inside the polygon (even-odd crossings).
fn contains(points: &[Point], p: Point) -> bool {
    let ring: Vec<[f64; 2]> = points.iter().map(|q| [q.x, q.y]).collect();
    crate::pieces::set3::winding(&ring, [p.x, p.y]) % 2 != 0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topo::Kind;

    /// A font the tests can rely on: one of the system's, if any (they are skipped otherwise).
    fn some_font() -> Option<Vec<u8>> {
        system_font("ttf", |_| true)
    }

    /// One of the system's fonts with the extension `extension` (and an 'O'), for which
    /// `wanted` holds.
    fn system_font(extension: &str, wanted: impl Fn(&ttf_parser::Face) -> bool) -> Option<Vec<u8>> {
        let dirs = ["/usr/share/fonts", "/usr/local/share/fonts", "/System/Library/Fonts", "C:\\Windows\\Fonts"];
        let mut stack: Vec<std::path::PathBuf> = dirs.iter().map(std::path::PathBuf::from).collect();
        while let Some(dir) = stack.pop() {
            let Ok(entries) = std::fs::read_dir(&dir) else { continue };
            for e in entries.flatten() {
                let p = e.path();
                if p.is_dir() {
                    stack.push(p);
                } else if p.extension().is_some_and(|x| x.eq_ignore_ascii_case(extension)) {
                    if let Ok(bytes) = std::fs::read(&p) {
                        if ttf_parser::Face::parse(&bytes, 0).is_ok_and(|f| f.glyph_index('O').is_some() && f.glyph_index('H').is_some() && wanted(&f)) {
                            return Some(bytes);
                        }
                    }
                }
            }
        }
        None
    }

    #[test]
    fn letters_are_faces_with_holes() {
        let Some(font) = some_font() else { return };
        let mut model = Model::new();
        let t = text(&mut model, &font, "O", 10.0, HorizontalAlignment::Left, VerticalAlignment::Bottom).unwrap();
        let faces = model.occurrences(&t, Kind::Face).unwrap();
        assert_eq!(faces.len(), 1);
        assert_eq!(model.occurrences(&t, Kind::Loop).unwrap().len(), 2);
        assert!(crate::validity::check(&model, t).is_valid());
        let area = crate::properties::area(&model, t).mass;
        assert!(area > 0.0);
        // Facing +Z: extruded along +Z, the solid has a positive volume.
        let solid = crate::sweep::extrude(&mut model, faces[0], Vector::new(0.0, 0.0, 1.0)).unwrap().shape;
        assert!((crate::properties::volume(&model, solid).mass - area).abs() < 1e-6 * area);
        let normal = match model.placed_surface(&faces[0]).unwrap() { crate::geometry::surface::Surface::Plane(p) => Vector::from(p.normal()), _ => panic!() };
        let normal = if model.outward_against_normal(&faces[0]).unwrap() { -normal } else { normal };
        assert!(normal.z > 0.99, "{normal:?}");
        // Facing +Z, on the baseline (bottom), starting past the pen (left).
        let b = crate::properties::bounding_box(&model, t);
        assert!(b.min.y > -0.5 && b.min.x >= 0.0 && b.max.y < 10.0);
    }

    /// A character the font lacks is set as the first fallback that has it sets it; one no
    /// font has as the font's sign for a missing glyph.
    #[test]
    fn characters_a_font_lacks_come_from_a_fallback() {
        let ideograph = '\u{590F}';
        let Some(font) = system_font("ttf", |f| f.glyph_index(ideograph).is_none()) else { return };
        let Some(other) = system_font("ttf", |f| f.glyph_index(ideograph).is_some()) else { return };
        assert_eq!(missing_characters(&font, 0, &format!("a {ideograph}{ideograph}\n")).unwrap(), [ideograph]);
        let mut model = Model::new();
        let mut area = |font: &[u8], fallbacks: &[Fallback]| {
            let t = text_with_fallbacks(&mut model, font, fallbacks, &ideograph.to_string(), 10.0, HorizontalAlignment::Left, VerticalAlignment::Bottom).unwrap();
            crate::properties::area(&model, t).mass
        };
        let own = area(&other, &[]);
        let none = area(&font, &[]);
        assert!(own > 0.0);
        let (lacking, having) = (Fallback { font: &font, index: 0 }, Fallback { font: &other, index: 0 });
        assert!((area(&font, &[lacking, having]) - own).abs() < 1e-9 * own);
        assert_eq!(area(&font, &[lacking]), none);
    }

    /// A font with CFF outlines stands as high and low as its glyphs' bounding box: aligned
    /// at the top, its baseline that far down; its lines that box's height apart.
    #[test]
    fn cff_fonts_stand_as_their_bounding_box() {
        let Some(font) = system_font("otf", |f| f.tables().cff.is_some() && f.global_bounding_box().y_max > f.ascender()) else { return };
        let face = ttf_parser::Face::parse(&font, 0).unwrap();
        let scale = 10.0 / f64::from(face.units_per_em());
        let b = face.global_bounding_box();
        let mut model = Model::new();
        let top = |model: &mut Model, s: &str, v: VerticalAlignment| {
            let t = text(model, &font, s, 10.0, HorizontalAlignment::Left, v).unwrap();
            crate::properties::bounding_box(model, t).max.y
        };
        let cap = top(&mut model, "H", VerticalAlignment::Bottom);
        let at_top = top(&mut model, "H", VerticalAlignment::Top);
        assert!((at_top - (cap - f64::from(b.y_max) * scale)).abs() < 1e-6, "{at_top} {cap}");
        let two = top(&mut model, "H\nH", VerticalAlignment::Bottom);
        assert!((two - cap - f64::from(b.y_max - b.y_min) * scale).abs() < 1e-6, "{two} {cap}");
    }
}
