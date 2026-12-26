//! OCCT's native BRep format (`.brep` files), as text and in binary.
//!
//! A file holds tables, each element referred to by its 1-based index: locations
//! (transformations), 2D curves, 3D curves, 3D polygons, polygons on triangulations,
//! surfaces, triangulations, then the shapes ("TShapes"), sub-shapes before the shapes using
//! them, and last a reference to the root shape. A reference to a shape is its orientation
//! sign, its number counted back from the end of the table, and a location.
//!
//! Reading builds the shapes in a [`Model`]. Locations of sub-shapes are applied to their
//! geometry, except those of a compound's children, which become the children's placements.
//! Meshes (polygons and triangulations) are skipped.

use std::collections::HashMap;
use std::io::{Read, Write};

use crate::error::{Error, Result};
use crate::geometry::curve::{
    BSplineCurve, BezierCurve, Circle, Curve, Ellipse, Hyperbola, Line, OffsetCurve, Parabola, TrimmedCurve,
};
use crate::geometry::curve2::{Circle2, Curve2, Ellipse2, Hyperbola2, Line2, OffsetCurve2, Parabola2};
use crate::geometry::surface::{
    BSplineSurface, BezierSurface, Cone, Cylinder, ExtrusionSurface, KnotVector, OffsetSurface, Plane,
    RevolutionSurface, Sphere, Surface, Torus, TrimmedSurface,
};
use crate::geometry::{ControlPoint, ParametricCurve};
use crate::math::{Axis, Direction, Direction2, Frame, Frame2, Point, Point2, Transform, Transformable, Vector};
use crate::topo::kernel::child_of;
use crate::topo::{is_rigid, AnyId, Directed, EdgeId, EdgeUseId, FaceId, Kind, LoopId, LoopRole, Model, Ref, ShellId, SolidId, TypedId, VertexId, WireId};

/// Revisions of the BRep format.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FormatVersion {
    /// Without the (u, v) end points of curves on surfaces.
    V1,
    /// Adds the (u, v) end points of curves on surfaces.
    V2,
    /// Adds per-node normals of triangulation-only faces.
    #[default]
    V3,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct WriteOptions {
    pub version: FormatVersion,
}

/// Writes `shape` and everything below it.
pub fn write(model: &Model, shape: Ref, out: &mut dyn Write, options: &WriteOptions) -> Result<()> {
    let text = Writer::<Text>::new(model, options.version).file(shape)?;
    out.write_all(text.as_bytes()).map_err(|e| Error::InvalidInput(format!("writing BRep: {e}")))
}

/// Writes `shape` and everything below it in OCCT's binary BRep format (`BinTools`, version
/// 3, without meshes).
pub fn write_binary(model: &Model, shape: Ref, out: &mut dyn Write) -> Result<()> {
    let bytes = Writer::<Bin>::new(model, FormatVersion::V3).file(shape)?;
    out.write_all(&bytes).map_err(|e| Error::InvalidInput(format!("writing BRep: {e}")))
}

/// Reads a shape into `model`; any format version is accepted.
pub fn read(model: &mut Model, input: &mut dyn Read) -> Result<Ref> {
    let mut text = String::new();
    input.read_to_string(&mut text).map_err(|e| Error::InvalidInput(format!("reading BRep: {e}")))?;
    let file = parse(&text)?;
    Builder::new(model, &file).root()
}

/// Reads a shape saved in OCCT's binary BRep format (`BinTools::Write`, DRAW's `binsave`)
/// into `model` (any version; of versions 1 and 2, files without vertex parameters).
pub fn read_binary(model: &mut Model, input: &mut dyn Read) -> Result<Ref> {
    let mut data = Vec::new();
    input.read_to_end(&mut data).map_err(|e| Error::InvalidInput(format!("reading BRep: {e}")))?;
    let file = parse_binary(&data)?;
    Builder::new(model, &file).root()
}

/// A point, curve or surface saved by OCCT's DRAW.
#[derive(Debug, Clone, PartialEq)]
pub enum SavedGeometry {
    Point(Point),
    Point2(Point2),
    Curve(Curve),
    Curve2(Curve2),
    Surface(Surface),
}

/// Reads a point, curve or surface saved by OCCT's DRAW (`DrawTrSurf_Point`,
/// `DrawTrSurf_Curve`, `DrawTrSurf_Curve2d`, `DrawTrSurf_Surface` and their B-spline and
/// Bézier forms: the record names the kind, then holds the geometry as in a BRep file).
/// `None` if the input holds something else (a shape, a triangulation).
pub fn read_saved_geometry(input: &mut dyn Read) -> Result<Option<SavedGeometry>> {
    let mut text = String::new();
    input.read_to_string(&mut text).map_err(|e| Error::InvalidInput(format!("reading DRAW geometry: {e}")))?;
    let mut w = Words::new(&text);
    let Ok(kind) = w.word() else { return Ok(None) };
    Ok(Some(match kind {
        "DrawTrSurf_Point" => match w.int()? {
            1 => SavedGeometry::Point(w.point()?),
            _ => SavedGeometry::Point2(w.point2()?),
        },
        "DrawTrSurf_Curve" | "DrawTrSurf_BSplineCurve" | "DrawTrSurf_BezierCurve" => {
            SavedGeometry::Curve(RawCurve::read(&mut w)?.build()?)
        }
        "DrawTrSurf_Curve2d" | "DrawTrSurf_BSplineCurve2d" | "DrawTrSurf_BezierCurve2d" => {
            SavedGeometry::Curve2(RawCurve2::read(&mut w)?.build()?)
        }
        "DrawTrSurf_Surface" | "DrawTrSurf_BSplineSurface" | "DrawTrSurf_BezierSurface" => {
            SavedGeometry::Surface(RawSurface::read(&mut w)?.build()?)
        }
        _ => return Ok(None),
    }))
}

// --- parsing ------------------------------------------------------------------------------

const VERSIONS: [(&str, FormatVersion); 3] = [
    ("CASCADE Topology V1, (c) Matra-Datavision", FormatVersion::V1),
    ("CASCADE Topology V2, (c) Matra-Datavision", FormatVersion::V2),
    ("CASCADE Topology V3, (c) Open Cascade", FormatVersion::V3),
];

fn bad(msg: impl Into<String>) -> Error {
    Error::InvalidInput(format!("BRep: {}", msg.into()))
}

/// Whitespace-separated words.
struct Words<'a> {
    words: std::str::SplitWhitespace<'a>,
    /// The rest of a word an integer was read from (C++ streams stop at the first character
    /// that is not a digit: old files write `2CN` for `2` and `CN`).
    rest: Option<&'a str>,
}

impl<'a> Words<'a> {
    fn new(text: &'a str) -> Self {
        Self { words: text.split_whitespace(), rest: None }
    }

    fn word(&mut self) -> Result<&'a str> {
        if let Some(rest) = self.rest.take() {
            return Ok(rest);
        }
        self.words.next().ok_or_else(|| bad("unexpected end of file"))
    }

    fn expect(&mut self, keyword: &str) -> Result<()> {
        let w = self.word()?;
        if w == keyword {
            Ok(())
        } else {
            Err(bad(format!("expected {keyword}, found {w}")))
        }
    }
}

/// What the tables are read from: the text format's words, or the binary format's numbers
/// ([`Bytes`]: type codes and flags there single bytes, degrees two).
trait Tokens {
    fn real(&mut self) -> Result<f64>;

    fn int(&mut self) -> Result<i64>;

    /// A geometry's type code.
    fn code(&mut self) -> Result<i64>;

    fn flag(&mut self) -> Result<bool>;

    /// A curve's or surface's degree.
    fn degree(&mut self) -> Result<usize>;

    fn count(&mut self) -> Result<usize> {
        usize::try_from(self.int()?).map_err(|_| bad("negative count"))
    }

    fn point(&mut self) -> Result<Point> {
        Ok(Point::new(self.real()?, self.real()?, self.real()?))
    }

    fn point2(&mut self) -> Result<Point2> {
        Ok(Point2::new(self.real()?, self.real()?))
    }

    fn direction(&mut self) -> Result<Direction> {
        let (x, y, z) = (self.real()?, self.real()?, self.real()?);
        Direction::try_new(x, y, z).ok_or_else(|| bad("a null direction"))
    }

    fn direction2(&mut self) -> Result<Direction2> {
        let (x, y) = (self.real()?, self.real()?);
        Direction2::try_new(x, y).ok_or_else(|| bad("a null direction"))
    }

    /// `gp_Ax2`: origin, main direction, X direction, Y direction (right-handed; the Y
    /// direction is not used).
    fn frame(&mut self) -> Result<Frame> {
        let (origin, z, x) = (self.point()?, self.direction()?, self.direction()?);
        self.direction()?;
        Ok(Frame::new(origin, z, x))
    }

    /// `gp_Ax3`: as `gp_Ax2`, left-handed if the Y direction says so.
    fn frame3(&mut self) -> Result<Frame> {
        let (origin, z, x, y) = (self.point()?, self.direction()?, self.direction()?, self.direction()?);
        let mut frame = Frame::new(origin, z, x);
        if Vector::from(y).dot(Vector::from(z).cross(Vector::from(x))) < 0.0 {
            frame.flip_y();
        }
        Ok(frame)
    }

    /// `gp_Ax22d`: origin, X and Y directions.
    fn frame2(&mut self) -> Result<Frame2> {
        let (origin, x, y) = (self.point2()?, self.direction2()?, self.direction2()?);
        Ok(Frame2::new(origin, x, x.x() * y.y() - x.y() * y.x() > 0.0))
    }

    fn knots(&mut self, count: usize) -> Result<(Vec<f64>, Vec<usize>)> {
        let mut knots = Vec::with_capacity(count);
        let mut multiplicities = Vec::with_capacity(count);
        for _ in 0..count {
            knots.push(self.real()?);
            multiplicities.push(self.count()?);
        }
        Ok((knots, multiplicities))
    }
}

impl Tokens for Words<'_> {
    /// A real number: the longest numeric prefix (0 if none).
    fn real(&mut self) -> Result<f64> {
        let w = self.word()?;
        if let Ok(v) = w.parse() {
            return Ok(v);
        }
        Ok((1..w.len()).rev().find_map(|n| w.get(..n)?.parse().ok()).unwrap_or(0.0))
    }

    fn int(&mut self) -> Result<i64> {
        let w = self.word()?;
        let digits = w.char_indices().find(|&(i, c)| !(c.is_ascii_digit() || (i == 0 && (c == '-' || c == '+'))));
        let (number, rest) = match digits {
            Some((i, _)) => (&w[..i], Some(&w[i..])),
            None => (w, None),
        };
        let value = number.parse().map_err(|_| bad(format!("expected an integer, found {w}")))?;
        self.rest = rest;
        Ok(value)
    }

    fn code(&mut self) -> Result<i64> {
        self.int()
    }

    fn flag(&mut self) -> Result<bool> {
        Ok(self.int()? != 0)
    }

    fn degree(&mut self) -> Result<usize> {
        self.count()
    }
}

fn pole3<T: Tokens>(w: &mut T) -> Result<Point> {
    w.point()
}

fn pole2<T: Tokens>(w: &mut T) -> Result<Point2> {
    w.point2()
}

/// A B-spline curve's data, built when used: periodic B-splines are not supported yet.
#[derive(Debug, Clone)]
struct Spline<P> {
    poles: Vec<P>,
    weights: Option<Vec<f64>>,
    knots: Vec<f64>,
    multiplicities: Vec<usize>,
    degree: usize,
    periodic: bool,
}

impl<P: ControlPoint> Spline<P> {
    fn read<T: Tokens>(w: &mut T, pole: impl Fn(&mut T) -> Result<P>) -> Result<Self> {
        let (rational, periodic) = (w.flag()?, w.flag()?);
        let (degree, pole_count, knot_count) = (w.degree()?, w.count()?, w.count()?);
        let mut poles = Vec::with_capacity(pole_count);
        let mut weights = Vec::with_capacity(pole_count);
        for _ in 0..pole_count {
            poles.push(pole(w)?);
            if rational {
                weights.push(w.real()?);
            }
        }
        let (knots, multiplicities) = w.knots(knot_count)?;
        Ok(Self { poles, weights: rational.then_some(weights), knots, multiplicities, degree, periodic })
    }

    fn build(&self) -> Result<BSplineCurve<P>> {
        let (poles, knots, mults) = (self.poles.clone(), self.knots.clone(), self.multiplicities.clone());
        let curve = if self.periodic {
            BSplineCurve::try_new_periodic(poles, knots, mults, self.degree)?
        } else {
            BSplineCurve::try_new(poles, knots, mults, self.degree)?
        };
        Ok(match &self.weights {
            Some(w) => curve.with_weights(w.clone()),
            None => curve,
        })
    }
}

fn bezier<P: ControlPoint, T: Tokens>(w: &mut T, pole: impl Fn(&mut T) -> Result<P>) -> Result<BezierCurve<P>> {
    let rational = w.flag()?;
    let degree = w.degree()?;
    let mut poles = Vec::with_capacity(degree + 1);
    let mut weights = Vec::with_capacity(degree + 1);
    for _ in 0..=degree {
        poles.push(pole(w)?);
        if rational {
            weights.push(w.real()?);
        }
    }
    Ok(if rational { BezierCurve::rational(poles, weights) } else { BezierCurve::new(poles) })
}

/// A 3D curve as read.
#[derive(Debug, Clone)]
enum RawCurve {
    Ready(Curve),
    BSpline(Spline<Point>),
    Trimmed(Box<RawCurve>, f64, f64),
    Offset(Box<RawCurve>, f64, Direction),
}

impl RawCurve {
    fn read<T: Tokens>(w: &mut T) -> Result<Self> {
        Ok(match w.code()? {
            1 => RawCurve::Ready(Curve::Line(Line::new(w.point()?, w.direction()?))),
            2 => RawCurve::Ready(Curve::Circle(Circle::new(w.frame()?, w.real()?))),
            3 => RawCurve::Ready(Curve::Ellipse(Ellipse::new(w.frame()?, w.real()?, w.real()?))),
            4 => RawCurve::Ready(Curve::Parabola(Parabola::new(w.frame()?, w.real()?))),
            5 => RawCurve::Ready(Curve::Hyperbola(Hyperbola::new(w.frame()?, w.real()?, w.real()?))),
            6 => RawCurve::Ready(Curve::Bezier(bezier(w, pole3)?)),
            7 => RawCurve::BSpline(Spline::read(w, pole3)?),
            8 => {
                let (u1, u2) = (w.real()?, w.real()?);
                RawCurve::Trimmed(Box::new(RawCurve::read(w)?), u1, u2)
            }
            9 => {
                let (offset, direction) = (w.real()?, w.direction()?);
                RawCurve::Offset(Box::new(RawCurve::read(w)?), offset, direction)
            }
            t => return Err(bad(format!("unknown curve type {t}"))),
        })
    }

    fn build(&self) -> Result<Curve> {
        Ok(match self {
            RawCurve::Ready(c) => c.clone(),
            RawCurve::BSpline(s) => Curve::BSpline(s.build()?),
            RawCurve::Trimmed(basis, u1, u2) => Curve::Trimmed(trimmed(basis.build()?, *u1, *u2)),
            RawCurve::Offset(basis, offset, direction) => {
                Curve::Offset(OffsetCurve::new(basis.build()?, *offset, *direction))
            }
        })
    }
}

/// `Geom_TrimmedCurve`: a reversed range on a non-periodic curve trims the reversed curve.
fn trimmed<C: ParametricCurve>(mut basis: C, u1: f64, u2: f64) -> TrimmedCurve<C> {
    if u1 > u2 && !basis.is_periodic() {
        let (r1, r2) = (basis.reversed_parameter(u1), basis.reversed_parameter(u2));
        basis.reverse();
        return TrimmedCurve::new(basis, r1, r2);
    }
    TrimmedCurve::new(basis, u1, u2)
}

/// A 2D curve as read.
#[derive(Debug, Clone)]
enum RawCurve2 {
    Ready(Curve2),
    BSpline(Spline<Point2>),
    Trimmed(Box<RawCurve2>, f64, f64),
    Offset(Box<RawCurve2>, f64),
}

impl RawCurve2 {
    fn read<T: Tokens>(w: &mut T) -> Result<Self> {
        Ok(match w.code()? {
            1 => RawCurve2::Ready(Curve2::Line(Line2::new(w.point2()?, w.direction2()?))),
            2 => RawCurve2::Ready(Curve2::Circle(Circle2::new(w.frame2()?, w.real()?))),
            3 => RawCurve2::Ready(Curve2::Ellipse(Ellipse2::new(w.frame2()?, w.real()?, w.real()?))),
            4 => RawCurve2::Ready(Curve2::Parabola(Parabola2::new(w.frame2()?, w.real()?))),
            5 => RawCurve2::Ready(Curve2::Hyperbola(Hyperbola2::new(w.frame2()?, w.real()?, w.real()?))),
            6 => RawCurve2::Ready(Curve2::Bezier(bezier(w, pole2)?)),
            7 => RawCurve2::BSpline(Spline::read(w, pole2)?),
            8 => {
                let (u1, u2) = (w.real()?, w.real()?);
                RawCurve2::Trimmed(Box::new(RawCurve2::read(w)?), u1, u2)
            }
            9 => {
                let offset = w.real()?;
                RawCurve2::Offset(Box::new(RawCurve2::read(w)?), offset)
            }
            t => return Err(bad(format!("unknown 2D curve type {t}"))),
        })
    }

    fn build(&self) -> Result<Curve2> {
        Ok(match self {
            RawCurve2::Ready(c) => c.clone(),
            RawCurve2::BSpline(s) => Curve2::BSpline(s.build()?),
            RawCurve2::Trimmed(basis, u1, u2) => Curve2::Trimmed(trimmed(basis.build()?, *u1, *u2)),
            RawCurve2::Offset(basis, offset) => Curve2::Offset(OffsetCurve2::new(basis.build()?, *offset)),
        })
    }
}

/// A surface as read.
#[derive(Debug, Clone)]
enum RawSurface {
    Ready(Surface),
    Extrusion(RawCurve, Direction),
    Revolution(RawCurve, Axis),
    BSpline { poles: Vec<Vec<Point>>, weights: Option<Vec<Vec<f64>>>, u: KnotVector, v: KnotVector },
    Trimmed(Box<RawSurface>, [f64; 4]),
    Offset(Box<RawSurface>, f64),
}

impl RawSurface {
    fn read<T: Tokens>(w: &mut T) -> Result<Self> {
        Ok(match w.code()? {
            1 => RawSurface::Ready(Surface::Plane(Plane::from_frame(w.frame3()?))),
            2 => RawSurface::Ready(Surface::Cylinder(Cylinder::new(w.frame3()?, w.real()?))),
            3 => {
                let (frame, radius, angle) = (w.frame3()?, w.real()?, w.real()?);
                RawSurface::Ready(Surface::Cone(Cone::new(frame, angle, radius)))
            }
            4 => RawSurface::Ready(Surface::Sphere(Sphere::new(w.frame3()?, w.real()?))),
            5 => RawSurface::Ready(Surface::Torus(Torus::new(w.frame3()?, w.real()?, w.real()?))),
            6 => {
                let direction = w.direction()?;
                RawSurface::Extrusion(RawCurve::read(w)?, direction)
            }
            7 => {
                let axis = Axis::new(w.point()?, w.direction()?);
                RawSurface::Revolution(RawCurve::read(w)?, axis)
            }
            8 => {
                let (u_rational, v_rational) = (w.flag()?, w.flag()?);
                let (u_degree, v_degree) = (w.degree()?, w.degree()?);
                let (poles, weights) = grid(w, u_degree + 1, v_degree + 1, u_rational || v_rational)?;
                RawSurface::Ready(Surface::Bezier(match weights {
                    Some(weights) => BezierSurface::rational(poles, weights),
                    None => BezierSurface::new(poles),
                }))
            }
            9 => {
                let (u_rational, v_rational) = (w.flag()?, w.flag()?);
                let (u_periodic, v_periodic) = (w.flag()?, w.flag()?);
                let (u_degree, v_degree) = (w.degree()?, w.degree()?);
                let (u_poles, v_poles) = (w.count()?, w.count()?);
                let (u_knots, v_knots) = (w.count()?, w.count()?);
                let (poles, weights) = grid(w, u_poles, v_poles, u_rational || v_rational)?;
                fn knot_vector<T: Tokens>(w: &mut T, count: usize, degree: usize, periodic: bool) -> Result<KnotVector> {
                    let (knots, mults) = w.knots(count)?;
                    Ok(if periodic {
                        KnotVector::periodic(knots, mults, degree)
                    } else {
                        KnotVector::new(knots, mults, degree)
                    })
                }
                let u = knot_vector(w, u_knots, u_degree, u_periodic)?;
                let v = knot_vector(w, v_knots, v_degree, v_periodic)?;
                RawSurface::BSpline { poles, weights, u, v }
            }
            10 => {
                let bounds = [w.real()?, w.real()?, w.real()?, w.real()?];
                RawSurface::Trimmed(Box::new(RawSurface::read(w)?), bounds)
            }
            11 => {
                let offset = w.real()?;
                RawSurface::Offset(Box::new(RawSurface::read(w)?), offset)
            }
            t => return Err(bad(format!("unknown surface type {t}"))),
        })
    }

    fn build(&self) -> Result<Surface> {
        Ok(match self {
            RawSurface::Ready(s) => s.clone(),
            RawSurface::Extrusion(c, d) => Surface::Extrusion(ExtrusionSurface::new(c.build()?, *d)),
            RawSurface::Revolution(c, a) => Surface::Revolution(RevolutionSurface::new(c.build()?, *a)),
            RawSurface::BSpline { poles, weights, u, v } => {
                let surface = BSplineSurface::try_new(poles.clone(), u.clone(), v.clone())?;
                Surface::BSpline(match weights {
                    Some(w) => surface.with_weights(w.clone()),
                    None => surface,
                })
            }
            RawSurface::Trimmed(basis, [u1, u2, v1, v2]) => {
                let trimmed = TrimmedSurface::try_new(basis.build()?, *u1, *u2, *v1, *v2);
                Surface::Trimmed(trimmed.ok_or_else(|| Error::InvalidInput("a trimmed surface's range is empty or outside the surface".into()))?)
            }
            RawSurface::Offset(basis, offset) => Surface::Offset(OffsetSurface::new(basis.build()?, *offset)),
        })
    }
}

/// A grid of poles `[i][j]` (with weights if `rational`).
#[allow(clippy::type_complexity)]
fn grid<T: Tokens>(w: &mut T, nu: usize, nv: usize, rational: bool) -> Result<(Vec<Vec<Point>>, Option<Vec<Vec<f64>>>)> {
    let mut poles = vec![Vec::with_capacity(nv); nu];
    let mut weights = vec![Vec::with_capacity(nv); nu];
    for i in 0..nu {
        for _ in 0..nv {
            poles[i].push(w.point()?);
            if rational {
                weights[i].push(w.real()?);
            }
        }
    }
    Ok((poles, rational.then_some(weights)))
}

/// How a reference in a file uses a shape (the formats' orientation codes): along it or
/// against it as a boundary part, or as a part lying inside (`Internal`) or outside
/// (`External`) without bounding anything.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Orientation {
    Forward,
    Reversed,
    Internal,
    External,
}

impl Orientation {
    fn of(reversed: bool) -> Self {
        if reversed { Orientation::Reversed } else { Orientation::Forward }
    }

    fn is_reversed(self) -> bool {
        self == Orientation::Reversed
    }

    /// Whether the part bounds what holds it.
    fn is_boundary(self) -> bool {
        matches!(self, Orientation::Forward | Orientation::Reversed)
    }

    /// How a part used with `self` inside something used with `outer` is used.
    fn within(self, outer: Orientation) -> Orientation {
        match outer {
            Orientation::Forward => self,
            Orientation::Reversed => match self {
                Orientation::Forward => Orientation::Reversed,
                Orientation::Reversed => Orientation::Forward,
                o => o,
            },
            o => o,
        }
    }
}

/// A reference to a shape in a file's table: its index (0-based), orientation and location.
#[derive(Debug, Clone, Copy)]
struct TableRef {
    index: usize,
    orientation: Orientation,
    location: usize,
}

/// A curve on a surface: one 2D curve, or two for a seam (forward and reversed uses).
#[derive(Debug, Clone)]
struct OnSurface {
    curve: usize,
    reversed_curve: Option<usize>,
    surface: usize,
    location: usize,
    first: f64,
    last: f64,
}

#[derive(Debug, Clone)]
enum Geometry {
    None,
    Vertex {
        point: Point,
        tolerance: f64,
    },
    Edge {
        tolerance: f64,
        degenerate: bool,
        /// Curve, location, range.
        curve: Option<(usize, usize, f64, f64)>,
        on_surfaces: Vec<OnSurface>,
    },
    Face {
        tolerance: f64,
        /// Surface and location; `None` for a face with only a triangulation.
        surface: Option<(usize, usize)>,
    },
}

#[derive(Debug, Clone)]
struct RawShape {
    kind: Kind,
    geometry: Geometry,
    children: Vec<TableRef>,
}

struct File {
    /// Locations as transformations; index 0 is the identity.
    locations: Vec<Transform>,
    curves2: Vec<RawCurve2>,
    curves: Vec<RawCurve>,
    surfaces: Vec<RawSurface>,
    shapes: Vec<RawShape>,
    root: TableRef,
}

fn parse(text: &str) -> Result<File> {
    // The words after the header line naming the version.
    let (start, version) = VERSIONS
        .iter()
        .filter_map(|&(header, v)| text.find(header).map(|i| (i + header.len(), v)))
        .min_by_key(|&(i, _)| i)
        .ok_or_else(|| bad("no CASCADE Topology header"))?;
    let mut w = Words::new(&text[start..]);
    let locations = read_locations(&mut w)?;
    w.expect("Curve2ds")?;
    let curves2 = (0..w.count()?).map(|_| RawCurve2::read(&mut w)).collect::<Result<Vec<_>>>()?;
    w.expect("Curves")?;
    let curves = (0..w.count()?).map(|_| RawCurve::read(&mut w)).collect::<Result<Vec<_>>>()?;
    skip_meshes(&mut w, version, "Polygon3D")?;
    w.expect("Surfaces")?;
    let surfaces = (0..w.count()?).map(|_| RawSurface::read(&mut w)).collect::<Result<Vec<_>>>()?;
    skip_meshes(&mut w, version, "Triangulations")?;
    w.expect("TShapes")?;
    let count = w.count()?;
    let mut shapes = Vec::with_capacity(count);
    for _ in 0..count {
        shapes.push(read_shape(&mut w, version, count)?);
    }
    let root = read_ref(&mut w, count)?.ok_or_else(|| bad("no root shape"))?;
    Ok(File { locations, curves2, curves, surfaces, shapes, root })
}

/// The 3D curve of `pcurve` on `surface` over `[first, last]`, at the same parameters:
/// exact on a plane, otherwise interpolated through points of it (doubled until within
/// 1e-9, relative, between them).
pub(crate) fn curve_on_surface(pcurve: &Curve2, surface: &Surface, first: f64, last: f64) -> Result<Curve> {
    use crate::geometry::ParametricSurface;
    if let Surface::Plane(plane) = surface {
        return Ok(pcurve.to_3d(plane.frame()));
    }
    let at = |t: f64| {
        let uv = pcurve.point(t);
        surface.point(uv.x, uv.y)
    };
    let mut n = 16;
    loop {
        let params: Vec<f64> = (0..=n).map(|i| first + (last - first) * i as f64 / n as f64).collect();
        let points: Vec<Point> = params.iter().map(|&t| at(t)).collect();
        let curve = crate::geometry::fit::interpolate_with_parameters(&points, &params)
            .map_err(|_| bad("an edge whose curve on a surface cannot be followed"))?;
        let size = points.iter().fold(1.0f64, |m, p| m.max((*p - Point::ORIGIN).length()));
        let error = params.windows(2).map(|w| {
            let t = 0.5 * (w[0] + w[1]);
            curve.point(t).distance(at(t))
        }).fold(0.0, f64::max);
        if error <= 1e-9 * size || n >= 4096 {
            return Ok(Curve::BSpline(curve));
        }
        n *= 2;
    }
}

/// The location table: elementary transformations (`1` and a 3×4 matrix) and products of
/// powers of earlier ones (`2`, then pairs of index and power ending with `0`). Identities
/// are not numbered.
fn read_locations(w: &mut Words) -> Result<Vec<Transform>> {
    w.expect("Locations")?;
    let count = w.count()?;
    let mut locations = vec![Transform::IDENTITY];
    for _ in 0..count {
        let t = match w.int()? {
            1 => {
                let mut rows = [[0.0; 4]; 3];
                for row in &mut rows {
                    for v in row.iter_mut() {
                        *v = w.real()?;
                    }
                }
                Some(Transform::from_rows(rows).ok_or_else(|| bad("a singular location"))?)
            }
            2 => {
                let mut product = Transform::IDENTITY;
                let mut empty = true;
                loop {
                    let index = w.count()?;
                    if index == 0 {
                        break;
                    }
                    let power = w.int()? as i32;
                    let l = locations.get(index).ok_or_else(|| bad(format!("no location {index}")))?;
                    product = l.powi(power) * product;
                    empty &= power == 0;
                }
                (!empty).then_some(product)
            }
            t => return Err(bad(format!("unknown location type {t}"))),
        };
        if let Some(t) = t {
            locations.push(t);
        }
    }
    Ok(locations)
}

/// Skips the mesh tables starting at `first`: 3D polygons and polygons on triangulations,
/// or triangulations.
fn skip_meshes(w: &mut Words, version: FormatVersion, first: &str) -> Result<()> {
    if first == "Polygon3D" {
        w.expect("Polygon3D")?;
        for _ in 0..w.count()? {
            let (nodes, has_parameters) = (w.count()?, w.flag()?);
            w.real()?;
            for _ in 0..nodes * 3 + if has_parameters { nodes } else { 0 } {
                w.word()?;
            }
        }
        w.expect("PolygonOnTriangulations")?;
        for _ in 0..w.count()? {
            let nodes = w.count()?;
            for _ in 0..nodes {
                w.word()?;
            }
            w.word()?; // "p"
            w.real()?;
            if w.flag()? {
                for _ in 0..nodes {
                    w.word()?;
                }
            }
        }
    } else {
        w.expect("Triangulations")?;
        for _ in 0..w.count()? {
            let (nodes, triangles, has_uv) = (w.count()?, w.count()?, w.flag()?);
            let has_normals = version == FormatVersion::V3 && w.flag()?;
            w.real()?;
            let words = nodes * 3
                + if has_uv { nodes * 2 } else { 0 }
                + triangles * 3
                + if has_normals { nodes * 3 } else { 0 };
            for _ in 0..words {
                w.word()?;
            }
        }
    }
    Ok(())
}

/// A shape reference (`+3 0`), or `None` for the end of a list (`*`).
fn read_ref(w: &mut Words, count: usize) -> Result<Option<TableRef>> {
    let word = w.word()?;
    if word.starts_with('*') {
        return Ok(None);
    }
    let orientation = match word.as_bytes()[0] {
        b'+' => Orientation::Forward,
        b'-' => Orientation::Reversed,
        b'i' => Orientation::Internal,
        b'e' => Orientation::External,
        _ => return Err(bad(format!("bad shape reference {word}"))),
    };
    let number: usize = word[1..].parse().map_err(|_| bad(format!("bad shape reference {word}")))?;
    if number == 0 || number > count {
        return Err(bad(format!("shape reference {word} out of range")));
    }
    let location = w.count()?;
    Ok(Some(TableRef { index: count - number, orientation, location }))
}

fn read_shape(w: &mut Words, version: FormatVersion, count: usize) -> Result<RawShape> {
    let kind = match w.word()? {
        "Ve" => Kind::Vertex,
        "Ed" => Kind::Edge,
        "Wi" => Kind::Wire,
        "Fa" => Kind::Face,
        "Sh" => Kind::Shell,
        "So" => Kind::Solid,
        "CS" => Kind::SolidGroup,
        "Co" => Kind::Compound,
        k => return Err(bad(format!("unknown shape type {k}"))),
    };
    let geometry = match kind {
        Kind::Vertex => {
            let (tolerance, point) = (w.real()?, w.point()?);
            // Parameters of the point on curves and surfaces: not needed.
            loop {
                w.real()?;
                match w.int()? {
                    0 => break,
                    1 => {
                        w.count()?;
                    }
                    2 => {
                        w.count()?;
                        w.count()?;
                    }
                    3 => {
                        w.real()?;
                        w.count()?;
                    }
                    t => return Err(bad(format!("unknown point representation {t}"))),
                }
                w.count()?;
            }
            Geometry::Vertex { point, tolerance }
        }
        Kind::Edge => {
            let tolerance = w.real()?;
            let (_same_parameter, _same_range, degenerate) = (w.flag()?, w.flag()?, w.flag()?);
            let (mut curve, mut on_surfaces) = (None, Vec::new());
            loop {
                match w.int()? {
                    0 => break,
                    1 => {
                        let (c, l) = (w.count()?, w.count()?);
                        curve = Some((c, l, w.real()?, w.real()?));
                    }
                    rep @ (2 | 3) => {
                        let curve = w.count()?;
                        let reversed_curve = if rep == 3 {
                            let c = w.count()?;
                            w.word()?; // continuity
                            Some(c)
                        } else {
                            None
                        };
                        let (surface, location) = (w.count()?, w.count()?);
                        let (first, last) = (w.real()?, w.real()?);
                        if version == FormatVersion::V2 {
                            for _ in 0..4 {
                                w.real()?;
                            }
                        }
                        on_surfaces.push(OnSurface { curve, reversed_curve, surface, location, first, last });
                    }
                    4 => {
                        // Continuity across two faces.
                        w.word()?;
                        for _ in 0..4 {
                            w.count()?;
                        }
                    }
                    5 => {
                        w.count()?;
                        w.count()?;
                    }
                    6 => {
                        for _ in 0..3 {
                            w.count()?;
                        }
                    }
                    7 => {
                        for _ in 0..4 {
                            w.count()?;
                        }
                    }
                    t => return Err(bad(format!("unknown edge representation {t}"))),
                }
            }
            Geometry::Edge { tolerance, degenerate, curve, on_surfaces }
        }
        Kind::Face => {
            let restriction = w.int()?;
            if restriction == 2 {
                w.count()?;
                Geometry::Face { tolerance: 0.0, surface: None }
            } else {
                let tolerance = w.real()?;
                let surface = (w.count()?, w.count()?);
                Geometry::Face { tolerance, surface: Some(surface) }
            }
        }
        _ => Geometry::None,
    };
    // An optional triangulation of the face (`2 index`), then the flags.
    let mut flags = w.word()?;
    if kind == Kind::Face && flags == "2" {
        w.count()?;
        flags = w.word()?;
    }
    if flags.len() < 7 || !flags.bytes().all(|b| b == b'0' || b == b'1') {
        return Err(bad(format!("bad shape flags {flags}")));
    }
    let mut children = Vec::new();
    while let Some(r) = read_ref(w, count)? {
        children.push(r);
    }
    Ok(RawShape { kind, geometry, children })
}

// --- the binary format --------------------------------------------------------------------

/// The binary format's header lines, by version (`BinTools_FormatVersion`: 2 adds the
/// (u, v) end points of curves on surfaces, 3 writes points on curves and surfaces
/// unambiguously, 4 adds meshes' normals and drops the end points again).
const BINARY_VERSIONS: [(&str, u8); 4] = [
    ("Open CASCADE Topology V1 (c)", 1),
    ("Open CASCADE Topology V2 (c)", 2),
    ("Open CASCADE Topology V3 (c)", 3),
    ("Open CASCADE Topology V4, (c) Open Cascade", 4),
];

/// The binary format's contents: little-endian numbers (reals of 8 bytes, integers of 4,
/// degrees of 2, type codes and flags of 1), each table headed by its name and size in
/// words, as the text format's.
struct Bytes<'a> {
    data: &'a [u8],
    at: usize,
}

impl<'a> Bytes<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let bytes = self.data.get(self.at..self.at + n).ok_or_else(|| bad("unexpected end of file"))?;
        self.at += n;
        Ok(bytes)
    }

    fn byte(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }

    fn skip_space(&mut self) {
        while self.data.get(self.at).is_some_and(|b| b.is_ascii_whitespace()) {
            self.at += 1;
        }
    }

    /// A word, as C++ streams read one (`>>`): after any white space, up to the next.
    fn word(&mut self) -> Result<&'a str> {
        self.skip_space();
        let start = self.at;
        while self.data.get(self.at).is_some_and(|b| !b.is_ascii_whitespace()) {
            self.at += 1;
        }
        if start == self.at {
            return Err(bad("unexpected end of file"));
        }
        std::str::from_utf8(&self.data[start..self.at]).map_err(|_| bad("a table header that is not text"))
    }

    /// A table's header: its name and size, then the end of the line.
    fn table(&mut self, name: &str) -> Result<usize> {
        let word = self.word()?;
        if word != name {
            return Err(bad(format!("expected {name}, found {word}")));
        }
        let count = self.word()?.parse().map_err(|_| bad(format!("a bad size of the {name} table")))?;
        self.byte()?;
        Ok(count)
    }

    fn skip(&mut self, n: usize) -> Result<()> {
        self.take(n).map(|_| ())
    }
}

impl Tokens for Bytes<'_> {
    fn real(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(self.take(8)?.try_into().expect("8 bytes")))
    }

    fn int(&mut self) -> Result<i64> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into().expect("4 bytes")) as i64)
    }

    fn code(&mut self) -> Result<i64> {
        Ok(self.byte()? as i64)
    }

    fn flag(&mut self) -> Result<bool> {
        Ok(self.byte()? != 0)
    }

    fn degree(&mut self) -> Result<usize> {
        Ok(u16::from_le_bytes(self.take(2)?.try_into().expect("2 bytes")) as usize)
    }
}

fn parse_binary(data: &[u8]) -> Result<File> {
    // The header line naming the version (the format's lines before it skipped).
    let mut at = 0;
    let version = loop {
        let end = data[at..].iter().position(|&b| b == b'\n').map_or(data.len(), |i| at + i);
        let line = String::from_utf8_lossy(&data[at..end]);
        let line = line.trim_end_matches('\r');
        if let Some(&(_, v)) = BINARY_VERSIONS.iter().find(|(h, _)| *h == line) {
            at = end + 1;
            break v;
        }
        if end >= data.len() {
            return Err(bad("no Open CASCADE Topology header"));
        }
        at = end + 1;
    };
    let mut b = Bytes { data, at };
    // The locations: elementary (`1` and a 3×4 matrix) or products of powers of earlier ones
    // (`2`, then index and power pairs ending with index 0); identities not numbered.
    let mut locations = vec![Transform::IDENTITY];
    for _ in 0..b.table("Locations")? {
        let t = match b.byte()? {
            1 => {
                let mut rows = [[0.0; 4]; 3];
                for row in &mut rows {
                    for v in row.iter_mut() {
                        *v = b.real()?;
                    }
                }
                Some(Transform::from_rows(rows).ok_or_else(|| bad("a singular location"))?)
            }
            2 => {
                let mut product = Transform::IDENTITY;
                let mut empty = true;
                loop {
                    let index = b.count()?;
                    if index == 0 {
                        break;
                    }
                    let power = b.int()? as i32;
                    let l = locations.get(index).ok_or_else(|| bad(format!("no location {index}")))?;
                    product = l.powi(power) * product;
                    empty &= power == 0;
                }
                (!empty).then_some(product)
            }
            t => return Err(bad(format!("unknown location type {t}"))),
        };
        if let Some(t) = t {
            locations.push(t);
        }
    }
    let curves2 = (0..b.table("Curve2ds")?).map(|_| RawCurve2::read(&mut b)).collect::<Result<Vec<_>>>()?;
    let curves = (0..b.table("Curves")?).map(|_| RawCurve::read(&mut b)).collect::<Result<Vec<_>>>()?;
    // Meshes, skipped: 3D polygons, polygons on triangulations.
    for _ in 0..b.table("Polygon3D")? {
        let (nodes, has_parameters) = (b.count()?, b.flag()?);
        b.skip(8 * (1 + 3 * nodes + if has_parameters { nodes } else { 0 }))?;
    }
    for _ in 0..b.table("PolygonOnTriangulations")? {
        let nodes = b.count()?;
        b.skip(4 * nodes + 8)?;
        if b.flag()? {
            b.skip(8 * nodes)?;
        }
    }
    let surfaces = (0..b.table("Surfaces")?).map(|_| RawSurface::read(&mut b)).collect::<Result<Vec<_>>>()?;
    for _ in 0..b.table("Triangulations")? {
        let (nodes, triangles, has_uv) = (b.count()?, b.count()?, b.flag()?);
        let has_normals = version >= 4 && b.flag()?;
        b.skip(8 + 8 * 3 * nodes + if has_uv { 8 * 2 * nodes } else { 0 } + 4 * 3 * triangles + if has_normals { 4 * 3 * nodes } else { 0 })?;
    }
    let count = b.table("TShapes")?;
    let mut shapes = Vec::with_capacity(count);
    for _ in 0..count {
        shapes.push(read_binary_shape(&mut b, version, count)?);
    }
    let root = read_binary_ref(&mut b, count)?.ok_or_else(|| bad("no root shape"))?;
    Ok(File { locations, curves2, curves, surfaces, shapes, root })
}

/// A shape reference (an orientation byte, the number counted back from the end of the
/// table and a location), or `None` for the end of a list (`*`).
fn read_binary_ref(b: &mut Bytes, count: usize) -> Result<Option<TableRef>> {
    // (Read as a C++ stream reads a character: after any white space.)
    b.skip_space();
    let orientation = match b.byte()? {
        b'*' => return Ok(None),
        0 => Orientation::Forward,
        1 => Orientation::Reversed,
        2 => Orientation::Internal,
        3 => Orientation::External,
        o => return Err(bad(format!("bad shape orientation {o}"))),
    };
    let number = b.count()?;
    if number == 0 || number > count {
        return Err(bad(format!("shape reference {number} out of range")));
    }
    let location = b.count()?;
    Ok(Some(TableRef { index: count - number, orientation, location }))
}

fn read_binary_shape(b: &mut Bytes, version: u8, count: usize) -> Result<RawShape> {
    // (`TopAbs_ShapeEnum`.)
    let kind = match b.byte()? {
        0 => Kind::Compound,
        1 => Kind::SolidGroup,
        2 => Kind::Solid,
        3 => Kind::Shell,
        4 => Kind::Face,
        5 => Kind::Wire,
        6 => Kind::Edge,
        7 => Kind::Vertex,
        k => return Err(bad(format!("unknown shape type {k}"))),
    };
    let geometry = match kind {
        Kind::Vertex => {
            let (tolerance, point) = (b.real()?, b.point()?);
            // Parameters of the point on curves and surfaces: not needed. (Versions 3 and 4
            // give each one's kind first. Of the older versions only vertices without such
            // parameters are read: their list's end, a kind of 0.)
            loop {
                let kind = b.byte()?;
                if version < 3 && kind != 0 {
                    return Err(bad("a vertex's parameters on curves or surfaces in a binary file before version 3"));
                }
                if kind != 0 {
                    b.skip(8)?; // the parameter (the first, on a surface)
                }
                match kind {
                    0 => break,
                    1 => b.skip(4)?,
                    2 => b.skip(8)?,
                    3 => b.skip(8 + 4)?,
                    t => return Err(bad(format!("unknown point representation {t}"))),
                }
                b.skip(4)?; // location
            }
            Geometry::Vertex { point, tolerance }
        }
        Kind::Edge => {
            let tolerance = b.real()?;
            let (_same_parameter, _same_range, degenerate) = (b.flag()?, b.flag()?, b.flag()?);
            let (mut curve, mut on_surfaces) = (None, Vec::new());
            loop {
                match b.byte()? {
                    0 => break,
                    1 => {
                        let (c, l) = (b.count()?, b.count()?);
                        curve = Some((c, l, b.real()?, b.real()?));
                    }
                    rep @ (2 | 3) => {
                        let curve = b.count()?;
                        let reversed_curve = if rep == 3 {
                            let c = b.count()?;
                            b.byte()?; // continuity
                            Some(c)
                        } else {
                            None
                        };
                        let (surface, location) = (b.count()?, b.count()?);
                        let (first, last) = (b.real()?, b.real()?);
                        if version == 2 || version == 3 {
                            b.skip(4 * 8)?; // the (u, v) end points
                        }
                        on_surfaces.push(OnSurface { curve, reversed_curve, surface, location, first, last });
                    }
                    // Continuity across two faces.
                    4 => b.skip(1 + 4 * 4)?,
                    5 => b.skip(4 * 2)?,
                    6 => b.skip(4 * 3)?,
                    7 => b.skip(4 * 4)?,
                    t => return Err(bad(format!("unknown edge representation {t}"))),
                }
            }
            Geometry::Edge { tolerance, degenerate, curve, on_surfaces }
        }
        Kind::Face => {
            let _natural_restriction = b.flag()?;
            let tolerance = b.real()?;
            let (surface, location) = (b.count()?, b.count()?);
            // An optional triangulation (`2` and its index).
            if b.byte()? == 2 {
                b.skip(4)?;
            }
            Geometry::Face { tolerance, surface: (surface > 0).then_some((surface, location)) }
        }
        _ => Geometry::None,
    };
    // The flags (free, modified, checked, orientable, closed, infinite, convex), then the
    // sub-shapes.
    b.skip(7)?;
    let mut children = Vec::new();
    while let Some(r) = read_binary_ref(b, count)? {
        children.push(r);
    }
    Ok(RawShape { kind, geometry, children })
}

// --- building -----------------------------------------------------------------------------

/// A face's surface (indices of the surface and its location) and the location of a wire
/// on it.
#[derive(Debug, Clone, Copy)]
struct OnFace {
    surface: usize,
    location: usize,
    wire_location: usize,
}

/// True if two transformations move points alike.
fn same_transform(a: &Transform, b: &Transform) -> bool {
    [Point::ORIGIN, Point::new(1.0, 0.0, 0.0), Point::new(0.0, 1.0, 0.0), Point::new(0.0, 0.0, 1.0)].iter().all(|p| {
        let (q, r) = (p.transformed(a), p.transformed(b));
        q.distance(r) <= 1e-9 * (1.0 + (q - Point::ORIGIN).length())
    })
}

/// The locations met from the root down to a shape (the indices of those other than the
/// identity).
type Path = Vec<usize>;

/// Shapes built, by index and placement: a shape reached along two paths of locations that
/// compose to the same placement is built once.
struct Memo<T>(HashMap<usize, Vec<(Transform, T)>>);

impl<T> Default for Memo<T> {
    fn default() -> Self {
        Memo(HashMap::new())
    }
}

impl<T: Copy> Memo<T> {
    fn get(&self, index: usize, t: &Transform) -> Option<T> {
        self.0.get(&index)?.iter().find(|(u, _)| same_transform(u, t)).map(|&(_, x)| x)
    }

    fn insert(&mut self, index: usize, t: Transform, x: T) {
        self.0.entry(index).or_default().push((t, x));
    }
}

/// One edge of a wire as a face uses it: the edge, how the face uses it, and its curve on
/// the face's surface with the range that curve is used over.
struct FaceSide {
    edge: EdgeId,
    orientation: Orientation,
    curve2: Option<(Curve2, f64, f64)>,
}

/// A piece of a chain: the vertices it runs from and to, and the (u, v) points its curve on
/// a face starts and ends at, if known.
type Piece = ((VertexId, VertexId), Option<(Point2, Point2)>);

/// The order in which to travel the pieces of a wire (OCCT lists a wire's edges in any
/// order). Pieces already in order keep it. Otherwise each run starts from a piece no other
/// piece left ends at (any piece of a cycle), and goes on with a piece starting where the
/// last one ended: at the very vertex before one within tolerance, then the one whose curve
/// on the face starts nearest (around a seam, where two pieces leave one vertex).
fn travel_order(model: &Model, pieces: &[Piece]) -> Result<Vec<usize>> {
    let mut numbers: HashMap<VertexId, usize> = HashMap::new();
    let mut vertices: Vec<VertexId> = Vec::new();
    let mut number = |v: VertexId| *numbers.entry(v).or_insert_with(|| { vertices.push(v); vertices.len() - 1 });
    let numbered: Vec<_> = pieces.iter().map(|&((a, b), uv)| ((number(a), number(b)), uv.map(|(s, e)| ([s.x, s.y], [e.x, e.y])))).collect();
    let mut positions = Vec::with_capacity(vertices.len());
    for &v in &vertices {
        let vertex = model.vertex(v)?;
        positions.push((vertex.point(), vertex.tolerance()));
    }
    Ok(crate::pieces::travel_order(&numbered, &|i| positions[i]))
    }

/// The loop among `loops` whose box in the surface's parameters is the largest (the
/// outer boundary; the first on a tie), by points of the sides' curves on the face.
fn outermost(loops: &[Vec<FaceSide>]) -> usize {
    let area = |sides: &Vec<FaceSide>| {
        let mut b = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
        for (c, first, last) in sides.iter().filter_map(|s| s.curve2.as_ref()) {
            for i in 0..=16 {
                let p = c.point(first + (last - first) * i as f64 / 16.0);
                b = (b.0.min(p.x), b.1.max(p.x), b.2.min(p.y), b.3.max(p.y));
            }
        }
        if b.0 > b.1 { 0.0 } else { (b.1 - b.0) * (b.3 - b.2) }
    };
    let mut best = (0, f64::NEG_INFINITY);
    for (i, sides) in loops.iter().enumerate() {
        let a = area(sides);
        if a > best.1 {
            best = (i, a);
        }
    }
    best.0
}

struct Builder<'a> {
    model: &'a mut Model,
    file: &'a File,
    vertices: Memo<VertexId>,
    edges: Memo<EdgeId>,
    shapes: Memo<Ref>,
}

impl<'a> Builder<'a> {
    fn new(model: &'a mut Model, file: &'a File) -> Self {
        Self { model, file, vertices: Memo::default(), edges: Memo::default(), shapes: Memo::default() }
    }

    fn location(&self, index: usize) -> Result<Transform> {
        self.file.locations.get(index).copied().ok_or_else(|| bad(format!("no location {index}")))
    }

    fn transform(&self, path: &[usize]) -> Result<Transform> {
        path.iter().try_fold(Transform::IDENTITY, |t, &l| Ok(t * self.location(l)?))
    }

    fn raw(&self, index: usize) -> &'a RawShape {
        &self.file.shapes[index]
    }

    fn root(&mut self) -> Result<Ref> {
        let root = self.file.root;
        self.placed(root)
    }

    /// The shape `r` refers to at the top or in a compound: its location becomes its
    /// placement where it is a rigid motion; another (a mirror, a scaling) is applied to
    /// its geometry.
    fn placed(&mut self, r: TableRef) -> Result<Ref> {
        let t = self.location(r.location)?;
        if is_rigid(&t) {
            Ok(self.shape(TableRef { location: 0, ..r }, &[])?.placed(&t))
        } else {
            self.shape(r, &[])
        }
    }

    /// The shape `r` refers to, below a parent reached by `path` (the locations applied to
    /// its geometry).
    fn shape(&mut self, r: TableRef, path: &[usize]) -> Result<Ref> {
        let mut path = path.to_vec();
        if r.location != 0 {
            path.push(r.location);
        }
        let shape = match self.raw(r.index).kind {
            Kind::Vertex => Ref::to(self.vertex(r.index, &path)?),
            Kind::Edge => Ref::to(self.edge(r.index, &path)?),
            Kind::Wire => Ref::to(self.wire(r.index, &path)?),
            _ => {
                let t = self.transform(&path)?;
                match self.shapes.get(r.index, &t) {
                    Some(s) => s,
                    None => {
                        let s = self.container(r.index, &path)?;
                        self.shapes.insert(r.index, t, s);
                        s
                    }
                }
            }
        };
        Ok(Ref { reversed: r.orientation.is_reversed(), ..shape })
    }

    fn vertex(&mut self, index: usize, path: &Path) -> Result<VertexId> {
        let t = self.transform(path)?;
        if let Some(v) = self.vertices.get(index, &t) {
            return Ok(v);
        }
        let Geometry::Vertex { point, tolerance } = self.raw(index).geometry else {
            return Err(bad("a vertex without a point"));
        };
        let v = self.model.add_vertex(point.transformed(&t), tolerance)?;
        self.vertices.insert(index, t, v);
        Ok(v)
    }

    fn edge(&mut self, index: usize, path: &Path) -> Result<EdgeId> {
        let placed = self.transform(path)?;
        if let Some(e) = self.edges.get(index, &placed) {
            return Ok(e);
        }
        let raw = self.raw(index);
        let Geometry::Edge { tolerance, degenerate, curve, on_surfaces } = &raw.geometry else {
            return Err(bad("an edge without geometry"));
        };
        let (mut start, mut end) = (None, None);
        for child in &raw.children {
            let mut child_path = path.clone();
            if child.location != 0 {
                child_path.push(child.location);
            }
            match child.orientation {
                Orientation::Forward => start = Some(self.vertex(child.index, &child_path)?),
                Orientation::Reversed => end = Some(self.vertex(child.index, &child_path)?),
                // Vertices inside the edge: not kept.
                _ => {}
            }
        }
        // The 3D curve: the edge's own, else made from its first curve on a surface; none
        // for a degenerate edge.
        let geometry: Option<(Curve, f64, f64)> = match curve {
            Some((c, l, first, last)) if !degenerate => {
                let t = placed * self.location(*l)?;
                let raw_curve = self.file.curves.get(c.wrapping_sub(1)).ok_or_else(|| bad(format!("no curve {c}")))?;
                Some((raw_curve.build()?.transformed(&t), *first, *last))
            }
            _ if *degenerate => None,
            _ => {
                let o = on_surfaces.first().ok_or_else(|| bad("an edge without curves"))?;
                let t = placed * self.location(o.location)?;
                let raw_surface = self.file.surfaces.get(o.surface.wrapping_sub(1)).ok_or_else(|| bad(format!("no surface {}", o.surface)))?;
                let raw_curve = self.file.curves2.get(o.curve.wrapping_sub(1)).ok_or_else(|| bad(format!("no 2D curve {}", o.curve)))?;
                let curve = curve_on_surface(&raw_curve.build()?, &raw_surface.build()?.transformed(&t), o.first, o.last)?;
                Some((curve, o.first, o.last))
            }
        };
        let (start, end) = match (start, end) {
            (Some(s), Some(e)) => (s, e),
            (Some(v), None) | (None, Some(v)) => (v, v),
            // (An edge without vertices (OCCT allows them, on an infinite line, say): vertices
            // made at the ends of its range, one where they meet.)
            (None, None) => {
                let Some((c, first, last)) = &geometry else { return Err(bad("a degenerate edge without vertices")) };
                let (a, b) = (c.point(*first), c.point(*last));
                let start = self.model.add_vertex(a, *tolerance)?;
                let end = if a.distance(b) <= *tolerance { start } else { self.model.add_vertex(b, *tolerance)? };
                (start, end)
            }
        };
        let edge = match geometry {
            Some((c, first, last)) => self.model.add_edge(start, end, Some(c), (first, last), *tolerance)?,
            // (A degenerate edge: one vertex, over the range of its curves on surfaces.)
            None => {
                let range = on_surfaces.first().map(|o| (o.first, o.last)).filter(|&(a, b)| a < b).unwrap_or((0.0, 1.0));
                self.model.add_edge(start, start, None, range, *tolerance)?
            }
        };
        self.edges.insert(index, placed, edge);
        Ok(edge)
    }

    /// The curve of an edge on a face's surface, with its range; for a seam, the one for
    /// `orientation`.
    fn pcurve(&self, edge: usize, orientation: Orientation, face: OnFace, expected: &Transform) -> Result<Option<(Curve2, f64, f64)>> {
        let Geometry::Edge { on_surfaces, .. } = &self.raw(edge).geometry else {
            return Ok(None);
        };
        let candidates: Vec<&OnSurface> = on_surfaces.iter().filter(|o| o.surface == face.surface).collect();
        let at = |o: &&&OnSurface| self.location(o.location).is_ok_and(|t| same_transform(&t, expected));
        // (On a plane, only a curve for the surface placed as expected is taken: where none
        // is, the curve on a plane is found from the edge's own.)
        let plane = self.file.surfaces.get(face.surface.wrapping_sub(1)).and_then(|r| r.build().ok()).is_some_and(|s| matches!(s, Surface::Plane(_)));
        let Some(on) = candidates
            .iter()
            .find(at)
            .or_else(|| if plane { None } else { candidates.iter().find(|o| o.location == face.location).or(candidates.first()) })
        else {
            return Ok(None);
        };
        let index = match (orientation, on.reversed_curve) {
            (Orientation::Reversed, Some(c)) => c,
            _ => on.curve,
        };
        let curve = self.file.curves2.get(index.wrapping_sub(1)).ok_or_else(|| bad(format!("no 2D curve {index}")))?;
        Ok(Some((curve.build()?, on.first, on.last)))
    }

    /// The edges of the wire `index`, used with `orientation` by a face, as the face uses
    /// them, each with its curve on the face's surface.
    fn sides(&mut self, index: usize, path: &Path, orientation: Orientation, on: OnFace) -> Result<Vec<FaceSide>> {
        let raw = self.raw(index);
        let mut sides = Vec::with_capacity(raw.children.len());
        for child in &raw.children {
            let mut edge_path = path.clone();
            if child.location != 0 {
                edge_path.push(child.location);
            }
            let edge = self.edge(child.index, &edge_path)?;
            // The curve on the surface placed where the face's surface is, seen from the
            // edge (both below the wire).
            let relative = self.location(on.wire_location)? * self.location(child.location)?;
            let expected = relative.inverse() * self.location(on.location)?;
            let used = child.orientation.within(orientation);
            let curve2 = self.pcurve(child.index, used, on, &expected)?;
            sides.push(FaceSide { edge, orientation: used, curve2 });
        }
        Ok(sides)
    }

    /// A wire outside any face.
    fn wire(&mut self, index: usize, path: &Path) -> Result<WireId> {
        let raw = self.raw(index);
        let mut edges = Vec::with_capacity(raw.children.len());
        for child in &raw.children {
            let mut edge_path = path.clone();
            if child.location != 0 {
                edge_path.push(child.location);
            }
            let edge = self.edge(child.index, &edge_path)?;
            edges.push(Directed { id: edge, reversed: child.orientation.is_reversed() });
        }
        let pieces = edges.iter().map(|&d| Ok((self.model.directed_ends(d)?, None))).collect::<Result<Vec<Piece>>>()?;
        let order = travel_order(self.model, &pieces)?;
        let edges: Vec<Directed<EdgeId>> = order.iter().map(|&i| edges[i]).collect();
        Ok(self.model.add_wire(&edges)?)
    }

    /// An edge use made from a side.
    fn edge_use(&mut self, side: FaceSide) -> Result<EdgeUseId> {
        let reversed = side.orientation.is_reversed();
        Ok(match side.curve2 {
            Some((c, first, last)) => self.model.add_edge_use_over(side.edge, reversed, c, (first, last))?,
            None => self.model.add_edge_use(side.edge, reversed, None)?,
        })
    }

    /// A face: its wires' edges used as boundary parts become its loops (the outer one
    /// first), those inside it (an internal wire's) its embedded edges, and vertices inside
    /// it its embedded vertices.
    fn face(&mut self, raw: &'a RawShape, tolerance: f64, surface: Option<(usize, usize)>, path: &Path) -> Result<FaceId> {
        let Some((s, l)) = surface else {
            return Err(bad("a face with only a triangulation (kentron's faces need a surface)"));
        };
        let t = self.transform(path)? * self.location(l)?;
        let raw_surface = self.file.surfaces.get(s.wrapping_sub(1)).ok_or_else(|| bad(format!("no surface {s}")))?;
        let surface = raw_surface.build()?.transformed(&t);
        let (mut loops, mut inside, mut points): (Vec<Vec<FaceSide>>, Vec<FaceSide>, Vec<VertexId>) = Default::default();
        for child in &raw.children {
            let mut child_path = path.clone();
            if child.location != 0 {
                child_path.push(child.location);
            }
            match self.raw(child.index).kind {
                Kind::Wire => {
                    let on = OnFace { surface: s, location: l, wire_location: child.location };
                    let sides = self.sides(child.index, &child_path, child.orientation, on)?;
                    let (boundary, rest): (Vec<FaceSide>, Vec<FaceSide>) = sides.into_iter().partition(|s| s.orientation.is_boundary());
                    inside.extend(rest);
                    if !boundary.is_empty() {
                        loops.push(boundary);
                    }
                }
                Kind::Vertex => {
                    let v = self.vertex(child.index, &child_path)?;
                    if !points.contains(&v) {
                        points.push(v);
                    }
                }
                k => return Err(bad(format!("a face holding a {k:?}"))),
            }
        }
        // Each loop in order of travel, the outer one first.
        let mut ordered: Vec<Vec<FaceSide>> = Vec::with_capacity(loops.len());
        for sides in loops {
            let mut pieces: Vec<Piece> = Vec::with_capacity(sides.len());
            for s in &sides {
                let reversed = s.orientation.is_reversed();
                let ends = self.model.directed_ends(Directed { id: s.edge, reversed })?;
                let uv = s.curve2.as_ref().map(|(c, first, last)| {
                    let (p, q) = (c.point(*first), c.point(*last));
                    if reversed { (q, p) } else { (p, q) }
                });
                pieces.push((ends, uv));
            }
            let order = travel_order(self.model, &pieces)?;
            let mut sides: Vec<Option<FaceSide>> = sides.into_iter().map(Some).collect();
            ordered.push(order.iter().filter_map(|&i| sides[i].take()).collect());
        }
        if ordered.len() > 1 {
            let outer = ordered.remove(outermost(&ordered));
            ordered.insert(0, outer);
        }
        let mut ids: Vec<LoopId> = Vec::with_capacity(ordered.len());
        for (i, sides) in ordered.into_iter().enumerate() {
            let mut uses = Vec::with_capacity(sides.len());
            for side in sides {
                uses.push(self.edge_use(side)?);
            }
            ids.push(self.model.add_loop(&uses, if i == 0 { LoopRole::Outer } else { LoopRole::Inner })?);
        }
        let face = self.model.add_face(surface, tolerance, false, &ids)?;
        let mut at = ids.len();
        for side in inside {
            let u = self.edge_use(FaceSide { orientation: Orientation::Forward, ..side })?;
            self.model.insert_child(face.into(), at, Ref::to(u).as_embedded())?;
            at += 1;
        }
        for v in points {
            self.model.insert_child(face.into(), at, Ref::to(v).as_embedded())?;
            at += 1;
        }
        Ok(face)
    }

    /// A face, shell, solid, compsolid or compound.
    fn container(&mut self, index: usize, path: &Path) -> Result<Ref> {
        let raw = self.raw(index);
        Ok(match (raw.kind, &raw.geometry) {
            (Kind::Face, Geometry::Face { tolerance, surface }) => Ref::to(self.face(raw, *tolerance, *surface, path)?),
            (Kind::Face, _) => return Err(bad("a face without a surface")),
            (Kind::Shell, _) => {
                // (Faces inside the shell (internal, external) are taken as boundary faces:
                // a shell holds no embedded parts.)
                let mut faces = Vec::with_capacity(raw.children.len());
                for child in &raw.children {
                    let r = self.shape(*child, path)?;
                    faces.push(child_of::<FaceId>(&r).map_err(|_| bad("a shell holding something other than faces"))?);
                }
                Ref::to(self.model.add_shell(&faces)?)
            }
            (Kind::Solid, _) => {
                // Shells bound it; the faces of a shell inside it, and edges and vertices,
                // are embedded in it.
                let (mut shells, mut inside) = (Vec::new(), Vec::new());
                for child in &raw.children {
                    let r = self.shape(*child, path)?;
                    match (r.kind(), child.orientation.is_boundary()) {
                        (Kind::Shell, true) => shells.push(child_of::<ShellId>(&r)?),
                        (Kind::Shell, false) => {
                            let shell = r.id.typed::<ShellId>().ok_or_else(|| bad("not a shell"))?;
                            inside.extend(self.model.shell(shell)?.faces().iter().map(|&c| Ref::from(c)));
                        }
                        (Kind::Face | Kind::Edge | Kind::Vertex, _) => inside.push(r),
                        (k, _) => return Err(bad(format!("a solid holding a {k:?}"))),
                    }
                }
                let solid = self.model.add_solid(&shells)?;
                for (k, r) in inside.into_iter().enumerate() {
                    self.model.insert_child(solid.into(), shells.len() + k, r.as_embedded())?;
                }
                Ref::to(solid)
            }
            (Kind::SolidGroup, _) => {
                let mut solids = Vec::with_capacity(raw.children.len());
                for child in &raw.children {
                    let r = self.shape(*child, path)?;
                    solids.push(child_of::<SolidId>(&r).map_err(|_| bad("a compsolid holding something other than solids"))?);
                }
                Ref::to(self.model.add_solid_group(&solids)?)
            }
            (Kind::Compound, _) => {
                // Children keep their locations as placements.
                let mut members = Vec::with_capacity(raw.children.len());
                for child in &raw.children {
                    members.push(self.placed(*child)?);
                }
                Ref::to(self.model.add_compound(&members)?)
            }
            (k, _) => return Err(bad(format!("a {k:?} where a container was expected"))),
        })
    }
}

// --- writing ------------------------------------------------------------------------------

/// Coordinates of a pole, as written.
trait Coordinates {
    fn coordinates(&self) -> Vec<f64>;
}

impl Coordinates for Point {
    fn coordinates(&self) -> Vec<f64> {
        vec![self.x, self.y, self.z]
    }
}

impl Coordinates for Point2 {
    fn coordinates(&self) -> Vec<f64> {
        vec![self.x, self.y]
    }
}

/// What the BRep formats write, typed: OCCT's text format writes each as a word, its binary
/// format each in its own width (reals 8 bytes, integers 4, degrees 2, type codes and flags 1,
/// little-endian). The geometry is written alike in both.
trait Out: Sized {
    fn real(&mut self, v: f64) -> &mut Self;
    fn int(&mut self, v: i64) -> &mut Self;
    /// A geometry's type code.
    fn code(&mut self, v: u8) -> &mut Self;
    /// A curve's or surface's degree.
    fn degree(&mut self, v: usize) -> &mut Self;
    fn flag(&mut self, b: bool) -> &mut Self;
    /// The end of a line (of the text format only).
    fn line(&mut self) -> &mut Self;

    fn count(&mut self, v: usize) -> &mut Self {
        self.int(v as i64)
    }

    fn reals(&mut self, values: &[f64]) -> &mut Self {
        for &v in values {
            self.real(v);
        }
        self
    }

    fn point(&mut self, p: impl Coordinates) -> &mut Self {
        self.reals(&p.coordinates())
    }

    fn direction(&mut self, d: Direction) -> &mut Self {
        self.reals(&[d.x(), d.y(), d.z()])
    }

    fn direction2(&mut self, d: Direction2) -> &mut Self {
        self.reals(&[d.x(), d.y()])
    }

    /// `gp_Ax3` (of surfaces): origin, main, X and Y directions, left-handed if the frame is.
    fn frame(&mut self, f: &Frame) -> &mut Self {
        self.point(f.origin()).direction(f.z()).direction(f.x()).direction(f.y())
    }

    /// `gp_Ax2` (of curves), always right-handed: a left-handed frame (a reflected conic's)
    /// is written with the opposite main direction, which keeps the parametrization.
    fn right_handed_frame(&mut self, f: &Frame) -> &mut Self {
        let z = Direction::from_vector(Vector::from(f.x()).cross(Vector::from(f.y())));
        self.point(f.origin()).direction(z).direction(f.x()).direction(f.y())
    }

    fn frame2(&mut self, f: &Frame2) -> &mut Self {
        self.point(f.origin()).direction2(f.x()).direction2(f.y())
    }

    fn knots(&mut self, knots: &[f64], multiplicities: &[usize]) -> &mut Self {
        for (k, m) in knots.iter().zip(multiplicities) {
            self.real(*k).count(*m);
        }
        self
    }

    fn poles<P: Coordinates + Copy>(&mut self, poles: &[P], weights: Option<&[f64]>) -> &mut Self {
        for (i, p) in poles.iter().enumerate() {
            self.point(*p);
            if let Some(w) = weights {
                self.real(w[i]);
            }
        }
        self
    }

    fn bezier<P: ControlPoint + Coordinates>(&mut self, c: &BezierCurve<P>) -> &mut Self {
        self.flag(c.is_rational()).degree(c.degree()).poles(c.poles(), c.weights())
    }

    fn bspline<P: ControlPoint + Coordinates>(&mut self, c: &BSplineCurve<P>) -> &mut Self {
        self.flag(c.is_rational()).flag(c.is_periodic()).degree(c.degree());
        self.count(c.poles().len()).count(c.knots().len());
        self.poles(c.poles(), c.weights()).knots(c.knots(), c.multiplicities())
    }

    fn curve(&mut self, c: &Curve) -> &mut Self {
        match c {
            Curve::Line(l) => self.code(1).point(l.origin).direction(l.direction),
            Curve::Circle(c) => self.code(2).right_handed_frame(c.frame()).real(c.radius()),
            Curve::Ellipse(e) => self.code(3).right_handed_frame(e.frame()).real(e.major_radius()).real(e.minor_radius()),
            Curve::Parabola(p) => self.code(4).right_handed_frame(p.frame()).real(p.focal()),
            Curve::Hyperbola(h) => self.code(5).right_handed_frame(h.frame()).real(h.major_radius()).real(h.minor_radius()),
            Curve::Bezier(b) => self.code(6).bezier(b),
            Curve::BSpline(b) => self.code(7).bspline(b),
            Curve::Trimmed(t) => {
                let (u1, u2) = t.range();
                self.code(8).real(u1).real(u2).line().curve(t.basis())
            }
            Curve::Offset(o) => self.code(9).real(o.offset()).direction(o.direction()).line().curve(o.basis()),
        }
    }

    fn curve2(&mut self, c: &Curve2) -> &mut Self {
        match c {
            Curve2::Line(l) => self.code(1).point(l.origin).direction2(l.direction),
            Curve2::Circle(c) => self.code(2).frame2(c.frame()).real(c.radius()),
            Curve2::Ellipse(e) => self.code(3).frame2(e.frame()).real(e.major_radius()).real(e.minor_radius()),
            Curve2::Parabola(p) => self.code(4).frame2(p.frame()).real(p.focal()),
            Curve2::Hyperbola(h) => self.code(5).frame2(h.frame()).real(h.major_radius()).real(h.minor_radius()),
            Curve2::Bezier(b) => self.code(6).bezier(b),
            Curve2::BSpline(b) => self.code(7).bspline(b),
            Curve2::Trimmed(t) => {
                let (u1, u2) = t.range();
                self.code(8).real(u1).real(u2).line().curve2(t.basis())
            }
            Curve2::Offset(o) => self.code(9).real(o.offset()).line().curve2(o.basis()),
        }
    }

    fn grid(&mut self, poles: &[Vec<Point>], weights: Option<&[Vec<f64>]>) -> &mut Self {
        for (i, row) in poles.iter().enumerate() {
            self.poles(row, weights.map(|w| w[i].as_slice()));
        }
        self
    }

    fn surface(&mut self, s: &Surface) -> &mut Self {
        match s {
            Surface::Plane(p) => self.code(1).frame(p.frame()),
            Surface::Cylinder(c) => self.code(2).frame(c.frame()).real(c.radius()),
            Surface::Cone(c) => self.code(3).frame(c.frame()).real(c.radius()).real(c.semi_angle()),
            Surface::Sphere(s) => self.code(4).frame(s.frame()).real(s.radius()),
            Surface::Torus(t) => self.code(5).frame(t.frame()).real(t.major_radius()).real(t.minor_radius()),
            Surface::Extrusion(e) => self.code(6).direction(e.direction()).line().curve(e.basis()),
            Surface::Revolution(r) => {
                let axis = r.axis();
                self.code(7).point(axis.origin).direction(axis.direction).line().curve(r.basis())
            }
            Surface::Bezier(b) => {
                let rational = b.weights().is_some();
                self.code(8).flag(rational).flag(rational).degree(b.u_degree()).degree(b.v_degree());
                self.grid(b.poles(), b.weights())
            }
            Surface::BSpline(b) => {
                let (u, v) = (b.u_knot_vector(), b.v_knot_vector());
                let rational = b.weights().is_some();
                self.code(9).flag(rational).flag(rational).flag(u.periodic).flag(v.periodic);
                self.degree(u.degree).degree(v.degree).count(b.u_pole_count()).count(b.v_pole_count());
                self.count(u.knots.len()).count(v.knots.len());
                self.grid(b.poles(), b.weights());
                self.knots(&u.knots, &u.multiplicities).knots(&v.knots, &v.multiplicities)
            }
            Surface::Trimmed(t) => {
                let (u1, u2, v1, v2) = t.trim();
                self.code(10).reals(&[u1, u2, v1, v2]).line().surface(t.basis())
            }
            Surface::Offset(o) => self.code(11).real(o.offset()).line().surface(o.basis()),
        }
    }
}

/// Text in the BRep format's word-separated style.
#[derive(Default)]
struct Text(String);

impl Text {
    fn word(&mut self, w: impl std::fmt::Display) -> &mut Self {
        use std::fmt::Write as _;
        let _ = write!(self.0, "{w} ");
        self
    }

    fn reference(&mut self, orientation: Orientation, number: usize, location: usize) -> &mut Self {
        let sign = match orientation {
            Orientation::Forward => '+',
            Orientation::Reversed => '-',
            Orientation::Internal => 'i',
            Orientation::External => 'e',
        };
        let _ = std::fmt::Write::write_fmt(&mut self.0, format_args!("{sign}{number} {location} "));
        self
    }
}

impl Out for Text {
    /// Reals, in exponent form when plain digits would be long: OCCT reads each number
    /// into a short buffer.
    fn real(&mut self, v: f64) -> &mut Self {
        if v == 0.0 || (1e-4..1e15).contains(&v.abs()) {
            self.word(v)
        } else {
            self.word(format_args!("{v:e}"))
        }
    }

    fn int(&mut self, v: i64) -> &mut Self {
        self.word(v)
    }

    fn code(&mut self, v: u8) -> &mut Self {
        self.word(v)
    }

    fn degree(&mut self, v: usize) -> &mut Self {
        self.word(v)
    }

    fn flag(&mut self, b: bool) -> &mut Self {
        self.word(u8::from(b))
    }

    fn line(&mut self) -> &mut Self {
        self.0.push('\n');
        self
    }
}

/// Bytes in OCCT's binary BRep format (`BinTools`).
#[derive(Default)]
struct Bin(Vec<u8>);

impl Bin {
    fn byte(&mut self, b: u8) -> &mut Self {
        self.0.push(b);
        self
    }

    /// A table's header: its name and size as words, then a line's end.
    fn table(&mut self, name: &str, count: usize) -> &mut Self {
        self.0.extend_from_slice(format!("{name} {count}\n").as_bytes());
        self
    }

    fn reference(&mut self, orientation: Orientation, number: usize, location: usize) -> &mut Self {
        let o = match orientation {
            Orientation::Forward => 0,
            Orientation::Reversed => 1,
            Orientation::Internal => 2,
            Orientation::External => 3,
        };
        self.byte(o).count(number).count(location)
    }

    /// A shape's flags (free, modified, checked, orientable, closed, infinite, convex), as
    /// the text format's digits.
    fn flags(&mut self, digits: &str) -> &mut Self {
        for c in digits.bytes() {
            self.byte(c - b'0');
        }
        self
    }
}

impl Out for Bin {
    fn real(&mut self, v: f64) -> &mut Self {
        self.0.extend_from_slice(&v.to_le_bytes());
        self
    }

    fn int(&mut self, v: i64) -> &mut Self {
        self.0.extend_from_slice(&(v as i32).to_le_bytes());
        self
    }

    fn code(&mut self, v: u8) -> &mut Self {
        self.byte(v)
    }

    fn degree(&mut self, v: usize) -> &mut Self {
        self.0.extend_from_slice(&(v as u16).to_le_bytes());
        self
    }

    fn flag(&mut self, b: bool) -> &mut Self {
        self.byte(u8::from(b))
    }

    fn line(&mut self) -> &mut Self {
        self
    }
}

/// A shape as the formats write it: an entity of the model, or the edges embedded in a
/// face (written as an internal wire of it), or the faces embedded in a solid (written as
/// an internal shell of it).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Node {
    Entity(AnyId),
    EdgesInside(FaceId),
    FacesInside(SolidId),
}

impl Node {
    /// The kind it is written as (a face's loop as a wire).
    fn kind(self) -> Result<Kind> {
        match self {
            Node::Entity(id) => match id.kind() {
                Kind::Loop => Ok(Kind::Wire),
                Kind::EdgeUse => Err(Error::InvalidInput("BRep files cannot hold an edge use".into())),
                k => Ok(k),
            },
            Node::EdgesInside(_) => Ok(Kind::Wire),
            Node::FacesInside(_) => Ok(Kind::Shell),
        }
    }

    fn id<I: TypedId>(self) -> Result<I> {
        match self {
            Node::Entity(id) => id.typed::<I>().ok_or_else(|| bad(format!("{id:?} is not a {:?}", I::KIND))),
            _ => Err(bad(format!("{self:?} is not a {:?}", I::KIND))),
        }
    }
}

/// How a reference to `r`'s entity is written. A face whose outward side is against its
/// surface's normal is written turned over (its loops reversed in it), so every reference
/// to it is turned too.
fn orientation_of(model: &Model, r: &Ref) -> Result<Orientation> {
    let turned = match r.id {
        AnyId::Face(f) => model.face(f)?.flipped(),
        _ => false,
    };
    Ok(Orientation::of(r.reversed != turned))
}

/// A child as written: the node, its orientation and its placement.
type Child = (Node, Orientation, Option<Transform>);

/// The children `node` is written with. An edge holds its start forward and its end
/// reversed; a face its loops (reversed if it is written turned over), then its embedded
/// edges as one internal wire and its embedded vertices; a solid its shells, then its
/// embedded faces as one internal shell and its embedded edges and vertices.
fn children(model: &Model, node: Node) -> Result<Vec<Child>> {
    let entity = |id: AnyId| Node::Entity(id);
    let mut out: Vec<Child> = Vec::new();
    match node {
        Node::Entity(AnyId::Vertex(_)) => {}
        Node::Entity(AnyId::Edge(e)) => {
            let edge = model.edge(e)?;
            out.push((entity(edge.start().into()), Orientation::Forward, None));
            out.push((entity(edge.end().into()), Orientation::Reversed, None));
        }
        Node::Entity(AnyId::Wire(w)) => {
            for d in model.wire(w)?.edges() {
                out.push((entity(d.id.into()), Orientation::of(d.reversed), None));
            }
        }
        Node::Entity(AnyId::Loop(l)) => {
            for &u in model.loop_(l)?.uses() {
                let eu = model.edge_use(u)?;
                out.push((entity(eu.edge().into()), Orientation::of(eu.reversed()), None));
            }
        }
        Node::Entity(AnyId::Face(f)) => {
            let face = model.face(f)?;
            for &l in face.loops() {
                out.push((entity(l.into()), Orientation::of(face.flipped()), None));
            }
            if !face.embedded_uses().is_empty() {
                out.push((Node::EdgesInside(f), Orientation::Internal, None));
            }
            for &v in face.embedded_vertices() {
                out.push((entity(v.into()), Orientation::Internal, None));
            }
        }
        Node::Entity(AnyId::Shell(s)) => {
            for c in model.shell(s)?.faces() {
                let r = Ref::from(*c);
                out.push((entity(r.id), orientation_of(model, &r)?, r.placement));
            }
        }
        Node::Entity(AnyId::Solid(s)) => {
            let solid = model.solid(s)?;
            for c in solid.shells() {
                out.push((entity(c.id.into()), Orientation::of(c.reversed), c.placement));
            }
            if solid.embedded().iter().any(|r| r.kind() == Kind::Face) {
                out.push((Node::FacesInside(s), Orientation::Internal, None));
            }
            for r in solid.embedded().iter().filter(|r| r.kind() != Kind::Face) {
                out.push((entity(r.id), Orientation::Internal, r.placement));
            }
        }
        Node::Entity(AnyId::SolidGroup(g)) => {
            for c in model.solid_group(g)?.solids() {
                out.push((entity(c.id.into()), Orientation::of(c.reversed), c.placement));
            }
        }
        Node::Entity(AnyId::Compound(c)) => {
            for r in model.compound(c)?.members() {
                out.push((entity(r.id), orientation_of(model, r)?, r.placement));
            }
        }
        Node::Entity(AnyId::EdgeUse(_)) => return Err(Error::InvalidInput("BRep files cannot hold an edge use".into())),
        Node::EdgesInside(f) => {
            for &u in model.face(f)?.embedded_uses() {
                let eu = model.edge_use(u)?;
                out.push((entity(eu.edge().into()), Orientation::of(eu.reversed()), None));
            }
        }
        Node::FacesInside(s) => {
            for r in model.solid(s)?.embedded().iter().filter(|r| r.kind() == Kind::Face) {
                out.push((entity(r.id), orientation_of(model, r)?, r.placement));
            }
        }
    }
    Ok(out)
}

/// Per edge, its uses on faces: (face, how the face as written uses it, edge use).
type Uses = HashMap<EdgeId, Vec<(FaceId, Orientation, EdgeUseId)>>;

/// Adds the uses of edges by `face` to `uses`.
fn add_uses(model: &Model, face: FaceId, uses: &mut Uses) -> Result<()> {
    let f = model.face(face)?;
    for &l in f.loops() {
        for &u in model.loop_(l)?.uses() {
            let eu = model.edge_use(u)?;
            uses.entry(eu.edge()).or_default().push((face, Orientation::of(eu.reversed() != f.flipped()), u));
        }
    }
    for &u in f.embedded_uses() {
        uses.entry(model.edge_use(u)?.edge()).or_default().push((face, Orientation::Internal, u));
    }
    Ok(())
}

/// For use `i` of an edge, the other use making a seam with it: on the same face, the other
/// way along, not yet written.
fn seam_of(edge_uses: &[(FaceId, Orientation, EdgeUseId)], done: &[bool], i: usize) -> Option<usize> {
    let (face, orientation, _) = edge_uses[i];
    if !orientation.is_boundary() {
        return None;
    }
    (i + 1..edge_uses.len()).find(|&j| !done[j] && edge_uses[j].0 == face && edge_uses[j].1.is_boundary() && edge_uses[j].1 != orientation)
}

/// Whether edge use `u`'s curve on its face is used over its edge's range.
fn same_range(model: &Model, u: EdgeUseId) -> bool {
    let Ok(eu) = model.edge_use(u) else { return false };
    let Ok(edge) = model.edge(eu.edge()) else { return false };
    if edge.is_degenerate() {
        return true;
    }
    let Ok((a, b)) = model.edge_use_curve2_range(u) else { return false };
    let (c, d) = edge.range();
    (a - c).abs() <= 1e-9 * (1.0 + c.abs()) && (b - d).abs() <= 1e-9 * (1.0 + d.abs())
}

/// Whether edge use `u`'s curve on its face, mapped onto the face's surface, passes within
/// the edge's tolerance of the edge's curve at the same parameters (over the same range):
/// the formats' "same parameter" flag.
fn same_parameter(model: &Model, u: EdgeUseId) -> bool {
    use crate::geometry::ParametricSurface;
    let Ok(eu) = model.edge_use(u) else { return false };
    let Ok(edge) = model.edge(eu.edge()) else { return false };
    let Some(curve) = edge.curve() else { return true };
    if !same_range(model, u) {
        return false;
    }
    let Some((pcurve, _, _)) = model.curve2_of(u) else { return true };
    let Some(face) = model.edge_use_face(u).ok().flatten().and_then(|f| model.face(f).ok()) else { return true };
    let (first, last) = edge.range();
    const STEPS: usize = 20;
    (0..=STEPS).all(|i| {
        let t = first + (last - first) * i as f64 / STEPS as f64;
        let uv = pcurve.point(t);
        face.surface().point(uv.x, uv.y).distance(curve.point(t)) <= edge.tolerance()
    })
}

/// Whether a chain of directed edges closes, each starting where the one before ends.
fn closed_chain(model: &Model, edges: &[Directed<EdgeId>]) -> Result<bool> {
    let ends = edges.iter().map(|&d| model.directed_ends(d)).collect::<std::result::Result<Vec<_>, _>>()?;
    Ok(!ends.is_empty() && (0..ends.len()).all(|i| ends[i].1 == ends[(i + 1) % ends.len()].0))
}

fn wire_is_closed(model: &Model, node: Node) -> Result<bool> {
    match node {
        Node::Entity(AnyId::Wire(w)) => closed_chain(model, model.wire(w)?.edges()),
        Node::Entity(AnyId::Loop(l)) => closed_chain(model, &model.loop_edges(l)?),
        _ => Ok(false),
    }
}

/// Whether a shell is closed: each of its (non-degenerate) edges used by its faces as often
/// along it as against it.
fn shell_is_closed(model: &Model, node: Node) -> Result<bool> {
    let Node::Entity(AnyId::Shell(s)) = node else { return Ok(false) };
    let mut count: HashMap<EdgeId, i64> = HashMap::new();
    for c in model.shell(s)?.faces() {
        for &l in model.face(c.id)?.loops() {
            for d in model.loop_edges(l)? {
                if model.edge(d.id)?.is_degenerate() {
                    continue;
                }
                *count.entry(d.id).or_default() += if d.reversed != c.reversed { -1 } else { 1 };
            }
        }
    }
    Ok(!count.is_empty() && count.values().all(|&n| n == 0))
}

/// Gathers the tables of a file, then writes them (as text or binary, by `O`).
struct Writer<'a, O> {
    model: &'a Model,
    version: FormatVersion,
    /// Locations other than the identity; location `i` is `locations[i - 1]`.
    locations: Vec<Transform>,
    curves2: O,
    curve2_count: usize,
    curves: O,
    curve_count: usize,
    surfaces: O,
    surface_count: usize,
    /// Shapes, each after its sub-shapes, with their children (orientation, location index).
    shapes: Vec<(Node, Vec<(Node, Orientation, usize)>)>,
    numbers: HashMap<Node, usize>,
    face_surfaces: HashMap<FaceId, usize>,
}

impl<'a, O: Out + Default> Writer<'a, O> {
    fn new(model: &'a Model, version: FormatVersion) -> Self {
        Self {
            model,
            version,
            locations: Vec::new(),
            curves2: O::default(),
            curve2_count: 0,
            curves: O::default(),
            curve_count: 0,
            surfaces: O::default(),
            surface_count: 0,
            shapes: Vec::new(),
            numbers: HashMap::new(),
            face_surfaces: HashMap::new(),
        }
    }

    fn location(&mut self, t: Option<Transform>) -> usize {
        let Some(t) = t.filter(|t| *t != Transform::IDENTITY) else { return 0 };
        match self.locations.iter().position(|l| *l == t) {
            Some(i) => i + 1,
            None => {
                self.locations.push(t);
                self.locations.len()
            }
        }
    }

    fn add_curve(&mut self, c: &Curve) -> usize {
        self.curves.curve(c).line();
        self.curve_count += 1;
        self.curve_count
    }

    fn add_curve2(&mut self, c: &Curve2) -> usize {
        self.curves2.curve2(c).line();
        self.curve2_count += 1;
        self.curve2_count
    }

    /// Adds `node` and everything below it to the shape table.
    fn collect(&mut self, node: Node) -> Result<()> {
        if self.numbers.contains_key(&node) {
            return Ok(());
        }
        node.kind()?;
        let mut written = Vec::new();
        for (child, orientation, placement) in children(self.model, node)? {
            let location = self.location(placement);
            written.push((child, orientation, location));
        }
        for &(child, _, _) in &written {
            self.collect(child)?;
        }
        self.numbers.insert(node, self.shapes.len());
        self.shapes.push((node, written));
        Ok(())
    }

    /// The faces' surfaces written, and per edge its uses on faces.
    fn surfaces_and_uses(&mut self) -> Result<Uses> {
        let model = self.model;
        let faces: Vec<FaceId> = self.shapes.iter().filter_map(|(n, _)| n.id::<FaceId>().ok()).collect();
        let mut uses = Uses::new();
        for &face in &faces {
            self.surfaces.surface(model.face(face)?.surface()).line();
            self.surface_count += 1;
            self.face_surfaces.insert(face, self.surface_count);
            add_uses(model, face, &mut uses)?;
        }
        Ok(uses)
    }
}

impl Writer<'_, Text> {
    fn file(mut self, root: Ref) -> Result<String> {
        let top = Node::Entity(root.id);
        self.collect(top)?;
        let root_location = self.location(root.placement);
        let model = self.model;
        // Surfaces, then the curves of edges and of their uses on faces.
        let mut uses = self.surfaces_and_uses()?;
        let mut shapes = Text::default();
        shapes.word("TShapes").word(self.shapes.len()).line();
        let count = self.shapes.len();
        let shape_list = std::mem::take(&mut self.shapes);
        for (node, children) in &shape_list {
            match node.kind()? {
                Kind::Vertex => {
                    let vertex = model.vertex(node.id()?)?;
                    shapes.word("Ve").line().real(vertex.tolerance()).line().point(vertex.point()).line();
                    shapes.word(0).word(0).line().line().word("0101101").line();
                }
                Kind::Edge => {
                    let id: EdgeId = node.id()?;
                    let edge = model.edge(id)?;
                    let edge_uses = uses.remove(&id).unwrap_or_default();
                    let same_parameter = edge_uses.iter().all(|u| same_parameter(model, u.2));
                    let same_range = edge_uses.iter().all(|u| same_range(model, u.2));
                    shapes.word("Ed").line().real(edge.tolerance());
                    shapes.flag(same_parameter).flag(same_range).flag(edge.is_degenerate()).line();
                    if let Some(curve) = edge.curve() {
                        let (first, last) = edge.range();
                        let c = self.add_curve(curve);
                        shapes.word(1).word(c).word(0).real(first).real(last).line();
                    }
                    let mut done = vec![false; edge_uses.len()];
                    for i in 0..edge_uses.len() {
                        if done[i] {
                            continue;
                        }
                        let (face, orientation, edge_use) = edge_uses[i];
                        let surface = self.face_surfaces[&face];
                        // A seam: the other use on the same face, the other way.
                        let seam = seam_of(&edge_uses, &done, i);
                        let Some((pcurve, first, last)) = model.curve2_of(edge_use) else { continue };
                        match seam {
                            Some(j) => {
                                done[j] = true;
                                let Some((other, _, _)) = model.curve2_of(edge_uses[j].2) else { continue };
                                let (forward, reversed) =
                                    if orientation.is_reversed() { (other, pcurve.clone()) } else { (pcurve.clone(), other) };
                                let (c1, c2) = (self.add_curve2(&forward), self.add_curve2(&reversed));
                                shapes.word(3).word(c1).word(c2).word("CN").word(surface).word(0).real(first).real(last);
                            }
                            None => {
                                let c = self.add_curve2(&pcurve);
                                shapes.word(2).word(c).word(surface).word(0).real(first).real(last);
                            }
                        }
                        if self.version == FormatVersion::V2 {
                            shapes.point(pcurve.point(first)).point(pcurve.point(last));
                        }
                        shapes.line();
                    }
                    let closed = edge.is_closed();
                    shapes.word(0).line().line().word(if closed { "0101100" } else { "0101000" }).line();
                }
                Kind::Wire => {
                    let closed = wire_is_closed(model, *node)?;
                    shapes.word("Wi").line().line().word(if closed { "0101100" } else { "0101000" }).line();
                }
                Kind::Face => {
                    let face: FaceId = node.id()?;
                    let surface = self.face_surfaces[&face];
                    shapes.word("Fa").line().word(0).real(model.face(face)?.tolerance()).word(surface).word(0).line();
                    shapes.line().word("0101000").line();
                }
                Kind::Shell => {
                    let closed = shell_is_closed(model, *node)?;
                    shapes.word("Sh").line().line().word(if closed { "0101100" } else { "0101000" }).line();
                }
                Kind::Solid => {
                    shapes.word("So").line().line().word("0100000").line();
                }
                Kind::SolidGroup => {
                    shapes.word("CS").line().line().word("0101000").line();
                }
                Kind::Compound => {
                    shapes.word("Co").line().line().word("0101000").line();
                }
                _ => unreachable!("not collected"),
            }
            for &(child, orientation, location) in children {
                shapes.reference(orientation, count - self.numbers[&child], location);
            }
            shapes.word("*").line().line();
        }
        shapes.reference(orientation_of(model, &root)?, count - self.numbers[&top], root_location).line();

        let header = VERSIONS.iter().find(|(_, v)| *v == self.version).map(|(h, _)| *h).unwrap_or(VERSIONS[2].0);
        let mut text = Text::default();
        text.0.push_str(header);
        text.line().word("Locations").word(self.locations.len()).line();
        for l in &self.locations {
            text.word(1).line();
            for row in l.rows() {
                text.reals(&row).line();
            }
        }
        text.word("Curve2ds").word(self.curve2_count).line();
        text.0.push_str(&self.curves2.0);
        text.word("Curves").word(self.curve_count).line();
        text.0.push_str(&self.curves.0);
        text.word("Polygon3D").word(0).line().word("PolygonOnTriangulations").word(0).line();
        text.word("Surfaces").word(self.surface_count).line();
        text.0.push_str(&self.surfaces.0);
        text.word("Triangulations").word(0).line().line();
        text.0.push_str(&shapes.0);
        Ok(text.0)
    }
}

impl Writer<'_, Bin> {
    /// The shape in OCCT's binary BRep format, version 3 (as `BinTools::Write` of OCCT 7.5
    /// writes it; later versions read it): its tables as the text format's, each number in
    /// its own width; no meshes.
    fn file(mut self, root: Ref) -> Result<Vec<u8>> {
        let top = Node::Entity(root.id);
        self.collect(top)?;
        let root_location = self.location(root.placement);
        let model = self.model;
        let mut uses = self.surfaces_and_uses()?;
        let mut shapes = Bin::default();
        let count = self.shapes.len();
        shapes.table("TShapes", count);
        let shape_list = std::mem::take(&mut self.shapes);
        for (node, children) in &shape_list {
            let kind = node.kind()?;
            shapes.byte(stream_code(kind));
            let flags = match kind {
                Kind::Vertex => {
                    // (No representations of the point on curves or surfaces.)
                    let vertex = model.vertex(node.id()?)?;
                    shapes.real(vertex.tolerance()).point(vertex.point()).byte(0);
                    "0101101"
                }
                Kind::Edge => {
                    let id: EdgeId = node.id()?;
                    let edge = model.edge(id)?;
                    let edge_uses = uses.remove(&id).unwrap_or_default();
                    let same_parameter = edge_uses.iter().all(|u| same_parameter(model, u.2));
                    let same_range = edge_uses.iter().all(|u| same_range(model, u.2));
                    shapes.real(edge.tolerance()).flag(same_parameter).flag(same_range).flag(edge.is_degenerate());
                    if let Some(curve) = edge.curve() {
                        let (first, last) = edge.range();
                        let c = self.add_curve(curve);
                        shapes.byte(1).count(c).count(0).real(first).real(last);
                    }
                    let mut done = vec![false; edge_uses.len()];
                    for i in 0..edge_uses.len() {
                        if done[i] {
                            continue;
                        }
                        let (face, orientation, edge_use) = edge_uses[i];
                        let surface = self.face_surfaces[&face];
                        let seam = seam_of(&edge_uses, &done, i);
                        let Some((pcurve, first, last)) = model.curve2_of(edge_use) else { continue };
                        match seam {
                            Some(j) => {
                                done[j] = true;
                                let Some((other, _, _)) = model.curve2_of(edge_uses[j].2) else { continue };
                                let (forward, reversed) = if orientation.is_reversed() { (other, pcurve.clone()) } else { (pcurve.clone(), other) };
                                let (c1, c2) = (self.add_curve2(&forward), self.add_curve2(&reversed));
                                // (Continuity across the seam: `GeomAbs_CN`.)
                                shapes.byte(3).count(c1).count(c2).byte(6).count(surface).count(0).real(first).real(last);
                                shapes.point(forward.point(first)).point(forward.point(last));
                            }
                            None => {
                                let c = self.add_curve2(&pcurve);
                                shapes.byte(2).count(c).count(surface).count(0).real(first).real(last);
                                shapes.point(pcurve.point(first)).point(pcurve.point(last));
                            }
                        }
                    }
                    shapes.byte(0);
                    if edge.is_closed() { "0101100" } else { "0101000" }
                }
                Kind::Wire => {
                    if wire_is_closed(model, *node)? { "0101100" } else { "0101000" }
                }
                Kind::Face => {
                    let face: FaceId = node.id()?;
                    let surface = self.face_surfaces[&face];
                    // (Natural restriction no; no triangulation, 1 (2 would be one).)
                    shapes.flag(false).real(model.face(face)?.tolerance()).count(surface).count(0).byte(1);
                    "0101000"
                }
                Kind::Shell => {
                    if shell_is_closed(model, *node)? { "0101100" } else { "0101000" }
                }
                Kind::Solid => "0100000",
                _ => "0101000",
            };
            shapes.flags(flags);
            for &(child, orientation, location) in children {
                shapes.reference(orientation, count - self.numbers[&child], location);
            }
            shapes.byte(b'*');
        }
        shapes.reference(orientation_of(model, &root)?, count - self.numbers[&top], root_location);

        let mut out = Bin::default();
        out.0.extend_from_slice(b"\nOpen CASCADE Topology V3 (c)\n");
        out.table("Locations", self.locations.len());
        for l in &self.locations {
            out.byte(1);
            for row in l.rows() {
                out.reals(&row);
            }
        }
        out.table("Curve2ds", self.curve2_count);
        out.0.extend_from_slice(&self.curves2.0);
        out.table("Curves", self.curve_count);
        out.0.extend_from_slice(&self.curves.0);
        out.table("Polygon3D", 0).table("PolygonOnTriangulations", 0);
        out.table("Surfaces", self.surface_count);
        out.0.extend_from_slice(&self.surfaces.0);
        out.table("Triangulations", 0);
        out.0.extend_from_slice(&shapes.0);
        Ok(out.0)
    }
}

/// The binary format's code of a kind of shape written.
fn stream_code(kind: Kind) -> u8 {
    match kind {
        Kind::Compound => 0,
        Kind::SolidGroup => 1,
        Kind::Solid => 2,
        Kind::Shell => 3,
        Kind::Face => 4,
        Kind::Wire => 5,
        Kind::Edge => 6,
        _ => 7,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// OCCT's binary BRep (BinTools), versions 3 and 4 (CadQuery 2.8's OCCT 7.9 writes 4):
    /// a box of 10 with a hole of radius 2 and its vertical edges rounded by 1, turned by 30°
    /// about z and moved to (1, 2, 3) by locations, and meshed (tables read past). Its
    /// volume and area are the box's less the corners' mouldings and the hole; its vertices
    /// farthest along x where the rounding leaves the side at (5, -4), turned: at
    /// 1 + 5 cos 30° + 4 sin 30°.
    #[test]
    fn reads_binary_files() {
        for data in [&include_bytes!("tests/filleted_box_v3.bin")[..], &include_bytes!("tests/filleted_box_v4.bin")[..]] {
            let mut model = Model::new();
            let solid = read_binary(&mut model, &mut &data[..]).unwrap();
            assert!(crate::validity::check(&model, solid).is_valid());
            let volume = crate::properties::volume(&model, solid);
            let area = crate::properties::area(&model, solid).mass;
            let pi = std::f64::consts::PI;
            let section = 100.0 - 4.0 * (1.0 - pi / 4.0) - 4.0 * pi;
            assert!((volume.mass - 10.0 * section).abs() < 1e-6, "{}", volume.mass);
            assert!((area - (2.0 * section + 10.0 * (32.0 + 6.0 * pi))).abs() < 1e-6, "{area}");
            assert!(volume.center_of_mass.distance(Point::new(1.0, 2.0, 3.0)) < 1e-6, "{:?}", volume.center_of_mass);
            let x = model.refs_below(&solid, Kind::Vertex).unwrap().iter().map(|v| model.placed_point(v).unwrap().x).fold(f64::MIN, f64::max);
            let (sin, cos) = 30f64.to_radians().sin_cos();
            assert!((x - (1.0 + 5.0 * cos + 4.0 * sin)).abs() < 1e-9, "{x}");
        }
    }

    /// A box 1 x 2 x 3 OCCT wrote unmeshed (version 4): each face's surface followed by 1, no
    /// triangulation.
    #[test]
    fn reads_binary_files_without_meshes() {
        let mut model = Model::new();
        let solid = read_binary(&mut model, &mut &include_bytes!("tests/box_unmeshed_v4.bin")[..]).unwrap();
        assert!(crate::validity::check(&model, solid).is_valid());
        assert!((crate::properties::volume(&model, solid).mass - 6.0).abs() < 1e-12);
    }

    /// The filleted box of `reads_binary_files`, written in the binary format and read back:
    /// the same volume, area and centre (its fillets' seams on two pcurves each).
    #[test]
    fn writes_binary_files_that_read_back() {
        let mut model = Model::new();
        let solid = read_binary(&mut model, &mut &include_bytes!("tests/filleted_box_v4.bin")[..]).unwrap();
        let mut bytes = Vec::new();
        write_binary(&model, solid, &mut bytes).unwrap();
        let mut other = Model::new();
        let back = read_binary(&mut other, &mut bytes.as_slice()).unwrap();
        assert!(crate::validity::check(&other, back).is_valid());
        let volume = crate::properties::volume(&other, back);
        assert!((volume.mass - 865.752220392).abs() < 1e-6, "{}", volume.mass);
        assert!((crate::properties::area(&other, back).mass - 681.646003294).abs() < 1e-6);
        assert!(volume.center_of_mass.distance(Point::new(1.0, 2.0, 3.0)) < 1e-6, "{:?}", volume.center_of_mass);
    }

    /// A line segment between two vertices, as OCCT writes it.
    #[test]
    fn reads_an_edge() {
        let text = "DBRep_DrawableShape\n\nCASCADE Topology V1, (c) Matra-Datavision\nLocations 1\n1\n\
            1 0 0 5\n0 1 0 0\n0 0 1 0\nCurve2ds 0\nCurves 1\n1 0 0 0 1 0 0 \nPolygon3D 0\n\
            PolygonOnTriangulations 0\nSurfaces 0\nTriangulations 0\n\nTShapes 3\n\
            Ve\n1e-07\n0 0 0\n0 0\n\n0101101\n*\n\
            Ve\n1e-07\n10 0 0\n0 0\n\n0101101\n*\n\
            Ed\n 1e-07 1 1 0\n1  1 0 0 10\n0\n\n0101000\n+3 0 -2 0 *\n\n+1 1 ";
        let mut model = Model::new();
        let edge = read(&mut model, &mut text.as_bytes()).unwrap();
        assert_eq!(edge.kind(), Kind::Edge);
        let (a, b) = model.ends(&edge).unwrap();
        assert_eq!(model.point(a).unwrap(), Point::ORIGIN);
        assert_eq!(model.point(b).unwrap(), Point::new(10.0, 0.0, 0.0));
        assert!(Point::ORIGIN.transformed(&edge.transform()).distance(Point::new(5.0, 0.0, 0.0)) < 1e-12);
    }
    /// Solids written and read back keep their volumes and stay valid (a cylinder has a
    /// seam; a compound child keeps its placement).
    #[test]
    fn writes_solids_that_read_back() {
        use crate::primitives::{Cuboid, Cylinder};
        let mut model = Model::new();
        let cuboid = Cuboid::new(1.0, 2.0, 3.0).build(&mut model).unwrap();
        let cylinder = Cylinder::new(1.0, 2.0).build(&mut model).unwrap();
        let moved = cylinder.placed(&Transform::translation(Vector::new(5.0, 0.0, 0.0)));
        let compound = Ref::to(model.add_compound(&[cuboid, moved]).unwrap());
        let mut bytes = Vec::new();
        write(&model, compound, &mut bytes, &WriteOptions::default()).unwrap();
        let mut other = Model::new();
        let back = read(&mut other, &mut bytes.as_slice()).unwrap();
        assert!(crate::validity::check(&other, back).is_valid());
        let volume = crate::properties::volume(&other, back);
        assert!((volume.mass - (6.0 + 2.0 * std::f64::consts::PI)).abs() < 1e-9, "{}", volume.mass);
        assert!(volume.center_of_mass.x > 2.0);
    }
}
