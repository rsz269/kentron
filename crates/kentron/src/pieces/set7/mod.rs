//! Loft sections made alike, STEP context entities and degenerate edges missing at poles,
//! written in a clean room from behavioural requirements (2026-12-21).

mod strand;
#[cfg(test)]
mod tests;

use strand::Strand;

pub type P3 = [f64; 3];
pub type P2 = [f64; 2];

// ---------------------------------------------------------------------------------------
// B-spline curves (given)
// ---------------------------------------------------------------------------------------

/// A clamped (open) B-spline curve, polynomial or rational.
///
/// - `degree` p ≥ 1; `knots` strictly increasing, with `multiplicities` (each between 1 and
///   p, the first and last exactly p + 1); the number of poles is Σ multiplicities − p − 1.
/// - `weights`: `None` (polynomial) or one positive weight per pole (the curve is then
///   Σ wᵢ Nᵢ Pᵢ / Σ wᵢ Nᵢ).
/// - The curve runs over `knots[0] ..= knots[last]`.
#[derive(Clone, Debug, PartialEq)]
pub struct BSpline {
    pub degree: usize,
    pub poles: Vec<P3>,
    pub weights: Option<Vec<f64>>,
    pub knots: Vec<f64>,
    pub multiplicities: Vec<usize>,
}

impl BSpline {
    /// The knots repeated by multiplicity.
    pub fn flat_knots(&self) -> Vec<f64> {
        self.knots.iter().zip(&self.multiplicities).flat_map(|(&k, &m)| std::iter::repeat_n(k, m)).collect()
    }

    /// The point at `t` (clamped into the range), straight from the definition of the basis
    /// functions (slow; for tests and checks).
    pub fn point(&self, t: f64) -> P3 {
        let flat = self.flat_knots();
        let (lo, hi) = (self.knots[0], *self.knots.last().unwrap());
        let t = t.clamp(lo, hi);
        let n = self.poles.len();
        let p = self.degree;
        // Basis functions of degree 0 .. p by the defining recursion, on the half-open spans
        // (the last span closed).
        let mut basis: Vec<f64> = (0..flat.len() - 1)
            .map(|i| {
                let inside = flat[i] <= t && t < flat[i + 1];
                let last_span = t == hi && flat[i] < flat[i + 1] && flat[i + 1] == hi;
                if inside || last_span { 1.0 } else { 0.0 }
            })
            .collect();
        for d in 1..=p {
            let mut next = vec![0.0; flat.len() - 1 - d];
            for (i, slot) in next.iter_mut().enumerate() {
                let left = if flat[i + d] > flat[i] { (t - flat[i]) / (flat[i + d] - flat[i]) * basis[i] } else { 0.0 };
                let right = if flat[i + d + 1] > flat[i + 1] { (flat[i + d + 1] - t) / (flat[i + d + 1] - flat[i + 1]) * basis[i + 1] } else { 0.0 };
                *slot = left + right;
            }
            basis = next;
        }
        let mut sum = [0.0; 3];
        let mut total = 0.0;
        for i in 0..n {
            let w = self.weights.as_ref().map_or(1.0, |w| w[i]);
            for (x, s) in sum.iter_mut().enumerate() {
                *s += basis[i] * w * self.poles[i][x];
            }
            total += basis[i] * w;
        }
        sum.map(|s| s / total)
    }
}

// ---------------------------------------------------------------------------------------
// V. Loft sections made alike
// ---------------------------------------------------------------------------------------

/// V1. The stretch of `curve` from parameter `first` to `last` exactly, as a B-spline over
/// [0, 1] running from the point at `first` (at 0) to that at `last` (at 1): reversed where
/// `first > last`, its parameter mapped linearly. The same curve point for point (to
/// rounding). `None` where `first` and `last` are equal or not both within the curve's
/// range.
pub fn stretch(curve: &BSpline, first: f64, last: f64) -> Option<BSpline> {
    let (lo, hi) = (*curve.knots.first()?, *curve.knots.last()?);
    let within = |t: f64| lo <= t && t <= hi;
    if first == last || !within(first) || !within(last) {
        return None;
    }
    let mut part = Strand::of(curve).cut(first.min(last), first.max(last));
    part.onto_unit(first, last);
    Some(part.curve(curve.weights.is_some()))
}

/// One edge of a section wire.
pub struct Piece<'a> {
    /// True where the edge's curve is itself a B-spline or Bézier curve (not a line, conic
    /// or other curve).
    pub spline_kind: bool,
    /// The edge's exact B-spline form where the kernel has one, with the parameters of the
    /// edge's start and end on it (`first > last` where the edge runs against it).
    pub form: Option<(BSpline, f64, f64)>,
    /// The edge's point at fraction `s` (0 at its start, 1 at its end).
    pub at: &'a dyn Fn(f64) -> P3,
    /// True where the edge is a straight segment.
    pub straight: bool,
}

/// A loft section: a wire of edges in order (closed or not), or a single point.
pub enum Section<'a> {
    Wire(Vec<Piece<'a>>),
    Point(P3),
}

/// The wire sections among `sections`.
fn wires<'s, 'a>(sections: &'s [Section<'a>]) -> impl Iterator<Item = &'s Vec<Piece<'a>>> {
    sections.iter().filter_map(|s| match s {
        Section::Wire(pieces) => Some(pieces),
        Section::Point(_) => None,
    })
}

/// V2. Loft sections made alike. Every wire section has the same number of edges, `edges`
/// (≥ 1), and edge `i` of one section is lofted to edge `i` of the next.
///
/// Where some section has an edge of `spline_kind` and every wire section's every edge has a
/// `form`: per section its edges as B-splines over [0, 1] (`None` for a point section), each
/// edge as its exact stretch (V1), then, edge index by edge index, the curves of all wire
/// sections made to share one degree (the greatest among them, others raised exactly), one
/// knot vector (every knot of any of them, at the greatest multiplicity it has in any), and
/// rationality (if one is rational all are; a polynomial curve gets unit weights). Each
/// curve stays the same curve (to rounding). `None` otherwise.
pub fn made_alike(sections: &[Section], edges: usize) -> Option<Vec<Option<Vec<BSpline>>>> {
    if !wires(sections).flatten().any(|piece| piece.spline_kind) {
        return None;
    }
    // Every edge's stretch first: a single one missing decides.
    let mut stretches: Vec<Vec<BSpline>> = Vec::new();
    for wire in wires(sections) {
        stretches.push(wire.iter().map(|piece| piece.form.as_ref().and_then(edge_stretch)).collect::<Option<_>>()?);
    }
    let mut made: Vec<Vec<BSpline>> = stretches.iter().map(|_| Vec::with_capacity(edges)).collect();
    for i in 0..edges {
        let rational = stretches.iter().any(|wire| wire[i].weights.is_some());
        let mut strands: Vec<Strand> = stretches.iter().map(|wire| Strand::of(&wire[i])).collect();
        strand::align(&mut strands);
        for ((strand, wire), out) in strands.iter().zip(&stretches).zip(&mut made) {
            let mut curve = strand.curve(wire[i].weights.is_some());
            if rational && curve.weights.is_none() {
                curve.weights = Some(vec![1.0; curve.poles.len()]);
            }
            out.push(curve);
        }
    }
    let mut made = made.into_iter();
    Some(
        sections
            .iter()
            .map(|s| match s {
                Section::Wire(_) => made.next(),
                Section::Point(_) => None,
            })
            .collect(),
    )
}

/// The stretch of an edge's form; ends outside the curve's range by no more than rounding
/// are taken as the range's ends.
fn edge_stretch(form: &(BSpline, f64, f64)) -> Option<BSpline> {
    let (curve, first, last) = form;
    let (lo, hi) = (*curve.knots.first()?, *curve.knots.last()?);
    let slack = 1e-12 * (hi - lo);
    let settle = |t: f64| {
        if t < lo && lo - t <= slack {
            lo
        } else if t > hi && t - hi <= slack {
            hi
        } else {
            t
        }
    };
    stretch(curve, settle(*first), settle(*last))
}

fn minus(a: P3, b: P3) -> P3 {
    std::array::from_fn(|x| a[x] - b[x])
}

fn length(a: P3) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}

// ---------------------------------------------------------------------------------------
// W. STEP files
// ---------------------------------------------------------------------------------------

/// W1. The context entities of a STEP file written to the AP214 schema
/// (`AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }`, ISO 10303-214): the application context,
/// its application protocol definition, the product context and the product definition
/// context, each as one entity instance in ISO 10303-21 syntax (`NAME(args)`, references to
/// other instances as `#n`), added through `add`, which stores the instance and returns its
/// number `n`. Returns the numbers of the application context, the product context and the
/// product definition context (in that order), for the products written afterwards.
/// Values as the standard's recommended practice has them for a mechanical design part.
pub fn contexts(add: &mut dyn FnMut(String) -> usize) -> (usize, usize, usize) {
    let application = add("APPLICATION_CONTEXT('core data for automotive mechanical design processes')".to_string());
    add(format!("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2001,#{application})"));
    let product = add(format!("PRODUCT_CONTEXT('',#{application},'mechanical')"));
    let definition = add(format!("PRODUCT_DEFINITION_CONTEXT('part definition',#{application},'design')"));
    (application, product, definition)
}

/// A surface, as far as W2 needs it.
pub trait SurfaceAt {
    /// The point at parameters `(u, v)`.
    fn point(&self, uv: P2) -> P3;
    /// `S_u` and `S_v` at `(u, v)`.
    fn derivatives(&self, uv: P2) -> (P3, P3);
    /// The periods in u and v (`None` where not periodic).
    fn periods(&self) -> (Option<f64>, Option<f64>);
}

/// W2. Where a loop read from a file needs a degenerate edge at a pole.
///
/// `uses[k] = (start, end)`: the parameter points where the loop's k-th edge use starts and
/// ends, in the loop's direction; the loop is closed (after the last use comes the first).
/// Files leave out the degenerate edges at a surface's singular points (a cone's apex, a
/// sphere's pole), so a use may end at such a point and the next start at the same point
/// in space but elsewhere in the parameters.
///
/// Return `(k, from, to)` for each `k` where use `k`'s end and use `k + 1`'s start (wrapping
/// round) are such a gap: the two parameter points map to the same point in space (within
/// `tolerance`), are not the same in the parameters (beyond `parameter_tolerance`, after
/// taking away whole periods), and the surface is singular there (`S_u` or `S_v` shorter
/// than `tolerance`, or the two parallel). `from` is use `k`'s end, `to` the next one's
/// start moved by whole periods to lie nearest it. Increasing `k`.
pub fn pole_gaps(uses: &[(P2, P2)], surface: &dyn SurfaceAt, tolerance: f64, parameter_tolerance: f64) -> Vec<(usize, P2, P2)> {
    let (period_u, period_v) = surface.periods();
    let mut gaps = Vec::new();
    for (k, &(_, from)) in uses.iter().enumerate() {
        let start = uses[(k + 1) % uses.len()].0;
        let to = [nearest_turn(start[0], from[0], period_u), nearest_turn(start[1], from[1], period_v)];
        let apart = (to[0] - from[0]).hypot(to[1] - from[1]) > parameter_tolerance;
        if apart
            && length(minus(surface.point(from), surface.point(start))) <= tolerance
            && singular(surface, from, tolerance)
            && singular(surface, start, tolerance)
        {
            gaps.push((k, from, to));
        }
    }
    gaps
}

/// `x` moved by whole periods to lie nearest `target`.
fn nearest_turn(x: f64, target: f64, period: Option<f64>) -> f64 {
    match period {
        Some(t) if t > 0.0 && t.is_finite() => x + ((target - x) / t).round() * t,
        _ => x,
    }
}

/// The sine of the angle below which two derivatives count as parallel.
const PARALLEL: f64 = 1e-7;

/// Whether the surface has no normal at `uv`: a derivative vanishes or the two are parallel.
fn singular(surface: &dyn SurfaceAt, uv: P2, tolerance: f64) -> bool {
    let (su, sv) = surface.derivatives(uv);
    let (lu, lv) = (length(su), length(sv));
    if lu < tolerance || lv < tolerance || lu == 0.0 || lv == 0.0 {
        return true;
    }
    let (a, b) = (su.map(|x| x / lu), sv.map(|x| x / lv));
    let cross = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    length(cross) <= PARALLEL
}
