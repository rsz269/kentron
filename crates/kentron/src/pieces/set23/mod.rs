//! Frames of a sweep steered by a guide curve, how a guide is made to run with its path,
//! and the colour a STEP presentation style gives, written in a clean room from behavioural
//! requirements (2026-12-22).

mod colour;
mod measure;
mod rail;
mod steer;
mod vector;
#[cfg(test)]
mod guide_tests;
#[cfg(test)]
mod colour_tests;

pub type P3 = [f64; 3];

// ---------------------------------------------------------------------------------------
// G. Frames steered by a guide
// ---------------------------------------------------------------------------------------

/// A parametric curve.
pub trait Path {
    /// The parameter range `(first, last)`, `first < last`, both finite.
    fn range(&self) -> (f64, f64);
    /// Point, first and second derivatives at `t` within the range.
    fn d2(&self, t: f64) -> (P3, P3, P3);
    /// The parameters strictly inside the range where the curve's tangent may jump (where
    /// it is only C0), increasing; empty for a smooth curve.
    fn corners(&self) -> Vec<f64>;
    /// Whether the curve ends where it starts.
    fn closed(&self) -> bool;
}

/// How spine points are matched with guide points.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Matching {
    /// By reduced arc length: the spine pieces' shares of the spine's length are matched
    /// with the same shares of the guide's length, in order; within a piece, the guide
    /// point at the same share of the piece's share as the spine point's arc length from
    /// the piece's start is of the piece's length.
    Curvilinear,
    /// By planes: the guide point on the plane through the spine point square to the
    /// spine's tangent there.
    Plane,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GuideError {
    /// A plane square to the spine misses the guide (Plane matching).
    Missed,
    /// The guide point lies on the spine's tangent line (no normal), or the spine has no
    /// tangent there.
    Degenerate,
}

/// What G1 keeps between calls (your own fields).
pub struct GuideLaw {
    law: steer::Law,
}

impl GuideLaw {
    /// G1a. The law along the spine `pieces` (in order, each running forward over its range,
    /// each piece's end at the next one's start) towards `guide`, matched by `matching`.
    ///
    /// For Plane matching the guide point followed along each piece is chosen so that it
    /// moves continuously with the spine point: at the start of the first piece, the meeting
    /// of the plane with the guide nearest the spine point; then, along the pieces, the
    /// meeting continuing the one followed so far (at a piece's start, from the previous
    /// piece's end). Guide parameters stay within the guide's range (a closed guide is
    /// followed round past its end). Where, somewhere along a piece, no meeting continues
    /// (the plane leaves the guide), the law is still made, `missed()` is true and `frame`
    /// fails with `Missed` there.
    pub(crate) fn new(pieces: &[&dyn Path], guide: &dyn Path, matching: Matching) -> GuideLaw {
        GuideLaw { law: steer::Law::new(pieces, guide, matching) }
    }

    /// G1b. Whether a plane square to the spine misses the guide somewhere (Plane matching).
    pub(crate) fn missed(&self) -> bool {
        self.law.missed()
    }

    /// G1c. The frame at fraction `s` (in `[0, 1]`) of piece `k`'s parameter range, the same
    /// `pieces` and `guide` passed again: `(tangent, normal)`, both unit, square to each
    /// other. The tangent is the spine's unit tangent there (at a corner inside the piece,
    /// that of the stretch after it; at the piece's end, that of the stretch before it;
    /// where the derivative vanishes, the limit of the unit tangent from inside the
    /// stretch); the normal points from the spine point towards the matched guide point:
    /// the part of `guide point − spine point` square to the tangent, made unit. Accurate
    /// to about 1e-9 (the guide point located to the guide's parameter resolution); fast
    /// enough for some hundreds of calls per sweep in well under a millisecond each.
    pub(crate) fn frame(&self, pieces: &[&dyn Path], guide: &dyn Path, k: usize, s: f64) -> Result<(P3, P3), GuideError> {
        self.law.frame(pieces, guide, k, s)
    }
}

/// How the guide is to be made to run with the spine (G2).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Opening {
    /// Keep the guide as it is.
    Keep,
    /// Run the guide the other way.
    Reverse,
    /// Open the closed guide at its point nearest `at`, running from there in the
    /// direction closer to `direction`.
    OpenAt { at: P3, direction: P3 },
}

/// G2. What makes a guide run beside its spine from the spine's start on, the way the spine
/// sets out (`spine_tangent`, not zero). Where a guide lies as well either way, it is kept.
pub(crate) fn opening(spine_closed: bool, spine_start: P3, spine_tangent: P3, guide_closed: bool, guide_start: P3, guide_end: P3) -> Opening {
    if guide_closed {
        return Opening::OpenAt { at: spine_start, direction: spine_tangent };
    }
    if spine_closed {
        return Opening::Keep;
    }
    let from_start = vector::norm(vector::sub(guide_start, spine_start));
    let from_end = vector::norm(vector::sub(guide_end, spine_start));
    // A difference of the order of rounding is a tie.
    if from_end < from_start * (1.0 - 1e-12) {
        Opening::Reverse
    } else {
        Opening::Keep
    }
}

// ---------------------------------------------------------------------------------------
// C. The colour of a STEP presentation style
// ---------------------------------------------------------------------------------------

/// A STEP attribute value (ISO 10303-21).
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Integer(i64),
    Real(f64),
    String(String),
    /// `.NAME.`, without the dots (booleans are T and F).
    Enumeration(String),
    /// `#n`.
    Reference(usize),
    List(Vec<Value>),
    /// `$`, `*`, or anything else.
    Unset,
}

/// The entities of a STEP file.
pub trait Entities {
    /// The attributes of entity `id`'s part of type `type_name` (upper case, as in the
    /// file: a complex entity has several parts; a simple one its single type), in the
    /// order the schema lists them, supertypes' first; None where `id` is no such entity.
    fn record(&self, id: usize, type_name: &str) -> Option<Vec<Value>>;
}

/// C1. The colour `assignments` give (each a reference to a presentation style assignment,
/// whose styles list is its first attribute), as RGB in [0, 1] with an opacity in [0, 1]:
/// of the styles, in order, the first that gives one wins: a surface style usage (its side
/// style's elements): the fill area's colour, with a rendering's colour, where there is
/// one, over it and the rendering's transparency (`1 − transparency` the opacity; else 1);
/// else the boundary's curve colour; a curve style's colour. A colour is a COLOUR_RGB
/// (red, green, blue after its name) or a pre-defined colour by name (DRAUGHTING_PRE_DEFINED_
/// COLOUR: red, green, blue, yellow, magenta, cyan, black, white, as in AP214's recommended
/// practice). None where no such colour is found (other styles, unknown names).
pub(crate) fn style_colour(entities: &dyn Entities, assignments: &[Value]) -> Option<[f64; 4]> {
    colour::of_styles(entities, assignments)
}
