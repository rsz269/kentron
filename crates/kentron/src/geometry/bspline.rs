//! B-spline (NURBS) curves (2D and 3D) and surfaces.
//!
//! A B-spline is given by its degree, poles, optional weights, and a knot vector stored as
//! distinct increasing knots with multiplicities. Indices (poles, knots) start at 0. A
//! periodic B-spline wraps around: its pole and knot lists describe one period.

use crate::error::{Error, Result};
use crate::math::{
    AffineTransform, AffineTransformable, Point, Point2, Transform, Transform2, Transformable,
    Transformable2,
};

use super::control::ControlPoint;
use super::{Continuity, ParametricCurve};

/// A B-spline curve. The type parameter is the point type: [`Point`] (3D, the default) or
/// [`Point2`] ([`BSplineCurve2`](super::curve2::BSplineCurve2)).
#[derive(Debug, Clone, PartialEq)]
pub struct BSplineCurve<P = Point> {
    degree: usize,
    poles: Vec<P>,
    weights: Option<Vec<f64>>,
    knots: Vec<f64>,
    multiplicities: Vec<usize>,
    periodic: bool,
    /// The knots repeated by multiplicity, kept for evaluation.
    flat: Vec<f64>,
    /// The curve as Bézier segments, for evaluating it (reset when it changes).
    segments: super::patches::SegmentCache,
}

/// `acc[k] += scale * v[k]` for 4-component homogeneous coordinates, using NEON (aarch64) or
/// SSE2 (x86_64) without FMA so rounding matches scalar arithmetic bit-for-bit.
#[inline(always)]
fn mul_add4(acc: &mut [f64; 4], scale: f64, v: &[f64; 4]) {
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is mandatory on all aarch64 targets.
        unsafe {
            use std::arch::aarch64::*;
            let s = vdupq_n_f64(scale);
            let a0 = vld1q_f64(acc.as_ptr());
            let a1 = vld1q_f64(acc.as_ptr().add(2));
            let v0 = vld1q_f64(v.as_ptr());
            let v1 = vld1q_f64(v.as_ptr().add(2));
            vst1q_f64(acc.as_mut_ptr(), vaddq_f64(a0, vmulq_f64(s, v0)));
            vst1q_f64(acc.as_mut_ptr().add(2), vaddq_f64(a1, vmulq_f64(s, v1)));
        }
        return;
    }
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY: SSE2 is mandatory on all x86_64 targets.
        unsafe {
            use std::arch::x86_64::*;
            let s = _mm_set1_pd(scale);
            let a0 = _mm_loadu_pd(acc.as_ptr());
            let a1 = _mm_loadu_pd(acc.as_ptr().add(2));
            let v0 = _mm_loadu_pd(v.as_ptr());
            let v1 = _mm_loadu_pd(v.as_ptr().add(2));
            _mm_storeu_pd(acc.as_mut_ptr(), _mm_add_pd(a0, _mm_mul_pd(s, v0)));
            _mm_storeu_pd(acc.as_mut_ptr().add(2), _mm_add_pd(a1, _mm_mul_pd(s, v1)));
        }
        return;
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    for k in 0..4 {
        acc[k] += scale * v[k];
    }
}

/// The knots repeated by multiplicity.
/// Flat knot `index` (counting each knot by its multiplicity), without spelling them out.
fn flat_knot(kv: &KnotVector, index: usize) -> f64 {
    let mut seen = 0;
    for (&k, &m) in kv.knots.iter().zip(&kv.multiplicities) {
        seen += m;
        if index < seen {
            return k;
        }
    }
    kv.knots[kv.knots.len() - 1]
}

fn flatten(knots: &[f64], multiplicities: &[usize]) -> Vec<f64> {
    knots.iter().zip(multiplicities).flat_map(|(&k, &m)| std::iter::repeat(k).take(m)).collect()
}

/// For reversing a periodic B-spline of `n` poles, degree `p` and end multiplicity `m0`:
/// the old index of new pole `j` (the one whose basis function has the reflected support).
fn reversed_pole(n: usize, p: usize, m0: usize) -> impl Fn(usize) -> usize {
    move |j| (2 * n + p - j - m0) % n
}

/// The flat knots of a periodic curve over one period, extended by whole periods on both
/// sides so that the `n` poles, repeated cyclically (pole `i mod n`), make an ordinary
/// B-spline of `n + degree` poles valid over the period.
pub(crate) fn periodic_flatten(knots: &[f64], multiplicities: &[usize], degree: usize) -> Vec<f64> {
    let period = knots[knots.len() - 1] - knots[0];
    // One period's knots (the last knot is the first of the next period).
    let one: Vec<f64> = flatten(&knots[..knots.len() - 1], &multiplicities[..multiplicities.len() - 1]);
    let n = one.len();
    let at = |j: isize| -> f64 {
        let (q, r) = (j.div_euclid(n as isize), j.rem_euclid(n as isize));
        one[r as usize] + q as f64 * period
    };
    // Index 0 of `one` (the first copy of the first knot) sits at position
    // `degree + 1 - m0`, so that position `degree` holds the last copy of the first knot.
    let shift = (degree + 1 - multiplicities[0]) as isize;
    (0..(n + 2 * degree + 1) as isize).map(|i| at(i - shift)).collect()
}

impl<P: ControlPoint> BSplineCurve<P> {


    /// The largest supported degree.
    pub const MAX_DEGREE: usize = 25;

    /// A non-periodic polynomial B-spline. Panics on inconsistent data (see
    /// [`BSplineCurve::try_new`]).
    pub fn new(poles: Vec<P>, knots: Vec<f64>, multiplicities: Vec<usize>, degree: usize) -> Self {
        Self::try_new(poles, knots, multiplicities, degree).expect("invalid B-spline curve")
    }

    /// Fails unless `1 <= degree <= MAX_DEGREE`, knots are strictly increasing,
    /// multiplicities are at most `degree` inside and `degree + 1` at the ends, and the
    /// pole count is `sum(multiplicities) - degree - 1`.
    pub fn try_new(
        poles: Vec<P>,
        knots: Vec<f64>,
        multiplicities: Vec<usize>,
        degree: usize,
    ) -> Result<Self> {
        let invalid = |msg: String| Err(Error::InvalidInput(msg));
        if !(1..=Self::MAX_DEGREE).contains(&degree) {
            return invalid(format!("B-spline degree {degree} out of range"));
        }
        if knots.len() < 2 || knots.len() != multiplicities.len() {
            return invalid("a B-spline needs at least two knots, each with a multiplicity".into());
        }
        if knots.windows(2).any(|w| !(w[0] < w[1])) {
            return invalid("B-spline knots must be strictly increasing".into());
        }
        let last = multiplicities.len() - 1;
        let bad_multiplicity = multiplicities.iter().enumerate().any(|(i, &m)| {
            let max = if i == 0 || i == last { degree + 1 } else { degree };
            m == 0 || m > max
        });
        if bad_multiplicity {
            return invalid(format!("invalid B-spline multiplicities {multiplicities:?} for degree {degree}"));
        }
        let total: usize = multiplicities.iter().sum();
        if total < degree + 2 || poles.len() != total - degree - 1 {
            return invalid(format!("a B-spline of degree {degree} with these knots needs {} poles, got {}", total.saturating_sub(degree + 1), poles.len()));
        }
        let flat = flatten(&knots, &multiplicities);
        Ok(Self { degree, poles, weights: None, knots, multiplicities, periodic: false, flat, segments: Default::default() })
    }

    /// A periodic polynomial B-spline: the pole count is `sum(multiplicities)` minus the
    /// last knot's multiplicity, and the curve wraps from the last pole to the first.
    pub fn new_periodic(poles: Vec<P>, knots: Vec<f64>, multiplicities: Vec<usize>, degree: usize) -> Self {
        Self::try_new_periodic(poles, knots, multiplicities, degree).expect("invalid periodic B-spline curve")
    }

    pub fn try_new_periodic(
        poles: Vec<P>,
        knots: Vec<f64>,
        multiplicities: Vec<usize>,
        degree: usize,
    ) -> Result<Self> {
        let invalid = |msg: String| Err(Error::InvalidInput(msg));
        if !(1..=Self::MAX_DEGREE).contains(&degree) {
            return invalid(format!("B-spline degree {degree} out of range"));
        }
        if knots.len() < 2 || knots.len() != multiplicities.len() {
            return invalid("a B-spline needs at least two knots, each with a multiplicity".into());
        }
        if knots.windows(2).any(|w| !(w[0] < w[1])) {
            return invalid("B-spline knots must be strictly increasing".into());
        }
        let last = multiplicities.len() - 1;
        if multiplicities.iter().any(|&m| m == 0 || m > degree) || multiplicities[0] != multiplicities[last] {
            return invalid(format!("invalid periodic B-spline multiplicities {multiplicities:?} for degree {degree}"));
        }
        let count: usize = multiplicities[..last].iter().sum();
        if poles.len() != count || count < 2 {
            return invalid(format!("a periodic B-spline with these knots needs {count} poles, got {}", poles.len()));
        }
        let flat = periodic_flatten(&knots, &multiplicities, degree);
        Ok(Self { degree, poles, weights: None, knots, multiplicities, periodic: true, flat, segments: Default::default() })
    }

    /// Makes the curve rational with the given weights. Panics unless there is one
    /// positive weight per pole.
    pub fn with_weights(mut self, weights: Vec<f64>) -> Self {
        assert!(
            weights.len() == self.poles.len() && weights.iter().all(|&w| w > 0.0),
            "invalid B-spline weights"
        );
        self.weights = Some(weights);
        self.segments = Default::default();
        self
    }

    pub fn degree(&self) -> usize {
        self.degree
    }

    pub fn poles(&self) -> &[P] {
        &self.poles
    }

    pub fn pole(&self, i: usize) -> P {
        self.poles[i]
    }

    pub fn weights(&self) -> Option<&[f64]> {
        self.weights.as_deref()
    }

    /// The weight of pole `i` (1 for a polynomial curve).
    pub fn weight(&self, i: usize) -> f64 {
        self.weights.as_ref().map_or(1.0, |w| w[i])
    }

    pub fn is_rational(&self) -> bool {
        self.weights.is_some()
    }

    /// The distinct knots, increasing.
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    pub fn knot(&self, i: usize) -> f64 {
        self.knots[i]
    }

    pub fn multiplicities(&self) -> &[usize] {
        &self.multiplicities
    }

    pub fn multiplicity(&self, i: usize) -> usize {
        self.multiplicities[i]
    }

    /// The knots repeated by multiplicity (the "flat" knot vector).
    pub fn flat_knots(&self) -> Vec<f64> {
        self.flat.clone()
    }

    /// The flat knots evaluation uses (extended by a period on both sides for a periodic
    /// curve).
    fn evaluation_knots(&self) -> &[f64] {
        &self.flat
    }

    /// Derivatives of orders `0..=order` at `t`, as coordinates: outside the parameter
    /// range those of the end spans' polynomials, wrapped round for a periodic curve.
    fn derivatives(&self, t: f64, order: usize) -> Vec<[f64; 3]> {
        self.derivatives_on(t, order, None)
    }

    /// [`Self::derivatives`] on the polynomial of the span of the flat knots starting at
    /// index `span` where given.
    fn derivatives_on(&self, t: f64, order: usize, span: Option<usize>) -> Vec<[f64; 3]> {
        let poles: Vec<[f64; 3]> = self.poles.iter().map(|p| p.coords()).collect();
        crate::pieces::set5::bspline_derivatives(&self.clean_room_view(&poles), t, order, span)
    }

    /// The curve as the clean-room evaluator takes it, over pole coordinates `poles`.
    fn clean_room_view<'a>(&'a self, poles: &'a [[f64; 3]]) -> crate::pieces::set5::BSpline<'a> {
        crate::pieces::set5::BSpline { degree: self.degree, poles, weights: self.weights.as_deref(), flat: self.evaluation_knots(), periodic: self.periodic }
    }

    /// [`Self::derivatives`] of orders up to 3, on the stack (degrees below `N`): the same
    /// steps, so the same values.
    fn derivatives_fixed<const N: usize>(&self, t: f64, order: usize) -> [[f64; 3]; 4] {
        // (The pole coordinates are gathered on the heap here; the evaluation itself does
        // not allocate.)
        let poles: Vec<[f64; 3]> = self.poles.iter().map(|p| p.coords()).collect();
        crate::pieces::set5::bspline_derivatives_upto3::<N>(&self.clean_room_view(&poles), t, order)
    }

    /// [`Self::derivatives`] of orders up to 3, without allocating where the degree allows.
    fn derivatives_upto3(&self, t: f64, order: usize) -> [[f64; 3]; 4] {
        match self.degree {
            0..=3 => self.derivatives_fixed::<4>(t, order),
            4..=8 => self.derivatives_fixed::<9>(t, order),
            9..=25 => self.derivatives_fixed::<26>(t, order),
            _ => {
                let mut out = [[0.0; 3]; 4];
                for (k, d) in self.derivatives(t, order).into_iter().enumerate() {
                    out[k] = d;
                }
                out
            }
        }
    }

    /// Derivatives of orders `0..=order` (at most 2) as [`Self::derivatives`] gives them, on
    /// the stack.
    fn fast_derivatives<const N: usize>(&self, t: f64, order: usize) -> [[f64; 3]; 3] {
        let flat = self.evaluation_knots();
        let p = self.degree;
        let poles = self.poles.len();
        let n = if self.periodic { poles + p } else { poles };
        let (lo, hi) = (flat[p], flat[n]);
        let t = if self.periodic && !(lo..=hi).contains(&t) { lo + (t - lo).rem_euclid(hi - lo) } else { t };
        let span = (flat[..n].partition_point(|&k| k <= t)).saturating_sub(1).clamp(p, n - 1);
        let basis = if order >= 2 {
            basis_to_second::<N>(flat, 0, span, t, p)
        } else {
            let (b, d) = basis_and_first::<N>(flat, 0, span, t, p, order >= 1);
            [b, d, [0.0; N]]
        };
        if self.weights.is_none() {
            let mut out = [[0.0f64; 3]; 3];
            if self.periodic {
                for j in 0..=p {
                    let i = (span - p + j) % poles;
                    let c = self.poles[i].coords();
                    for k in 0..=order {
                        let f = basis[k][j];
                        out[k][0] += f * c[0];
                        out[k][1] += f * c[1];
                        out[k][2] += f * c[2];
                    }
                }
            } else {
                let start = span - p;
                for j in 0..=p {
                    let c = self.poles[start + j].coords();
                    for k in 0..=order {
                        let f = basis[k][j];
                        out[k][0] += f * c[0];
                        out[k][1] += f * c[1];
                        out[k][2] += f * c[2];
                    }
                }
            }
            return out;
        }
        let mut homogeneous = [[0.0f64; 4]; 3];
        for j in 0..=p {
            let i = if self.periodic { (span - p + j) % poles } else { span - p + j };
            let w = self.weight(i);
            let c = self.poles[i].coords();
            let h = [w * c[0], w * c[1], w * c[2], w];
            for k in 0..=order {
                mul_add4(&mut homogeneous[k], basis[k][j], &h);
            }
        }
        let inv_w = 1.0 / homogeneous[0][3];
        let mut out = [[0.0f64; 3]; 3];
        for d in 0..3 {
            out[0][d] = homogeneous[0][d] * inv_w;
        }
        if order >= 1 {
            for d in 0..3 {
                out[1][d] = (homogeneous[1][d] - homogeneous[1][3] * out[0][d]) * inv_w;
            }
        }
        if order >= 2 {
            for d in 0..3 {
                out[2][d] = (homogeneous[2][d] - 2.0 * homogeneous[1][3] * out[1][d] - homogeneous[2][3] * out[0][d]) * inv_w;
            }
        }
        out
    }

    /// [`Self::fast_derivatives`] with arrays sized for the degree (they are zeroed on every
    /// evaluation); `None` beyond the largest degree. From the Bézier segments where there
    /// are.
    fn fast_derivatives_by_degree(&self, t: f64, order: usize) -> Option<[[f64; 3]; 3]> {
        if let Some(d) = self.segments().and_then(|s| s.evaluate(t, order)) {
            return Some(d);
        }
        Some(match self.degree {
            0..=3 => self.fast_derivatives::<4>(t, order),
            4..=8 => self.fast_derivatives::<9>(t, order),
            9..=25 => self.fast_derivatives::<26>(t, order),
            _ => return None,
        })
    }

    /// The curve as Bézier segments (made on first use); `None` for one with too many.
    fn segments(&self) -> Option<&super::patches::Segments> {
        self.segments.get(|| {
            let p = self.degree;
            let count = self.flat.len() - p - 1;
            let n = self.poles.len();
            // (A periodic curve's poles repeat cyclically.)
            let points: Vec<[f64; 4]> = (0..count)
                .map(|i| {
                    let w = self.weight(i % n);
                    let c = self.poles[i % n].coords();
                    [w * c[0], w * c[1], w * c[2], w]
                })
                .collect();
            super::patches::Segments::new(&self.flat, p, &points, self.periodic)
        })
    }

    /// The poles as homogeneous rows `w·x, w·y, w·z, w`.
    fn rows(&self) -> Vec<Vec<f64>> {
        (0..self.poles.len())
            .map(|i| {
                let (w, c) = (self.weight(i), self.poles[i].coords());
                vec![w * c[0], w * c[1], w * c[2], w]
            })
            .collect()
    }

    /// Poles and weights (`None` unless `rational`) from homogeneous rows.
    fn from_rows(rows: &[Vec<f64>], rational: bool) -> (Vec<P>, Option<Vec<f64>>) {
        let poles = rows.iter().map(|r| P::from_coords([r[0] / r[3], r[1] / r[3], r[2] / r[3]])).collect();
        (poles, rational.then(|| rows.iter().map(|r| r[3]).collect()))
    }

    /// The (non-periodic) curve as a [`Spline`](super::knots::Spline); a periodic one
    /// unrolled over its period.
    pub(crate) fn spline(&self) -> super::knots::Spline {
        match self.periodic {
            true => {
                let (lo, hi) = (self.knots[0], self.knots[self.knots.len() - 1]);
                self.periodic_form().unroll(lo, hi)
            }
            false => super::knots::Spline { degree: self.degree, flat: self.flat.clone(), poles: self.rows() },
        }
    }

    fn periodic_form(&self) -> super::knots::Periodic {
        super::knots::Periodic {
            degree: self.degree,
            knots: self.knots.clone(),
            multiplicities: self.multiplicities.clone(),
            poles: self.rows(),
        }
    }

    /// Becomes the non-periodic curve of `spline`.
    pub(crate) fn set_spline(&mut self, spline: super::knots::Spline) {
        let (knots, multiplicities) = super::knots::group(&spline.flat);
        let (poles, weights) = Self::from_rows(&spline.poles, self.is_rational());
        *self = Self { degree: spline.degree, poles, weights, knots, multiplicities, periodic: false, flat: spline.flat, segments: Default::default() };
    }

    /// Becomes the periodic curve of `periodic`.
    fn set_periodic_form(&mut self, periodic: super::knots::Periodic) {
        let (poles, weights) = Self::from_rows(&periodic.poles, self.is_rational());
        let flat = periodic_flatten(&periodic.knots, &periodic.multiplicities, periodic.degree);
        *self = Self {
            degree: periodic.degree,
            poles,
            weights,
            knots: periodic.knots,
            multiplicities: periodic.multiplicities,
            periodic: true,
            flat,
            segments: Default::default(),
        };
    }

    /// `u` moved onto a knot within the parametric tolerance of it.
    fn snapped(&self, u: f64) -> f64 {
        self.knots.iter().copied().find(|k| (k - u).abs() <= crate::tolerance::PARAMETRIC).unwrap_or(u)
    }

    /// The same curve, non-periodic and clamped (end knots of full multiplicity).
    pub(crate) fn clamped(&self) -> Self {
        let mut spline = self.spline();
        let (lo, hi) = spline.domain();
        spline.segment(lo, hi);
        let mut out = self.clone();
        out.set_spline(spline);
        out
    }

    /// This clamped curve followed by `next` (clamped, of the same degree, starting where
    /// this one ends): `next`'s parameters continue this one's, the junction is one pole
    /// (the mean of the two) with a knot of multiplicity `degree`.
    pub(crate) fn joined(&self, next: &Self) -> Self {
        let p = self.degree;
        let rational = self.is_rational() || next.is_rational();
        let (a, mut b) = (self.rows(), next.rows());
        // Weights scaled so that the junction poles weigh the same (the curve is unchanged).
        let scale = a[a.len() - 1][3] / b[0][3];
        for row in &mut b {
            row.iter_mut().for_each(|x| *x *= scale);
        }
        let junction: Vec<f64> = a[a.len() - 1].iter().zip(&b[0]).map(|(x, y)| 0.5 * (x + y)).collect();
        let mut rows: Vec<Vec<f64>> = a[..a.len() - 1].to_vec();
        rows.push(junction);
        rows.extend_from_slice(&b[1..]);
        let shift = self.knots[self.knots.len() - 1] - next.knots[0];
        let mut flat: Vec<f64> = self.flat[..self.flat.len() - 1].to_vec();
        flat.extend(next.flat[p + 1..].iter().map(|k| k + shift));
        let mut out = self.clone();
        out.weights = rational.then(|| vec![1.0; rows.len()]);
        out.set_spline(super::knots::Spline { degree: p, flat, poles: rows });
        if !rational {
            out.weights = None;
        }
        out
    }

    pub fn set_pole(&mut self, i: usize, p: P) {
        self.poles[i] = p;
        self.segments = Default::default();
    }

    /// Sets the weight of pole `i`, making the curve rational. Panics if `weight <= 0`.
    pub fn set_weight(&mut self, i: usize, weight: f64) {
        assert!(weight > 0.0, "non-positive weight {weight}");
        let n = self.poles.len();
        self.weights.get_or_insert_with(|| vec![1.0; n])[i] = weight;
        self.segments = Default::default();
    }

    /// Moves knot `i` to `value`; panics if that breaks the knots' increasing order.
    pub fn set_knot(&mut self, i: usize, value: f64) {
        let last = self.knots.len() - 1;
        assert!(
            (i == 0 || self.knots[i - 1] < value) && (i == last || value < self.knots[i + 1]),
            "knot {i} moved to {value} would break the knots' order"
        );
        self.knots[i] = value;
        self.flat = match self.periodic {
            true => periodic_flatten(&self.knots, &self.multiplicities, self.degree),
            false => flatten(&self.knots, &self.multiplicities),
        };
        self.segments = Default::default();
    }

    /// Raises the degree without changing the shape.
    pub fn increase_degree(&mut self, degree: usize) {
        if degree <= self.degree {
            return;
        }
        assert!(degree <= Self::MAX_DEGREE, "B-spline degree {degree} out of range");
        let periodic = self.periodic;
        let mut spline = self.spline();
        let (lo, hi) = spline.domain();
        spline.segment(lo, hi);
        spline.elevate(degree - self.degree);
        self.set_spline(spline);
        if periodic {
            self.set_periodic();
        }
    }

    /// Inserts knot `u` with multiplicity `multiplicity` (or raises an existing knot's
    /// multiplicity to it), without changing the shape.
    pub fn insert_knot(&mut self, u: f64, multiplicity: usize) {
        let u = self.snapped(u);
        let current = self.knots.iter().position(|&k| k == u).map_or(0, |i| self.multiplicities[i]);
        let multiplicity = multiplicity.min(self.degree);
        if multiplicity <= current {
            return;
        }
        if self.periodic {
            let mut periodic = self.periodic_form();
            for _ in current..multiplicity {
                periodic.insert_once(u);
            }
            self.set_periodic_form(periodic);
        } else {
            let mut spline = self.spline();
            spline.insert(u, multiplicity - current);
            self.set_spline(spline);
        }
    }

    /// Inserts several `(knot, multiplicity)` pairs.
    pub fn insert_knots(&mut self, knots: &[(f64, usize)]) {
        for &(u, multiplicity) in knots {
            self.insert_knot(u, multiplicity);
        }
    }

    /// Restricts the curve to `[u1, u2]`, keeping the parametrization.
    pub fn segment(&mut self, u1: f64, u2: f64) {
        assert!(u1 < u2, "segment [{u1}, {u2}] is empty");
        let (u1, u2) = (self.snapped(u1), self.snapped(u2));
        let mut spline = match self.periodic {
            true => self.periodic_form().unroll(u1, u2),
            false => self.spline(),
        };
        let (lo, hi) = spline.domain();
        spline.segment(u1.max(lo), u2.min(hi));
        self.set_spline(spline);
    }

    /// Makes a periodic curve non-periodic, without changing its shape.
    pub fn set_not_periodic(&mut self) {
        if self.periodic {
            let mut spline = self.spline();
            let (lo, hi) = spline.domain();
            spline.segment(lo, hi);
            self.set_spline(spline);
        }
    }

    /// Makes a closed curve periodic.
    ///
    /// The ends' multiplicities become the degree (the curve stays the same); panics unless
    /// the curve is clamped and its end poles (and weights) coincide.
    pub fn set_periodic(&mut self) {
        if self.periodic {
            return;
        }
        let (p, last, n) = (self.degree, self.knots.len() - 1, self.poles.len());
        assert!(
            self.multiplicities[0] == p + 1 && self.multiplicities[last] == p + 1,
            "only a clamped B-spline can be made periodic"
        );
        let rows = self.rows();
        let gap = rows[0].iter().zip(&rows[n - 1]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(gap <= crate::tolerance::LINEAR, "only a closed B-spline can be made periodic");
        let mut multiplicities = self.multiplicities.clone();
        multiplicities[0] = p;
        multiplicities[last] = p;
        let periodic = super::knots::Periodic { degree: p, knots: self.knots.clone(), multiplicities, poles: rows[..n - 1].to_vec() };
        self.set_periodic_form(periodic);
    }

    /// For a periodic curve: makes knot `i` the start of the parameter range.
    pub fn set_origin(&mut self, i: usize) {
        assert!(self.periodic, "only a periodic B-spline has an origin to move");
        let last = self.knots.len() - 1;
        if i == 0 || i == last {
            return;
        }
        let period = self.knots[last] - self.knots[0];
        let (m0, mi) = (self.multiplicities[0], self.multiplicities[i]);
        // Pole j of the new origin is old pole j + (flat knots before knot i) + mi - m0.
        let before: usize = self.multiplicities[..i].iter().sum();
        let n = self.poles.len();
        let rotation = (before + mi + n - m0) % n;
        let mut knots: Vec<f64> = self.knots[i..].to_vec();
        knots.extend(self.knots[1..=i].iter().map(|k| k + period));
        let mut multiplicities: Vec<usize> = self.multiplicities[i..].to_vec();
        multiplicities.extend_from_slice(&self.multiplicities[1..=i]);
        let rows = self.rows();
        let poles = (0..n).map(|j| rows[(j + rotation) % n].clone()).collect();
        self.set_periodic_form(super::knots::Periodic { degree: self.degree, knots, multiplicities, poles });
    }

    /// The knots bounding `u`: `(i, i)` if `u` is knot `i` within `tolerance`, otherwise
    /// `(i, i + 1)` with `knot(i) < u < knot(i + 1)`.
    pub fn locate(&self, u: f64, tolerance: f64) -> (usize, usize) {
        if let Some(i) = self.knots.iter().position(|k| (k - u).abs() <= tolerance) {
            return (i, i);
        }
        let i = self.knots.partition_point(|&k| k < u);
        match i {
            0 => (0, 0),
            i if i == self.knots.len() => (i - 1, i - 1),
            i => (i - 1, i),
        }
    }

    /// The curve's piece between knots `from` and `to`, whose end polynomials extend it.
    fn local(&self, from: usize, to: usize) -> Self {
        let mut piece = self.clone();
        piece.segment(self.knots[from.min(to)], self.knots[from.max(to)]);
        piece
    }

    /// The derivatives of orders `0..=order` at `u` (as coordinates) of the polynomial of the
    /// span from knot `from` to the next (0-based), computed on the curve's own knots and
    /// poles, not on
    /// a segment of it. A periodic curve's by its segment.
    pub(crate) fn span_derivatives(&self, u: f64, from: usize, order: usize) -> Vec<[f64; 3]> {
        if self.periodic {
            let piece = self.local(from, from + 1);
            return piece.derivatives(u, order);
        }
        // (The flat knots repeat each knot its multiplicity: the span starting at knot
        // `from` starts at the last of its copies.)
        let span = self.multiplicities[..=from].iter().sum::<usize>() - 1;
        self.derivatives_on(u, order, Some(span))
    }

    /// True if both curves have the same degree, knots, multiplicities and periodicity,
    /// and poles (and weights) within `tolerance`.
    pub fn is_equal(&self, other: &Self, tolerance: f64) -> bool {
        let near = |a: [f64; 3], b: [f64; 3]| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt() <= tolerance;
        self.degree == other.degree
            && self.periodic == other.periodic
            && self.multiplicities == other.multiplicities
            && self.knots.len() == other.knots.len()
            && self.knots.iter().zip(&other.knots).all(|(a, b)| (a - b).abs() <= crate::tolerance::PARAMETRIC)
            && self.poles.len() == other.poles.len()
            && self.poles.iter().zip(&other.poles).all(|(a, b)| near(a.coords(), b.coords()))
            && (0..self.poles.len()).all(|i| (self.weight(i) - other.weight(i)).abs() <= crate::tolerance::PARAMETRIC)
    }
}

/// The non-zero basis functions of degree `p` on span `span` and their derivatives up to
/// `order`: `result[k][j]` is the `k`-th derivative of `N(span - p + j, p)` at `t` (The NURBS
/// Book, algorithm A2.3).

/// The span of `t` among `count` poles (as in a flat knot vector: the last flat knot <= t,
/// kept within [p, count - 1]) and the flat knots from `span - p + 1` to `span + p`, found
/// from the distinct knots and multiplicities without spelling the flat vector out, or by
/// bisection in the `flat` knots when given (for long knot vectors).
fn knot_window<const N: usize, const W: usize>(kv: &KnotVector, count: usize, t: f64, flat: Option<&[f64]>) -> ([f64; W], usize) {
    let p = kv.degree;
    if let Some(flat) = flat {
        let at_most = flat[..count.min(flat.len())].partition_point(|&k| k <= t);
        let span = at_most.saturating_sub(1).clamp(p, count - 1);
        let mut window = [0.0f64; W];
        let (lo, hi) = (span + 1 - p, (span + p).min(flat.len() - 1));
        window[..=hi - lo].copy_from_slice(&flat[lo..=hi]);
        return (window, span);
    }
    // How many of the first `count` flat knots are <= t.
    let mut at_most = 0;
    let mut seen = 0;
    for (&k, &m) in kv.knots.iter().zip(&kv.multiplicities) {
        if seen >= count || k > t {
            break;
        }
        at_most += m.min(count - seen);
        seen += m;
    }
    let span = at_most.saturating_sub(1).clamp(p, count - 1);
    let (lo, hi) = (span + 1 - p, span + p);
    let mut window = [0.0f64; W];
    let mut index = 0;
    for (&k, &m) in kv.knots.iter().zip(&kv.multiplicities) {
        let (from, to) = (index.max(lo), (index + m).min(hi + 1));
        for i in from..to {
            window[i - lo] = k;
        }
        index += m;
        if index > hi {
            break;
        }
    }
    (window, span)
}

/// The span of `t` among `count` poles, the non-zero basis functions of degree `p` there and
/// (with `derivatives`) their first derivatives (The NURBS Book, A2.2 and eq. 2.7), all on
/// the stack (arrays of `N`, `W = 2 N`, more than the degree); `None` for a higher degree.
fn fast_basis<const N: usize, const W: usize>(kv: &KnotVector, count: usize, t: f64, derivatives: bool, flat: Option<&[f64]>) -> Option<([f64; N], [f64; N], usize)> {
    if kv.degree >= N {
        return None;
    }
    let (window, span) = knot_window::<N, W>(kv, count, t, flat);
    let (n, d) = basis_and_first::<N>(&window, span + 1 - kv.degree, span, t, kv.degree, derivatives);
    Some((n, d, span))
}

/// The basis functions of degree `p` non-zero at `t` in `span` and (with `derivatives`) their
/// first derivatives.
pub(crate) fn basis_and_first<const N: usize>(flat: &[f64], offset: usize, span: usize, t: f64, p: usize, derivatives: bool) -> ([f64; N], [f64; N]) {
    crate::pieces::basis_and_first::<N>(flat, offset, span, t, p, derivatives)
}

/// The span of `t` and the non-zero basis functions there with their first and second
/// derivatives (The NURBS Book, A2.3), on the stack (as [`fast_basis`]); `None` for a
/// higher degree.
fn fast_basis_derivatives<const N: usize, const W: usize>(kv: &KnotVector, count: usize, t: f64, flat: Option<&[f64]>) -> Option<([[f64; N]; 3], usize)> {
    if kv.degree >= N {
        return None;
    }
    let (window, span) = knot_window::<N, W>(kv, count, t, flat);
    Some((basis_to_second::<N>(&window, span + 1 - kv.degree, span, t, kv.degree), span))
}

/// The basis functions of degree `p` non-zero at `t` in `span`, with their first and second
/// derivatives.
fn basis_to_second<const N: usize>(flat: &[f64], offset: usize, span: usize, t: f64, p: usize) -> [[f64; N]; 3] {
    crate::pieces::basis_to_second::<N>(flat, offset, span, t, p)
}

pub(crate) fn basis_derivatives(flat: &[f64], span: usize, t: f64, p: usize, order: usize) -> Vec<Vec<f64>> {
    crate::pieces::basis_derivatives(flat, span, t, p, order)
}

impl<P: ControlPoint> ParametricCurve for BSplineCurve<P> {
    type Point = P;
    type Vector = P::Vector;
    fn first_parameter(&self) -> f64 {
        if self.periodic { self.knots[0] } else { self.flat[self.degree] }
    }
    fn last_parameter(&self) -> f64 {
        if self.periodic {
            *self.knots.last().expect("knots")
        } else {
            self.flat[self.poles.len()]
        }
    }
    fn is_closed(&self) -> bool {
        let (a, b) = (self.point(self.first_parameter()).coords(), self.point(self.last_parameter()).coords());
        self.periodic || (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt() <= crate::tolerance::LINEAR
    }
    fn is_periodic(&self) -> bool {
        self.periodic
    }
    fn period(&self) -> Option<f64> {
        self.periodic.then(|| self.last_parameter() - self.first_parameter())
    }
    fn continuity(&self) -> Continuity {
        let n = self.multiplicities.len();
        let inner = self.multiplicities[1..n - 1].iter().copied().max().unwrap_or(0);
        match self.degree.saturating_sub(inner) {
            _ if inner == 0 => Continuity::CN,
            0 => Continuity::C0,
            1 => Continuity::C1,
            2 => Continuity::C2,
            _ => Continuity::C3,
        }
    }
    fn is_cn(&self, n: u32) -> bool {
        let m = self.multiplicities.len();
        let inner = self.multiplicities[1..m - 1].iter().copied().max().unwrap_or(0);
        inner == 0 || (self.degree - inner) as u32 >= n
    }
    fn point(&self, t: f64) -> P {
        if let Some(d) = self.fast_derivatives_by_degree(t, 0) {
            return P::from_coords(d[0]);
        }
        P::from_coords(self.derivatives(t, 0)[0])
    }
    fn d1(&self, t: f64) -> (P, P::Vector) {
        if let Some(d) = self.fast_derivatives_by_degree(t, 1) {
            return (P::from_coords(d[0]), P::vector_from_coords(d[1]));
        }
        let d = self.derivatives(t, 1);
        (P::from_coords(d[0]), P::vector_from_coords(d[1]))
    }
    fn d2(&self, t: f64) -> (P, P::Vector, P::Vector) {
        if let Some(d) = self.fast_derivatives_by_degree(t, 2) {
            return (P::from_coords(d[0]), P::vector_from_coords(d[1]), P::vector_from_coords(d[2]));
        }
        let d = self.derivatives(t, 2);
        (P::from_coords(d[0]), P::vector_from_coords(d[1]), P::vector_from_coords(d[2]))
    }
    fn d3(&self, t: f64) -> (P, P::Vector, P::Vector, P::Vector) {
        let d = self.derivatives_upto3(t, 3);
        (P::from_coords(d[0]), P::vector_from_coords(d[1]), P::vector_from_coords(d[2]), P::vector_from_coords(d[3]))
    }
    fn dn(&self, t: f64, n: u32) -> P::Vector {
        assert!(n > 0, "derivative of order 0");
        if n <= 3 {
            return P::vector_from_coords(self.derivatives_upto3(t, n as usize)[n as usize]);
        }
        P::vector_from_coords(self.derivatives(t, n as usize)[n as usize])
    }
    fn reversed_parameter(&self, t: f64) -> f64 {
        self.first_parameter() + self.last_parameter() - t
    }
    fn reverse(&mut self) {
        let (a, b) = (self.knots[0], *self.knots.last().expect("knots"));
        if self.periodic {
            let (n, p, m0) = (self.poles.len(), self.degree, self.multiplicities[0]);
            let old = reversed_pole(n, p, m0);
            self.knots = self.knots.iter().rev().map(|&k| a + b - k).collect();
            self.multiplicities.reverse();
            self.flat = periodic_flatten(&self.knots, &self.multiplicities, p);
            self.poles = (0..n).map(|j| self.poles[old(j)]).collect();
            if let Some(w) = &self.weights {
                self.weights = Some((0..n).map(|j| w[old(j)]).collect());
            }
            self.segments = Default::default();
            return;
        }
        self.knots = self.knots.iter().rev().map(|&k| a + b - k).collect();
        self.multiplicities.reverse();
        self.flat = flatten(&self.knots, &self.multiplicities);
        self.poles.reverse();
        self.segments = Default::default();
        if let Some(w) = &mut self.weights {
            w.reverse();
        }
    }
    fn breaks(&self) -> Vec<f64> {
        let last = self.knots.len() - 1;
        self.knots[1..last].to_vec()
    }
    fn resolution(&self, tolerance: f64) -> f64 {
        // The parameter step moving the curve by at most `tolerance`: tolerance over a bound
        // of the first derivative (degree times the largest pole step over its knot span).
        let flat = &self.flat;
        let p = self.degree;
        let mut bound: f64 = 0.0;
        for i in 0..self.poles.len().saturating_sub(1) {
            let (a, b) = (self.poles[i].coords(), self.poles[i + 1].coords());
            let step = (0..3).map(|k| (b[k] - a[k]).powi(2)).sum::<f64>().sqrt();
            let span = flat.get(i + p + 1).copied().unwrap_or(0.0) - flat.get(i + 1).copied().unwrap_or(0.0);
            if span > 0.0 {
                bound = bound.max(p as f64 * step / span);
            }
        }
        if bound > 0.0 { tolerance / bound } else { f64::INFINITY }
    }
}

// (The transformed curves and surfaces make their Bézier pieces again, from their own
// poles: the same however much of them was made before, which mapping them would not be,
// to the last bit.)

impl Transformable for BSplineCurve<Point> {
    fn transformed(&self, t: &Transform) -> Self {
        if *t == Transform::IDENTITY {
            return self.clone();
        }
        let moved = Self { poles: self.poles.iter().map(|p| p.transformed(t)).collect(), segments: Default::default(), ..self.clone() };
        // (A helix moved rigidly is a helix of the moved screw.)
        match self.helix().and_then(|h| h.transformed(t)) {
            Some(helix) => moved.with_helix(helix),
            None => moved,
        }
    }
}

impl BSplineCurve<Point> {
    /// The screw the curve is a helix of, where it is one (kept with its clones until it
    /// changes).
    pub(crate) fn helix(&self) -> Option<&super::screw_strip::Helix> {
        self.segments.shared().helix.get()
    }

    /// The curve, kept with the screw it is a helix of (which the caller vouches for: it lies
    /// on one point's path along it).
    pub(crate) fn with_helix(self, helix: super::screw_strip::Helix) -> Self {
        let _ = self.segments.shared().helix.set(helix);
        self
    }
}

impl Transformable2 for BSplineCurve<Point2> {
    fn transformed(&self, t: &Transform2) -> Self {
        if *t == Transform2::IDENTITY {
            return self.clone();
        }
        Self { poles: self.poles.iter().map(|p| p.transformed(t)).collect(), segments: Default::default(), ..self.clone() }
    }
}

impl AffineTransformable for BSplineCurve<Point> {
    fn affine_transformed(&self, t: &AffineTransform) -> Self {
        // Affine maps commute with (rational) B-spline evaluation: map the poles.
        Self { poles: self.poles.iter().map(|p| p.affine_transformed(t)).collect(), segments: Default::default(), ..self.clone() }
    }
}

/// The knot vector of one parameter direction of a [`BSplineSurface`].
#[derive(Debug, Clone, PartialEq)]
pub struct KnotVector {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub multiplicities: Vec<usize>,
    pub periodic: bool,
}

impl KnotVector {
    /// A non-periodic knot vector.
    pub fn new(knots: Vec<f64>, multiplicities: Vec<usize>, degree: usize) -> Self {
        Self { degree, knots, multiplicities, periodic: false }
    }

    /// A periodic knot vector.
    pub fn periodic(knots: Vec<f64>, multiplicities: Vec<usize>, degree: usize) -> Self {
        Self { degree, knots, multiplicities, periodic: true }
    }
}

/// A B-spline surface: poles `poles[i][j]` (`i` along u, `j` along v), optional weights, and
/// a knot vector per direction.
#[derive(Debug, Clone, PartialEq)]
pub struct BSplineSurface {
    /// (Shared by the surface's clones until one changes them: a long sweep's surfaces hold
    /// millions of poles, and a boolean operation clones its operands' surfaces many times.)
    poles: std::sync::Arc<Vec<Vec<Point>>>,
    weights: Option<std::sync::Arc<Vec<Vec<f64>>>>,
    u: KnotVector,
    v: KnotVector,
    /// The surface as Bézier patches, for evaluating it (reset when it changes).
    patches: super::patches::PatchCache,
    /// A periodic surface as a non-periodic one over one period, for evaluating it (reset
    /// when it changes).
    unrolled: super::patches::Shared<BSplineSurface>,
    /// The flat knot vectors along u and v, for finding spans by bisection on a surface
    /// with many knots (reset when it changes).
    flat_knots: super::patches::Shared<[Vec<f64>; 2]>,
    /// The flat knots, poles and weights as plain numbers, for the derivatives of any order
    /// (made on first use, reset when it changes).
    net: super::patches::Shared<Net>,
}

/// [`BSplineSurface`]'s data as the derivative piece takes it.
#[derive(Debug)]
struct Net {
    knots: [Vec<f64>; 2],
    poles: Vec<Vec<[f64; 3]>>,
    weights: Option<Vec<Vec<f64>>>,
}

impl BSplineSurface {
    pub const MAX_DEGREE: usize = 25;

    /// Panics on inconsistent data (see [`BSplineSurface::try_new`]).
    pub fn new(poles: Vec<Vec<Point>>, u: KnotVector, v: KnotVector) -> Self {
        Self::try_new(poles, u, v).expect("invalid B-spline surface")
    }

    /// Fails unless each knot vector is valid (as for [`BSplineCurve::try_new`]) and the
    /// pole grid has the matching size.
    pub fn try_new(poles: Vec<Vec<Point>>, u: KnotVector, v: KnotVector) -> Result<Self> {
        let invalid = |msg: String| Err(Error::InvalidInput(msg));
        for kv in [&u, &v] {
            let (p, knots, mults) = (kv.degree, &kv.knots, &kv.multiplicities);
            if kv.periodic {
                let last = mults.len().saturating_sub(1);
                if !(1..=Self::MAX_DEGREE).contains(&p) || knots.len() < 2 || knots.len() != mults.len() || knots.windows(2).any(|w| !(w[0] < w[1])) {
                    return invalid(format!("invalid periodic B-spline surface knot vector {kv:?}"));
                }
                if mults.iter().any(|&m| m == 0 || m > p) || mults[0] != mults[last] {
                    return invalid(format!("invalid periodic B-spline surface multiplicities {mults:?}"));
                }
                continue;
            }
            if !(1..=Self::MAX_DEGREE).contains(&p) || knots.len() < 2 || knots.len() != mults.len() {
                return invalid(format!("invalid B-spline surface knot vector {kv:?}"));
            }
            if knots.windows(2).any(|w| !(w[0] < w[1])) {
                return invalid("B-spline surface knots must be strictly increasing".into());
            }
            let last = mults.len() - 1;
            if mults.iter().enumerate().any(|(i, &m)| m == 0 || m > if i == 0 || i == last { p + 1 } else { p }) {
                return invalid(format!("invalid B-spline surface multiplicities {mults:?}"));
            }
        }
        let count = |kv: &KnotVector| match kv.periodic {
            true => kv.multiplicities[..kv.multiplicities.len() - 1].iter().sum::<usize>(),
            false => kv.multiplicities.iter().sum::<usize>().saturating_sub(kv.degree + 1),
        };
        if poles.len() != count(&u) || poles.iter().any(|row| row.len() != count(&v)) {
            return invalid(format!("a B-spline surface with these knots needs {} x {} poles", count(&u), count(&v)));
        }
        Ok(Self { poles: std::sync::Arc::new(poles), weights: None, u, v, patches: Default::default(), unrolled: Default::default(), flat_knots: Default::default(), net: Default::default() })
    }

    /// What identifies this surface and its unchanged clones (for caches keyed by surface).
    pub(crate) fn id(&self) -> super::SurfaceId {
        self.patches.id()
    }

    /// What the surface's clones share (until it changes).
    pub(crate) fn shared(&self) -> &super::patches::SurfaceShared {
        self.patches.shared()
    }

    /// The segment and screw the surface was swept from, where it is such a strip (kept with
    /// its clones until it changes).
    pub(crate) fn screw_strip(&self) -> Option<&super::screw_strip::ScrewStrip> {
        self.shared().screw.get()
    }

    /// The surface, kept with the segment and screw it was swept from (which the caller
    /// vouches for: it lies on the strip they make, at the same parameters).
    pub(crate) fn with_screw_strip(self, strip: super::screw_strip::ScrewStrip) -> Self {
        let _ = self.shared().screw.set(strip);
        self
    }

    /// A lower bound on the distance from `p` to the surface, by the boxes of its Bézier
    /// patches' control points (with positive weights, each patch lies in their convex hull);
    /// `None` where the weights are not all positive, on a periodic surface, and where the
    /// patches are more than `most` (their boxes scanned costing more than the bound spares).
    pub(crate) fn distance_at_least(&self, p: Point, most: usize) -> Option<f64> {
        use super::parametric::ParametricSurface;
        if self.is_u_periodic() || self.is_v_periodic() {
            return None;
        }
        let patches = self.patches()?;
        if patches.count() > most {
            return None;
        }
        patches.distance_at_least(p)
    }

    /// The surface as Bézier patches (made on first use); `None` for one with too many.
    fn patches(&self) -> Option<&super::patches::Patches> {
        self.patches.get(|| {
            let net: Vec<Vec<[f64; 4]>> = self
                .poles
                .iter()
                .enumerate()
                .map(|(i, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(j, p)| {
                            let w = self.weights.as_ref().map_or(1.0, |w| w[i][j]);
                            [w * p.x, w * p.y, w * p.z, w]
                        })
                        .collect()
                })
                .collect();
            super::patches::Patches::new(&self.u, &self.v, &net)
        })
    }

    /// The points and first derivatives at `(u, v)` for each `u` of `us` (best ascending),
    /// at once: bit for bit [`ParametricSurface::d1`] at each, for less work.
    pub fn d1_along_u(&self, us: &[f64], v: f64) -> Vec<(Point, crate::math::Vector, crate::math::Vector)> {
        use super::ParametricSurface;
        if let Some(s) = self.unrolled() {
            let wrapped: Vec<f64> = us.iter().map(|&u| self.wrapped(u, v).0).collect();
            return s.d1_along_u(&wrapped, self.wrapped(us.first().copied().unwrap_or(0.0), v).1);
        }
        let mut found = Vec::new();
        if !self.patches().is_some_and(|p| p.evaluate_along_u(us, v, 1, &mut found)) {
            return us.iter().map(|&u| self.d1(u, v)).collect();
        }
        us.iter().zip(found).map(|(&u, d)| d.map_or_else(|| self.d1(u, v), |d| (d.point, d.du, d.dv))).collect()
    }

    /// The points at `(u, v)` for each `u` of `us` (best ascending), bit for bit
    /// [`ParametricSurface::point`] at each.
    pub fn points_along_u(&self, us: &[f64], v: f64) -> Vec<Point> {
        use super::ParametricSurface;
        if let Some(s) = self.unrolled() {
            let wrapped: Vec<f64> = us.iter().map(|&u| self.wrapped(u, v).0).collect();
            return s.points_along_u(&wrapped, self.wrapped(us.first().copied().unwrap_or(0.0), v).1);
        }
        let mut found = Vec::new();
        if !self.patches().is_some_and(|p| p.evaluate_along_u(us, v, 0, &mut found)) {
            return us.iter().map(|&u| self.point(u, v)).collect();
        }
        us.iter().zip(found).map(|(&u, d)| d.map_or_else(|| self.point(u, v), |d| d.point)).collect()
    }

    /// How far (radians, to first order) the normal at `(u, v)` turns at most when every pole
    /// is off by `error` in length: small where the poles lie far apart, large where they
    /// crowd. Infinite where the surface has no normal there.
    pub(crate) fn normal_error(&self, u: f64, v: f64, error: f64) -> f64 {
        let (nu, nv) = (self.poles.len(), self.poles[0].len());
        let span = |kv: &KnotVector, count: usize, t: f64| {
            let flat: Vec<f64> = kv.knots.iter().zip(&kv.multiplicities).flat_map(|(&k, &m)| std::iter::repeat_n(k, m)).collect();
            let span = flat[..count].partition_point(|&k| k <= t).saturating_sub(1).clamp(kv.degree, count - 1);
            (basis_derivatives(&flat, span, t, kv.degree, 1), span - kv.degree)
        };
        let ((bu, i0), (bv, j0)) = (span(&self.u, nu, u), span(&self.v, nv, v));
        // Each active pole's share in the point, and its derivatives along u and v (before the
        // division by the weights' sum).
        let mut shares = Vec::with_capacity(bu[0].len() * bv[0].len());
        let mut sums = [0.0f64; 3];
        for i in 0..bu[0].len() {
            for j in 0..bv[0].len() {
                let w = self.weight(i0 + i, j0 + j);
                let share = [w * bu[0][i] * bv[0][j], w * bu[1][i] * bv[0][j], w * bu[0][i] * bv[1][j]];
                (0..3).for_each(|k| sums[k] += share[k]);
                shares.push(share);
            }
        }
        // How much the derivative along u (1) or v (2) moves with the poles.
        let gain = |k: usize| shares.iter().map(|s| ((s[k] - s[0] * sums[k] / sums[0]) / sums[0]).abs()).sum::<f64>();
        let (_, a, b) = crate::geometry::ParametricSurface::d1(self, u, v);
        let across = a.cross(b).length();
        if across > 0.0 { error * (gain(1) * b.length() + gain(2) * a.length()) / across } else { f64::INFINITY }
    }

    /// The flat knot vectors, kept for surfaces with many knots (where scanning the knots
    /// for a span would cost more than evaluating).
    fn flat_knots(&self) -> Option<&[Vec<f64>; 2]> {
        let flat = |kv: &KnotVector| -> Vec<f64> { kv.knots.iter().zip(&kv.multiplicities).flat_map(|(&k, &m)| std::iter::repeat_n(k, m)).collect() };
        self.flat_knots.get(|| (self.u.knots.len() + self.v.knots.len() > 64).then(|| [flat(&self.u), flat(&self.v)]))
    }

    /// The point and derivatives up to `order` from the Bézier patches.
    fn patch_derivatives(&self, u: f64, v: f64, order: usize) -> Option<super::patches::Derivatives> {
        self.patches()?.evaluate(u, v, order)
    }

    /// [`Self::fast_d1`] with arrays sized for the degrees (they are zeroed on every
    /// evaluation).
    fn fast_d1_by_degree(&self, u: f64, v: f64, derivatives: bool) -> Option<(Point, crate::math::Vector, crate::math::Vector)> {
        match self.u.degree.max(self.v.degree) {
            0..=3 => self.fast_d1::<4, 8>(u, v, derivatives),
            4..=8 => self.fast_d1::<9, 18>(u, v, derivatives),
            9..=25 => self.fast_d1::<26, 52>(u, v, derivatives),
            _ => None,
        }
    }

    /// [`Self::fast_d2`] with arrays sized for the degrees.
    fn fast_d2_by_degree(&self, u: f64, v: f64) -> Option<crate::geometry::SurfaceD2> {
        match self.u.degree.max(self.v.degree) {
            0..=3 => self.fast_d2::<4, 8>(u, v),
            4..=8 => self.fast_d2::<9, 18>(u, v),
            9..=25 => self.fast_d2::<26, 52>(u, v),
            _ => None,
        }
    }

    /// The point and first derivatives at `(u, v)` without allocating (the frequent case):
    /// basis functions in fixed arrays from the flat knots gathered on the stack. `None` for
    /// knot vectors too long for the buffer.
    fn fast_d1<const N: usize, const W: usize>(&self, u: f64, v: f64, derivatives: bool) -> Option<(Point, crate::math::Vector, crate::math::Vector)> {
        let (nu, nv) = (self.poles.len(), self.poles[0].len());
        let flat = self.flat_knots();
        let (bu, du, su) = fast_basis::<N, W>(&self.u, nu, u, derivatives, flat.map(|f| &f[0][..]))?;
        let (bv, dv, sv) = fast_basis::<N, W>(&self.v, nv, v, derivatives, flat.map(|f| &f[1][..]))?;
        let (pu, pv) = (self.u.degree, self.v.degree);
        let j0 = sv - pv;
        if let Some(ref weights_all) = self.weights {
            let (mut a, mut au, mut av) = ([0.0f64; 4], [0.0f64; 4], [0.0f64; 4]);
            for i in 0..=pu {
                let row = &self.poles[su - pu + i];
                let weights = &weights_all[su - pu + i];
                let (mut r0, mut r1) = ([0.0f64; 4], [0.0f64; 4]);
                for j in 0..=pv {
                    let jj = j0 + j;
                    let w = weights[jj];
                    let pt = row[jj];
                    let h = [w * pt.x, w * pt.y, w * pt.z, w];
                    mul_add4(&mut r0, bv[j], &h);
                    if derivatives {
                        mul_add4(&mut r1, dv[j], &h);
                    }
                }
                mul_add4(&mut a, bu[i], &r0);
                if derivatives {
                    mul_add4(&mut au, du[i], &r0);
                    mul_add4(&mut av, bu[i], &r1);
                }
            }
            let inv_w = 1.0 / a[3];
            let p = [a[0] * inv_w, a[1] * inv_w, a[2] * inv_w];
            let point = Point::new(p[0], p[1], p[2]);
            if !derivatives {
                return Some((point, crate::math::Vector::new(0.0, 0.0, 0.0), crate::math::Vector::new(0.0, 0.0, 0.0)));
            }
            let along = |d: [f64; 4]| crate::math::Vector::new((d[0] - d[3] * p[0]) * inv_w, (d[1] - d[3] * p[1]) * inv_w, (d[2] - d[3] * p[2]) * inv_w);
            Some((point, along(au), along(av)))
        } else {
            let (mut a, mut au, mut av) = ([0.0f64; 3], [0.0f64; 3], [0.0f64; 3]);
            for i in 0..=pu {
                let row = &self.poles[su - pu + i];
                let (mut r0, mut r1) = ([0.0f64; 3], [0.0f64; 3]);
                for j in 0..=pv {
                    let pt = row[j0 + j];
                    let b = bv[j];
                    r0[0] += b * pt.x;
                    r0[1] += b * pt.y;
                    r0[2] += b * pt.z;
                    if derivatives {
                        let d = dv[j];
                        r1[0] += d * pt.x;
                        r1[1] += d * pt.y;
                        r1[2] += d * pt.z;
                    }
                }
                let bi = bu[i];
                a[0] += bi * r0[0];
                a[1] += bi * r0[1];
                a[2] += bi * r0[2];
                if derivatives {
                    let di = du[i];
                    au[0] += di * r0[0];
                    au[1] += di * r0[1];
                    au[2] += di * r0[2];
                    av[0] += bi * r1[0];
                    av[1] += bi * r1[1];
                    av[2] += bi * r1[2];
                }
            }
            Some((Point::new(a[0], a[1], a[2]), crate::math::Vector::new(au[0], au[1], au[2]), crate::math::Vector::new(av[0], av[1], av[2])))
        }
    }

    /// [`Self::fast_d1`] with the second derivatives.
    fn fast_d2<const N: usize, const W: usize>(&self, u: f64, v: f64) -> Option<crate::geometry::SurfaceD2> {
        let (nu, nv) = (self.poles.len(), self.poles[0].len());
        let flat = self.flat_knots();
        let (bu, su) = fast_basis_derivatives::<N, W>(&self.u, nu, u, flat.map(|f| &f[0][..]))?;
        let (bv, sv) = fast_basis_derivatives::<N, W>(&self.v, nv, v, flat.map(|f| &f[1][..]))?;
        let (pu, pv) = (self.u.degree, self.v.degree);
        let j0 = sv - pv;
        let vector = |c: [f64; 3]| crate::math::Vector::new(c[0], c[1], c[2]);
        if let Some(ref weights_all) = self.weights {
            let mut a = [[[0.0f64; 4]; 3]; 3];
            for i in 0..=pu {
                let row = &self.poles[su - pu + i];
                let weights = &weights_all[su - pu + i];
                let mut rv = [[0.0f64; 4]; 3];
                for j in 0..=pv {
                    let jj = j0 + j;
                    let w = weights[jj];
                    let pt = row[jj];
                    let h = [w * pt.x, w * pt.y, w * pt.z, w];
                    for l in 0..3 {
                        mul_add4(&mut rv[l], bv[l][j], &h);
                    }
                }
                for (k, l) in [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2), (1, 1)] {
                    mul_add4(&mut a[k][l], bu[k][i], &rv[l]);
                }
            }
            let inv_w = 1.0 / a[0][0][3];
            let s = [a[0][0][0] * inv_w, a[0][0][1] * inv_w, a[0][0][2] * inv_w];
            let first = |k: usize, l: usize| std::array::from_fn::<f64, 3, _>(|c| (a[k][l][c] - a[k][l][3] * s[c]) * inv_w);
            let (s_u, s_v) = (first(1, 0), first(0, 1));
            let s_uu: [f64; 3] = std::array::from_fn(|c| (a[2][0][c] - 2.0 * a[1][0][3] * s_u[c] - a[2][0][3] * s[c]) * inv_w);
            let s_vv: [f64; 3] = std::array::from_fn(|c| (a[0][2][c] - 2.0 * a[0][1][3] * s_v[c] - a[0][2][3] * s[c]) * inv_w);
            let s_uv: [f64; 3] = std::array::from_fn(|c| (a[1][1][c] - a[1][0][3] * s_v[c] - a[0][1][3] * s_u[c] - a[1][1][3] * s[c]) * inv_w);
            Some(crate::geometry::SurfaceD2 {
                point: Point::new(s[0], s[1], s[2]),
                du: vector(s_u),
                dv: vector(s_v),
                duu: vector(s_uu),
                dvv: vector(s_vv),
                duv: vector(s_uv),
            })
        } else {
            let mut a = [[[0.0f64; 3]; 3]; 3];
            for i in 0..=pu {
                let row = &self.poles[su - pu + i];
                let mut rv = [[0.0f64; 3]; 3];
                for j in 0..=pv {
                    let pt = row[j0 + j];
                    for l in 0..3 {
                        let b = bv[l][j];
                        rv[l][0] += b * pt.x;
                        rv[l][1] += b * pt.y;
                        rv[l][2] += b * pt.z;
                    }
                }
                for (k, l) in [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2), (1, 1)] {
                    let b = bu[k][i];
                    a[k][l][0] += b * rv[l][0];
                    a[k][l][1] += b * rv[l][1];
                    a[k][l][2] += b * rv[l][2];
                }
            }
            Some(crate::geometry::SurfaceD2 {
                point: Point::new(a[0][0][0], a[0][0][1], a[0][0][2]),
                du: vector(a[1][0]),
                dv: vector(a[0][1]),
                duu: vector(a[2][0]),
                dvv: vector(a[0][2]),
                duv: vector(a[1][1]),
            })
        }
    }

    /// Derivatives `S(k, l)` for `k <= ku`, `l <= kv` at `(u, v)` (outside the bounds,
    /// those of the end spans' polynomials), as coordinates.
    fn derivatives(&self, u: f64, v: f64, ku: usize, kv: usize) -> Vec<Vec<[f64; 3]>> {
        self.derivatives_to(u, v, ku, kv, ku + kv)
    }

    /// [`Self::derivatives_to`] of orders up to 3 in all, on the stack (degrees below `N`;
    /// `W` holding a span's `2N` knots): the same sums in the same order, so the same values.
    fn fast_d3<const N: usize, const W: usize>(&self, u: f64, v: f64) -> [[[f64; 3]; 4]; 4] {
        let g = self.derivatives_to(u, v, 3, 3, 3);
        let mut d = [[[0.0; 3]; 4]; 4];
        for (k, row) in g.iter().enumerate().take(4) {
            for (l, value) in row.iter().enumerate().take(4 - k) {
                d[k][l] = *value;
            }
        }
        d
    }

    /// [`Self::derivatives`] of orders `k + l <= total` only (the others left zero).
    fn derivatives_to(&self, u: f64, v: f64, ku: usize, kv: usize, total: usize) -> Vec<Vec<[f64; 3]>> {
        if let Some(s) = self.unrolled() {
            let (u, v) = self.wrapped(u, v);
            return s.derivatives_to(u, v, ku, kv, total);
        }
        let net = self.net.get(|| {
            let flat = |kv: &KnotVector| -> Vec<f64> { kv.knots.iter().zip(&kv.multiplicities).flat_map(|(&k, &m)| std::iter::repeat_n(k, m)).collect() };
            Some(Net {
                knots: [flat(&self.u), flat(&self.v)],
                poles: self.poles.iter().map(|row| row.iter().map(|p| [p.x, p.y, p.z]).collect()).collect(),
                weights: self.weights.as_ref().map(|w| w.as_ref().clone()),
            })
        });
        let net = net.expect("net");
        crate::pieces::set18::surface_derivatives(&net.knots[0], &net.knots[1], self.u.degree, self.v.degree, &net.poles, net.weights.as_deref(), u, v, ku, kv, total)
    }

    /// Makes the surface rational. Panics unless the weights match the poles and are
    /// positive.
    pub fn with_weights(mut self, weights: Vec<Vec<f64>>) -> Self {
        assert!(
            weights.len() == self.poles.len()
                && weights.iter().all(|row| row.len() == self.poles[0].len())
                && weights.iter().flatten().all(|&w| w > 0.0),
            "invalid B-spline surface weights"
        );
        self.weights = Some(std::sync::Arc::new(weights));
        self.patches = Default::default();
        self.flat_knots = Default::default();
        self.net = Default::default();
        self.unrolled = Default::default();
        self
    }

    pub fn u_degree(&self) -> usize {
        self.u.degree
    }

    /// Whether the surface is straight along u, its normal keeping its direction along each
    /// line of constant v: of degree 1 along u (not periodic), the weights the same along u,
    /// and each row of poles the one before moved (a cylinder's) or scaled by a positive
    /// factor about one point (a cone's), to a billionth of the net's size. (Along u, the
    /// integrands of the mass properties then have degree 3 at most.)
    pub(crate) fn straight_along_u(&self) -> bool {
        if self.u.degree != 1 || self.u.periodic || self.poles.len() < 2 || self.poles[0].len() < 2 {
            return false;
        }
        if let Some(weights) = &self.weights {
            if weights.windows(2).any(|w| w[0] != w[1]) {
                return false;
            }
        }
        let (lo, hi) = self.poles.iter().flatten().fold((Point::new(f64::INFINITY, f64::INFINITY, f64::INFINITY), Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY)), |(lo, hi), p| {
            (Point::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)), Point::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)))
        });
        let tol = 1e-9 * lo.distance(hi);
        let moved = |a: &[Point], b: &[Point]| {
            let d = b[0] - a[0];
            a.iter().zip(b).all(|(&p, &q)| ((q - p) - d).length() <= tol)
        };
        let scaled = |a: &[Point], b: &[Point]| {
            // (The factor from the first pole and the one farthest from it, the apex from the
            // first poles; a row of one point, a cone's apex, is not taken.)
            let far = (1..a.len()).max_by(|&i, &j| a[i].distance(a[0]).total_cmp(&a[j].distance(a[0]))).unwrap_or(0);
            let (from, to) = (a[far].distance(a[0]), b[far].distance(b[0]));
            if !(from > 0.0) {
                return false;
            }
            let factor = to / from;
            if !(factor > 0.0) || factor == 1.0 {
                return false;
            }
            let apex = Point::ORIGIN + ((b[0] - Point::ORIGIN) - (a[0] - Point::ORIGIN) * factor) * (1.0 / (1.0 - factor));
            a.iter().zip(b).all(|(&p, &q)| (q - (apex + (p - apex) * factor)).length() <= tol)
        };
        self.poles.windows(2).all(|r| moved(&r[0], &r[1]) || scaled(&r[0], &r[1]))
    }

    pub fn v_degree(&self) -> usize {
        self.v.degree
    }

    pub fn u_knot_vector(&self) -> &KnotVector {
        &self.u
    }

    pub fn v_knot_vector(&self) -> &KnotVector {
        &self.v
    }

    pub fn u_knots(&self) -> &[f64] {
        &self.u.knots
    }

    pub fn v_knots(&self) -> &[f64] {
        &self.v.knots
    }

    pub fn u_multiplicities(&self) -> &[usize] {
        &self.u.multiplicities
    }

    pub fn v_multiplicities(&self) -> &[usize] {
        &self.v.multiplicities
    }

    pub fn u_pole_count(&self) -> usize {
        self.poles.len()
    }

    pub fn v_pole_count(&self) -> usize {
        self.poles[0].len()
    }

    pub fn poles(&self) -> &[Vec<Point>] {
        &self.poles
    }

    pub fn pole(&self, i: usize, j: usize) -> Point {
        self.poles[i][j]
    }

    pub fn weights(&self) -> Option<&[Vec<f64>]> {
        self.weights.as_deref().map(|w| w.as_slice())
    }

    pub fn weight(&self, i: usize, j: usize) -> f64 {
        self.weights.as_ref().map_or(1.0, |w| w[i][j])
    }

    pub fn set_pole(&mut self, i: usize, j: usize, p: Point) {
        std::sync::Arc::make_mut(&mut self.poles)[i][j] = p;
        self.patches = Default::default();
        self.flat_knots = Default::default();
        self.net = Default::default();
        self.unrolled = Default::default();
    }

    /// Panics if `weight <= 0`.
    pub fn set_weight(&mut self, i: usize, j: usize, weight: f64) {
        assert!(weight > 0.0, "non-positive weight {weight}");
        let (nu, nv) = (self.u_pole_count(), self.v_pole_count());
        std::sync::Arc::make_mut(self.weights.get_or_insert_with(|| std::sync::Arc::new(vec![vec![1.0; nv]; nu])))[i][j] = weight;
        self.patches = Default::default();
        self.flat_knots = Default::default();
        self.net = Default::default();
        self.unrolled = Default::default();
    }

    /// Raises the degrees without changing the shape.
    pub fn increase_degree(&mut self, u_degree: usize, v_degree: usize) {
        if u_degree > self.u.degree {
            self.set_u_not_periodic();
            let lo_hi = (flatten(&self.u.knots, &self.u.multiplicities), self.poles.len());
            let (lo, hi) = (lo_hi.0[self.u.degree], lo_hi.0[lo_hi.1]);
            let t = u_degree - self.u.degree;
            self.edit_u(|s| {
                s.segment(lo, hi);
                s.elevate(t);
            });
        }
        if v_degree > self.v.degree {
            self.along_v(|s| s.increase_degree(v_degree, s.v.degree));
        }
    }

    /// Restricts the surface to `[u1, u2] x [v1, v2]`, keeping the parametrization.
    pub fn segment(&mut self, u1: f64, u2: f64, v1: f64, v2: f64) {
        self.segment_u(u1, u2);
        self.along_v(|s| s.segment_u(v1, v2));
    }

    /// Restricts the surface to `[u1, u2]` along u (non-periodic and clamped there).
    fn segment_u(&mut self, u1: f64, u2: f64) {
        let snap = |kv: &KnotVector, x: f64| kv.knots.iter().copied().find(|k| (k - x).abs() <= crate::tolerance::PARAMETRIC).unwrap_or(x);
        let (u1, u2) = (snap(&self.u, u1), snap(&self.u, u2));
        if self.u.periodic {
            let periodic = super::knots::Periodic {
                degree: self.u.degree,
                knots: self.u.knots.clone(),
                multiplicities: self.u.multiplicities.clone(),
                poles: self.u_rows(),
            };
            let spline = periodic.unroll(u1, u2);
            let (knots, multiplicities) = super::knots::group(&spline.flat);
            let kv = KnotVector::new(knots, multiplicities, spline.degree);
            self.set_u_rows(spline.poles, kv);
        }
        let flat = flatten(&self.u.knots, &self.u.multiplicities);
        let (lo, hi) = (flat[self.u.degree], flat[self.poles.len()]);
        self.edit_u(|s| s.segment(u1.max(lo), u2.min(hi)));
    }

    pub fn set_u_not_periodic(&mut self) {
        if !self.u.periodic {
            return;
        }
        let (lo, hi) = (self.u.knots[0], self.u.knots[self.u.knots.len() - 1]);
        let periodic = super::knots::Periodic {
            degree: self.u.degree,
            knots: self.u.knots.clone(),
            multiplicities: self.u.multiplicities.clone(),
            poles: self.u_rows(),
        };
        let mut spline = periodic.unroll(lo, hi);
        spline.segment(lo, hi);
        let (knots, multiplicities) = super::knots::group(&spline.flat);
        let kv = KnotVector::new(knots, multiplicities, spline.degree);
        self.set_u_rows(spline.poles, kv);
    }

    pub fn set_v_not_periodic(&mut self) {
        if self.v.periodic {
            self.along_v(|s| s.set_u_not_periodic());
        }
    }
}

impl BSplineSurface {
    /// For a periodic surface, the same surface non-periodic over its period (made on first
    /// use); `None` for a non-periodic one.
    fn unrolled(&self) -> Option<&BSplineSurface> {
        if !self.u.periodic && !self.v.periodic {
            return None;
        }
        self.unrolled.get(|| {
            let mut s = self.clone();
            s.unrolled = Default::default();
            s.set_u_not_periodic();
            s.set_v_not_periodic();
            Some(s)
        })
    }

    /// `(u, v)` moved into the period in each periodic direction.
    fn wrapped(&self, u: f64, v: f64) -> (f64, f64) {
        let wrap = |x: f64, kv: &KnotVector| match kv.periodic {
            true => {
                let (lo, hi) = (kv.knots[0], kv.knots[kv.knots.len() - 1]);
                lo + (x - lo).rem_euclid(hi - lo)
            }
            false => x,
        };
        (wrap(u, &self.u), wrap(v, &self.v))
    }

    /// The rows of poles along u as homogeneous numbers: row `i` holds `w·x, w·y, w·z, w`
    /// of each pole of it.
    fn u_rows(&self) -> Vec<Vec<f64>> {
        (0..self.poles.len())
            .map(|i| {
                (0..self.poles[i].len())
                    .flat_map(|j| {
                        let (p, w) = (self.poles[i][j], self.weight(i, j));
                        [w * p.x, w * p.y, w * p.z, w]
                    })
                    .collect()
            })
            .collect()
    }

    /// Takes poles and weights from homogeneous rows along u, and the u knot vector.
    fn set_u_rows(&mut self, rows: Vec<Vec<f64>>, u: KnotVector) {
        let rational = self.weights.is_some();
        let poles: Vec<Vec<Point>> = rows.iter().map(|r| r.chunks(4).map(|c| Point::new(c[0] / c[3], c[1] / c[3], c[2] / c[3])).collect()).collect();
        let weights: Vec<Vec<f64>> = rows.iter().map(|r| r.chunks(4).map(|c| c[3]).collect()).collect();
        self.poles = std::sync::Arc::new(poles);
        self.weights = rational.then(|| std::sync::Arc::new(weights));
        self.u = u;
        self.patches = Default::default();
        self.flat_knots = Default::default();
        self.net = Default::default();
        self.unrolled = Default::default();
    }

    /// Runs a knot operation along u on the (non-periodic) surface.
    pub(crate) fn edit_u(&mut self, f: impl FnOnce(&mut super::knots::Spline)) {
        let mut spline = super::knots::Spline { degree: self.u.degree, flat: flatten(&self.u.knots, &self.u.multiplicities), poles: self.u_rows() };
        f(&mut spline);
        let (knots, multiplicities) = super::knots::group(&spline.flat);
        let u = KnotVector::new(knots, multiplicities, spline.degree);
        self.set_u_rows(spline.poles, u);
    }

    /// Runs `f` with u and v exchanged.
    pub(crate) fn along_v<R>(&mut self, f: impl FnOnce(&mut BSplineSurface) -> R) -> R {
        let mut swapped = self.swapped();
        let r = f(&mut swapped);
        *self = swapped.swapped();
        r
    }
}


fn locate_knot(knots: &[f64], x: f64, tolerance: f64) -> (usize, usize) {
    if let Some(i) = knots.iter().position(|k| (k - x).abs() <= tolerance) {
        return (i, i);
    }
    match knots.partition_point(|&k| k < x) {
        0 => (0, 0),
        i if i == knots.len() => (i - 1, i - 1),
        i => (i - 1, i),
    }
}

impl BSplineSurface {
    /// The piece between the given knots in each direction (its end polynomials extend it).
    fn local(&self, (a, b): (usize, usize), (c, d): (usize, usize)) -> BSplineSurface {
        let mut piece = self.clone();
        let (u1, u2) = (self.u.knots[a.min(b)], self.u.knots[a.max(b)]);
        let (v1, v2) = (self.v.knots[c.min(d)], self.v.knots[c.max(d)]);
        if u1 < u2 && v1 < v2 {
            piece.segment(u1, u2, v1, v2);
        }
        piece
    }
}

impl crate::geometry::ParametricSurface for BSplineSurface {
    fn bounds(&self) -> (f64, f64, f64, f64) {
        let (u, v) = (&self.u, &self.v);
        // (Clamped ends, as most are, are the first and last knots: found without counting
        // through the knots.)
        let range = |kv: &KnotVector, count: usize| match kv.periodic {
            true => (kv.knots[0], kv.knots[kv.knots.len() - 1]),
            false => {
                let n = kv.knots.len();
                let first = if kv.multiplicities[0] > kv.degree { kv.knots[0] } else { flat_knot(kv, kv.degree) };
                // (The knots number the poles and the degree plus one, as made.)
                (first, if kv.multiplicities[n - 1] > kv.degree { kv.knots[n - 1] } else { flat_knot(kv, count) })
            }
        };
        let ((a, b), (c, d)) = (range(u, self.poles.len()), range(v, self.poles[0].len()));
        (a, b, c, d)
    }
    fn is_u_closed(&self) -> bool {
        if self.u.periodic {
            return true;
        }
        let (a, b) = (&self.poles[0], &self.poles[self.poles.len() - 1]);
        a.iter().zip(b).all(|(p, q)| p.distance(*q) <= crate::tolerance::LINEAR)
    }
    fn is_v_closed(&self) -> bool {
        if self.v.periodic {
            return true;
        }
        let n = self.poles[0].len();
        self.poles.iter().all(|row| row[0].distance(row[n - 1]) <= crate::tolerance::LINEAR)
    }
    fn is_u_periodic(&self) -> bool {
        self.u.periodic
    }
    fn is_v_periodic(&self) -> bool {
        self.v.periodic
    }
    fn u_period(&self) -> Option<f64> {
        let (a, b, _, _) = self.bounds();
        self.u.periodic.then_some(b - a)
    }
    fn v_period(&self) -> Option<f64> {
        let (_, _, a, b) = self.bounds();
        self.v.periodic.then_some(b - a)
    }
    fn continuity(&self) -> Continuity {
        let inner = |kv: &KnotVector| {
            let n = kv.multiplicities.len();
            let m = kv.multiplicities[1..n - 1].iter().copied().max().unwrap_or(0);
            if m == 0 { usize::MAX } else { kv.degree - m }
        };
        match inner(&self.u).min(inner(&self.v)) {
            0 => Continuity::C0,
            1 => Continuity::C1,
            2 => Continuity::C2,
            usize::MAX => Continuity::CN,
            _ => Continuity::C3,
        }
    }
    fn is_cn_u(&self, n: u32) -> bool {
        let m = self.u.multiplicities.len();
        let inner = self.u.multiplicities[1..m - 1].iter().copied().max().unwrap_or(0);
        inner == 0 || (self.u.degree - inner) as u32 >= n
    }
    fn is_cn_v(&self, n: u32) -> bool {
        let m = self.v.multiplicities.len();
        let inner = self.v.multiplicities[1..m - 1].iter().copied().max().unwrap_or(0);
        inner == 0 || (self.v.degree - inner) as u32 >= n
    }
    fn point(&self, u: f64, v: f64) -> Point {
        if let Some(s) = self.unrolled() {
            let (u, v) = self.wrapped(u, v);
            return s.point(u, v);
        }
        if let Some(d) = self.patch_derivatives(u, v, 0) {
            return d.point;
        }
        if let Some((p, _, _)) = self.fast_d1_by_degree(u, v, false) {
            return p;
        }
        let c = self.derivatives(u, v, 0, 0)[0][0];
        Point::new(c[0], c[1], c[2])
    }
    fn d1(&self, u: f64, v: f64) -> (Point, crate::math::Vector, crate::math::Vector) {
        if let Some(s) = self.unrolled() {
            let (u, v) = self.wrapped(u, v);
            return s.d1(u, v);
        }
        if let Some(d) = self.patch_derivatives(u, v, 1) {
            return (d.point, d.du, d.dv);
        }
        if let Some(d) = self.fast_d1_by_degree(u, v, true) {
            return d;
        }
        let d = self.derivatives(u, v, 1, 1);
        let vec = |c: [f64; 3]| crate::math::Vector::new(c[0], c[1], c[2]);
        (Point::new(d[0][0][0], d[0][0][1], d[0][0][2]), vec(d[1][0]), vec(d[0][1]))
    }
    fn d2(&self, u: f64, v: f64) -> crate::geometry::SurfaceD2 {
        if let Some(s) = self.unrolled() {
            let (u, v) = self.wrapped(u, v);
            return s.d2(u, v);
        }
        if let Some(d) = self.patch_derivatives(u, v, 2) {
            return crate::geometry::SurfaceD2 { point: d.point, du: d.du, dv: d.dv, duu: d.duu, dvv: d.dvv, duv: d.duv };
        }
        if let Some(d) = self.fast_d2_by_degree(u, v) {
            return d;
        }
        let d = self.derivatives(u, v, 2, 2);
        let vec = |c: [f64; 3]| crate::math::Vector::new(c[0], c[1], c[2]);
        crate::geometry::SurfaceD2 {
            point: Point::new(d[0][0][0], d[0][0][1], d[0][0][2]),
            du: vec(d[1][0]),
            dv: vec(d[0][1]),
            duu: vec(d[2][0]),
            dvv: vec(d[0][2]),
            duv: vec(d[1][1]),
        }
    }
    fn d3(&self, u: f64, v: f64) -> crate::geometry::SurfaceD3 {
        if let Some(s) = self.unrolled() {
            let (u, v) = self.wrapped(u, v);
            return s.d3(u, v);
        }
        let at = |d: &[[[f64; 3]; 4]; 4], k: usize, l: usize| d[k][l];
        // (From the Bézier patches where there are, as the lower derivatives are.)
        let patched = self.patches().and_then(|p| p.evaluate3(u, v));
        let d: [[[f64; 3]; 4]; 4] = match self.u.degree.max(self.v.degree) {
            _ if patched.is_some() => patched.expect("patched"),
            0..=3 => self.fast_d3::<4, 8>(u, v),
            4..=8 => self.fast_d3::<9, 18>(u, v),
            9..=25 => self.fast_d3::<26, 52>(u, v),
            _ => {
                let g = self.derivatives_to(u, v, 3, 3, 3);
                let mut d = [[[0.0; 3]; 4]; 4];
                for k in 0..4 {
                    for l in 0..4 - k {
                        d[k][l] = g[k][l];
                    }
                }
                d
            }
        };
        let d = [0, 1, 2, 3].map(|k| [0, 1, 2, 3].map(|l| at(&d, k, l)));
        let vec = |c: [f64; 3]| crate::math::Vector::new(c[0], c[1], c[2]);
        crate::geometry::SurfaceD3 {
            point: Point::new(d[0][0][0], d[0][0][1], d[0][0][2]),
            du: vec(d[1][0]),
            dv: vec(d[0][1]),
            duu: vec(d[2][0]),
            dvv: vec(d[0][2]),
            duv: vec(d[1][1]),
            duuu: vec(d[3][0]),
            dvvv: vec(d[0][3]),
            duuv: vec(d[2][1]),
            duvv: vec(d[1][2]),
        }
    }
    fn dn(&self, u: f64, v: f64, nu: u32, nv: u32) -> crate::math::Vector {
        assert!(nu + nv > 0, "derivative of order 0");
        if let Some(s) = self.unrolled() {
            let (u, v) = self.wrapped(u, v);
            return s.dn(u, v, nu, nv);
        }
        let c = self.derivatives(u, v, nu as usize, nv as usize)[nu as usize][nv as usize];
        crate::math::Vector::new(c[0], c[1], c[2])
    }
    fn u_iso(&self, u: f64) -> crate::geometry::curve::Curve {
        if let Some(s) = self.unrolled() {
            let (u, _) = self.wrapped(u, 0.0);
            return s.u_iso(u);
        }
        // Poles along v: the u-combinations of each column, in homogeneous form.
        let flat = flatten(&self.u.knots, &self.u.multiplicities);
        let (n, p) = (self.poles.len(), self.u.degree);
        let t = u.clamp(flat[p], flat[n]);
        let span = flat[..n].partition_point(|&k| k <= t).saturating_sub(1).clamp(p, n - 1);
        let basis = basis_derivatives(&flat, span, t, p, 0);
        let m = self.poles[0].len();
        let (mut poles, mut weights) = (Vec::with_capacity(m), Vec::with_capacity(m));
        for j in 0..m {
            let (mut c, mut w) = ([0.0; 3], 0.0);
            for (i, &b) in basis[0].iter().enumerate() {
                let ii = span - p + i;
                let wi = self.weight(ii, j) * b;
                let q = self.poles[ii][j];
                c[0] += wi * q.x;
                c[1] += wi * q.y;
                c[2] += wi * q.z;
                w += wi;
            }
            poles.push(Point::new(c[0] / w, c[1] / w, c[2] / w));
            weights.push(w);
        }
        let curve = BSplineCurve::new(poles, self.v.knots.clone(), self.v.multiplicities.clone(), self.v.degree);
        crate::geometry::curve::Curve::BSpline(if self.weights.is_some() { curve.with_weights(weights) } else { curve })
    }
    fn v_iso(&self, v: f64) -> crate::geometry::curve::Curve {
        if let Some(s) = self.unrolled() {
            let (_, v) = self.wrapped(0.0, v);
            return s.v_iso(v);
        }
        let swapped = self.swapped();
        swapped.u_iso(v)
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        let (a, b, _, _) = self.bounds();
        a + b - u
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        let (_, _, a, b) = self.bounds();
        a + b - v
    }
    fn u_reverse(&mut self) {
        let (a, b) = (self.u.knots[0], *self.u.knots.last().expect("knots"));
        let (n, p, m0) = (self.poles.len(), self.u.degree, self.u.multiplicities[0]);
        self.u.knots = self.u.knots.iter().rev().map(|&k| a + b - k).collect();
        self.u.multiplicities.reverse();
        if self.u.periodic {
            let old = reversed_pole(n, p, m0);
            self.poles = std::sync::Arc::new((0..n).map(|j| self.poles[old(j)].clone()).collect());
            if let Some(w) = &mut self.weights {
                *w = std::sync::Arc::new((0..n).map(|j| w[old(j)].clone()).collect());
            }
        } else {
            std::sync::Arc::make_mut(&mut self.poles).reverse();
            if let Some(w) = &mut self.weights {
                std::sync::Arc::make_mut(w).reverse();
            }
        }
        self.patches = Default::default();
        self.flat_knots = Default::default();
        self.net = Default::default();
        self.unrolled = Default::default();
    }
    fn v_reverse(&mut self) {
        let (a, b) = (self.v.knots[0], *self.v.knots.last().expect("knots"));
        let (n, p, m0) = (self.poles[0].len(), self.v.degree, self.v.multiplicities[0]);
        self.v.knots = self.v.knots.iter().rev().map(|&k| a + b - k).collect();
        self.v.multiplicities.reverse();
        let periodic = self.v.periodic;
        let old = reversed_pole(n, p, m0);
        let flip = |row: &mut Vec<_>| {
            if periodic {
                *row = (0..n).map(|j| row[old(j)]).collect();
            } else {
                row.reverse();
            }
        };
        for row in std::sync::Arc::make_mut(&mut self.poles) {
            flip(row);
        }
        if let Some(w) = &mut self.weights {
            for row in std::sync::Arc::make_mut(w) {
                if periodic {
                    *row = (0..n).map(|j| row[old(j)]).collect();
                } else {
                    row.reverse();
                }
            }
        }
        self.patches = Default::default();
        self.flat_knots = Default::default();
        self.net = Default::default();
        self.unrolled = Default::default();
    }
    fn resolution(&self, tolerance: f64) -> (f64, f64) {
        let (a, b, c, d) = self.bounds();
        let size = self.poles.iter().flatten().fold(0.0f64, |m, p| m.max((*p - Point::ORIGIN).length())) * 2.0;
        let k = (self.u.degree.max(self.v.degree) as f64) * size.max(1e-300);
        (tolerance * (b - a) / k, tolerance * (d - c) / k)
    }
}

impl BSplineSurface {
    /// The same surface with u and v exchanged.
    fn swapped(&self) -> BSplineSurface {
        let (n, m) = (self.poles.len(), self.poles[0].len());
        let poles = std::sync::Arc::new((0..m).map(|j| (0..n).map(|i| self.poles[i][j]).collect()).collect());
        let weights = self.weights.as_ref().map(|w| std::sync::Arc::new((0..m).map(|j| (0..n).map(|i| w[i][j]).collect()).collect()));
        BSplineSurface { poles, weights, u: self.v.clone(), v: self.u.clone(), patches: Default::default(), unrolled: Default::default(), flat_knots: Default::default(), net: Default::default() }
    }
}


impl Transformable for BSplineSurface {
    fn transformed(&self, t: &Transform) -> Self {
        if *t == Transform::IDENTITY {
            return self.clone();
        }
        let poles = std::sync::Arc::new(self.poles.iter().map(|row| row.iter().map(|p| p.transformed(t)).collect()).collect());
        let moved = BSplineSurface { poles, weights: self.weights.clone(), u: self.u.clone(), v: self.v.clone(), patches: Default::default(), unrolled: Default::default(), flat_knots: Default::default(), net: Default::default() };
        // (A screw strip moved rigidly is the moved segment along the moved screw.)
        match self.screw_strip().and_then(|s| s.transformed(t)) {
            Some(strip) => moved.with_screw_strip(strip),
            None => moved,
        }
    }
}

impl AffineTransformable for BSplineSurface {
    fn affine_transformed(&self, t: &AffineTransform) -> Self {
        // Affine maps commute with (rational) B-spline evaluation: map the poles.
        let poles = std::sync::Arc::new(self.poles.iter().map(|row| row.iter().map(|p| p.affine_transformed(t)).collect()).collect());
        BSplineSurface { poles, weights: self.weights.clone(), u: self.u.clone(), v: self.v.clone(), patches: Default::default(), unrolled: Default::default(), flat_knots: Default::default(), net: Default::default() }
    }
}

#[cfg(test)]
mod fast_evaluation_tests {
    use super::*;
    use crate::geometry::{ParametricCurve, ParametricSurface};

    #[test]
    fn fast_curve_derivatives_match_the_general_ones() {
        let poles: Vec<Point> = (0..7).map(|i| Point::new(i as f64, (i as f64 * 0.7).sin(), (i * i) as f64 * 0.1)).collect();
        let plain = BSplineCurve::new(poles, vec![0.0, 0.3, 0.5, 1.0], vec![4, 2, 1, 4], 3);
        let rational = plain.clone().with_weights((0..7).map(|i| 1.0 + 0.2 * (i % 3) as f64).collect());
        for curve in [plain, rational] {
            for i in -3..=43 {
                let t = i as f64 / 40.0;
                let general = curve.derivatives(t, 2);
                let (p, d1, d2) = curve.d2(t);
                let close = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() <= 1e-12 * (1.0 + b[k].abs()));
                assert!(close([p.x, p.y, p.z], general[0]) && close([d1.x, d1.y, d1.z], general[1]) && close([d2.x, d2.y, d2.z], general[2]), "at {t}");
                assert_eq!(curve.point(t), p);
                assert_eq!(curve.d1(t).1, d1);
            }
        }
    }

    /// Poles moved by up to an error turn the normal by no more than `normal_error` says, and
    /// some way of moving them by about as much.
    #[test]
    fn a_normal_turns_as_far_as_its_poles_errors_allow() {
        let knots = |n: usize| KnotVector::new((0..n).map(|i| i as f64).collect(), (0..n).map(|i| if i == 0 || i + 1 == n { 4 } else { 1 }).collect(), 3);
        let at = |i: usize, j: usize| Point::new(0.02 * i as f64, 0.5 * j as f64, 0.01 * (i as f64 * 0.8).sin() + 0.1 * (j as f64 * 0.6).cos());
        let (u, v) = (knots(5), knots(4));
        let (nu, nv) = (7, 6);
        let error = 1e-9;
        let plain = BSplineSurface::new((0..nu).map(|i| (0..nv).map(|j| at(i, j)).collect()).collect(), u, v);
        let rational = plain.clone().with_weights((0..nu).map(|i| (0..nv).map(|j| 1.0 + 0.3 * ((i + 2 * j) % 3) as f64).collect()).collect());
        for surface in [plain, rational] {
            for (u, v) in [(0.0, 0.0), (0.3, 1.7), (2.0, 1.0), (3.9, 2.2), (4.0, 3.0)] {
                let (_, a, b) = surface.d1(u, v);
                let n = a.cross(b).normalized();
                let bound = surface.normal_error(u, v, error);
                let mut most = 0.0f64;
                for pattern in 0..512usize {
                    let mut moved = surface.clone();
                    for i in 0..nu {
                        for j in 0..nv {
                            // (Alternating along u, along v, or neither, over a scatter of signs.)
                            let sign = (pattern & 1) * i + (pattern >> 1 & 1) * j + (pattern >> 2) * (i * 7 + j * 3 + i * j) / 5;
                            moved.set_pole(i, j, surface.pole(i, j) + n * if sign % 2 == 0 { error } else { -error });
                        }
                    }
                    let (_, a, b) = moved.d1(u, v);
                    most = most.max(n.cross(a.cross(b).normalized()).length());
                }
                assert!(most <= bound * (1.0 + 1e-6), "at ({u}, {v}): {most:e} against {bound:e}");
                assert!(most >= 0.3 * bound, "at ({u}, {v}): {most:e} against {bound:e}");
            }
        }
    }

    #[test]
    fn segments_match_the_general_derivatives() {
        // Periodic, unclamped ends, degree 5, a knot of full multiplicity; rational and not;
        // 2D too; inside and outside the range.
        let poles: Vec<Point> = (0..9).map(|i| Point::new((i as f64 * 0.8).cos() * 3.0, (i as f64 * 0.8).sin() * 2.0, (i % 4) as f64 * 0.3)).collect();
        // (With whether to check outside the range too: not for the fitted-like curve, whose
        // short end span, extrapolated 100 times its length, magnifies rounding.)
        let curves = [
            BSplineCurve::new_periodic(poles.clone(), (0..=9).map(|i| i as f64 * 0.5).collect(), vec![1; 10], 3),
            BSplineCurve::new(poles.clone(), vec![0.0, 0.1, 0.2, 0.5, 0.8, 0.9, 1.0], vec![1, 1, 2, 3, 2, 1, 3], 3),
            BSplineCurve::new(poles[..6].to_vec(), vec![0.0, 1.0], vec![6, 6], 5),
            BSplineCurve::new(poles[..4].to_vec(), vec![0.0, 1.0, 2.0, 3.0], vec![2, 1, 1, 2], 1),
            // Like a fitted curve: many poles, uneven knots, two nearly together.
            {
                let n = 200;
                let poles: Vec<Point> = (0..n).map(|i| Point::new(i as f64 * 0.1, (i as f64 * 0.37).sin(), (i as f64 * 0.11).cos())).collect();
                let mut knots: Vec<f64> = (0..=n - 3).map(|i| (i as f64 / (n - 3) as f64).powf(1.3)).collect();
                knots[50] = knots[49] + 1e-9;
                let mut mults = vec![1; knots.len()];
                mults[0] = 4;
                *mults.last_mut().unwrap() = 4;
                BSplineCurve::new(poles, knots, mults, 3)
            },
        ];
        let count = curves.len();
        for (k, plain) in curves.into_iter().enumerate() {
            let range = if k + 1 == count { 0..=40 } else { -5..=45 };
            let rational = plain.clone().with_weights((0..plain.poles().len()).map(|i| 0.7 + 0.2 * (i % 3) as f64).collect());
            for curve in [plain, rational] {
                let (a, b) = (curve.first_parameter(), curve.last_parameter());
                for i in range.clone() {
                    let t = a + (b - a) * i as f64 / 40.0;
                    let general = curve.derivatives(t, 2);
                    let (p, d1, d2) = curve.d2(t);
                    let scale = 1.0 + general[0].iter().fold(0.0f64, |m, x| m.max(x.abs()));
                    // (Each order to its own size: a short span's derivatives are large.)
                    let close = |a: [f64; 3], b: [f64; 3]| {
                        let size = 1.0 + b.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                        (0..3).all(|k| (a[k] - b[k]).abs() <= 1e-10 * size)
                    };
                    assert!(close([p.x, p.y, p.z], general[0]) && close([d1.x, d1.y, d1.z], general[1]) && close([d2.x, d2.y, d2.z], general[2]), "at {t}: {p:?} {d1:?} {d2:?} vs {general:?}");
                    assert!(curve.point(t).distance(p) <= 1e-14 * scale);
                }
                let flat: BSplineCurve<Point2> = BSplineCurve::new(
                    curve.poles().iter().take(4).map(|p| Point2::new(p.x, p.y)).collect(),
                    vec![0.0, 1.0],
                    vec![4, 4],
                    3,
                );
                let q = flat.point(0.3);
                let g = flat.derivatives(0.3, 0)[0];
                assert!((q.x - g[0]).abs() <= 1e-12 && (q.y - g[1]).abs() <= 1e-12);
            }
        }
    }

    #[test]
    fn fast_point_and_derivatives_match_the_general_ones() {
        // Degrees 3 x 2, an inner knot of multiplicity 2 along u, rational and not.
        let u = KnotVector::new(vec![0.0, 0.4, 1.0], vec![4, 2, 4], 3);
        let v = KnotVector::new(vec![-1.0, 0.0, 2.0], vec![3, 1, 3], 2);
        let poles: Vec<Vec<Point>> = (0..6)
            .map(|i| (0..4).map(|j| Point::new(i as f64, j as f64 + 0.3 * (i as f64).sin(), ((i * j) as f64).cos())).collect())
            .collect();
        let plain = BSplineSurface::new(poles, u, v);
        let weights: Vec<Vec<f64>> = (0..6).map(|i| (0..4).map(|j| 1.0 + 0.1 * ((i + 2 * j) % 5) as f64).collect()).collect();
        let rational = plain.clone().with_weights(weights);
        for surface in [plain, rational] {
            for i in -2..=22 {
                for j in -2..=22 {
                    let (s, t) = (i as f64 / 20.0, -1.0 + 3.0 * j as f64 / 20.0);
                    let general = surface.derivatives(s, t, 1, 1);
                    let (p, du, dv) = surface.d1(s, t);
                    let close = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() <= 1e-12 * (1.0 + b[k].abs()));
                    assert!(close([p.x, p.y, p.z], general[0][0]), "point at {s} {t}");
                    assert!(close([du.x, du.y, du.z], general[1][0]), "du at {s} {t}");
                    assert!(close([dv.x, dv.y, dv.z], general[0][1]), "dv at {s} {t}");
                    assert!(surface.point(s, t).distance(p) <= 1e-14 * (1.0 + p.distance(Point::ORIGIN)));
                    let general = surface.derivatives(s, t, 2, 2);
                    let d2 = surface.d2(s, t);
                    let c = |v: crate::math::Vector| [v.x, v.y, v.z];
                    assert!(close(c(d2.duu), general[2][0]) && close(c(d2.dvv), general[0][2]) && close(c(d2.duv), general[1][1]), "second derivatives at {s} {t}");
                    assert!(close(c(d2.du), general[1][0]) && close(c(d2.dv), general[0][1]) && close([d2.point.x, d2.point.y, d2.point.z], general[0][0]));
                }
            }
        }
    }

    #[test]
    fn patches_match_the_general_derivatives() {
        // Unclamped ends, a knot of full multiplicity, degree 5 (the larger arrays), a
        // single span; rational and not; inside and outside the bounds. (Up to the third
        // derivatives.)
        let cases = [
            (KnotVector::new(vec![0.0, 0.1, 0.2, 0.5, 0.8, 0.9, 1.0], vec![1, 1, 2, 3, 1, 1, 2], 3), KnotVector::new(vec![0.0, 1.0], vec![6, 6], 5)),
            (KnotVector::new(vec![2.0, 3.0], vec![2, 2], 1), KnotVector::new(vec![0.0, 0.25, 0.5, 1.0], vec![3, 2, 1, 3], 2)),
        ];
        for (u, v) in cases {
            let count = |kv: &KnotVector| kv.multiplicities.iter().sum::<usize>() - kv.degree - 1;
            let (nu, nv) = (count(&u), count(&v));
            let poles: Vec<Vec<Point>> = (0..nu)
                .map(|i| (0..nv).map(|j| Point::new(i as f64 + 0.2 * (j as f64).sin(), j as f64, ((i * j) as f64 * 0.7).cos())).collect())
                .collect();
            let plain = BSplineSurface::new(poles, u, v);
            let weights: Vec<Vec<f64>> = (0..nu).map(|i| (0..nv).map(|j| 0.6 + 0.15 * ((i + 3 * j) % 5) as f64).collect()).collect();
            let rational = plain.clone().with_weights(weights);
            for surface in [plain, rational] {
                let (u0, u1, v0, v1) = surface.bounds();
                for i in -3..=33 {
                    for j in -3..=33 {
                        let (s, t) = (u0 + (u1 - u0) * i as f64 / 30.0, v0 + (v1 - v0) * j as f64 / 30.0);
                        let general = surface.derivatives(s, t, 2, 2);
                        let d2 = surface.d2(s, t);
                        let scale = 1.0 + general[0][0].iter().fold(0.0f64, |m, x| m.max(x.abs()));
                        let close = |a: crate::math::Vector, b: [f64; 3]| (a.x - b[0]).abs().max((a.y - b[1]).abs()).max((a.z - b[2]).abs()) <= 1e-10 * scale;
                        let p = d2.point;
                        assert!(close(crate::math::Vector::new(p.x, p.y, p.z), general[0][0]), "point at {s} {t}");
                        assert!(close(d2.du, general[1][0]) && close(d2.dv, general[0][1]), "first derivatives at {s} {t}");
                        assert!(close(d2.duu, general[2][0]) && close(d2.dvv, general[0][2]) && close(d2.duv, general[1][1]), "second derivatives at {s} {t}");
                        let (q, du, _) = surface.d1(s, t);
                        assert!(q.distance(p) <= 1e-14 * scale && (du - d2.du).length() <= 1e-12 * scale);
                        let third = surface.derivatives_to(s, t, 3, 3, 3);
                        let d3 = surface.d3(s, t);
                        let close3 = |a: crate::math::Vector, b: [f64; 3]| (a.x - b[0]).abs().max((a.y - b[1]).abs()).max((a.z - b[2]).abs()) <= 1e-9 * scale;
                        assert!(close(d3.duu, third[2][0]) && close(d3.duv, third[1][1]) && close(d3.dvv, third[0][2]), "second derivatives (d3) at {s} {t}");
                        assert!(close3(d3.duuu, third[3][0]) && close3(d3.duuv, third[2][1]) && close3(d3.duvv, third[1][2]) && close3(d3.dvvv, third[0][3]), "third derivatives at {s} {t}");
                    }
                }
            }
        }
    }

    /// Rows evaluated at once agree with single evaluations to the last bit (in and out of
    /// bounds, rational and not, low and high degree, periodic).
    #[test]
    fn rows_match_single_evaluations() {
        let cases = [
            (KnotVector::new(vec![0.0, 0.1, 0.2, 0.5, 0.8, 0.9, 1.0], vec![1, 1, 2, 3, 1, 1, 2], 3), KnotVector::new(vec![0.0, 1.0], vec![6, 6], 5)),
            (KnotVector::new(vec![2.0, 3.0], vec![2, 2], 1), KnotVector::new(vec![0.0, 0.25, 0.5, 1.0], vec![3, 2, 1, 3], 2)),
            (KnotVector::new(vec![0.0, 0.5, 1.0], vec![4, 2, 4], 3), KnotVector::new(vec![0.0, 0.3, 0.6, 1.0], vec![4, 1, 1, 4], 3)),
        ];
        let bits = |p: Point| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
        let vbits = |p: crate::math::Vector| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
        for (u, v) in cases {
            let count = |kv: &KnotVector| kv.multiplicities.iter().sum::<usize>() - kv.degree - 1;
            let (nu, nv) = (count(&u), count(&v));
            let poles: Vec<Vec<Point>> = (0..nu)
                .map(|i| (0..nv).map(|j| Point::new(i as f64 + 0.2 * (j as f64).sin(), j as f64, ((i * j) as f64 * 0.7).cos())).collect())
                .collect();
            let plain = BSplineSurface::new(poles, u, v);
            let weights: Vec<Vec<f64>> = (0..nu).map(|i| (0..nv).map(|j| 0.6 + 0.15 * ((i + 3 * j) % 5) as f64).collect()).collect();
            let rational = plain.clone().with_weights(weights);
            // Periodic in u: 6 poles along u, the net's rows reused.
            let around = KnotVector::periodic(vec![0.0, 0.2, 0.4, 0.6, 0.8, 0.9, 1.0], vec![1; 7], 3);
            let periodic_poles: Vec<Vec<Point>> = (0..6).map(|i| (0..nv).map(|j| Point::new((i as f64).cos() * 3.0, (i as f64).sin() * 3.0, j as f64 + 0.1 * i as f64)).collect()).collect();
            let periodic = BSplineSurface::new(periodic_poles, around, plain.v.clone());
            for surface in [plain, rational, periodic] {
                let (u0, u1, v0, v1) = surface.bounds();
                let us: Vec<f64> = (-3..=33).map(|i| u0 + (u1 - u0) * i as f64 / 30.0).collect();
                for j in -3..=33 {
                    let t = v0 + (v1 - v0) * j as f64 / 30.0;
                    let rows = surface.d1_along_u(&us, t);
                    let points = surface.points_along_u(&us, t);
                    for ((&s, (p, du, dv)), q) in us.iter().zip(rows).zip(points) {
                        let (p1, du1, dv1) = surface.d1(s, t);
                        assert_eq!((bits(p), vbits(du), vbits(dv)), (bits(p1), vbits(du1), vbits(dv1)), "d1 at {s} {t}");
                        assert_eq!(bits(q), bits(surface.point(s, t)), "point at {s} {t}");
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod move_tests {
    use super::*;

    fn wavy(rational: bool) -> BSplineCurve {
        let poles: Vec<Point> = (0..7).map(|i| Point::new(i as f64, (i as f64 * 0.7).sin(), 0.1 * i as f64)).collect();
        let curve = BSplineCurve::new(poles, vec![0.0, 0.3, 0.5, 1.0], vec![4, 2, 1, 4], 3);
        if rational { curve.with_weights((0..7).map(|i| 1.0 + 0.2 * (i % 3) as f64).collect()) } else { curve }
    }

}
